"""Reproducible dose x parameter-uncertainty sweeps and run-manifest output.

Executes matched ``(BAP, EPSP, BAC[, CaBurst])`` triads across scenarios
defined in ``configs/*.yaml`` using deterministic Latin Hypercube Sampling
(LHS) over normalized dose strata. Every simulated triad—including solver
failures and physiologically invalid runs—is preserved in both the flat CSV
table and the machine-readable JSON manifest.

Outputs written to ``--output-dir`` (Git-ignored under ``results/``):
- ``sweep_results.csv``: one row per triad (dose, sampled/applied params, status,
  reasons, flags, and v1.0.0 coupling metrics).
- ``sweep_manifest.json``: full provenance (revisions, config SHA-256 hashes,
  sampling design, seed, environment, status counts, per-scenario summaries,
  sensitivity correlations, and output SHA-256 digests).
- ``dose_response_coupling.png``: dose-response median/IQR curves across all
  scenarios.
- ``scenario_effect_distributions.png``: ``dose = 1.0`` effect distributions
  with explicit validity denominators.
- ``parameter_sensitivity.png``: Spearman rank correlations between sampled
  parameters and co-primary coupling metrics for multi-parameter scenarios.
"""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import time
from typing import Any, Callable, Sequence

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from src.effectors import (
    EffectorConfig,
    ParameterSpec,
    ScenarioSpec,
    build_perturbation_fn,
    describe_config_summary,
    load_effector_config,
)
from src.metrics import METRIC_SPEC_VERSION, compute_coupling_metrics
from src.protocols import (
    BACProtocolConfig,
    MODELDB_ACCESSION,
    MODEL_REVISION,
    RecordingMode,
    run_bac_protocol,
)


DEFAULT_DOSE_LEVELS = (0.0, 0.25, 0.5, 0.75, 1.0)
METRIC_COLUMNS = (
    "delta_spike_synergy",
    "delta_soma_depol_area_mV_ms",
    "delta_distal_depol_area_mV_ms",
    "delta_hotzone_depol_area_mV_ms",
    "delta_distal_peak_boost_mV",
    "delta_distal_plateau_dur_ms",
    "delta_hotzone_peak_boost_mV",
    "delta_hotzone_plateau_dur_ms",
    "delta_distal_cai_integral_mM_ms",
    "delta_hotzone_cai_integral_mM_ms",
    "bap_soma_spike_count",
    "epsp_soma_spike_count",
    "bac_soma_spike_count",
    "caburst_soma_spike_count",
    "caburst_soma_depol_area_mV_ms",
    "caburst_distal_peak_mV",
    "caburst_distal_plateau_dur_ms",
    "epsp_soma_peak_delta_mV",
    "epsp_distal_peak_delta_mV",
    "epsp_transfer_ratio",
    "bap_soma_peak_delta_mV",
    "bap_distal_peak_delta_mV",
    "bap_invasion_ratio",
    "spike_synergy_ratio",
    "soma_area_synergy_index",
    "distal_area_synergy_index",
    "hotzone_area_synergy_index",
)


@dataclass(frozen=True)
class SweepTask:
    """Single reproducible triad job."""

    run_id: str
    effector: str
    scenario_name: str
    config_path: str
    config_sha256: str
    dose: float
    sample_index: int
    sampled_params: dict[str, float]
    include_caburst: bool
    recording_mode: RecordingMode


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def latin_hypercube_samples(
    params: Sequence[ParameterSpec], n: int, rng: np.random.Generator
) -> list[dict[str, float]]:
    """Generate ``n`` stratified Latin Hypercube samples for ``params`` (pure NumPy)."""
    if n <= 0:
        return []
    if not params:
        return [{} for _ in range(n)]

    columns: dict[str, np.ndarray] = {}
    for p in params:
        if p.distribution != "uniform":
            raise ValueError(f"Unsupported distribution {p.distribution!r} for {p.name}")
        perm = rng.permutation(n)
        u = (perm + rng.random(n)) / float(n)
        columns[p.name] = p.lower + u * (p.upper - p.lower)

    return [{p.name: float(columns[p.name][i]) for p in params} for i in range(n)]


def build_sweep_tasks(
    configs: Sequence[EffectorConfig],
    *,
    dose_levels: Sequence[float] = DEFAULT_DOSE_LEVELS,
    n_samples_per_dose: int = 8,
    seed: int = 20261218,
    include_caburst: bool = True,
    recording_mode: RecordingMode = "cvode_exact_tstop",
    scenario_filter: set[str] | None = None,
) -> list[SweepTask]:
    """Build deterministic sweep tasks spawned independently per scenario."""
    if n_samples_per_dose < 1:
        raise ValueError("n_samples_per_dose must be >= 1")
    for d in dose_levels:
        if d < 0.0 or d > 1.0:
            raise ValueError(f"dose level must be in [0.0, 1.0], got {d}")

    master_ss = np.random.SeedSequence(seed)
    all_scenarios: list[tuple[EffectorConfig, ScenarioSpec]] = []
    for cfg in configs:
        for scen in cfg.scenarios:
            if scenario_filter is not None and scen.name not in scenario_filter:
                continue
            all_scenarios.append((cfg, scen))
    if not all_scenarios:
        raise ValueError("No matching scenarios selected for sweep")

    child_seeds = master_ss.spawn(len(all_scenarios))
    tasks: list[SweepTask] = []
    run_counter = 0
    for (cfg, scen), child_ss in zip(all_scenarios, child_seeds):
        scen_rng = np.random.default_rng(child_ss)
        for dose in dose_levels:
            dose_f = float(dose)
            if dose_f == 0.0:
                # Dose=0 is an exact deterministic identity; one anchor run suffices.
                sample_dicts = [{p.name: 0.0 for p in scen.parameters}]
            else:
                sample_dicts = latin_hypercube_samples(
                    scen.parameters, n_samples_per_dose, scen_rng
                )
            for s_idx, sampled in enumerate(sample_dicts):
                run_counter += 1
                tasks.append(
                    SweepTask(
                        run_id=f"run_{run_counter:04d}",
                        effector=cfg.effector,
                        scenario_name=scen.name,
                        config_path=cfg.config_path,
                        config_sha256=cfg.config_sha256,
                        dose=dose_f,
                        sample_index=s_idx,
                        sampled_params=sampled,
                        include_caburst=include_caburst,
                        recording_mode=recording_mode,
                    )
                )
    return tasks


def execute_task(task: SweepTask) -> dict[str, Any]:
    """Execute one triad task and return a flat, JSON-serializable result record."""
    t0 = time.perf_counter()
    row: dict[str, Any] = {
        "run_id": task.run_id,
        "effector": task.effector,
        "scenario": task.scenario_name,
        "config_sha256": task.config_sha256,
        "dose": task.dose,
        "sample_index": task.sample_index,
        "sampled_params_json": json.dumps(task.sampled_params, sort_keys=True),
        "applied_params_json": "{}",
        "status": "solver_failure",
        "reasons_json": "[]",
        "flags_json": "[]",
        "metric_notes_json": "{}",
        "spec_version": METRIC_SPEC_VERSION,
        "elapsed_s": 0.0,
    }
    for col in METRIC_COLUMNS:
        row[col] = None

    try:
        cfg = load_effector_config(Path(task.config_path))
        scen = cfg.get_scenario(task.scenario_name)
        pert_fn, applied = build_perturbation_fn(
            scen, task.dose, task.sampled_params, tstop_ms=600.0
        )
        row["applied_params_json"] = json.dumps(applied, sort_keys=True)

        bap = run_bac_protocol(
            BACProtocolConfig(mode="BAP", recording_mode=task.recording_mode),
            perturbation_fn=pert_fn,
        )
        epsp = run_bac_protocol(
            BACProtocolConfig(mode="EPSP", recording_mode=task.recording_mode),
            perturbation_fn=pert_fn,
        )
        bac = run_bac_protocol(
            BACProtocolConfig(mode="BAC", recording_mode=task.recording_mode),
            perturbation_fn=pert_fn,
        )
        cab_traces = None
        if task.include_caburst:
            cab = run_bac_protocol(
                BACProtocolConfig(mode="CaBurst", recording_mode=task.recording_mode),
                perturbation_fn=pert_fn,
            )
            cab_traces = cab.traces

        cm = compute_coupling_metrics(
            bap.traces, epsp.traces, bac.traces, caburst_traces=cab_traces
        )
        cm_dict = cm.to_dict()
        row["status"] = cm.status
        row["reasons_json"] = json.dumps(cm.reasons)
        row["flags_json"] = json.dumps(cm.flags)
        row["metric_notes_json"] = json.dumps(cm.metric_notes, sort_keys=True)
        row["spec_version"] = cm.spec_version
        for col in METRIC_COLUMNS:
            row[col] = cm_dict.get(col)
    except Exception as exc:  # Preserve every failure with explicit reason.
        row["status"] = "solver_failure"
        row["reasons_json"] = json.dumps([f"exception:{type(exc).__name__}:{exc}"])
    finally:
        row["elapsed_s"] = round(time.perf_counter() - t0, 4)

    return row


def _average_ranks(values: np.ndarray) -> np.ndarray:
    order = np.argsort(values, kind="mergesort")
    ranks = np.empty(len(values), dtype=float)
    i = 0
    while i < len(values):
        j = i
        while j + 1 < len(values) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_rank
        i = j + 1
    return ranks


def spearman_corr(x: Sequence[float], y: Sequence[float]) -> float | None:
    """Pure-NumPy Spearman rank correlation; returns ``None`` if constant or n < 4."""
    xa = np.asarray(x, dtype=float)
    ya = np.asarray(y, dtype=float)
    mask = np.isfinite(xa) & np.isfinite(ya)
    if int(np.sum(mask)) < 4:
        return None
    rx = _average_ranks(xa[mask])
    ry = _average_ranks(ya[mask])
    rx = rx - np.mean(rx)
    ry = ry - np.mean(ry)
    denom = float(np.sqrt(np.sum(rx * rx) * np.sum(ry * ry)))
    if denom == 0.0:
        return None
    return float(np.sum(rx * ry) / denom)


def _summarize_numeric(values: list[float]) -> dict[str, float | int | None]:
    if not values:
        return {"n": 0, "median": None, "q25": None, "q75": None, "min": None, "max": None}
    arr = np.asarray(values, dtype=float)
    return {
        "n": int(len(arr)),
        "median": float(np.median(arr)),
        "q25": float(np.percentile(arr, 25)),
        "q75": float(np.percentile(arr, 75)),
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
    }


def summarize_results(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Compute per-scenario validity counts, dose=1 effect stats, and sensitivity."""
    status_counts = dict(Counter(r["status"] for r in rows))
    by_scenario: dict[str, list[dict[str, Any]]] = {}
    for r in rows:
        by_scenario.setdefault(r["scenario"], []).append(r)

    # Zero-dose reference values per scenario for directional shift comparisons.
    scenario_summaries: dict[str, Any] = {}
    key_metrics = (
        "delta_spike_synergy",
        "delta_soma_depol_area_mV_ms",
        "delta_distal_depol_area_mV_ms",
        "delta_hotzone_depol_area_mV_ms",
        "delta_hotzone_cai_integral_mM_ms",
        "epsp_transfer_ratio",
        "bap_invasion_ratio",
        "caburst_soma_spike_count",
    )

    for scen_name, srows in sorted(by_scenario.items()):
        s_counts = dict(Counter(r["status"] for r in srows))
        invalid_reasons: Counter[str] = Counter()
        for r in srows:
            if r["status"] != "valid":
                for reason in json.loads(r["reasons_json"]):
                    invalid_reasons[reason] += 1

        zero_rows = [r for r in srows if r["dose"] == 0.0 and r["status"] == "valid"]
        baseline_ref: dict[str, float | None] = {}
        if zero_rows:
            for km in key_metrics:
                val = zero_rows[0].get(km)
                baseline_ref[km] = float(val) if val is not None else None

        dose1_valid = [r for r in srows if r["dose"] == 1.0 and r["status"] == "valid"]
        dose1_stats = {
            km: _summarize_numeric(
                [float(r[km]) for r in dose1_valid if r.get(km) is not None]
            )
            for km in key_metrics
        }

        direction_counts_dose1: dict[str, dict[str, int]] = {}
        for km in key_metrics:
            bval = baseline_ref.get(km)
            if bval is None:
                continue
            inc = dec = same = 0
            tol = 1e-6 if "cai" not in km else 1e-9
            for r in dose1_valid:
                rv = r.get(km)
                if rv is None:
                    continue
                diff = float(rv) - bval
                if diff > tol:
                    inc += 1
                elif diff < -tol:
                    dec += 1
                else:
                    same += 1
            direction_counts_dose1[km] = {
                "increase": inc,
                "decrease": dec,
                "unchanged": same,
            }

        # Spearman rank sensitivity over valid non-zero runs using effective applied dose*param.
        nonzero_valid = [r for r in srows if r["dose"] > 0.0 and r["status"] == "valid"]
        param_names: list[str] = []
        if nonzero_valid:
            param_names = sorted(json.loads(nonzero_valid[0]["applied_params_json"]).keys())
        sensitivity: dict[str, dict[str, float | None]] = {}
        for pname in param_names:
            x = [float(json.loads(r["applied_params_json"])[pname]) for r in nonzero_valid]
            sensitivity[pname] = {}
            for km in (
                "delta_spike_synergy",
                "delta_soma_depol_area_mV_ms",
                "delta_hotzone_depol_area_mV_ms",
                "delta_hotzone_cai_integral_mM_ms",
            ):
                pairs = [
                    (xi, float(r[km]))
                    for xi, r in zip(x, nonzero_valid)
                    if r.get(km) is not None
                ]
                sensitivity[pname][km] = (
                    spearman_corr([p[0] for p in pairs], [p[1] for p in pairs])
                    if pairs
                    else None
                )

        scenario_summaries[scen_name] = {
            "effector": srows[0]["effector"],
            "total_runs": len(srows),
            "status_counts": s_counts,
            "nonvalid_reasons": dict(invalid_reasons),
            "baseline_dose0": baseline_ref,
            "dose1_valid_stats": dose1_stats,
            "dose1_direction_vs_dose0": direction_counts_dose1,
            "spearman_sensitivity_nonzero_valid": sensitivity,
        }

    return {
        "total_runs": len(rows),
        "status_counts": status_counts,
        "scenarios": scenario_summaries,
    }


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fieldnames = [
        "run_id",
        "effector",
        "scenario",
        "config_sha256",
        "dose",
        "sample_index",
        "status",
        "reasons_json",
        "flags_json",
        "metric_notes_json",
        "spec_version",
        "elapsed_s",
        "sampled_params_json",
        "applied_params_json",
        *METRIC_COLUMNS,
    ]
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow({k: r.get(k) for k in fieldnames})


def _plot_dose_response(output_path: Path, rows: list[dict[str, Any]]) -> None:
    panels = [
        ("delta_spike_synergy", "Spike synergy\nN_BAC - (N_BAP + N_EPSP)"),
        ("delta_soma_depol_area_mV_ms", "Soma depol. area synergy\n(mV·ms)"),
        ("delta_hotzone_depol_area_mV_ms", "Hot-zone (777 μm) area synergy\n(mV·ms)"),
        ("delta_hotzone_cai_integral_mM_ms", "Hot-zone [Ca²⁺] integral synergy\n(mM·ms)"),
    ]
    palette = {
        "psychedelic_im_down": "#d95f02",
        "psychedelic_im_up": "#7570b3",
        "psychedelic_bg_drive": "#e6ab02",
        "psychedelic_im_down_plus_drive": "#b2182b",
        "psychedelic_im_up_plus_drive": "#984ea3",
        "anesthetic_ih_down": "#1b9e77",
        "anesthetic_ih_up": "#66a61e",
        "anesthetic_ca_down": "#2166ac",
        "anesthetic_dendritic_shunt": "#4393c3",
        "anesthetic_combined_decoupling": "#053061",
    }

    by_scen: dict[str, list[dict[str, Any]]] = {}
    for r in rows:
        if r["status"] == "valid":
            by_scen.setdefault(r["scenario"], []).append(r)

    fig, axes = plt.subplots(2, 2, figsize=(13, 8.5), sharex=True)
    for ax, (metric, ylabel) in zip(axes.flat, panels):
        baseline_val: float | None = None
        for scen_name, srows in sorted(by_scen.items()):
            doses = sorted({float(r["dose"]) for r in srows})
            meds, q25s, q75s = [], [], []
            xs = []
            for d in doses:
                vals = [
                    float(r[metric])
                    for r in srows
                    if float(r["dose"]) == d and r.get(metric) is not None
                ]
                if not vals:
                    continue
                xs.append(d)
                meds.append(float(np.median(vals)))
                q25s.append(float(np.percentile(vals, 25)))
                q75s.append(float(np.percentile(vals, 75)))
                if d == 0.0 and baseline_val is None:
                    baseline_val = meds[-1]
            if not xs:
                continue
            color = palette.get(scen_name, "#555555")
            ls = "-" if "psychedelic" in scen_name else "--"
            ax.plot(xs, meds, marker="o", markersize=3.5, linestyle=ls, color=color, label=scen_name)
            ax.fill_between(xs, q25s, q75s, color=color, alpha=0.10)
        if baseline_val is not None:
            ax.axhline(baseline_val, color="black", linewidth=0.7, linestyle=":", alpha=0.6)
        ax.set_ylabel(ylabel)
        ax.spines[["top", "right"]].set_visible(False)

    for ax in axes[1, :]:
        ax.set_xlabel("Normalized scenario dose index (0 = baseline, 1 = full exploratory range)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncol=3,
        frameon=False,
        fontsize=8,
        bbox_to_anchor=(0.5, -0.01),
    )
    fig.suptitle(
        "Exploratory dose-response (median & IQR, valid runs only; not measured drug doses)",
        fontsize=12,
    )
    fig.tight_layout(rect=(0.0, 0.09, 1.0, 0.96))
    fig.savefig(output_path, dpi=160)
    plt.close(fig)


def _plot_dose1_distributions(
    output_path: Path, rows: list[dict[str, Any]], summary: dict[str, Any]
) -> None:
    scenarios = sorted(summary["scenarios"].keys())
    if not scenarios:
        return
    metrics = [
        ("delta_soma_depol_area_mV_ms", "Soma depol. area synergy (mV·ms)"),
        ("delta_hotzone_depol_area_mV_ms", "Hot-zone (777 μm) area synergy (mV·ms)"),
        ("delta_spike_synergy", "Spike synergy ΔN"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(14.5, max(4.5, 0.52 * len(scenarios) + 1.5)), sharey=True)
    y_pos = np.arange(len(scenarios))
    rng = np.random.default_rng(0)

    labels = []
    for s in scenarios:
        d1_all = [r for r in rows if r["scenario"] == s and float(r["dose"]) == 1.0]
        d1_ok = sum(1 for r in d1_all if r["status"] == "valid")
        labels.append(f"{s}  ({d1_ok}/{len(d1_all)})")

    for ax, (metric, xlabel) in zip(axes, metrics):
        bval = None
        for idx, s in enumerate(scenarios):
            if bval is None:
                bval = summary["scenarios"][s]["baseline_dose0"].get(metric)
            vals = [
                float(r[metric])
                for r in rows
                if r["scenario"] == s
                and float(r["dose"]) == 1.0
                and r["status"] == "valid"
                and r.get(metric) is not None
            ]
            color = "#d95f02" if "psychedelic" in s else "#2166ac"
            if vals:
                jitter = rng.uniform(-0.18, 0.18, size=len(vals))
                ax.scatter(vals, np.full(len(vals), idx) + jitter, color=color, alpha=0.65, s=18)
                med = float(np.median(vals))
                ax.plot([med, med], [idx - 0.3, idx + 0.3], color="black", linewidth=2.0)
        if bval is not None:
            ax.axvline(bval, color="black", linestyle=":", linewidth=0.9, label="dose=0")
        ax.set_xlabel(xlabel)
        ax.spines[["top", "right"]].set_visible(False)

    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(labels, fontsize=8.5)
    fig.suptitle(
        "Dose = 1.0 effect distributions (valid/total shown in labels; black bar = median)",
        fontsize=11.5,
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.94))
    fig.savefig(output_path, dpi=160)
    plt.close(fig)


def _plot_sensitivity(output_path: Path, summary: dict[str, Any]) -> None:
    target_metrics = [
        ("delta_spike_synergy", "ΔN_syn"),
        ("delta_soma_depol_area_mV_ms", "ΔA_soma"),
        ("delta_hotzone_depol_area_mV_ms", "ΔA_hotzone"),
        ("delta_hotzone_cai_integral_mM_ms", "ΔCa²⁺_hz"),
    ]
    row_labels: list[str] = []
    matrix: list[list[float]] = []

    for scen_name, sdata in sorted(summary["scenarios"].items()):
        sens = sdata["spearman_sensitivity_nonzero_valid"]
        if len(sens) < 2:
            continue
        for pname, mdict in sorted(sens.items()):
            row_labels.append(f"{scen_name} :: {pname}")
            matrix.append(
                [
                    np.nan if mdict.get(mk) is None else float(mdict[mk])
                    for mk, _ in target_metrics
                ]
            )

    if not matrix:
        return

    arr = np.asarray(matrix, dtype=float)
    fig, ax = plt.subplots(figsize=(7.5, max(3.5, 0.48 * len(row_labels) + 1.5)))
    im = ax.imshow(arr, vmin=-1.0, vmax=1.0, cmap="coolwarm", aspect="auto")
    ax.set_xticks(np.arange(len(target_metrics)))
    ax.set_xticklabels([lbl for _, lbl in target_metrics])
    ax.set_yticks(np.arange(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=8.5)
    for i in range(arr.shape[0]):
        for j in range(arr.shape[1]):
            val = arr[i, j]
            txt = "—" if not np.isfinite(val) else f"{val:+.2f}"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8, color="black")
    fig.colorbar(im, ax=ax, label="Spearman ρ (applied value vs metric)")
    ax.set_title("Multi-parameter sensitivity (valid non-zero dose runs)")
    fig.tight_layout()
    fig.savefig(output_path, dpi=160)
    plt.close(fig)


def run_sweep(
    config_paths: Sequence[Path],
    output_dir: Path,
    *,
    dose_levels: Sequence[float] = DEFAULT_DOSE_LEVELS,
    n_samples_per_dose: int = 8,
    seed: int = 20261218,
    include_caburst: bool = True,
    recording_mode: RecordingMode = "cvode_exact_tstop",
    workers: int = 1,
    scenario_filter: set[str] | None = None,
    runner: Callable[[SweepTask], dict[str, Any]] = execute_task,
    make_plots: bool = True,
) -> dict[str, Any]:
    """Execute a full reproducible sweep and write CSV, manifest JSON, and plots."""
    configs = [load_effector_config(Path(p)) for p in config_paths]
    tasks = build_sweep_tasks(
        configs,
        dose_levels=dose_levels,
        n_samples_per_dose=n_samples_per_dose,
        seed=seed,
        include_caburst=include_caburst,
        recording_mode=recording_mode,
        scenario_filter=scenario_filter,
    )

    started_utc = datetime.now(timezone.utc).isoformat()
    t0 = time.perf_counter()

    rows: list[dict[str, Any]] = []
    if workers > 1 and runner is execute_task:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            future_map = {pool.submit(execute_task, task): task.run_id for task in tasks}
            for fut in as_completed(future_map):
                rows.append(fut.result())
        rows.sort(key=lambda r: r["run_id"])
    else:
        for task in tasks:
            rows.append(runner(task))

    elapsed_s = round(time.perf_counter() - t0, 3)
    output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = output_dir / "sweep_results.csv"
    _write_csv(csv_path, rows)

    summary = summarize_results(rows)
    output_hashes: dict[str, str] = {csv_path.name: _sha256_file(csv_path)}

    if make_plots:
        dr_png = output_dir / "dose_response_coupling.png"
        dist_png = output_dir / "scenario_effect_distributions.png"
        sens_png = output_dir / "parameter_sensitivity.png"
        _plot_dose_response(dr_png, rows)
        _plot_dose1_distributions(dist_png, rows, summary)
        _plot_sensitivity(sens_png, summary)
        for p in (dr_png, dist_png, sens_png):
            if p.is_file():
                output_hashes[p.name] = _sha256_file(p)

    try:
        import neuron

        neuron_ver = neuron.__version__
    except Exception:
        neuron_ver = "unavailable"

    manifest = {
        "started_utc": started_utc,
        "elapsed_s": elapsed_s,
        "modeldb_accession": MODELDB_ACCESSION,
        "modeldb_revision": MODEL_REVISION,
        "model_variant": "L5PCbiophys3; cell1.asc",
        "metric_spec_version": METRIC_SPEC_VERSION,
        "sampling": {
            "method": "stratified_dose_latin_hypercube",
            "seed": seed,
            "dose_levels": [float(d) for d in dose_levels],
            "n_samples_per_dose": n_samples_per_dose,
            "include_caburst": include_caburst,
            "recording_mode": recording_mode,
            "workers": workers,
        },
        "environment": {
            "platform": platform.platform(),
            "python": platform.python_version(),
            "neuron": neuron_ver,
            "numpy": np.__version__,
            "matplotlib": matplotlib.__version__,
        },
        "configs": [describe_config_summary(c) for c in configs],
        "summary": summary,
        "output_sha256": output_hashes,
    }
    manifest_path = output_dir / "sweep_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    repo = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--configs",
        nargs="+",
        type=Path,
        default=[
            repo / "configs" / "psychedelic_like.yaml",
            repo / "configs" / "anesthetic_like.yaml",
        ],
        help="Effector YAML configuration files",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=repo / "results" / "exploratory_sweep",
        help="Directory for sweep CSV, manifest JSON, and plots",
    )
    parser.add_argument(
        "--dose-levels",
        nargs="+",
        type=float,
        default=list(DEFAULT_DOSE_LEVELS),
    )
    parser.add_argument("--n-samples", type=int, default=8)
    parser.add_argument("--seed", type=int, default=20261218)
    parser.add_argument("--workers", type=int, default=max(1, min(4, os.cpu_count() or 1)))
    parser.add_argument("--no-caburst", action="store_true")
    parser.add_argument("--scenarios", nargs="*", default=None)
    args = parser.parse_args()

    manifest = run_sweep(
        args.configs,
        args.output_dir.resolve(),
        dose_levels=args.dose_levels,
        n_samples_per_dose=args.n_samples,
        seed=args.seed,
        include_caburst=not args.no_caburst,
        workers=args.workers,
        scenario_filter=set(args.scenarios) if args.scenarios else None,
    )
    print(
        f"Sweep finished in {manifest['elapsed_s']:.1f}s | "
        f"total={manifest['summary']['total_runs']} | "
        f"status_counts={manifest['summary']['status_counts']}"
    )
    print(f"Manifest: {args.output_dir.resolve() / 'sweep_manifest.json'}")


if __name__ == "__main__":
    main()
