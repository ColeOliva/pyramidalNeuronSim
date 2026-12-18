"""Export real Hay et al. (2011) NEURON simulations for the interactive web viewer.

Generates compact, gzipped JSON payloads under ``docs/viz/data/`` containing:
- ``morphology.json``: exact 3D ``cell1.asc`` section polylines mapped to all
  642 NEURON segments plus exact coordinates for soma, 400 um, 620 um, and
  777 um (Ca2+ hot-zone) markers.
- ``meta.json``: scenario metadata, parameter midpoints, color scale, time
  grid, and list of lazy-loaded scenario data files.
- ``baseline.json.gz``: shared ``dose = 0.0`` replays (``BAC``, ``BAP``,
  ``EPSP``, ``CaBurst``) and exact ``v1.0.0`` baseline metrics.
- ``<scenario>.json.gz``: replays for ``dose in {0.25, 0.5, 0.75, 1.0}`` at each
  scenario's parameter-range midpoint across all four stimulation modes, with
  exact ``v1.0.0`` coupling metrics computed on the full CVode traces.
"""

from __future__ import annotations

import argparse
import base64
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import json
import os
from pathlib import Path
from typing import Any

import numpy as np

from src.effectors import (
    EffectorConfig,
    ScenarioSpec,
    build_perturbation_fn,
    load_effector_config,
)
from src.metrics import METRIC_SPEC_VERSION, compute_coupling_metrics
from src.protocols import (
    BACMode,
    BACProtocolConfig,
    MODELDB_ACCESSION,
    MODEL_REVISION,
    _clear_recordings,
    instantiate_cell,
    locate_max_diam_site,
)


V_QUANT_MIN = -90.0
V_QUANT_MAX = 45.0
DOSE_LEVELS = (0.25, 0.5, 0.75, 1.0)
MODES: tuple[BACMode, ...] = ("BAC", "BAP", "EPSP", "CaBurst")


def build_frame_grid() -> np.ndarray:
    """Non-uniform frame grid: fine during AP/Ca-spike window, coarser in tails."""
    early = np.arange(285.0, 294.0, 1.5)
    core = np.arange(294.0, 340.0, 0.35)
    late = np.arange(340.0, 395.0, 1.5)
    grid = np.unique(np.round(np.concatenate([early, core, late, [395.0]]), 3))
    return grid


def _section_type(sec_name: str) -> str:
    if ".soma" in sec_name:
        return "soma"
    if ".apic" in sec_name:
        return "apic"
    if ".dend" in sec_name:
        return "dend"
    if ".axon" in sec_name:
        return "axon"
    return "other"


def _interpolate_point_on_polyline(
    pts: np.ndarray, arc: np.ndarray, x: float
) -> list[float]:
    total = float(arc[-1]) if len(arc) else 0.0
    if total <= 0.0:
        return [round(float(pts[0, 0]), 1), round(float(pts[0, 1]), 1), round(float(pts[0, 2]), 1)]
    target = max(0.0, min(1.0, float(x))) * total
    px = float(np.interp(target, arc, pts[:, 0]))
    py = float(np.interp(target, arc, pts[:, 1]))
    pz = float(np.interp(target, arc, pts[:, 2]))
    return [round(px, 1), round(py, 1), round(pz, 1)]


def _extract_morphology() -> tuple[dict[str, Any], list[tuple[str, float]]]:
    """Extract centered 3D line segments mapped to NEURON segment indices."""
    cell, h, _cvode, _ = instantiate_cell()
    soma_sec = cell.soma[0]
    n_s = int(soma_sec.n3d())
    sx = float(np.mean([soma_sec.x3d(i) for i in range(n_s)]))
    sy = float(np.mean([soma_sec.y3d(i) for i in range(n_s)]))
    sz = float(np.mean([soma_sec.z3d(i) for i in range(n_s)]))

    seg_keys: list[tuple[str, float]] = []
    edges: list[list[Any]] = []
    # edges format: [x0, y0, z0, x1, y1, z1, diam, seg_idx, sec_type_code]
    type_code = {"soma": 0, "apic": 1, "dend": 2, "axon": 3, "other": 4}
    sec_polylines: dict[str, tuple[np.ndarray, np.ndarray]] = {}

    all_secs = list(cell.all)
    all_x: list[float] = []
    all_y: list[float] = []
    all_z: list[float] = []

    for sec in all_secs:
        sname = sec.name()
        stype = _section_type(sname)
        segs = list(sec)
        nseg = len(segs)
        sec_seg_start = len(seg_keys)
        for seg in segs:
            seg_keys.append((sname, float(seg.x)))

        n3 = int(sec.n3d())
        if n3 >= 2:
            pts = np.array(
                [
                    [sec.x3d(i) - sx, sec.y3d(i) - sy, sec.z3d(i) - sz]
                    for i in range(n3)
                ],
                dtype=float,
            )
            diams = np.array([float(sec.diam3d(i)) for i in range(n3)], dtype=float)
            arc = np.array([float(sec.arc3d(i)) for i in range(n3)], dtype=float)
        elif stype == "axon":
            # L5PCtemplate replaces the axon with two 30 um cylinders (no 3D points).
            if "[0]" in sname:
                pts = np.array([[0.0, -5.0, 0.0], [0.0, -35.0, 0.0]], dtype=float)
            else:
                pts = np.array([[0.0, -35.0, 0.0], [0.0, -65.0, 0.0]], dtype=float)
            diams = np.array([1.0, 1.0], dtype=float)
            arc = np.array([0.0, 30.0], dtype=float)
        else:
            continue

        sec_polylines[sname] = (pts, arc)
        total_arc = float(arc[-1]) if float(arc[-1]) > 0.0 else 1.0
        for i in range(len(pts) - 1):
            p0, p1 = pts[i], pts[i + 1]
            # Merge ultra-tiny sub-micron segments slightly to keep JSON compact.
            seg_len = float(np.linalg.norm(p1 - p0))
            if seg_len < 0.15 and len(pts) > 2:
                continue
            mid_arc = 0.5 * (float(arc[i]) + float(arc[i + 1])) / total_arc
            local_seg = min(nseg - 1, max(0, int(mid_arc * nseg)))
            d_mid = 0.5 * (float(diams[i]) + float(diams[i + 1]))
            edges.append(
                [
                    round(float(p0[0]), 1),
                    round(float(p0[1]), 1),
                    round(float(p0[2]), 1),
                    round(float(p1[0]), 1),
                    round(float(p1[1]), 1),
                    round(float(p1[2]), 1),
                    round(d_mid, 2),
                    sec_seg_start + local_seg,
                    type_code[stype],
                ]
            )
            all_x.extend([float(p0[0]), float(p1[0])])
            all_y.extend([float(p0[1]), float(p1[1])])
            all_z.extend([float(p0[2]), float(p1[2])])

    # Record exact marker locations for soma, 400 um, 620 um, and 777 um hot zone.
    sites: dict[str, dict[str, Any]] = {
        "soma": {"xyz": [0.0, 0.0, 0.0], "label": "Soma", "distance_um": 0.0}
    }
    for key, dist, label in (
        ("proximal_400", 400.0, "Apical 400 μm"),
        ("distal_620", 620.0, "Apical 620 μm"),
        ("hotzone_777", 785.0, "Hot zone 777 μm"),
    ):
        sec, site = locate_max_diam_site(cell, h, "apic", dist)
        pts, arc = sec_polylines[sec.name()]
        xyz = _interpolate_point_on_polyline(pts, arc, site.x)
        sites[key] = {
            "xyz": xyz,
            "label": label,
            "section": sec.name(),
            "x": round(site.x, 4),
            "distance_um": round(site.actual_distance_um, 2),
        }

    morph = {
        "n_segments": len(seg_keys),
        "n_edges": len(edges),
        "bounds": {
            "x": [round(min(all_x), 1), round(max(all_x), 1)],
            "y": [round(min(all_y), 1), round(max(all_y), 1)],
            "z": [round(min(all_z), 1), round(max(all_z), 1)],
        },
        "sites": sites,
        "type_codes": type_code,
        "edges": edges,
    }
    return morph, seg_keys


def _quantize_matrix(mat: np.ndarray) -> str:
    """Quantize float voltages [n_frames, n_seg] into uint8 base64 string."""
    scaled = (mat - V_QUANT_MIN) / (V_QUANT_MAX - V_QUANT_MIN)
    q = np.clip(np.round(scaled * 255.0), 0, 255).astype(np.uint8)
    return base64.b64encode(q.tobytes(order="C")).decode("ascii")


def _run_mode_with_all_segments(
    mode: BACMode,
    frame_grid: np.ndarray,
    pert_fn: Any = None,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Run one BAC-family mode recording all 642 segments + key metric traces."""
    cfg = BACProtocolConfig(mode=mode, recording_mode="cvode_exact_tstop")
    soma_amp, epsp_amp = cfg.stimulus_amplitudes()
    cell, h, cvode, _ = instantiate_cell()

    pert_handles = pert_fn(cell) if pert_fn is not None else None

    distal_sec, distal_site = locate_max_diam_site(cell, h, "apic", cfg.distal_distance_um)
    proximal_sec, proximal_site = locate_max_diam_site(cell, h, "apic", cfg.proximal_distance_um)
    hotzone_sec, hotzone_site = locate_max_diam_site(cell, h, "apic", cfg.hotzone_distance_um)
    soma_sec = cell.soma[0]

    st1 = h.IClamp(soma_sec(0.5))
    st1.amp = soma_amp
    st1.delay = cfg.soma_delay_ms
    st1.dur = cfg.soma_dur_ms
    st2 = h.IClamp(distal_sec(distal_site.x))
    st2.amp = 0.0
    rec_site = h.IClamp(proximal_sec(proximal_site.x))
    rec_site.amp = 0.0

    syn1 = h.epsp(distal_sec(distal_site.x))
    syn1.tau0 = cfg.epsp_rise_tau_ms
    syn1.tau1 = cfg.epsp_decay_tau_ms
    syn1.onset = cfg.soma_delay_ms + cfg.bac_dt_ms
    syn1.imax = epsp_amp

    # Record every segment in cell.all order (must match _extract_morphology).
    tvec = h.Vector()
    seg_vecs: list[Any] = []
    for sec in cell.all:
        for seg in sec:
            vec = h.Vector()
            cvode.record(seg._ref_v, vec, tvec, sec=sec)
            seg_vecs.append(vec)

    key_targets = {
        "soma_mV": (soma_sec, soma_sec(0.5)._ref_v),
        "distal_apical_mV": (distal_sec, distal_sec(distal_site.x)._ref_v),
        "proximal_apical_mV": (proximal_sec, proximal_sec(proximal_site.x)._ref_v),
        "distal_hotzone_mV": (hotzone_sec, hotzone_sec(hotzone_site.x)._ref_v),
        "soma_cai_mM": (soma_sec, soma_sec(0.5)._ref_cai),
        "distal_apical_cai_mM": (distal_sec, distal_sec(distal_site.x)._ref_cai),
        "distal_hotzone_cai_mM": (hotzone_sec, hotzone_sec(hotzone_site.x)._ref_cai),
    }
    key_vecs: dict[str, Any] = {}
    for k, (sec, ref) in key_targets.items():
        v = h.Vector()
        cvode.record(ref, v, tvec, sec=sec)
        key_vecs[k] = v

    def _stop_event() -> None:
        cvode.event(cfg.tstop_ms)

    fih = h.FInitializeHandler(1, _stop_event)

    h.v_init = cfg.v_init_mV
    h.tstop = cfg.tstop_ms
    h.init()
    h.run()

    t_arr = np.asarray(tvec.to_python(), dtype=float)
    append_final = float(h.t) > float(t_arr[-1])
    if append_final:
        t_arr = np.append(t_arr, float(h.t))

    traces: dict[str, np.ndarray] = {"time_ms": t_arr}
    for k, v in key_vecs.items():
        arr = np.asarray(v.to_python(), dtype=float)
        if append_final:
            arr = np.append(arr, float(key_targets[k][1][0]))
        traces[k] = arr

    n_seg = len(seg_vecs)
    n_frames = len(frame_grid)
    seg_mat = np.empty((n_frames, n_seg), dtype=float)
    for idx, v in enumerate(seg_vecs):
        arr = np.asarray(v.to_python(), dtype=float)
        if append_final:
            arr = np.append(arr, arr[-1])
        seg_mat[:, idx] = np.interp(frame_grid, t_arr, arr)

    # Compact exact-time oscilloscope traces aligned to frame_grid.
    replay = {
        "seg_v_b64": _quantize_matrix(seg_mat),
        "soma_mV": [round(float(x), 2) for x in np.interp(frame_grid, t_arr, traces["soma_mV"])],
        "distal_mV": [round(float(x), 2) for x in np.interp(frame_grid, t_arr, traces["distal_apical_mV"])],
        "hotzone_mV": [round(float(x), 2) for x in np.interp(frame_grid, t_arr, traces["distal_hotzone_mV"])],
        "hotzone_cai_uM": [
            round(float(x) * 1000.0, 4)
            for x in np.interp(frame_grid, t_arr, traces["distal_hotzone_cai_mM"])
        ],
    }

    for v in seg_vecs:
        cvode.record_remove(v)
    for v in key_vecs.values():
        cvode.record_remove(v)
    _clear_recordings(cvode)
    del fih, st1, st2, rec_site, syn1, tvec, seg_vecs, key_vecs, pert_handles
    return traces, replay


def _compact_metrics(cm_dict: dict[str, Any]) -> dict[str, Any]:
    keys = (
        "status",
        "reasons",
        "flags",
        "delta_spike_synergy",
        "delta_soma_depol_area_mV_ms",
        "delta_distal_depol_area_mV_ms",
        "delta_hotzone_depol_area_mV_ms",
        "delta_hotzone_cai_integral_mM_ms",
        "bap_soma_spike_count",
        "epsp_soma_spike_count",
        "bac_soma_spike_count",
        "caburst_soma_spike_count",
        "epsp_transfer_ratio",
        "bap_invasion_ratio",
        "caburst_distal_peak_mV",
        "caburst_distal_plateau_dur_ms",
        "delta_distal_peak_boost_mV",
        "delta_hotzone_peak_boost_mV",
    )
    out: dict[str, Any] = {}
    for k in keys:
        val = cm_dict.get(k)
        if isinstance(val, float):
            out[k] = round(val, 5) if "cai" in k else round(val, 2)
        else:
            out[k] = val
    return out


def _export_one_scenario(
    config_path: str, scenario_name: str, frame_grid_list: list[float], out_dir_str: str
) -> dict[str, Any]:
    frame_grid = np.asarray(frame_grid_list, dtype=float)
    out_dir = Path(out_dir_str)
    cfg = load_effector_config(Path(config_path))
    scen = cfg.get_scenario(scenario_name)

    midpoints = {p.name: 0.5 * (p.lower + p.upper) for p in scen.parameters}
    doses_payload: dict[str, Any] = {}

    for dose in DOSE_LEVELS:
        pert_fn, applied = build_perturbation_fn(scen, dose, midpoints, tstop_ms=600.0)
        raw_traces: dict[BACMode, dict[str, np.ndarray]] = {}
        mode_replays: dict[str, Any] = {}
        for mode in MODES:
            tr, rep = _run_mode_with_all_segments(mode, frame_grid, pert_fn)
            raw_traces[mode] = tr
            mode_replays[mode] = rep
        cm = compute_coupling_metrics(
            raw_traces["BAP"],
            raw_traces["EPSP"],
            raw_traces["BAC"],
            caburst_traces=raw_traces["CaBurst"],
        )
        doses_payload[f"{dose:.2f}"] = {
            "dose": dose,
            "applied": {k: round(float(v), 4) for k, v in applied.items()},
            "metrics": _compact_metrics(cm.to_dict()),
            "modes": mode_replays,
        }

    payload = {
        "scenario": scen.name,
        "effector": cfg.effector,
        "label": scen.label,
        "description": scen.description,
        "midpoints": {k: round(float(v), 4) for k, v in midpoints.items()},
        "doses": doses_payload,
    }
    gz_path = out_dir / f"{scen.name}.json.gz"
    raw_bytes = json.dumps(payload, separators=(",", ":")).encode("utf-8")
    with gzip.open(gz_path, "wb", compresslevel=6) as fh:
        fh.write(raw_bytes)

    return {
        "name": scen.name,
        "effector": cfg.effector,
        "label": scen.label,
        "description": scen.description,
        "file": gz_path.name,
        "size_kb": round(gz_path.stat().st_size / 1024.0, 1),
        "parameters": [
            {
                "name": p.name,
                "mode": p.mode,
                "variable": p.model_variable,
                "compartment": p.compartment,
                "direction": p.direction,
                "range": [p.lower, p.upper],
                "midpoint": round(0.5 * (p.lower + p.upper), 4),
                "evidence_tier": p.evidence_tier,
                "units": p.units,
            }
            for p in scen.parameters
        ],
    }


def export_all(out_dir: Path, workers: int = 6) -> dict[str, Any]:
    repo = Path(__file__).resolve().parents[1]
    data_dir = out_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    frame_grid = build_frame_grid()

    print(f"Extracting 3D morphology ({len(frame_grid)} frames)...")
    morph, _seg_keys = _extract_morphology()
    morph_path = data_dir / "morphology.json"
    morph_path.write_text(json.dumps(morph, separators=(",", ":")), encoding="utf-8")
    print(f"  morphology.json: {morph_path.stat().st_size / 1024.0:.1f} KB ({morph['n_segments']} segs, {morph['n_edges']} edges)")

    print("Exporting baseline (dose = 0.0)...")
    raw_base: dict[BACMode, dict[str, np.ndarray]] = {}
    base_replays: dict[str, Any] = {}
    for mode in MODES:
        tr, rep = _run_mode_with_all_segments(mode, frame_grid, pert_fn=None)
        raw_base[mode] = tr
        base_replays[mode] = rep
    base_cm = compute_coupling_metrics(
        raw_base["BAP"],
        raw_base["EPSP"],
        raw_base["BAC"],
        caburst_traces=raw_base["CaBurst"],
    )
    base_payload = {
        "scenario": "baseline",
        "effector": "baseline",
        "label": "Baseline (unperturbed Hay 2011)",
        "dose": 0.0,
        "metrics": _compact_metrics(base_cm.to_dict()),
        "modes": base_replays,
    }
    base_gz = data_dir / "baseline.json.gz"
    with gzip.open(base_gz, "wb", compresslevel=6) as fh:
        fh.write(json.dumps(base_payload, separators=(",", ":")).encode("utf-8"))
    print(f"  baseline.json.gz: {base_gz.stat().st_size / 1024.0:.1f} KB")

    # Export all 10 scenarios across DOSE_LEVELS in parallel.
    cfg_paths = [
        repo / "configs" / "anesthetic_like.yaml",
        repo / "configs" / "psychedelic_like.yaml",
    ]
    jobs: list[tuple[str, str]] = []
    for p in cfg_paths:
        cfg = load_effector_config(p)
        for s in cfg.scenarios:
            jobs.append((str(p), s.name))

    frame_grid_list = [float(x) for x in frame_grid]
    scen_meta: dict[str, dict[str, Any]] = {}
    print(f"Exporting {len(jobs)} scenarios x {len(DOSE_LEVELS)} doses x {len(MODES)} modes ({workers} workers)...")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futs = {
            pool.submit(_export_one_scenario, cp, sn, frame_grid_list, str(data_dir)): sn
            for cp, sn in jobs
        }
        for fut in as_completed(futs):
            info = fut.result()
            scen_meta[info["name"]] = info
            print(f"  {info['name']}: {info['size_kb']:.1f} KB")

    ordered_scenarios = [scen_meta[sn] for _, sn in jobs]
    meta = {
        "modeldb_accession": MODELDB_ACCESSION,
        "modeldb_revision": MODEL_REVISION,
        "model_variant": "L5PCbiophys3; cell1.asc",
        "metric_spec_version": METRIC_SPEC_VERSION,
        "v_quant_min": V_QUANT_MIN,
        "v_quant_max": V_QUANT_MAX,
        "n_segments": morph["n_segments"],
        "times_ms": [round(float(x), 3) for x in frame_grid],
        "dose_levels": [0.0, *DOSE_LEVELS],
        "modes": list(MODES),
        "stimulus": {
            "soma_pulse_start_ms": 295.0,
            "soma_pulse_end_ms": 300.0,
            "epsp_onset_ms": 300.0,
        },
        "baseline_file": base_gz.name,
        "baseline_size_kb": round(base_gz.stat().st_size / 1024.0, 1),
        "scenarios": ordered_scenarios,
    }
    meta_path = data_dir / "meta.json"
    meta_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    total_kb = sum(p.stat().st_size for p in data_dir.iterdir()) / 1024.0
    print(f"Done! Total viz bundle size: {total_kb:.1f} KB ({total_kb / 1024.0:.2f} MB)")
    return meta


def main() -> None:
    repo = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=repo / "docs" / "viz")
    parser.add_argument("--workers", type=int, default=max(1, min(6, os.cpu_count() or 1)))
    args = parser.parse_args()
    export_all(args.out_dir.resolve(), workers=args.workers)


if __name__ == "__main__":
    main()
