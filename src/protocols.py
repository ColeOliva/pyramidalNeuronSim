"""Reusable Hay et al. (2011) model loader and baseline stimulation protocols.

Loads the pinned ModelDB 139653 snapshot (L5PCbiophys3 + cell1.asc) directly
from Python without modifying any file inside ``models/hay2011/``. Compiled
MOD mechanisms are cached outside the snapshot directory keyed by a SHA-256
digest of the upstream MOD sources, revision, NEURON version, and architecture.

Supported protocols mirror the upstream HOC scripts:
- ``BAC_firing.hoc`` modes: ``BAC``, ``BAP``, ``EPSP``, and ``CaBurst``.
- ``Step_current_firing.hoc`` prolonged somatic step currents (default presets:
  0.619, 0.793, and 1.507 nA).
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict, dataclass
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
from typing import Any, Callable, Literal

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np


MODELDB_ACCESSION = 139653
MODEL_REVISION = "50a4aab3ce5c295ad16a134c5d9261b7cc3fbe58"
MODEL_RELATIVE_DIR = Path("models/hay2011") / f"139653-{MODEL_REVISION}"
DEFAULT_MORPHOLOGY = "morphologies/cell1.asc"
DEFAULT_BIOPHYS = "models/L5PCbiophys3.hoc"
DEFAULT_TEMPLATE = "models/L5PCtemplate.hoc"

BACMode = Literal["BAC", "BAP", "EPSP", "CaBurst"]
RecordingMode = Literal["cvode_upstream", "cvode_exact_tstop", "cvode_fixed_dt"]

STEP_PRESET_AMPS_NA = (0.619, 0.793, 1.507)

_LOADED_MECH_DIR: Path | None = None
_LOADED_HOC_MODEL: Path | None = None
_CVODE_OBJ: Any | None = None
_ACTIVE_CELL: Any | None = None
_ACTIVE_RECORD_VECS: list[Any] = []


def _clear_recordings(cvode: Any) -> None:
    while _ACTIVE_RECORD_VECS:
        vec = _ACTIVE_RECORD_VECS.pop()
        cvode.record_remove(vec)


@dataclass(frozen=True)
class SiteLocation:
    """Selected compartment site on a section list (matching ``locateSites``)."""

    section_list: str
    target_distance_um: float
    section_index: int
    x: float
    diam_um: float
    actual_distance_um: float


@dataclass(frozen=True)
class BACProtocolConfig:
    """Parameters matching upstream ``simulationcode/BAC_firing.hoc``."""

    mode: BACMode = "BAC"
    v_init_mV: float = -80.0
    tstop_ms: float = 600.0
    bac_dt_ms: float = 5.0
    soma_amp_nA: float = 1.9
    soma_delay_ms: float = 295.0
    soma_dur_ms: float = 5.0
    epsp_rise_tau_ms: float = 0.5
    epsp_decay_tau_ms: float = 5.0
    epsp_imax_nA: float = 0.5
    proximal_distance_um: float = 400.0
    distal_distance_um: float = 620.0
    hotzone_distance_um: float = 785.0
    record_hotzone: bool = True
    record_calcium: bool = True
    recording_mode: RecordingMode = "cvode_exact_tstop"
    fixed_dt_ms: float = 0.1

    def stimulus_amplitudes(self) -> tuple[float, float]:
        """Return ``(soma_amp_nA, epsp_amp_nA)`` for the selected mode."""
        if self.mode == "BAP":
            return (self.soma_amp_nA, 0.0)
        if self.mode == "CaBurst":
            return (0.0, self.epsp_imax_nA * 3.0)
        if self.mode == "BAC":
            return (self.soma_amp_nA, self.epsp_imax_nA)
        if self.mode == "EPSP":
            return (0.0, self.epsp_imax_nA)
        raise ValueError(f"Unsupported BAC protocol mode: {self.mode!r}")


@dataclass(frozen=True)
class StepProtocolConfig:
    """Parameters matching upstream ``simulationcode/Step_current_firing.hoc``."""

    step_amp_nA: float = 0.793
    v_init_mV: float = -80.0
    tstop_ms: float = 3000.0
    step_delay_ms: float = 700.0
    step_dur_ms: float = 2000.0
    ap_thresh_mV: float = -10.0
    recording_mode: RecordingMode = "cvode_exact_tstop"
    fixed_dt_ms: float = 0.1


@dataclass
class SimulationResult:
    """Recorded traces and metadata from a single NEURON protocol run."""

    protocol: str
    config: dict[str, Any]
    traces: dict[str, np.ndarray]
    sites: dict[str, dict[str, Any]]
    metadata: dict[str, Any]


def repo_root() -> Path:
    return Path(__file__).resolve().parents[1]


def default_model_dir() -> Path:
    return repo_root() / MODEL_RELATIVE_DIR


def default_mech_cache_root() -> Path:
    env_override = os.environ.get("PYRAMIDAL_SIM_MECH_CACHE")
    if env_override:
        return Path(env_override)
    xdg_cache = os.environ.get("XDG_CACHE_HOME")
    base = Path(xdg_cache) if xdg_cache else Path.home() / ".cache"
    return base / "pyramidalNeuronSim" / "mechanisms"


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _mod_cache_key(model_dir: Path, neuron_version: str) -> str:
    mod_dir = model_dir / "mod"
    if not mod_dir.is_dir():
        raise FileNotFoundError(f"MOD directory not found: {mod_dir}")
    mod_files = sorted(mod_dir.glob("*.mod"))
    if not mod_files:
        raise FileNotFoundError(f"No .mod files found in {mod_dir}")

    digest = hashlib.sha256()
    digest.update(f"revision={MODEL_REVISION}\n".encode("utf-8"))
    digest.update(f"neuron={neuron_version}\n".encode("utf-8"))
    digest.update(f"machine={platform.machine()}\n".encode("utf-8"))
    for mod_path in mod_files:
        digest.update(f"{mod_path.name}:{_sha256_file(mod_path)}\n".encode("utf-8"))
    return digest.hexdigest()[:16]


def ensure_mechanisms_compiled(
    model_dir: Path | None = None,
    cache_root: Path | None = None,
) -> Path:
    """Compile upstream MOD files once into an external cache directory."""
    import neuron

    resolved_model = (model_dir or default_model_dir()).resolve()
    resolved_cache_root = (cache_root or default_mech_cache_root()).resolve()
    key = _mod_cache_key(resolved_model, neuron.__version__)
    target_dir = resolved_cache_root / f"hay2011-{key}"
    arch_dir = target_dir / platform.machine()
    marker = target_dir / ".build_complete"

    if marker.is_file() and arch_dir.is_dir():
        return target_dir

    nrnivmodl = Path(sys.prefix) / "bin" / "nrnivmodl"
    if not nrnivmodl.is_file():
        which_nrnivmodl = shutil.which("nrnivmodl")
        if which_nrnivmodl:
            nrnivmodl = Path(which_nrnivmodl)
        else:
            raise FileNotFoundError(
                f"nrnivmodl not found in {sys.prefix}/bin or on PATH"
            )

    resolved_cache_root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        prefix=f"hay2011-{key}-build-", dir=resolved_cache_root
    ) as tmp:
        stage = Path(tmp) / "mech"
        stage.mkdir(parents=True, exist_ok=True)
        shutil.copytree(resolved_model / "mod", stage / "mod")

        build = subprocess.run(
            [str(nrnivmodl), "mod"],
            cwd=stage,
            check=False,
            capture_output=True,
            text=True,
        )
        if build.returncode != 0:
            raise RuntimeError(
                "Failed to compile Hay model MOD mechanisms:\n"
                f"STDOUT:\n{build.stdout}\nSTDERR:\n{build.stderr}"
            )
        (stage / ".build_complete").write_text(
            f"key={key}\nmodel_revision={MODEL_REVISION}\nneuron={neuron.__version__}\n",
            encoding="utf-8",
        )

        # Avoid failing if another process finished populating target_dir concurrently.
        if marker.is_file() and arch_dir.is_dir():
            return target_dir
        if target_dir.exists():
            shutil.rmtree(target_dir)
        shutil.move(str(stage), str(target_dir))

    return target_dir


def load_model_runtime(
    model_dir: Path | None = None,
    cache_root: Path | None = None,
) -> tuple[Any, Any, Path]:
    """Ensure mechanisms and upstream HOC templates are loaded once per process."""
    global _LOADED_MECH_DIR, _LOADED_HOC_MODEL, _CVODE_OBJ

    from neuron import h, load_mechanisms

    resolved_model = (model_dir or default_model_dir()).resolve()
    if _LOADED_MECH_DIR is None:
        mech_dir = ensure_mechanisms_compiled(resolved_model, cache_root)
        if not load_mechanisms(str(mech_dir)):
            raise RuntimeError(f"Could not load compiled mechanisms from {mech_dir}")
        _LOADED_MECH_DIR = mech_dir
    else:
        mech_dir = _LOADED_MECH_DIR

    if _LOADED_HOC_MODEL != resolved_model:
        if _LOADED_HOC_MODEL is not None:
            raise RuntimeError(
                "Cannot load two different Hay model directories in one NEURON process "
                f"({_LOADED_HOC_MODEL} vs {resolved_model})."
            )
        if h.load_file("stdrun.hoc") != 1:
            raise RuntimeError("NEURON failed to load stdrun.hoc")
        if h.load_file("import3d.hoc") != 1:
            raise RuntimeError("NEURON failed to load import3d.hoc")
        if h.load_file(str(resolved_model / DEFAULT_BIOPHYS)) != 1:
            raise RuntimeError(f"NEURON failed to load {DEFAULT_BIOPHYS}")
        if h.load_file(str(resolved_model / DEFAULT_TEMPLATE)) != 1:
            raise RuntimeError(f"NEURON failed to load {DEFAULT_TEMPLATE}")
        _CVODE_OBJ = h.CVode()
        _CVODE_OBJ.active(1)
        _LOADED_HOC_MODEL = resolved_model

    return h, _CVODE_OBJ, mech_dir


def instantiate_cell(
    model_dir: Path | None = None,
    cache_root: Path | None = None,
) -> tuple[Any, Any, Any, Path]:
    """Build a fresh ``L5PCtemplate`` instance (deleting any previous cell)."""
    global _ACTIVE_CELL

    h, cvode, mech_dir = load_model_runtime(model_dir, cache_root)
    resolved_model = (model_dir or default_model_dir()).resolve()
    morphology_path = resolved_model / DEFAULT_MORPHOLOGY
    if not morphology_path.is_file():
        raise FileNotFoundError(f"Morphology file not found: {morphology_path}")

    # Release references to any prior cell before instantiating (which runs forall delete_section()).
    _clear_recordings(cvode)
    _ACTIVE_CELL = None
    cvode.active(1)
    cell = h.L5PCtemplate(str(morphology_path))
    _ACTIVE_CELL = cell
    return cell, h, cvode, mech_dir


def locate_max_diam_site(
    cell: Any,
    h: Any,
    section_list_name: str,
    distance_um: float,
) -> tuple[Any, SiteLocation]:
    """Match the upstream ``BAC_firing.hoc`` max-diameter site selection rule."""
    sl = cell.locateSites(section_list_name, distance_um)
    count = int(sl.count())
    if count == 0:
        raise ValueError(
            f"No {section_list_name} site found at {distance_um} um"
        )

    section_list = getattr(cell, section_list_name)
    best_idx = 0
    max_diam = -1.0
    for i in range(count):
        item = sl.o(i)
        sec_idx = int(item.x[0])
        seg_x = float(item.x[1])
        diam = float(section_list[sec_idx](seg_x).diam)
        if diam > max_diam:
            max_diam = diam
            best_idx = i

    chosen_item = sl.o(best_idx)
    chosen_sec_idx = int(chosen_item.x[0])
    chosen_x = float(chosen_item.x[1])
    chosen_sec = section_list[chosen_sec_idx]
    h.distance(0, 0.5, sec=cell.soma[0])
    actual_dist = float(h.distance(chosen_x, sec=chosen_sec))
    return chosen_sec, SiteLocation(
        section_list=section_list_name,
        target_distance_um=float(distance_um),
        section_index=chosen_sec_idx,
        x=chosen_x,
        diam_um=max_diam,
        actual_distance_um=actual_dist,
    )


def _setup_cvode_recording(
    h: Any,
    cvode: Any,
    recording_mode: RecordingMode,
    tstop_ms: float,
    fixed_dt_ms: float,
    targets: dict[str, tuple[Any, Any]],
) -> tuple[Any, dict[str, Any], list[Any]]:
    """Configure CVode recording vectors using the requested endpoint mode."""
    tvec = h.Vector()
    vecs = {name: h.Vector() for name in targets}
    fih_handles: list[Any] = []

    if recording_mode == "cvode_upstream":
        for name, (sec, ref) in targets.items():
            cvode.record(ref, vecs[name], tvec, sec=sec)
            _ACTIVE_RECORD_VECS.append(vecs[name])
    elif recording_mode == "cvode_exact_tstop":
        for name, (sec, ref) in targets.items():
            cvode.record(ref, vecs[name], tvec, sec=sec)
            _ACTIVE_RECORD_VECS.append(vecs[name])

        def _register_stop() -> None:
            cvode.event(tstop_ms)

        fih_handles.append(h.FInitializeHandler(1, _register_stop))
    elif recording_mode == "cvode_fixed_dt":
        if fixed_dt_ms <= 0:
            raise ValueError(f"fixed_dt_ms must be positive, got {fixed_dt_ms}")
        tvec.record(h._ref_t, fixed_dt_ms)
        _ACTIVE_RECORD_VECS.append(tvec)
        for name, (sec, ref) in targets.items():
            vecs[name].record(ref, fixed_dt_ms, sec=sec)
            _ACTIVE_RECORD_VECS.append(vecs[name])

        def _register_stop() -> None:
            cvode.event(tstop_ms)

        fih_handles.append(h.FInitializeHandler(1, _register_stop))
    else:
        raise ValueError(f"Unsupported recording_mode: {recording_mode!r}")

    return tvec, vecs, fih_handles


def _validate_traces(traces: dict[str, np.ndarray]) -> None:
    lengths = {len(arr) for arr in traces.values()}
    if len(lengths) != 1 or not lengths or next(iter(lengths)) == 0:
        raise RuntimeError(f"Recorded trace vectors have invalid lengths: {lengths}")
    for name, arr in traces.items():
        if not np.all(np.isfinite(arr)):
            raise RuntimeError(f"Recorded trace {name!r} contains non-finite values")
    if np.any(np.diff(traces["time_ms"]) <= 0):
        raise RuntimeError("Recorded time vector is not strictly increasing")


def _extract_vectors(
    tvec: Any,
    vecs: dict[str, Any],
    *,
    append_final_state: tuple[Any, dict[str, tuple[Any, Any]]] | None = None,
) -> tuple[dict[str, np.ndarray], bool]:
    t_arr = np.asarray(tvec.to_python(), dtype=float)
    traces = {"time_ms": t_arr}
    for name, vec in vecs.items():
        traces[name] = np.asarray(vec.to_python(), dtype=float)

    endpoint_appended = False
    if append_final_state is not None:
        h, targets = append_final_state
        t_final = float(h.t)
        if len(t_arr) == 0 or t_final > float(t_arr[-1]):
            traces["time_ms"] = np.append(traces["time_ms"], t_final)
            for name, (_sec, ref) in targets.items():
                traces[name] = np.append(traces[name], float(ref[0]))
            endpoint_appended = True

    _validate_traces(traces)
    return traces, endpoint_appended


def _count_threshold_crossings(
    t: np.ndarray, v: np.ndarray, t_start: float, t_end: float, threshold: float = 0.0
) -> np.ndarray:
    in_window = (t >= t_start) & (t <= t_end)
    indices = (
        np.flatnonzero(
            in_window[1:] & (v[:-1] < threshold) & (v[1:] >= threshold)
        )
        + 1
    )
    return t[indices]


def run_bac_protocol(
    config: BACProtocolConfig | None = None,
    *,
    model_dir: Path | None = None,
    cache_root: Path | None = None,
    perturbation_fn: Callable[[Any], None] | None = None,
) -> SimulationResult:
    """Run one of the four upstream ``BAC_firing.hoc`` protocols."""
    cfg = config or BACProtocolConfig()
    soma_amp, epsp_amp = cfg.stimulus_amplitudes()
    cell, h, cvode, mech_dir = instantiate_cell(model_dir, cache_root)

    perturbation_handles: Any = None
    if perturbation_fn is not None:
        perturbation_handles = perturbation_fn(cell)

    distal_sec, distal_site = locate_max_diam_site(
        cell, h, "apic", cfg.distal_distance_um
    )
    proximal_sec, proximal_site = locate_max_diam_site(
        cell, h, "apic", cfg.proximal_distance_um
    )

    soma_sec = cell.soma[0]
    st1 = h.IClamp(soma_sec(0.5))
    st1.amp = soma_amp
    st1.delay = cfg.soma_delay_ms
    st1.dur = cfg.soma_dur_ms

    # Keep zero-amp markers matching BAC_firing.hoc for geometric parity.
    st2 = h.IClamp(distal_sec(distal_site.x))
    st2.amp = 0.0
    rec_site = h.IClamp(proximal_sec(proximal_site.x))
    rec_site.amp = 0.0

    syn1 = h.epsp(distal_sec(distal_site.x))
    syn1.tau0 = cfg.epsp_rise_tau_ms
    syn1.tau1 = cfg.epsp_decay_tau_ms
    syn1.onset = cfg.soma_delay_ms + cfg.bac_dt_ms
    syn1.imax = epsp_amp

    sites_dict = {
        "distal_apical": asdict(distal_site),
        "proximal_apical": asdict(proximal_site),
    }
    targets = {
        "soma_mV": (soma_sec, soma_sec(0.5)._ref_v),
        "distal_apical_mV": (distal_sec, distal_sec(distal_site.x)._ref_v),
        "proximal_apical_mV": (proximal_sec, proximal_sec(proximal_site.x)._ref_v),
        "soma_current_nA": (soma_sec, st1._ref_i),
        "distal_input_current_nA": (distal_sec, syn1._ref_i),
    }
    hotzone_sec = None
    hotzone_site = None
    if cfg.record_hotzone:
        hotzone_sec, hotzone_site = locate_max_diam_site(
            cell, h, "apic", cfg.hotzone_distance_um
        )
        sites_dict["hotzone_apical"] = asdict(hotzone_site)
        targets["distal_hotzone_mV"] = (
            hotzone_sec,
            hotzone_sec(hotzone_site.x)._ref_v,
        )
    if cfg.record_calcium:
        targets["soma_cai_mM"] = (soma_sec, soma_sec(0.5)._ref_cai)
        targets["distal_apical_cai_mM"] = (
            distal_sec,
            distal_sec(distal_site.x)._ref_cai,
        )
        if hotzone_sec is not None and hotzone_site is not None:
            targets["distal_hotzone_cai_mM"] = (
                hotzone_sec,
                hotzone_sec(hotzone_site.x)._ref_cai,
            )
    tvec, vecs, _fih = _setup_cvode_recording(
        h, cvode, cfg.recording_mode, cfg.tstop_ms, cfg.fixed_dt_ms, targets
    )

    h.v_init = cfg.v_init_mV
    h.tstop = cfg.tstop_ms
    h.init()
    h.run()

    append_arg = (
        (h, targets)
        if cfg.recording_mode in ("cvode_exact_tstop", "cvode_fixed_dt")
        else None
    )
    traces, endpoint_appended = _extract_vectors(
        tvec, vecs, append_final_state=append_arg
    )
    t = traces["time_ms"]
    spike_times = _count_threshold_crossings(t, traces["soma_mV"], 285.0, 350.0, 0.0)
    dend_window = (t >= 300.0) & (t <= 350.0)
    prox_window = (t >= 285.0) & (t <= 350.0)

    metadata = {
        "simulator_time_ms": float(h.t),
        "requested_stop_time_ms": float(h.tstop),
        "recording_mode": cfg.recording_mode,
        "endpoint_appended": endpoint_appended,
        "mech_cache_dir": str(mech_dir),
        "samples": int(len(t)),
        "recorded_time_range_ms": [float(t[0]), float(t[-1])],
        "somatic_amp_nA": float(soma_amp),
        "epsp_amp_nA": float(epsp_amp),
        "somatic_spike_count_285_350_ms": int(len(spike_times)),
        "somatic_spike_times_ms": [float(x) for x in spike_times],
        "somatic_peak_mV": float(np.max(traces["soma_mV"])),
        "distal_peak_300_350_ms_mV": float(
            np.max(traces["distal_apical_mV"][dend_window])
        ),
        "distal_peak_mV": float(np.max(traces["distal_apical_mV"])),
        "proximal_peak_285_350_ms_mV": float(
            np.max(traces["proximal_apical_mV"][prox_window])
        ),
        "proximal_peak_mV": float(np.max(traces["proximal_apical_mV"])),
    }
    if "distal_hotzone_mV" in traces:
        metadata["hotzone_peak_300_350_ms_mV"] = float(
            np.max(traces["distal_hotzone_mV"][dend_window])
        )
        metadata["hotzone_peak_mV"] = float(np.max(traces["distal_hotzone_mV"]))
    if "distal_apical_cai_mM" in traces:
        metadata["distal_cai_peak_mM"] = float(np.max(traces["distal_apical_cai_mM"]))
    if "distal_hotzone_cai_mM" in traces:
        metadata["hotzone_cai_peak_mM"] = float(
            np.max(traces["distal_hotzone_cai_mM"])
        )

    # Explicit cleanup of recording hooks before returning.
    _clear_recordings(cvode)
    del _fih, st1, st2, rec_site, syn1, tvec, vecs, perturbation_handles

    return SimulationResult(
        protocol=f"bac_{cfg.mode.lower()}",
        config=asdict(cfg),
        traces=traces,
        sites=sites_dict,
        metadata=metadata,
    )


def run_step_protocol(
    config: StepProtocolConfig | None = None,
    *,
    model_dir: Path | None = None,
    cache_root: Path | None = None,
    perturbation_fn: Callable[[Any], None] | None = None,
) -> SimulationResult:
    """Run the upstream ``Step_current_firing.hoc`` prolonged step protocol."""
    cfg = config or StepProtocolConfig()
    cell, h, cvode, mech_dir = instantiate_cell(model_dir, cache_root)

    perturbation_handles: Any = None
    if perturbation_fn is not None:
        perturbation_handles = perturbation_fn(cell)

    soma_sec = cell.soma[0]
    st1 = h.IClamp(soma_sec(0.5))
    st1.dur = cfg.step_dur_ms
    st1.delay = cfg.step_delay_ms
    st1.amp = cfg.step_amp_nA

    apc = h.APCount(soma_sec(0.5))
    apc.thresh = cfg.ap_thresh_mV
    apcvec = h.Vector()
    apc.record(apcvec)

    targets = {
        "soma_mV": (soma_sec, soma_sec(0.5)._ref_v),
        "soma_current_nA": (soma_sec, st1._ref_i),
    }
    tvec, vecs, _fih = _setup_cvode_recording(
        h, cvode, cfg.recording_mode, cfg.tstop_ms, cfg.fixed_dt_ms, targets
    )

    h.v_init = cfg.v_init_mV
    h.tstop = cfg.tstop_ms
    h.init()
    h.run()

    append_arg = (
        (h, targets)
        if cfg.recording_mode in ("cvode_exact_tstop", "cvode_fixed_dt")
        else None
    )
    traces, endpoint_appended = _extract_vectors(
        tvec, vecs, append_final_state=append_arg
    )
    t = traces["time_ms"]
    apc_times = np.asarray(apcvec.to_python(), dtype=float)
    step_end = cfg.step_delay_ms + cfg.step_dur_ms
    pre_stim_spikes = apc_times[apc_times < cfg.step_delay_ms]
    during_step_spikes = apc_times[
        (apc_times >= cfg.step_delay_ms) & (apc_times <= step_end)
    ]

    metadata = {
        "simulator_time_ms": float(h.t),
        "requested_stop_time_ms": float(h.tstop),
        "recording_mode": cfg.recording_mode,
        "endpoint_appended": endpoint_appended,
        "mech_cache_dir": str(mech_dir),
        "samples": int(len(t)),
        "recorded_time_range_ms": [float(t[0]), float(t[-1])],
        "step_amp_nA": float(cfg.step_amp_nA),
        "apc_thresh_mV": float(cfg.ap_thresh_mV),
        "apc_spike_count": int(len(apc_times)),
        "pre_stim_spike_count": int(len(pre_stim_spikes)),
        "during_step_spike_count": int(len(during_step_spikes)),
        "apc_spike_times_ms": [float(x) for x in apc_times],
        "somatic_peak_mV": float(np.max(traces["soma_mV"])),
    }

    _clear_recordings(cvode)
    del _fih, st1, apc, apcvec, tvec, vecs, perturbation_handles

    return SimulationResult(
        protocol=f"step_{cfg.step_amp_nA:.3f}nA",
        config=asdict(cfg),
        traces=traces,
        sites={"soma": {"section_list": "somatic", "section_index": 0, "x": 0.5}},
        metadata=metadata,
    )


def _write_traces_csv(path: Path, traces: dict[str, np.ndarray]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(traces.keys())
        writer.writerows(zip(*traces.values()))


def _plot_bac_panel(output_path: Path, results: list[SimulationResult]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True, sharey=True)
    for ax, res in zip(axes.flat, results):
        t = res.traces["time_ms"]
        ax.plot(t, res.traces["soma_mV"], color="black", label="Soma")
        ax.plot(t, res.traces["distal_apical_mV"], color="red", label="Apical 620 μm")
        if "distal_hotzone_mV" in res.traces:
            ax.plot(
                t,
                res.traces["distal_hotzone_mV"],
                color="darkorange",
                linestyle="--",
                label="Apical 785 μm",
            )
        ax.plot(t, res.traces["proximal_apical_mV"], color="blue", label="Apical 400 μm")
        mode = res.config["mode"]
        n_spk = res.metadata["somatic_spike_count_285_350_ms"]
        d_pk = res.metadata["distal_peak_300_350_ms_mV"]
        ax.set_title(f"{mode} (spikes={n_spk}, distal peak={d_pk:.2f} mV)")
        ax.set_xlim(260.0, 500.0)
        ax.set_ylim(-92.0, 52.0)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0, 0].legend(loc="upper right", frameon=False, fontsize=8)
    for ax in axes[:, 0]:
        ax.set_ylabel("Membrane voltage (mV)")
    for ax in axes[1, :]:
        ax.set_xlabel("Time (ms)")
    fig.suptitle("Hay et al. (2011) L5PCbiophys3 — BAC_firing.hoc baseline modes")
    fig.tight_layout()
    fig.savefig(output_path, dpi=160)
    plt.close(fig)


def _plot_step_panel(output_path: Path, results: list[SimulationResult]) -> None:
    fig, axes = plt.subplots(len(results), 1, figsize=(10, 2.4 * len(results)), sharex=True)
    if len(results) == 1:
        axes = [axes]
    for ax, res in zip(axes, results):
        t = res.traces["time_ms"]
        ax.plot(t, res.traces["soma_mV"], color="black", linewidth=0.8)
        amp = res.config["step_amp_nA"]
        n_spk = res.metadata["apc_spike_count"]
        ax.set_title(f"Step current = {amp:.3f} nA (APCount spikes={n_spk})")
        ax.set_ylabel("Soma V (mV)")
        ax.set_xlim(0.0, res.config["tstop_ms"])
        ax.set_ylim(-92.0, 52.0)
        ax.spines[["top", "right"]].set_visible(False)
    axes[-1].set_xlabel("Time (ms)")
    fig.suptitle("Hay et al. (2011) L5PCbiophys3 — Step_current_firing.hoc baselines")
    fig.tight_layout()
    fig.savefig(output_path, dpi=160)
    plt.close(fig)


def run_baseline_suite(
    output_dir: Path,
    recording_mode: RecordingMode = "cvode_exact_tstop",
) -> dict[str, Any]:
    """Run all four BAC modes and all three step presets; write traces + manifest."""
    import neuron

    output_dir.mkdir(parents=True, exist_ok=True)
    bac_modes: tuple[BACMode, ...] = ("BAP", "EPSP", "CaBurst", "BAC")
    bac_results = [
        run_bac_protocol(BACProtocolConfig(mode=mode, recording_mode=recording_mode))
        for mode in bac_modes
    ]
    step_results = [
        run_step_protocol(StepProtocolConfig(step_amp_nA=amp, recording_mode=recording_mode))
        for amp in STEP_PRESET_AMPS_NA
    ]

    files: dict[str, str] = {}
    summaries: dict[str, Any] = {}
    for res in (*bac_results, *step_results):
        csv_name = f"{res.protocol}_traces.csv"
        csv_path = output_dir / csv_name
        _write_traces_csv(csv_path, res.traces)
        files[csv_name] = _sha256_file(csv_path)
        summaries[res.protocol] = {
            "config": res.config,
            "sites": res.sites,
            "metadata": res.metadata,
            "traces_csv": csv_name,
        }

    bac_png = output_dir / "bac_modes_baseline.png"
    step_png = output_dir / "step_currents_baseline.png"
    _plot_bac_panel(bac_png, bac_results)
    _plot_step_panel(step_png, step_results)
    files[bac_png.name] = _sha256_file(bac_png)
    files[step_png.name] = _sha256_file(step_png)

    manifest = {
        "modeldb_accession": MODELDB_ACCESSION,
        "modeldb_revision": MODEL_REVISION,
        "model_variant": "L5PCbiophys3; cell1.asc",
        "recording_mode": recording_mode,
        "environment": {
            "platform": platform.platform(),
            "python": platform.python_version(),
            "neuron": neuron.__version__,
            "numpy": np.__version__,
            "matplotlib": matplotlib.__version__,
        },
        "protocols": summaries,
        "output_sha256": files,
    }
    manifest_path = output_dir / "baseline_suite_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=repo_root() / "results" / "baseline_validation",
        help="Directory for baseline protocol traces, figures, and manifest",
    )
    parser.add_argument(
        "--recording-mode",
        choices=("cvode_upstream", "cvode_exact_tstop", "cvode_fixed_dt"),
        default="cvode_exact_tstop",
        help="CVode recording / endpoint handling mode",
    )
    args = parser.parse_args()
    manifest = run_baseline_suite(args.output_dir.resolve(), args.recording_mode)
    for name, entry in manifest["protocols"].items():
        meta = entry["metadata"]
        print(
            f"{name}: h.t={meta['simulator_time_ms']:.4f} ms, "
            f"recorded=[{meta['recorded_time_range_ms'][0]:.2f}, "
            f"{meta['recorded_time_range_ms'][1]:.4f}] ms, "
            f"samples={meta['samples']}"
        )
    print(f"Manifest: {args.output_dir.resolve() / 'baseline_suite_manifest.json'}")


if __name__ == "__main__":
    main()
