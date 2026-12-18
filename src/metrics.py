"""Prespecified, unbiased dendrite–soma coupling and validity metrics (v1.0.0).

Pure NumPy implementation (no NEURON dependency) implementing the frozen metric
specification documented in ``docs/PROTOCOL.md``. Every metric is designed to
avoid single-ratio fragility, baseline-shift confounding, and silent dropping of
failed or invalid simulations:

- **Co-primary additive synergy metrics** (zero-safe, defined even when single
  inputs produce zero spikes or zero response):
  1. ``delta_spike_synergy`` = N_BAC - (N_BAP + N_EPSP)
  2. ``delta_soma_depol_area_mV_ms`` = A_soma,BAC - (A_soma,BAP + A_soma,EPSP)
  3. ``delta_distal_depol_area_mV_ms`` = A_dist,BAC - (A_dist,BAP + A_dist,EPSP)
- **Secondary transfer & calcium metrics** (independent single-input forward
  EPSP attenuation, backward bAP invasion, optional CaBurst 3x EPSP transfer,
  distal Ca2+ plateau duration, intracellular [Ca2+] integral synergy, and
  explicitly guarded normalized ratios with logged ``metric_notes`` whenever a
  denominator is near zero).
- **Uniform validity gating** returning ``status`` (``"valid"``,
  ``"invalid_physiology"``, or ``"solver_failure"``) plus explicit ``reasons``
  without discarding finite raw measurements.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any, Literal

import numpy as np


METRIC_SPEC_VERSION = "1.0.0"

ValidityStatus = Literal["valid", "invalid_physiology", "solver_failure"]


@dataclass(frozen=True)
class MetricSpec:
    """Frozen windows, thresholds, and near-zero guards for v1.0.0."""

    version: str = METRIC_SPEC_VERSION

    # Time windows (ms)
    pre_stim_spike_window_ms: tuple[float, float] = (100.0, 290.0)
    baseline_window_ms: tuple[float, float] = (200.0, 290.0)
    spike_window_ms: tuple[float, float] = (285.0, 400.0)
    response_window_ms: tuple[float, float] = (295.0, 400.0)
    late_window_ms: tuple[float, float] = (450.0, 600.0)
    terminal_rest_window_ms: tuple[float, float] = (550.0, 600.0)
    depol_block_window_ms: tuple[float, float] = (295.0, 600.0)

    # Spike and plateau thresholds
    spike_threshold_mV: float = 0.0
    spike_refractory_ms: float = 2.0
    plateau_threshold_mV: float = -30.0
    ca_spike_peak_mV: float = -20.0
    ca_spike_min_duration_ms: float = 5.0

    # Validity / physiology gates
    min_rest_mV: float = -100.0
    max_rest_mV: float = -55.0
    depol_block_v_mV: float = -40.0
    depol_block_min_duration_ms: float = 50.0
    max_late_spikes: int = 1

    # Near-zero denominator guards for secondary ratios
    min_distal_epsp_delta_mV: float = 1.0
    min_somatic_bap_delta_mV: float = 10.0
    min_linear_area_sum_mV_ms: float = 50.0


DEFAULT_SPEC = MetricSpec()


@dataclass
class TraceMetrics:
    """Waveform and physiological validity metrics for a single protocol trace."""

    status: ValidityStatus
    reasons: list[str] = field(default_factory=list)
    recorded_time_range_ms: list[float] | None = None

    # Soma
    soma_rest_mV: float | None = None
    soma_peak_mV: float | None = None
    soma_peak_delta_mV: float | None = None
    soma_spike_count: int = 0
    soma_spike_times_ms: list[float] = field(default_factory=list)
    soma_pre_stim_spike_count: int = 0
    soma_late_spike_count: int = 0
    soma_depol_area_mV_ms: float | None = None
    soma_signed_area_mV_ms: float | None = None
    soma_max_depol_block_ms: float | None = None
    soma_terminal_mean_mV: float | None = None

    # Distal apical (canonical 620 um site)
    distal_rest_mV: float | None = None
    distal_peak_mV: float | None = None
    distal_peak_delta_mV: float | None = None
    distal_depol_area_mV_ms: float | None = None
    distal_signed_area_mV_ms: float | None = None
    distal_plateau_dur_ms: float | None = None
    distal_ca_spike_flag: bool | None = None

    # Optional hot-zone apical readout (~785 um)
    hotzone_rest_mV: float | None = None
    hotzone_peak_mV: float | None = None
    hotzone_peak_delta_mV: float | None = None
    hotzone_depol_area_mV_ms: float | None = None
    hotzone_plateau_dur_ms: float | None = None
    hotzone_ca_spike_flag: bool | None = None

    # Optional intracellular [Ca2+] readouts (mM)
    soma_cai_rest_mM: float | None = None
    soma_cai_peak_mM: float | None = None
    soma_cai_integral_mM_ms: float | None = None
    distal_cai_rest_mM: float | None = None
    distal_cai_peak_mM: float | None = None
    distal_cai_integral_mM_ms: float | None = None
    hotzone_cai_rest_mM: float | None = None
    hotzone_cai_peak_mM: float | None = None
    hotzone_cai_integral_mM_ms: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class CouplingMetrics:
    """Matched (BAP, EPSP, BAC[, CaBurst]) dendrite–soma coupling summary."""

    spec_version: str
    status: ValidityStatus
    reasons: list[str] = field(default_factory=list)
    metric_notes: dict[str, str] = field(default_factory=dict)
    flags: list[str] = field(default_factory=list)

    # Co-primary additive synergy metrics (zero-safe)
    delta_spike_synergy: int | None = None
    delta_soma_depol_area_mV_ms: float | None = None
    delta_distal_depol_area_mV_ms: float | None = None
    delta_hotzone_depol_area_mV_ms: float | None = None

    # Raw single-input and paired counts/areas (always reported alongside synergy)
    bap_soma_spike_count: int | None = None
    epsp_soma_spike_count: int | None = None
    bac_soma_spike_count: int | None = None
    caburst_soma_spike_count: int | None = None
    caburst_soma_depol_area_mV_ms: float | None = None
    caburst_distal_peak_mV: float | None = None
    caburst_distal_plateau_dur_ms: float | None = None

    # Secondary directional transfer metrics (single-input, pairing-free)
    epsp_soma_peak_delta_mV: float | None = None
    epsp_distal_peak_delta_mV: float | None = None
    epsp_transfer_ratio: float | None = None
    bap_soma_peak_delta_mV: float | None = None
    bap_distal_peak_delta_mV: float | None = None
    bap_invasion_ratio: float | None = None

    # Secondary distal regenerative & calcium synergy
    delta_distal_peak_boost_mV: float | None = None
    delta_distal_plateau_dur_ms: float | None = None
    delta_hotzone_peak_boost_mV: float | None = None
    delta_hotzone_plateau_dur_ms: float | None = None
    delta_distal_cai_integral_mM_ms: float | None = None
    delta_hotzone_cai_integral_mM_ms: float | None = None

    # Secondary guarded normalized ratios (None + note when denominator is near zero)
    spike_synergy_ratio: float | None = None
    soma_area_synergy_index: float | None = None
    distal_area_synergy_index: float | None = None
    hotzone_area_synergy_index: float | None = None

    # Component trace summaries
    traces: dict[str, dict[str, Any]] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _check_trace_arrays(
    traces: dict[str, np.ndarray], required_keys: tuple[str, ...]
) -> list[str]:
    reasons: list[str] = []
    if "time_ms" not in traces:
        return ["missing_time_ms"]
    for key in required_keys:
        if key not in traces:
            reasons.append(f"missing_{key}")
    if reasons:
        return reasons

    t = np.asarray(traces["time_ms"], dtype=float)
    if t.ndim != 1 or len(t) < 2:
        return ["invalid_time_length"]
    if not np.all(np.isfinite(t)):
        reasons.append("nonfinite_time_ms")
    elif np.any(np.diff(t) <= 0.0):
        reasons.append("non_monotonic_time_ms")

    for key in required_keys:
        arr = np.asarray(traces[key], dtype=float)
        if arr.ndim != 1 or len(arr) != len(t):
            reasons.append(f"length_mismatch_{key}")
        elif not np.all(np.isfinite(arr)):
            reasons.append(f"nonfinite_{key}")
    return reasons


def slice_window(
    t: np.ndarray, y: np.ndarray, t_start: float, t_end: float
) -> tuple[np.ndarray, np.ndarray]:
    """Slice ``(t, y)`` to ``[t_start, t_end]`` with linear endpoint interpolation."""
    if t_end < t_start:
        raise ValueError(f"Invalid window [{t_start}, {t_end}]")
    if t_start < float(t[0]) or t_end > float(t[-1]):
        raise ValueError(
            f"Window [{t_start}, {t_end}] exceeds trace range [{float(t[0])}, {float(t[-1])}]"
        )

    interior = (t > t_start) & (t < t_end)
    t_out = np.concatenate(([t_start], t[interior], [t_end]))
    y_start = float(np.interp(t_start, t, y))
    y_end = float(np.interp(t_end, t, y))
    y_out = np.concatenate(([y_start], y[interior], [y_end]))
    return t_out, y_out


def time_weighted_mean(
    t: np.ndarray, y: np.ndarray, t_start: float, t_end: float
) -> float:
    """Trapezoidal time-weighted mean over ``[t_start, t_end]``."""
    tw, yw = slice_window(t, y, t_start, t_end)
    dur = t_end - t_start
    if dur <= 0.0:
        return float(yw[0])
    return float(np.trapezoid(yw, tw) / dur)


def signed_area_above_baseline(
    t: np.ndarray, y: np.ndarray, t_start: float, t_end: float, baseline: float
) -> float:
    """Trapezoidal integral of ``y(t) - baseline`` over ``[t_start, t_end]``."""
    tw, yw = slice_window(t, y, t_start, t_end)
    return float(np.trapezoid(yw - baseline, tw))


def positive_area_above_baseline(
    t: np.ndarray, y: np.ndarray, t_start: float, t_end: float, baseline: float
) -> float:
    """Exact trapezoidal integral of ``max(y(t) - baseline, 0)`` over ``[t_start, t_end]``."""
    tw, yw = slice_window(t, y, t_start, t_end)
    d = yw - baseline
    total = 0.0
    for i in range(len(tw) - 1):
        dt = float(tw[i + 1] - tw[i])
        a = float(d[i])
        b = float(d[i + 1])
        if a >= 0.0 and b >= 0.0:
            total += 0.5 * (a + b) * dt
        elif a > 0.0 and b < 0.0:
            frac = a / (a - b)
            total += 0.5 * a * (dt * frac)
        elif a < 0.0 and b > 0.0:
            frac = b / (b - a)
            total += 0.5 * b * (dt * frac)
    return float(total)


def duration_above_threshold(
    t: np.ndarray, y: np.ndarray, t_start: float, t_end: float, threshold: float
) -> tuple[float, float]:
    """Return ``(total_duration_ms, max_contiguous_duration_ms)`` with ``y >= threshold``."""
    tw, yw = slice_window(t, y, t_start, t_end)
    d = yw - threshold
    total = 0.0
    max_run = 0.0
    cur_run = 0.0

    for i in range(len(tw) - 1):
        dt = float(tw[i + 1] - tw[i])
        a = float(d[i])
        b = float(d[i + 1])
        if a >= 0.0 and b >= 0.0:
            total += dt
            cur_run += dt
            if cur_run > max_run:
                max_run = cur_run
        elif a >= 0.0 and b < 0.0:
            frac = a / (a - b) if (a - b) > 0.0 else 0.0
            seg = dt * frac
            total += seg
            cur_run += seg
            if cur_run > max_run:
                max_run = cur_run
            cur_run = 0.0
        elif a < 0.0 and b >= 0.0:
            frac = b / (b - a) if (b - a) > 0.0 else 0.0
            seg = dt * frac
            total += seg
            cur_run = seg
            if cur_run > max_run:
                max_run = cur_run
        else:
            cur_run = 0.0

    return float(total), float(max_run)


def detect_spikes(
    t: np.ndarray,
    v: np.ndarray,
    t_start: float,
    t_end: float,
    threshold_mV: float = 0.0,
    refractory_ms: float = 2.0,
) -> list[float]:
    """Detect upward crossings of ``threshold_mV`` with linear time interpolation."""
    tw, vw = slice_window(t, v, t_start, t_end)
    spike_times: list[float] = []
    last_spike = -np.inf
    for i in range(len(tw) - 1):
        v0 = float(vw[i])
        v1 = float(vw[i + 1])
        if v0 < threshold_mV and v1 >= threshold_mV:
            frac = (threshold_mV - v0) / (v1 - v0)
            t_cross = float(tw[i] + frac * (tw[i + 1] - tw[i]))
            if t_cross - last_spike >= refractory_ms:
                spike_times.append(t_cross)
                last_spike = t_cross
    return spike_times


def _summarize_voltage_site(
    t: np.ndarray, v: np.ndarray, spec: MetricSpec
) -> tuple[float, float, float, float, float, float, bool]:
    rest = time_weighted_mean(t, v, *spec.baseline_window_ms)
    _tw, vw = slice_window(t, v, *spec.response_window_ms)
    peak = float(np.max(vw))
    peak_delta = peak - rest
    depol_area = positive_area_above_baseline(t, v, *spec.response_window_ms, rest)
    signed_area = signed_area_above_baseline(t, v, *spec.response_window_ms, rest)
    plateau_dur, _max_run = duration_above_threshold(
        t, v, *spec.response_window_ms, spec.plateau_threshold_mV
    )
    ca_flag = (peak >= spec.ca_spike_peak_mV) and (
        plateau_dur >= spec.ca_spike_min_duration_ms
    )
    return rest, peak, peak_delta, depol_area, signed_area, plateau_dur, ca_flag


def _summarize_cai_site(
    t: np.ndarray, cai: np.ndarray, spec: MetricSpec
) -> tuple[float, float, float]:
    rest = time_weighted_mean(t, cai, *spec.baseline_window_ms)
    _tw, cw = slice_window(t, cai, *spec.response_window_ms)
    peak = float(np.max(cw))
    integral = positive_area_above_baseline(t, cai, *spec.response_window_ms, rest)
    return rest, peak, integral


def summarize_trace(
    traces: dict[str, np.ndarray], spec: MetricSpec = DEFAULT_SPEC
) -> TraceMetrics:
    """Compute per-trace waveform summaries and physiological validity gates."""
    required = ("soma_mV", "distal_apical_mV")
    structural_errors = _check_trace_arrays(traces, required)
    if structural_errors:
        return TraceMetrics(status="solver_failure", reasons=structural_errors)

    t = np.asarray(traces["time_ms"], dtype=float)
    t_range = [float(t[0]), float(t[-1])]
    if t[0] > spec.baseline_window_ms[0] or t[-1] < spec.response_window_ms[1]:
        return TraceMetrics(
            status="solver_failure",
            reasons=["insufficient_window_coverage"],
            recorded_time_range_ms=t_range,
        )

    soma_v = np.asarray(traces["soma_mV"], dtype=float)
    dist_v = np.asarray(traces["distal_apical_mV"], dtype=float)

    soma_rest = time_weighted_mean(t, soma_v, *spec.baseline_window_ms)
    _ts, soma_resp_v = slice_window(t, soma_v, *spec.spike_window_ms)
    soma_peak = float(np.max(soma_resp_v))
    soma_peak_delta = soma_peak - soma_rest
    spike_times = detect_spikes(
        t,
        soma_v,
        *spec.spike_window_ms,
        threshold_mV=spec.spike_threshold_mV,
        refractory_ms=spec.spike_refractory_ms,
    )
    soma_depol_area = positive_area_above_baseline(
        t, soma_v, *spec.response_window_ms, soma_rest
    )
    soma_signed_area = signed_area_above_baseline(
        t, soma_v, *spec.response_window_ms, soma_rest
    )

    pre_spikes: list[float] = []
    if t[0] <= spec.pre_stim_spike_window_ms[0]:
        pre_spikes = detect_spikes(
            t,
            soma_v,
            *spec.pre_stim_spike_window_ms,
            threshold_mV=spec.spike_threshold_mV,
            refractory_ms=spec.spike_refractory_ms,
        )

    late_spikes: list[float] = []
    if t[-1] >= spec.late_window_ms[1]:
        late_spikes = detect_spikes(
            t,
            soma_v,
            *spec.late_window_ms,
            threshold_mV=spec.spike_threshold_mV,
            refractory_ms=spec.spike_refractory_ms,
        )

    block_end = min(spec.depol_block_window_ms[1], float(t[-1]))
    _block_total, max_block_ms = duration_above_threshold(
        t, soma_v, spec.depol_block_window_ms[0], block_end, spec.depol_block_v_mV
    )
    terminal_mean: float | None = None
    if t[-1] >= spec.terminal_rest_window_ms[1]:
        terminal_mean = time_weighted_mean(t, soma_v, *spec.terminal_rest_window_ms)

    (
        dist_rest,
        dist_peak,
        dist_peak_delta,
        dist_depol_area,
        dist_signed_area,
        dist_plateau_dur,
        dist_ca_flag,
    ) = _summarize_voltage_site(t, dist_v, spec)

    tm = TraceMetrics(
        status="valid",
        recorded_time_range_ms=t_range,
        soma_rest_mV=soma_rest,
        soma_peak_mV=soma_peak,
        soma_peak_delta_mV=soma_peak_delta,
        soma_spike_count=len(spike_times),
        soma_spike_times_ms=spike_times,
        soma_pre_stim_spike_count=len(pre_spikes),
        soma_late_spike_count=len(late_spikes),
        soma_depol_area_mV_ms=soma_depol_area,
        soma_signed_area_mV_ms=soma_signed_area,
        soma_max_depol_block_ms=max_block_ms,
        soma_terminal_mean_mV=terminal_mean,
        distal_rest_mV=dist_rest,
        distal_peak_mV=dist_peak,
        distal_peak_delta_mV=dist_peak_delta,
        distal_depol_area_mV_ms=dist_depol_area,
        distal_signed_area_mV_ms=dist_signed_area,
        distal_plateau_dur_ms=dist_plateau_dur,
        distal_ca_spike_flag=dist_ca_flag,
    )

    # Optional hot-zone readout (~785 um)
    if "distal_hotzone_mV" in traces:
        hz_err = _check_trace_arrays(traces, ("distal_hotzone_mV",))
        if hz_err:
            tm.reasons.extend(hz_err)
            tm.status = "solver_failure"
        else:
            hz_v = np.asarray(traces["distal_hotzone_mV"], dtype=float)
            (
                tm.hotzone_rest_mV,
                tm.hotzone_peak_mV,
                tm.hotzone_peak_delta_mV,
                tm.hotzone_depol_area_mV_ms,
                _hz_signed,
                tm.hotzone_plateau_dur_ms,
                tm.hotzone_ca_spike_flag,
            ) = _summarize_voltage_site(t, hz_v, spec)

    # Optional intracellular [Ca2+] readouts
    for key, prefix in (
        ("soma_cai_mM", "soma_cai"),
        ("distal_apical_cai_mM", "distal_cai"),
        ("distal_hotzone_cai_mM", "hotzone_cai"),
    ):
        if key in traces:
            cai_err = _check_trace_arrays(traces, (key,))
            if cai_err:
                tm.reasons.extend(cai_err)
                tm.status = "solver_failure"
            else:
                rest, peak, integral = _summarize_cai_site(
                    t, np.asarray(traces[key], dtype=float), spec
                )
                setattr(tm, f"{prefix}_rest_mM", rest)
                setattr(tm, f"{prefix}_peak_mM", peak)
                setattr(tm, f"{prefix}_integral_mM_ms", integral)

    # Apply physiological validity rules uniformly (do not overwrite solver_failure).
    if tm.status != "solver_failure":
        phys_reasons: list[str] = []
        if soma_rest < spec.min_rest_mV or soma_rest > spec.max_rest_mV:
            phys_reasons.append("depolarized_or_hyperpolarized_rest")
        if len(pre_spikes) > 0:
            phys_reasons.append("pre_stim_spontaneous_firing")
        if max_block_ms >= spec.depol_block_min_duration_ms or (
            terminal_mean is not None and terminal_mean >= spec.depol_block_v_mV
        ):
            phys_reasons.append("depolarization_block")
        if len(late_spikes) > spec.max_late_spikes:
            phys_reasons.append("post_stim_runaway_firing")
        if phys_reasons:
            tm.status = "invalid_physiology"
            tm.reasons.extend(phys_reasons)

    return tm


def _guarded_ratio(
    numerator: float,
    denominator: float,
    min_denominator: float,
    note_key: str,
    note_reason: str,
    notes: dict[str, str],
) -> float | None:
    if denominator < min_denominator:
        notes[note_key] = (
            f"{note_reason} (denom={denominator:.4g} < {min_denominator:.4g})"
        )
        return None
    return float(numerator / denominator)


def compute_coupling_metrics(
    bap_traces: dict[str, np.ndarray],
    epsp_traces: dict[str, np.ndarray],
    bac_traces: dict[str, np.ndarray],
    *,
    caburst_traces: dict[str, np.ndarray] | None = None,
    spec: MetricSpec = DEFAULT_SPEC,
) -> CouplingMetrics:
    """Compute matched dendrite–soma coupling metrics from a ``(BAP, EPSP, BAC)`` triad."""
    m_bap = summarize_trace(bap_traces, spec)
    m_epsp = summarize_trace(epsp_traces, spec)
    m_bac = summarize_trace(bac_traces, spec)

    trace_map: dict[str, TraceMetrics] = {
        "BAP": m_bap,
        "EPSP": m_epsp,
        "BAC": m_bac,
    }
    if caburst_traces is not None:
        trace_map["CaBurst"] = summarize_trace(caburst_traces, spec)

    reasons: list[str] = []
    any_solver_failure = False
    any_invalid_phys = False
    for label, tm in trace_map.items():
        if tm.status == "solver_failure":
            any_solver_failure = True
            reasons.extend(f"{label}:{r}" for r in tm.reasons)
        elif tm.status == "invalid_physiology":
            any_invalid_phys = True
            reasons.extend(f"{label}:{r}" for r in tm.reasons)

    status: ValidityStatus = "valid"
    if any_solver_failure:
        status = "solver_failure"
    elif any_invalid_phys:
        status = "invalid_physiology"

    cm = CouplingMetrics(
        spec_version=spec.version,
        status=status,
        reasons=reasons,
        traces={k: v.to_dict() for k, v in trace_map.items()},
    )

    if any_solver_failure:
        return cm

    # Raw counts (always reported alongside synergy so excitability shifts stay visible).
    cm.bap_soma_spike_count = m_bap.soma_spike_count
    cm.epsp_soma_spike_count = m_epsp.soma_spike_count
    cm.bac_soma_spike_count = m_bac.soma_spike_count

    if m_bap.soma_spike_count != 1 or m_epsp.soma_spike_count != 0:
        cm.flags.append("single_input_baseline_shifted")

    if "CaBurst" in trace_map:
        m_cab = trace_map["CaBurst"]
        cm.caburst_soma_spike_count = m_cab.soma_spike_count
        cm.caburst_soma_depol_area_mV_ms = m_cab.soma_depol_area_mV_ms
        cm.caburst_distal_peak_mV = m_cab.distal_peak_mV
        cm.caburst_distal_plateau_dur_ms = m_cab.distal_plateau_dur_ms

    # Co-primary additive synergy metrics (zero-safe, continuous + discrete).
    lin_spikes = m_bap.soma_spike_count + m_epsp.soma_spike_count
    cm.delta_spike_synergy = m_bac.soma_spike_count - lin_spikes

    assert m_bap.soma_depol_area_mV_ms is not None
    assert m_epsp.soma_depol_area_mV_ms is not None
    assert m_bac.soma_depol_area_mV_ms is not None
    lin_soma_area = m_bap.soma_depol_area_mV_ms + m_epsp.soma_depol_area_mV_ms
    cm.delta_soma_depol_area_mV_ms = m_bac.soma_depol_area_mV_ms - lin_soma_area

    assert m_bap.distal_depol_area_mV_ms is not None
    assert m_epsp.distal_depol_area_mV_ms is not None
    assert m_bac.distal_depol_area_mV_ms is not None
    lin_dist_area = m_bap.distal_depol_area_mV_ms + m_epsp.distal_depol_area_mV_ms
    cm.delta_distal_depol_area_mV_ms = m_bac.distal_depol_area_mV_ms - lin_dist_area

    # Secondary guarded normalized synergy indices.
    cm.spike_synergy_ratio = _guarded_ratio(
        float(m_bac.soma_spike_count),
        float(lin_spikes),
        1.0,
        "spike_synergy_ratio",
        "zero_single_input_spikes",
        cm.metric_notes,
    )
    cm.soma_area_synergy_index = _guarded_ratio(
        cm.delta_soma_depol_area_mV_ms,
        lin_soma_area,
        spec.min_linear_area_sum_mV_ms,
        "soma_area_synergy_index",
        "near_zero_linear_soma_area_sum",
        cm.metric_notes,
    )
    cm.distal_area_synergy_index = _guarded_ratio(
        cm.delta_distal_depol_area_mV_ms,
        lin_dist_area,
        spec.min_linear_area_sum_mV_ms,
        "distal_area_synergy_index",
        "near_zero_linear_distal_area_sum",
        cm.metric_notes,
    )

    # Secondary single-input directional transfer metrics.
    assert m_epsp.soma_peak_delta_mV is not None
    assert m_epsp.distal_peak_delta_mV is not None
    cm.epsp_soma_peak_delta_mV = m_epsp.soma_peak_delta_mV
    cm.epsp_distal_peak_delta_mV = m_epsp.distal_peak_delta_mV
    cm.epsp_transfer_ratio = _guarded_ratio(
        m_epsp.soma_peak_delta_mV,
        m_epsp.distal_peak_delta_mV,
        spec.min_distal_epsp_delta_mV,
        "epsp_transfer_ratio",
        "near_zero_distal_epsp",
        cm.metric_notes,
    )

    assert m_bap.soma_peak_delta_mV is not None
    assert m_bap.distal_peak_delta_mV is not None
    cm.bap_soma_peak_delta_mV = m_bap.soma_peak_delta_mV
    cm.bap_distal_peak_delta_mV = m_bap.distal_peak_delta_mV
    cm.bap_invasion_ratio = _guarded_ratio(
        m_bap.distal_peak_delta_mV,
        m_bap.soma_peak_delta_mV,
        spec.min_somatic_bap_delta_mV,
        "bap_invasion_ratio",
        "near_zero_somatic_bap",
        cm.metric_notes,
    )

    # Secondary distal regenerative boost & plateau synergy.
    assert m_bap.distal_peak_mV is not None
    assert m_epsp.distal_peak_mV is not None
    assert m_bac.distal_peak_mV is not None
    cm.delta_distal_peak_boost_mV = m_bac.distal_peak_mV - max(
        m_bap.distal_peak_mV, m_epsp.distal_peak_mV
    )
    assert m_bap.distal_plateau_dur_ms is not None
    assert m_epsp.distal_plateau_dur_ms is not None
    assert m_bac.distal_plateau_dur_ms is not None
    cm.delta_distal_plateau_dur_ms = m_bac.distal_plateau_dur_ms - (
        m_bap.distal_plateau_dur_ms + m_epsp.distal_plateau_dur_ms
    )

    # Optional hot-zone apical (~785 um) synergy metrics.
    if (
        m_bap.hotzone_depol_area_mV_ms is not None
        and m_epsp.hotzone_depol_area_mV_ms is not None
        and m_bac.hotzone_depol_area_mV_ms is not None
    ):
        lin_hz_area = m_bap.hotzone_depol_area_mV_ms + m_epsp.hotzone_depol_area_mV_ms
        cm.delta_hotzone_depol_area_mV_ms = m_bac.hotzone_depol_area_mV_ms - lin_hz_area
        cm.hotzone_area_synergy_index = _guarded_ratio(
            cm.delta_hotzone_depol_area_mV_ms,
            lin_hz_area,
            spec.min_linear_area_sum_mV_ms,
            "hotzone_area_synergy_index",
            "near_zero_linear_hotzone_area_sum",
            cm.metric_notes,
        )
        assert m_bap.hotzone_peak_mV is not None
        assert m_epsp.hotzone_peak_mV is not None
        assert m_bac.hotzone_peak_mV is not None
        cm.delta_hotzone_peak_boost_mV = m_bac.hotzone_peak_mV - max(
            m_bap.hotzone_peak_mV, m_epsp.hotzone_peak_mV
        )
        assert m_bap.hotzone_plateau_dur_ms is not None
        assert m_epsp.hotzone_plateau_dur_ms is not None
        assert m_bac.hotzone_plateau_dur_ms is not None
        cm.delta_hotzone_plateau_dur_ms = m_bac.hotzone_plateau_dur_ms - (
            m_bap.hotzone_plateau_dur_ms + m_epsp.hotzone_plateau_dur_ms
        )

    # Optional intracellular [Ca2+] integral synergy.
    if (
        m_bap.distal_cai_integral_mM_ms is not None
        and m_epsp.distal_cai_integral_mM_ms is not None
        and m_bac.distal_cai_integral_mM_ms is not None
    ):
        cm.delta_distal_cai_integral_mM_ms = m_bac.distal_cai_integral_mM_ms - (
            m_bap.distal_cai_integral_mM_ms + m_epsp.distal_cai_integral_mM_ms
        )
    if (
        m_bap.hotzone_cai_integral_mM_ms is not None
        and m_epsp.hotzone_cai_integral_mM_ms is not None
        and m_bac.hotzone_cai_integral_mM_ms is not None
    ):
        cm.delta_hotzone_cai_integral_mM_ms = m_bac.hotzone_cai_integral_mM_ms - (
            m_bap.hotzone_cai_integral_mM_ms + m_epsp.hotzone_cai_integral_mM_ms
        )

    return cm
