"""Unit and baseline regression tests for ``src.metrics`` (v1.0.0)."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import unittest

import numpy as np

from src.metrics import (
    DEFAULT_SPEC,
    METRIC_SPEC_VERSION,
    compute_coupling_metrics,
    detect_spikes,
    duration_above_threshold,
    positive_area_above_baseline,
    signed_area_above_baseline,
    slice_window,
    summarize_trace,
    time_weighted_mean,
)


REPO_ROOT = Path(__file__).resolve().parents[1]
BASELINE_DIR = REPO_ROOT / "results" / "baseline_validation"


def _make_base_trace(
    *,
    t_end: float = 600.0,
    dt: float = 1.0,
    soma_rest: float = -75.0,
    dist_rest: float = -72.0,
) -> dict[str, np.ndarray]:
    t = np.arange(0.0, t_end + 1e-9, dt, dtype=float)
    return {
        "time_ms": t,
        "soma_mV": np.full_like(t, soma_rest),
        "distal_apical_mV": np.full_like(t, dist_rest),
    }


def _add_triangle_pulse(
    t: np.ndarray, y: np.ndarray, t0: float, t_peak: float, t1: float, amp: float
) -> None:
    mask_up = (t >= t0) & (t <= t_peak)
    mask_dn = (t > t_peak) & (t <= t1)
    y[mask_up] += amp * (t[mask_up] - t0) / (t_peak - t0)
    y[mask_dn] += amp * (t1 - t[mask_dn]) / (t1 - t_peak)


def _load_csv(path: Path) -> dict[str, np.ndarray]:
    with path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        cols: dict[str, list[float]] = {k: [] for k in reader.fieldnames or []}
        for row in reader:
            for k, v in row.items():
                cols[k].append(float(v))
    return {k: np.asarray(v, dtype=float) for k, v in cols.items()}


class TestSignalHelpers(unittest.TestCase):
    def test_slice_window_interpolates_endpoints(self) -> None:
        t = np.array([0.0, 10.0, 20.0, 30.0])
        y = np.array([0.0, 10.0, 20.0, 30.0])
        tw, yw = slice_window(t, y, 5.0, 25.0)
        np.testing.assert_allclose(tw, [5.0, 10.0, 20.0, 25.0])
        np.testing.assert_allclose(yw, [5.0, 10.0, 20.0, 25.0])

    def test_slice_window_out_of_range_raises(self) -> None:
        t = np.array([10.0, 20.0])
        y = np.array([0.0, 1.0])
        with self.assertRaises(ValueError):
            slice_window(t, y, 5.0, 15.0)
        with self.assertRaises(ValueError):
            slice_window(t, y, 15.0, 25.0)
        with self.assertRaises(ValueError):
            slice_window(t, y, 18.0, 12.0)

    def test_positive_and_signed_area_exact_across_zero_crossing(self) -> None:
        # Line from -10 at t=0 to +10 at t=20 crosses 0 at t=10.
        # Positive triangle area = 0.5 * 10 * 10 = 50; signed area = 0.
        t = np.array([0.0, 20.0])
        y = np.array([-10.0, 10.0])
        self.assertAlmostEqual(
            positive_area_above_baseline(t, y, 0.0, 20.0, 0.0), 50.0, places=9
        )
        self.assertAlmostEqual(
            signed_area_above_baseline(t, y, 0.0, 20.0, 0.0), 0.0, places=9
        )
        # Reversed segment (+10 to -10) should give the same positive area.
        self.assertAlmostEqual(
            positive_area_above_baseline(t, -y, 0.0, 20.0, 0.0), 50.0, places=9
        )
        self.assertAlmostEqual(time_weighted_mean(t, y, 0.0, 20.0), 0.0, places=9)

    def test_duration_above_threshold_total_and_max_contiguous(self) -> None:
        # First bump: rises linearly from -10 to +10 over [0, 20] (above 0 for [10, 20] -> 10 ms),
        # stays at +10 over [20, 25] (5 ms), falls to -10 at t=35 (above 0 for [25, 30] -> 5 ms) => 20 ms.
        # Second bump: above 0 for [45, 55] -> 10 ms. Total = 30 ms, max_run = 20 ms.
        t = np.array([0.0, 20.0, 25.0, 35.0, 40.0, 50.0, 60.0])
        y = np.array([-10.0, 10.0, 10.0, -10.0, -10.0, 10.0, -10.0])
        total, max_run = duration_above_threshold(t, y, 0.0, 60.0, 0.0)
        self.assertAlmostEqual(total, 30.0, places=9)
        self.assertAlmostEqual(max_run, 20.0, places=9)

    def test_detect_spikes_interpolation_and_refractory(self) -> None:
        t = np.array([0.0, 1.0, 2.0, 2.5, 3.0, 4.0, 6.0, 7.0])
        # Crossing #1 between 0 and 1 at t=0.5; chatter crossing #2 at t=2.25 (<2ms refractory);
        # real crossing #3 between 6 and 7 at t=6.5.
        v = np.array([-10.0, 10.0, -5.0, 5.0, -10.0, -10.0, -10.0, 10.0])
        spikes = detect_spikes(t, v, 0.0, 7.0, threshold_mV=0.0, refractory_ms=2.0)
        self.assertEqual(len(spikes), 2)
        self.assertAlmostEqual(spikes[0], 0.5, places=9)
        self.assertAlmostEqual(spikes[1], 6.5, places=9)


class TestValidityGates(unittest.TestCase):
    def test_valid_silent_trace(self) -> None:
        tm = summarize_trace(_make_base_trace())
        self.assertEqual(tm.status, "valid")
        self.assertEqual(tm.reasons, [])
        self.assertEqual(tm.soma_spike_count, 0)
        self.assertAlmostEqual(tm.soma_rest_mV or 0.0, -75.0, places=9)

    def test_solver_failure_modes(self) -> None:
        # Missing key
        bad = _make_base_trace()
        del bad["distal_apical_mV"]
        res = summarize_trace(bad)
        self.assertEqual(res.status, "solver_failure")
        self.assertIn("missing_distal_apical_mV", res.reasons)

        # Non-finite value
        bad = _make_base_trace()
        bad["soma_mV"][10] = np.nan
        res = summarize_trace(bad)
        self.assertEqual(res.status, "solver_failure")
        self.assertIn("nonfinite_soma_mV", res.reasons)

        # Non-monotonic time
        bad = _make_base_trace()
        bad["time_ms"][5] = bad["time_ms"][4]
        res = summarize_trace(bad)
        self.assertEqual(res.status, "solver_failure")
        self.assertIn("non_monotonic_time_ms", res.reasons)

        # Length mismatch
        bad = _make_base_trace()
        bad["soma_mV"] = bad["soma_mV"][:-1]
        res = summarize_trace(bad)
        self.assertEqual(res.status, "solver_failure")
        self.assertIn("length_mismatch_soma_mV", res.reasons)

        # Insufficient window coverage
        short = _make_base_trace(t_end=350.0)
        res = summarize_trace(short)
        self.assertEqual(res.status, "solver_failure")
        self.assertIn("insufficient_window_coverage", res.reasons)

        # Malformed optional calcium trace
        bad_opt = _make_base_trace()
        bad_opt["distal_apical_cai_mM"] = np.full_like(bad_opt["time_ms"], np.inf)
        res = summarize_trace(bad_opt)
        self.assertEqual(res.status, "solver_failure")
        self.assertIn("nonfinite_distal_apical_cai_mM", res.reasons)

    def test_invalid_physiology_gates(self) -> None:
        # Depolarized rest
        tr = _make_base_trace(soma_rest=-50.0)
        res = summarize_trace(tr)
        self.assertEqual(res.status, "invalid_physiology")
        self.assertIn("depolarized_or_hyperpolarized_rest", res.reasons)

        # Hyperpolarized rest
        tr = _make_base_trace(soma_rest=-105.0)
        res = summarize_trace(tr)
        self.assertEqual(res.status, "invalid_physiology")
        self.assertIn("depolarized_or_hyperpolarized_rest", res.reasons)

        # Pre-stim spontaneous firing
        tr = _make_base_trace()
        _add_triangle_pulse(tr["time_ms"], tr["soma_mV"], 150.0, 151.0, 153.0, 100.0)
        res = summarize_trace(tr)
        self.assertEqual(res.status, "invalid_physiology")
        self.assertIn("pre_stim_spontaneous_firing", res.reasons)

        # Depolarization block (>= -40 mV for >= 50 ms)
        tr = _make_base_trace()
        t = tr["time_ms"]
        tr["soma_mV"][(t >= 310.0) & (t <= 370.0)] = -30.0
        res = summarize_trace(tr)
        self.assertEqual(res.status, "invalid_physiology")
        self.assertIn("depolarization_block", res.reasons)

        # Stuck depolarized at terminal window [550, 600] (duration 45 ms < 50 ms,
        # so this specifically verifies the terminal_rest_window mean >= -40 mV gate).
        tr = _make_base_trace()
        t = tr["time_ms"]
        tr["soma_mV"][t >= 555.0] = -30.0
        res = summarize_trace(tr)
        self.assertEqual(res.status, "invalid_physiology")
        self.assertIn("depolarization_block", res.reasons)

        # Post-stim runaway firing (>= 2 spikes in [450, 600])
        tr = _make_base_trace()
        _add_triangle_pulse(tr["time_ms"], tr["soma_mV"], 470.0, 471.0, 473.0, 100.0)
        _add_triangle_pulse(tr["time_ms"], tr["soma_mV"], 500.0, 501.0, 503.0, 100.0)
        res = summarize_trace(tr)
        self.assertEqual(res.status, "invalid_physiology")
        self.assertIn("post_stim_runaway_firing", res.reasons)


class TestCouplingMetrics(unittest.TestCase):
    def test_zero_and_near_zero_single_input_guards(self) -> None:
        bap = _make_base_trace()
        epsp = _make_base_trace()
        bac = _make_base_trace()
        # Give BAC a small positive response while single inputs are completely flat (zero).
        _add_triangle_pulse(bac["time_ms"], bac["soma_mV"], 300.0, 305.0, 320.0, 10.0)
        _add_triangle_pulse(
            bac["time_ms"], bac["distal_apical_mV"], 300.0, 310.0, 330.0, 20.0
        )

        cm = compute_coupling_metrics(bap, epsp, bac)
        self.assertEqual(cm.spec_version, METRIC_SPEC_VERSION)
        self.assertEqual(cm.status, "valid")
        self.assertEqual(cm.delta_spike_synergy, 0)
        self.assertAlmostEqual(cm.delta_soma_depol_area_mV_ms or 0.0, 100.0, places=6)
        self.assertAlmostEqual(cm.delta_distal_depol_area_mV_ms or 0.0, 300.0, places=6)

        # Every ratio with zero/near-zero denominator must be None + documented note.
        for key in (
            "spike_synergy_ratio",
            "soma_area_synergy_index",
            "distal_area_synergy_index",
            "epsp_transfer_ratio",
            "bap_invasion_ratio",
        ):
            self.assertIsNone(getattr(cm, key), f"{key} should be None")
            self.assertIn(key, cm.metric_notes, f"{key} missing metric_notes entry")

        # Single-input baseline shifted flag should be set (BAP spikes = 0 != 1).
        self.assertIn("single_input_baseline_shifted", cm.flags)

    def test_propagates_invalid_physiology_and_keeps_finite_values(self) -> None:
        bap = _make_base_trace()
        epsp = _make_base_trace()
        bac = _make_base_trace()
        _add_triangle_pulse(bap["time_ms"], bap["soma_mV"], 297.0, 298.0, 300.0, 110.0)
        bac["soma_mV"][(bac["time_ms"] >= 300.0) & (bac["time_ms"] <= 380.0)] = -30.0

        cm = compute_coupling_metrics(bap, epsp, bac)
        self.assertEqual(cm.status, "invalid_physiology")
        self.assertIn("BAC:depolarization_block", cm.reasons)
        self.assertIsNotNone(cm.delta_soma_depol_area_mV_ms)

    def test_propagates_solver_failure_without_crashing(self) -> None:
        bap = _make_base_trace()
        epsp = _make_base_trace()
        bac = _make_base_trace()
        epsp["distal_apical_mV"][5] = np.nan

        cm = compute_coupling_metrics(bap, epsp, bac)
        self.assertEqual(cm.status, "solver_failure")
        self.assertIn("EPSP:nonfinite_distal_apical_mV", cm.reasons)
        self.assertIsNone(cm.delta_spike_synergy)

    def test_baseline_shift_flag_and_hotzone_cai_synergy(self) -> None:
        bap = _make_base_trace()
        epsp = _make_base_trace()
        bac = _make_base_trace()
        for tr in (bap, epsp, bac):
            tr["distal_hotzone_mV"] = np.full_like(tr["time_ms"], -70.0)
            tr["distal_apical_cai_mM"] = np.full_like(tr["time_ms"], 1e-4)
            tr["distal_hotzone_cai_mM"] = np.full_like(tr["time_ms"], 1e-4)

        # Two spikes in BAP (shifted from baseline 1), zero in EPSP, three in BAC => synergy = +1.
        _add_triangle_pulse(bap["time_ms"], bap["soma_mV"], 296.0, 297.0, 299.0, 110.0)
        _add_triangle_pulse(bap["time_ms"], bap["soma_mV"], 305.0, 306.0, 308.0, 110.0)
        _add_triangle_pulse(bac["time_ms"], bac["soma_mV"], 296.0, 297.0, 299.0, 110.0)
        _add_triangle_pulse(bac["time_ms"], bac["soma_mV"], 305.0, 306.0, 308.0, 110.0)
        _add_triangle_pulse(bac["time_ms"], bac["soma_mV"], 315.0, 316.0, 318.0, 110.0)
        _add_triangle_pulse(
            bac["time_ms"], bac["distal_hotzone_mV"], 300.0, 310.0, 340.0, 80.0
        )
        _add_triangle_pulse(
            bac["time_ms"], bac["distal_hotzone_cai_mM"], 300.0, 310.0, 340.0, 0.002
        )

        cm = compute_coupling_metrics(bap, epsp, bac)
        self.assertEqual(cm.status, "valid")
        self.assertIn("single_input_baseline_shifted", cm.flags)
        self.assertEqual(cm.delta_spike_synergy, 1)
        self.assertIsNotNone(cm.delta_hotzone_depol_area_mV_ms)
        self.assertGreater(cm.delta_hotzone_cai_integral_mM_ms or 0.0, 0.0)

    def test_saved_baseline_metrics_regression(self) -> None:
        ref_path = BASELINE_DIR / "baseline_coupling_metrics.json"
        if not (BASELINE_DIR / "bac_bac_traces.csv").is_file() or not ref_path.is_file():
            self.skipTest("Local Git-ignored baseline validation outputs not present")

        ref = json.loads(ref_path.read_text(encoding="utf-8"))
        bap = _load_csv(BASELINE_DIR / "bac_bap_traces.csv")
        epsp = _load_csv(BASELINE_DIR / "bac_epsp_traces.csv")
        bac = _load_csv(BASELINE_DIR / "bac_bac_traces.csv")
        cab = _load_csv(BASELINE_DIR / "bac_caburst_traces.csv")

        cm = compute_coupling_metrics(bap, epsp, bac, caburst_traces=cab, spec=DEFAULT_SPEC)
        self.assertEqual(cm.status, "valid")
        self.assertEqual(cm.flags, [])
        self.assertEqual(cm.metric_notes, {})
        self.assertEqual(cm.delta_spike_synergy, ref["delta_spike_synergy"])
        self.assertAlmostEqual(
            cm.delta_soma_depol_area_mV_ms or 0.0,
            ref["delta_soma_depol_area_mV_ms"],
            places=9,
        )
        self.assertAlmostEqual(
            cm.delta_hotzone_cai_integral_mM_ms or 0.0,
            ref["delta_hotzone_cai_integral_mM_ms"],
            places=12,
        )


if __name__ == "__main__":
    unittest.main()
