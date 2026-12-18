"""Protocol configuration, upstream parity, and NEURON regression tests."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import re
import unittest

import numpy as np

from src.metrics import compute_coupling_metrics
from src.protocols import (
    BACProtocolConfig,
    MODEL_RELATIVE_DIR,
    STEP_PRESET_AMPS_NA,
    StepProtocolConfig,
    default_model_dir,
    run_bac_protocol,
    run_step_protocol,
)


REPO_ROOT = Path(__file__).resolve().parents[1]
HAS_NEURON = importlib.util.find_spec("neuron") is not None


def _parse_hoc_float(source: str, name: str) -> float:
    match = re.search(rf"^\s*{re.escape(name)}\s*=\s*([+-]?\d+(?:\.\d+)?)\b", source, re.M)
    if not match:
        raise AssertionError(f"Could not find {name} assignment in upstream HOC")
    return float(match.group(1))


class TestProtocolConfigsAndUpstreamParity(unittest.TestCase):
    def test_bac_stimulus_amplitudes_all_modes(self) -> None:
        cfg_bac = BACProtocolConfig(mode="BAC")
        self.assertEqual(cfg_bac.stimulus_amplitudes(), (1.9, 0.5))
        self.assertEqual(BACProtocolConfig(mode="BAP").stimulus_amplitudes(), (1.9, 0.0))
        self.assertEqual(BACProtocolConfig(mode="EPSP").stimulus_amplitudes(), (0.0, 0.5))
        self.assertEqual(
            BACProtocolConfig(mode="CaBurst").stimulus_amplitudes(), (0.0, 1.5)
        )
        with self.assertRaises(ValueError):
            BACProtocolConfig(mode="INVALID").stimulus_amplitudes()  # type: ignore[arg-type]

    def test_bac_defaults_match_upstream_hoc(self) -> None:
        hoc_path = REPO_ROOT / MODEL_RELATIVE_DIR / "simulationcode" / "BAC_firing.hoc"
        source = hoc_path.read_text(encoding="utf-8")
        cfg = BACProtocolConfig()

        self.assertEqual(cfg.v_init_mV, _parse_hoc_float(source, "v_init"))
        self.assertEqual(cfg.bac_dt_ms, _parse_hoc_float(source, "BACdt"))
        self.assertEqual(cfg.soma_amp_nA, _parse_hoc_float(source, "squareAmp"))
        self.assertEqual(cfg.epsp_rise_tau_ms, _parse_hoc_float(source, "risetau"))
        self.assertEqual(cfg.epsp_decay_tau_ms, _parse_hoc_float(source, "decaytau"))
        self.assertEqual(cfg.epsp_imax_nA, _parse_hoc_float(source, "Imax"))
        self.assertEqual(cfg.proximal_distance_um, _parse_hoc_float(source, "proximalpoint"))
        self.assertEqual(cfg.distal_distance_um, _parse_hoc_float(source, "distalpoint"))
        self.assertEqual(cfg.tstop_ms, _parse_hoc_float(source, "tstop"))
        self.assertEqual(cfg.soma_delay_ms, _parse_hoc_float(source, "st1.del"))
        self.assertEqual(cfg.soma_dur_ms, _parse_hoc_float(source, "st1.dur"))

    def test_step_defaults_match_upstream_hoc(self) -> None:
        hoc_path = (
            REPO_ROOT / MODEL_RELATIVE_DIR / "simulationcode" / "Step_current_firing.hoc"
        )
        source = hoc_path.read_text(encoding="utf-8")
        cfg = StepProtocolConfig()

        self.assertEqual(cfg.v_init_mV, _parse_hoc_float(source, "v_init"))
        self.assertEqual(cfg.step_amp_nA, _parse_hoc_float(source, "step_amp"))
        self.assertEqual(cfg.tstop_ms, _parse_hoc_float(source, "tstop"))
        self.assertEqual(cfg.step_dur_ms, _parse_hoc_float(source, "st1.dur"))
        self.assertEqual(cfg.step_delay_ms, _parse_hoc_float(source, "st1.del"))
        self.assertEqual(cfg.ap_thresh_mV, _parse_hoc_float(source, "apc.thresh"))
        self.assertEqual(STEP_PRESET_AMPS_NA, (0.619, 0.793, 1.507))

    def test_model_snapshot_exists(self) -> None:
        model_dir = default_model_dir()
        self.assertTrue((model_dir / "models" / "L5PCbiophys3.hoc").is_file())
        self.assertTrue((model_dir / "morphologies" / "cell1.asc").is_file())
        self.assertTrue((model_dir / "mod").is_dir())


@unittest.skipUnless(HAS_NEURON, "NEURON is not installed in this Python environment")
class TestNeuronBaselineRegression(unittest.TestCase):
    def test_bac_modes_and_exact_tstop_regression(self) -> None:
        bap = run_bac_protocol(BACProtocolConfig(mode="BAP"))
        epsp = run_bac_protocol(BACProtocolConfig(mode="EPSP"))
        cab = run_bac_protocol(BACProtocolConfig(mode="CaBurst"))
        bac = run_bac_protocol(BACProtocolConfig(mode="BAC"))

        for res in (bap, epsp, cab, bac):
            self.assertEqual(res.metadata["simulator_time_ms"], 600.0)
            self.assertEqual(res.metadata["recorded_time_range_ms"], [0.0, 600.0])
            self.assertTrue(res.metadata["endpoint_appended"])
            hz_dist = res.sites["hotzone_apical"]["actual_distance_um"]
            self.assertGreaterEqual(hz_dist, 685.0)
            self.assertLessEqual(hz_dist, 885.0)

        self.assertEqual(bap.metadata["somatic_spike_count_285_350_ms"], 1)
        self.assertEqual(epsp.metadata["somatic_spike_count_285_350_ms"], 0)
        self.assertEqual(cab.metadata["somatic_spike_count_285_350_ms"], 1)
        self.assertEqual(bac.metadata["somatic_spike_count_285_350_ms"], 3)

        self.assertAlmostEqual(bap.metadata["distal_peak_300_350_ms_mV"], -37.029574, places=4)
        self.assertAlmostEqual(epsp.metadata["distal_peak_300_350_ms_mV"], -59.575825, places=4)
        self.assertAlmostEqual(cab.metadata["distal_peak_300_350_ms_mV"], 7.457977, places=4)
        self.assertAlmostEqual(bac.metadata["distal_peak_300_350_ms_mV"], 6.418830, places=4)

        # Cross-check against upstream HOC manifest if present locally.
        upstream_manifest = REPO_ROOT / "results" / "bac_baseline" / "bac_fig4a_run.json"
        if upstream_manifest.is_file():
            ref = json.loads(upstream_manifest.read_text(encoding="utf-8"))["observations"]
            np.testing.assert_allclose(
                bac.metadata["somatic_spike_times_ms"],
                ref["somatic_spike_times_ms"],
                rtol=0.0,
                atol=1e-9,
            )

        # Live triad coupling metrics sanity check.
        cm = compute_coupling_metrics(
            bap.traces, epsp.traces, bac.traces, caburst_traces=cab.traces
        )
        self.assertEqual(cm.status, "valid")
        self.assertEqual(cm.flags, [])
        self.assertEqual(cm.metric_notes, {})
        self.assertEqual(cm.delta_spike_synergy, 2)

    def test_sequential_run_state_isolation(self) -> None:
        first_bac = run_bac_protocol(BACProtocolConfig(mode="BAC"))
        _ = run_bac_protocol(BACProtocolConfig(mode="EPSP"))
        second_bac = run_bac_protocol(BACProtocolConfig(mode="BAC"))

        np.testing.assert_array_equal(
            first_bac.traces["time_ms"], second_bac.traces["time_ms"]
        )
        np.testing.assert_array_equal(
            first_bac.traces["soma_mV"], second_bac.traces["soma_mV"]
        )
        np.testing.assert_array_equal(
            first_bac.traces["distal_hotzone_cai_mM"],
            second_bac.traces["distal_hotzone_cai_mM"],
        )

    def test_step_current_0793_regression(self) -> None:
        res = run_step_protocol(StepProtocolConfig(step_amp_nA=0.793))
        self.assertEqual(res.metadata["simulator_time_ms"], 3000.0)
        self.assertEqual(res.metadata["recorded_time_range_ms"], [0.0, 3000.0])
        self.assertEqual(res.metadata["pre_stim_spike_count"], 0)
        self.assertEqual(res.metadata["apc_spike_count"], 27)
        self.assertAlmostEqual(res.metadata["somatic_peak_mV"], 27.436739, places=4)


if __name__ == "__main__":
    unittest.main()
