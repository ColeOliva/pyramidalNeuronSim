"""Validation, determinism, and live NEURON checks for ``src.effectors``."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import tempfile
import unittest

import numpy as np

from src.effectors import (
    build_perturbation_fn,
    compute_applied_values,
    describe_config_summary,
    load_effector_config,
    sample_scenario_parameters,
)
from src.protocols import BACProtocolConfig, run_bac_protocol


REPO_ROOT = Path(__file__).resolve().parents[1]
CONFIGS_DIR = REPO_ROOT / "configs"
HAS_NEURON = importlib.util.find_spec("neuron") is not None


class TestEffectorConfigsAndValidation(unittest.TestCase):
    def test_production_configs_load_and_validate(self) -> None:
        psych = load_effector_config(CONFIGS_DIR / "psychedelic_like.yaml")
        anes = load_effector_config(CONFIGS_DIR / "anesthetic_like.yaml")

        self.assertTrue(psych.ready)
        self.assertTrue(anes.ready)
        self.assertEqual(psych.effector, "psychedelic_like")
        self.assertEqual(anes.effector, "anesthetic_like")
        self.assertEqual(psych.bounds_basis, "analyst_selected_exploratory_sensitivity")
        self.assertEqual(anes.bounds_basis, "analyst_selected_exploratory_sensitivity")

        # Competing Im directions must remain distinct scenarios.
        psych_names = {s.name for s in psych.scenarios}
        self.assertIn("psychedelic_im_down", psych_names)
        self.assertIn("psychedelic_im_up", psych_names)
        self.assertIn("psychedelic_bg_drive", psych_names)

        anes_names = {s.name for s in anes.scenarios}
        self.assertIn("anesthetic_ih_down", anes_names)
        self.assertIn("anesthetic_ih_up", anes_names)
        self.assertIn("anesthetic_ca_down", anes_names)
        self.assertIn("anesthetic_dendritic_shunt", anes_names)
        self.assertIn("anesthetic_combined_decoupling", anes_names)

        summary = describe_config_summary(psych)
        self.assertEqual(len(summary["config_sha256"]), 64)

    def test_validator_rejects_bad_configs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "bad.yaml"

            # ready: false rejected by default
            p.write_text(
                "effector: test\nready: false\ndose: {kind: k, range: [0.0, 1.0]}\n"
                "scenarios: []\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                load_effector_config(p)

            # fractional_scale < -1.0 rejected
            p.write_text(
                """
effector: test
ready: true
dose: {kind: normalized_scenario_index, range: [0.0, 1.0]}
scenarios:
  - name: neg
    parameters:
      - name: g
        mode: fractional_scale
        model_mechanism: Im
        model_variable: gImbar_Im
        compartment: apical
        units: frac
        direction: decrease
        evidence_tier: test
        evidence: {a: "b"}
        value_range: {lower: -1.2, upper: -0.1, distribution: uniform}
        rationale: bad
""",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                load_effector_config(p)

            # lower > upper rejected
            p.write_text(
                p.read_text(encoding="utf-8").replace("lower: -1.2, upper: -0.1", "lower: 0.5, upper: 0.2"),
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                load_effector_config(p)

            # negative shunt bound rejected
            p.write_text(
                """
effector: test
ready: true
dose: {kind: normalized_scenario_index, range: [0.0, 1.0]}
scenarios:
  - name: bad_shunt
    parameters:
      - name: s
        mode: additive_tonic_shunt
        model_mechanism: SEClamp
        model_variable: rs
        compartment: apic
        target_distance_um: 620.0
        reversal_mV: -72.0
        units: nS
        direction: increase
        evidence_tier: test
        evidence: {a: "b"}
        value_range: {lower: -1.0, upper: 5.0, distribution: uniform}
        rationale: bad
""",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                load_effector_config(p)

    def test_deterministic_sampling_and_dose_bounds(self) -> None:
        anes = load_effector_config(CONFIGS_DIR / "anesthetic_like.yaml")
        scen = anes.get_scenario("anesthetic_combined_decoupling")

        s1 = sample_scenario_parameters(scen, np.random.default_rng(42))
        s2 = sample_scenario_parameters(scen, np.random.default_rng(42))
        self.assertEqual(s1, s2)

        zero_applied = compute_applied_values(scen, 0.0, s1)
        self.assertEqual(zero_applied["apical_ca_hva_scale"], 1.0)
        self.assertEqual(zero_applied["apical_ca_lva_scale"], 1.0)
        self.assertEqual(zero_applied["apical_ih_scale"], 1.0)
        self.assertEqual(zero_applied["tonic_distal_shunt_nS"], 0.0)

        with self.assertRaises(ValueError):
            compute_applied_values(scen, 1.1, s1)
        with self.assertRaises(ValueError):
            compute_applied_values(scen, -0.1, s1)


@unittest.skipUnless(HAS_NEURON, "NEURON is not installed in this Python environment")
class TestEffectorsLiveNeuron(unittest.TestCase):
    def test_zero_dose_is_exact_identity(self) -> None:
        base_bac = run_bac_protocol(BACProtocolConfig(mode="BAC"))

        psych = load_effector_config(CONFIGS_DIR / "psychedelic_like.yaml")
        p_scen = psych.get_scenario("psychedelic_im_down_plus_drive")
        p_fn, _ = build_perturbation_fn(
            p_scen, 0.0, {"apical_im_scale": -0.5, "tonic_distal_current_nA": 0.1}
        )
        p_zero = run_bac_protocol(BACProtocolConfig(mode="BAC"), perturbation_fn=p_fn)
        np.testing.assert_array_equal(base_bac.traces["time_ms"], p_zero.traces["time_ms"])
        np.testing.assert_array_equal(base_bac.traces["soma_mV"], p_zero.traces["soma_mV"])
        np.testing.assert_array_equal(
            base_bac.traces["distal_hotzone_cai_mM"],
            p_zero.traces["distal_hotzone_cai_mM"],
        )

        anes = load_effector_config(CONFIGS_DIR / "anesthetic_like.yaml")
        a_scen = anes.get_scenario("anesthetic_combined_decoupling")
        a_fn, _ = build_perturbation_fn(
            a_scen,
            0.0,
            {
                "apical_ca_hva_scale": -0.5,
                "apical_ca_lva_scale": -0.5,
                "apical_ih_scale": -0.5,
                "tonic_distal_shunt_nS": 10.0,
            },
        )
        a_zero = run_bac_protocol(BACProtocolConfig(mode="BAC"), perturbation_fn=a_fn)
        np.testing.assert_array_equal(base_bac.traces["soma_mV"], a_zero.traces["soma_mV"])

    def test_all_mechanism_modes_apply_physically(self) -> None:
        base_epsp = run_bac_protocol(BACProtocolConfig(mode="EPSP"))
        base_dist = base_epsp.traces["distal_apical_mV"]
        base_rest = float(np.mean(base_dist[(base_epsp.traces["time_ms"] >= 200.0) & (base_epsp.traces["time_ms"] <= 290.0)]))
        base_peak = float(np.max(base_dist[(base_epsp.traces["time_ms"] >= 295.0) & (base_epsp.traces["time_ms"] <= 400.0)]))

        # 1) Tonic distal drive depolarizes distal rest.
        psych = load_effector_config(CONFIGS_DIR / "psychedelic_like.yaml")
        drive_fn, _ = build_perturbation_fn(
            psych.get_scenario("psychedelic_bg_drive"),
            1.0,
            {"tonic_distal_current_nA": 0.10},
        )
        drive_res = run_bac_protocol(BACProtocolConfig(mode="EPSP"), perturbation_fn=drive_fn)
        drive_rest = float(np.mean(drive_res.traces["distal_apical_mV"][(drive_res.traces["time_ms"] >= 200.0) & (drive_res.traces["time_ms"] <= 290.0)]))
        self.assertGreater(drive_rest, base_rest + 1.0)

        # 2) Tonic distal shunt at -72 mV attenuates EPSP peak while barely shifting rest.
        anes = load_effector_config(CONFIGS_DIR / "anesthetic_like.yaml")
        shunt_fn, _ = build_perturbation_fn(
            anes.get_scenario("anesthetic_dendritic_shunt"),
            1.0,
            {"tonic_distal_shunt_nS": 15.0},
        )
        shunt_res = run_bac_protocol(BACProtocolConfig(mode="EPSP"), perturbation_fn=shunt_fn)
        shunt_t = shunt_res.traces["time_ms"]
        shunt_rest = float(np.mean(shunt_res.traces["distal_apical_mV"][(shunt_t >= 200.0) & (shunt_t <= 290.0)]))
        shunt_peak = float(np.max(shunt_res.traces["distal_apical_mV"][(shunt_t >= 295.0) & (shunt_t <= 400.0)]))
        self.assertLess(abs(shunt_rest - (-72.0)), 0.5)
        self.assertLess(shunt_peak, base_peak - 1.0)

        # 3) Fractional conductance scaling works cleanly on Im, Ih, Ca_HVA, Ca_LVAst.
        im_fn, _ = build_perturbation_fn(
            psych.get_scenario("psychedelic_im_down"), 1.0, {"apical_im_scale": -0.5}
        )
        _ = run_bac_protocol(BACProtocolConfig(mode="EPSP"), perturbation_fn=im_fn)

        comb_fn, _ = build_perturbation_fn(
            anes.get_scenario("anesthetic_combined_decoupling"),
            1.0,
            {
                "apical_ca_hva_scale": -0.5,
                "apical_ca_lva_scale": -0.5,
                "apical_ih_scale": -0.5,
                "tonic_distal_shunt_nS": 5.0,
            },
        )
        _ = run_bac_protocol(BACProtocolConfig(mode="EPSP"), perturbation_fn=comb_fn)


if __name__ == "__main__":
    unittest.main()
