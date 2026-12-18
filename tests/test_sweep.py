"""Unit, manifest-completeness, and live smoke tests for ``src.sweep``."""

from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from src.effectors import load_effector_config
from src.sweep import (
    METRIC_COLUMNS,
    SweepTask,
    build_sweep_tasks,
    latin_hypercube_samples,
    run_sweep,
    spearman_corr,
)


REPO_ROOT = Path(__file__).resolve().parents[1]
CONFIGS_DIR = REPO_ROOT / "configs"
HAS_NEURON = importlib.util.find_spec("neuron") is not None


class TestSweepSamplingAndManifest(unittest.TestCase):
    def test_lhs_stratification_and_determinism(self) -> None:
        anes = load_effector_config(CONFIGS_DIR / "anesthetic_like.yaml")
        scen = anes.get_scenario("anesthetic_combined_decoupling")
        n = 10

        s1 = latin_hypercube_samples(scen.parameters, n, np.random.default_rng(7))
        s2 = latin_hypercube_samples(scen.parameters, n, np.random.default_rng(7))
        self.assertEqual(s1, s2)
        self.assertEqual(len(s1), n)

        for p in scen.parameters:
            vals = np.array([row[p.name] for row in s1])
            norm = (vals - p.lower) / (p.upper - p.lower)
            bins = np.floor(norm * n).astype(int)
            # Every stratum 0..n-1 must be hit exactly once.
            self.assertEqual(sorted(bins.tolist()), list(range(n)))

    def test_spearman_corr_edge_cases(self) -> None:
        self.assertAlmostEqual(spearman_corr([1, 2, 3, 4], [10, 20, 30, 40]) or 0.0, 1.0, places=9)
        self.assertAlmostEqual(spearman_corr([1, 2, 3, 4], [40, 30, 20, 10]) or 0.0, -1.0, places=9)
        self.assertIsNone(spearman_corr([1, 1, 1, 1], [1, 2, 3, 4]))
        self.assertIsNone(spearman_corr([1, 2, 3], [1, 2, 3]))
        # Ties handled cleanly.
        rho = spearman_corr([1, 2, 2, 4, 5], [1, 2, 3, 4, 5])
        self.assertIsNotNone(rho)
        self.assertGreater(rho or 0.0, 0.9)

    def test_task_determinism_single_dose0_anchor(self) -> None:
        cfg = load_effector_config(CONFIGS_DIR / "psychedelic_like.yaml")
        t1 = build_sweep_tasks(
            [cfg], dose_levels=(0.0, 0.5, 1.0), n_samples_per_dose=4, seed=99
        )
        t2 = build_sweep_tasks(
            [cfg], dose_levels=(0.0, 0.5, 1.0), n_samples_per_dose=4, seed=99
        )
        self.assertEqual(t1, t2)
        # 5 scenarios * (1 anchor at dose=0 + 4 at dose=0.5 + 4 at dose=1.0) = 45
        self.assertEqual(len(t1), 45)
        dose0_runs = [t for t in t1 if t.dose == 0.0]
        self.assertEqual(len(dose0_runs), 5)

    def test_manifest_preserves_failures_and_invalid_runs(self) -> None:
        cfg_path = CONFIGS_DIR / "psychedelic_like.yaml"

        def mock_runner(task: SweepTask) -> dict:
            row = {
                "run_id": task.run_id,
                "effector": task.effector,
                "scenario": task.scenario_name,
                "config_sha256": task.config_sha256,
                "dose": task.dose,
                "sample_index": task.sample_index,
                "sampled_params_json": json.dumps(task.sampled_params, sort_keys=True),
                "applied_params_json": json.dumps(task.sampled_params, sort_keys=True),
                "status": "valid",
                "reasons_json": "[]",
                "flags_json": "[]",
                "metric_notes_json": "{}",
                "spec_version": "1.0.0",
                "elapsed_s": 0.01,
            }
            for col in METRIC_COLUMNS:
                row[col] = 0.0
            row["delta_spike_synergy"] = 2
            row["delta_soma_depol_area_mV_ms"] = 300.0
            if task.sample_index == 0 and task.dose == 1.0:
                row["status"] = "invalid_physiology"
                row["reasons_json"] = json.dumps(["BAC:depolarization_block"])
            elif task.sample_index == 1 and task.dose == 1.0:
                row["status"] = "solver_failure"
                row["reasons_json"] = json.dumps(["exception:RuntimeError:boom"])
                row["delta_soma_depol_area_mV_ms"] = None
            return row

        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "sweep"
            manifest = run_sweep(
                [cfg_path],
                out_dir,
                dose_levels=(0.0, 1.0),
                n_samples_per_dose=2,
                seed=123,
                scenario_filter={"psychedelic_im_down"},
                runner=mock_runner,
                make_plots=False,
            )
            self.assertEqual(manifest["summary"]["total_runs"], 3)
            self.assertEqual(
                manifest["summary"]["status_counts"],
                {"valid": 1, "invalid_physiology": 1, "solver_failure": 1},
            )
            scen_sum = manifest["summary"]["scenarios"]["psychedelic_im_down"]
            self.assertIn("BAC:depolarization_block", scen_sum["nonvalid_reasons"])
            self.assertIn("exception:RuntimeError:boom", scen_sum["nonvalid_reasons"])
            self.assertIn("sweep_results.csv", manifest["output_sha256"])

            with (out_dir / "sweep_results.csv").open("r", encoding="utf-8") as fh:
                csv_rows = list(csv.DictReader(fh))
            self.assertEqual(len(csv_rows), 3)


@unittest.skipUnless(HAS_NEURON, "NEURON is not installed in this Python environment")
class TestSweepLiveSmoke(unittest.TestCase):
    def test_live_smoke_sweep_zero_dose_matches_baseline(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "smoke"
            manifest = run_sweep(
                [CONFIGS_DIR / "psychedelic_like.yaml"],
                out_dir,
                dose_levels=(0.0, 1.0),
                n_samples_per_dose=1,
                seed=42,
                include_caburst=False,
                workers=1,
                scenario_filter={"psychedelic_im_down"},
                make_plots=False,
            )
            self.assertEqual(manifest["summary"]["total_runs"], 2)
            base_ref = manifest["summary"]["scenarios"]["psychedelic_im_down"]["baseline_dose0"]
            self.assertEqual(base_ref["delta_spike_synergy"], 2.0)


if __name__ == "__main__":
    unittest.main()
