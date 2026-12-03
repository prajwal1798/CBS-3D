#!/usr/bin/env python3
"""Regression tests for the independent comparison mathematics (not solver validation)."""
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

MODULE_PATH = Path(__file__).resolve().parents[1] / "cases" / "lid_driven_cavity" / "validation" / "compute_metrics.py"
SPEC = importlib.util.spec_from_file_location("ldc_metrics", MODULE_PATH)
module = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(module)


class LDCMetricsTests(unittest.TestCase):
    def test_identical_reference_has_zero_error(self):
        ref = module.GHIA[100]["u"]
        sampled = ref[np.argsort(ref[:, 0])]
        result = module.comparison(sampled[:, 0], sampled[:, 1], ref, "u")
        self.assertAlmostEqual(result["rmse"], 0.0, places=12)
        self.assertAlmostEqual(result["max_absolute_error"], 0.0, places=12)

    def test_constant_offset_error(self):
        ref = module.GHIA[100]["v"]
        sampled = ref[np.argsort(ref[:, 0])]
        result = module.comparison(sampled[:, 0], sampled[:, 1] + .01, ref, "v")
        self.assertAlmostEqual(result["rmse"], .01, places=12)
        self.assertAlmostEqual(result["max_absolute_error"], .01, places=12)

    def test_missing_mesh_sample_rejected(self):
        ref = module.GHIA[100]["u"]
        sampled = ref[np.argsort(ref[:, 0])]
        values = sampled[:, 1].copy()
        values[4] = np.nan
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            module.comparison(sampled[:, 0], values, ref, "u")

    def test_truncated_domain_rejected(self):
        ref = module.GHIA[100]["u"]
        sampled = ref[np.argsort(ref[:, 0])]
        use = (sampled[:, 0] >= .15) & (sampled[:, 0] <= .85)
        with self.assertRaisesRegex(ValueError, "exceed"):
            module.comparison(sampled[use, 0], sampled[use, 1], ref, "u")

    def test_end_to_end_writes_review_only_status(self):
        u = module.GHIA[100]["u"]
        v = module.GHIA[100]["v"]
        y = np.linspace(0, 1, 401)
        # Synthetic mathematical data to unit-test interpolation, NOT a CFD run.
        ub = np.interp(y, *[col for col in u[np.argsort(u[:, 0])].T])
        vb = np.interp(y, *[col for col in v[np.argsort(v[:, 0])].T])
        with tempfile.TemporaryDirectory() as t:
            f = Path(t) / "synthetic.csv"
            np.savetxt(f, np.column_stack([y, ub, y, vb]), delimiter=",")
            metrics = module.validate(f)
            self.assertEqual(metrics["status"], "COMPARISON_ONLY_NOT_ACCEPTED")
            self.assertEqual(metrics["u_vertical_centerline"]["reference_points"], len(u))
            self.assertEqual(metrics["v_horizontal_centerline"]["reference_points"], len(v))


if __name__ == "__main__":
    unittest.main()
