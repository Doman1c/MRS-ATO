"""Regression tests for paired inference mechanics and failure denominators."""
import unittest

import numpy as np

from phase4b.analysis import draw_counts, nrmse_pair, paired_cell


class IndependentStatisticsTests(unittest.TestCase):
    def test_nrmse_uses_same_paired_truth_and_preserves_multiplicity(self):
        truth = np.array([1., 2., 3.])
        a = np.array([1., 3., 6.])
        b = np.array([np.nan, 2., 3.])
        valid = np.array([False, True, True])
        weights = np.array([[1, 1, 1], [2, 0, 1], [0, 2, 1], [3, 0, 0]])
        result = nrmse_pair(a, b, truth, valid, weights)
        np.testing.assert_allclose(result[0, :3], [np.sqrt(10/13), 1., np.sqrt(11/17)])
        np.testing.assert_allclose(result[1, :3], [0., 0., 0.])
        self.assertTrue(np.isnan(result[:, -1]).all())

    def test_bootstrap_counts_are_reproducible_and_scenario_specific(self):
        cfg = {"seed": 418724, "replicates": 32}
        first = draw_counts(10, 0, cfg)
        second = draw_counts(10, 1, cfg)
        np.testing.assert_array_equal(first, draw_counts(10, 0, cfg))
        np.testing.assert_array_equal(first.sum(axis=1), np.full(32, 10))
        self.assertFalse(np.array_equal(first, second))

    def test_pair_comparison_retains_valid_fallback_and_failed_attempt(self):
        a = [dict(id="r0", seed="1", status="success", estimated_projection="1", truth_projection="0", fallback_reason="reference_unsupported"),
             dict(id="r1", seed="2", status="fit_failure", estimated_projection="", truth_projection="2")]
        b = [dict(id="r0", seed="1", status="success", estimated_projection="2", truth_projection="0"),
             dict(id="r1", seed="2", status="success", estimated_projection="1", truth_projection="2")]
        counts = np.array([[1, 1], [0, 2], [2, 0]])
        cfg = {"seed": 418724, "confidence": .95, "quantile_method": "linear"}
        rules = {"minimum_material_gain": .001, "clean_absolute_margin": .005, "clean_relative_margin": .05}
        compare = {"scenario": "sparse", "na": 32, "method": "A3", "comparator": "B3-new"}
        point, bootstrap, cases = paired_cell(a, b, compare, counts, cfg, rules)
        self.assertEqual((point["attempted_pairs"], point["paired_success"], point["method_failures"], point["method_fallbacks"]), (2, 1, 1, 1))
        self.assertIsNone(point["delta_nrmse"])
        self.assertEqual(bootstrap["unusable_draws"], 3)
        self.assertIsNone(cases[0]["method_relative_error"])
        self.assertFalse(cases[1]["paired_success"])


if __name__ == "__main__":
    unittest.main()
