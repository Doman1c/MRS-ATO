"""Regression tests for phase gauge, pair integrity and bounded development."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from simulation.benchmark_3b import edit_average
from simulation.benchmark_preprocess import correction, estimate_registration
from simulation.fid import Grid, peak
from simulation.realism import Observation

from phase4a.development import allowed_spec, development_keys, paired_statistics
from phase4a.fixtures import periodic_fpc_fixture
from phase4a.pairs import validate_pairs
from phase4a.registration import aligned_registration, transform, wrap
from phase4a.weighting import choose_weights, guard, pair_average, quality_scores, simplex, support


ROOT = Path(__file__).resolve().parents[2]
CONFIG = json.loads((ROOT / "configs/phase4a_development.json").read_bytes())


def observation(n=32):
    grid = Grid()
    off = .07 * peak(grid, 4.02, 6) + .06 * peak(grid, 3.02, 6) + .10 * peak(grid, 2.01, 7)
    diff = .012j * peak(grid, 2.4, 7) - .015 * peak(grid, 2.01, 6)
    edit = np.arange(n) % 2
    return Observation(off + edit[:, None] * diff, edit, 10 + np.arange(n) // 2, grid)


class Phase4ATests(unittest.TestCase):
    def test_old_defect_and_new_identity_discovers_genuine_edit(self):
        o = observation()
        hz, phi = estimate_registration(o)
        clean = edit_average(o.fids)
        changed = edit_average(correction(o, hz, phi).fids)
        self.assertGreater(np.linalg.norm(changed - clean) / np.linalg.norm(clean), .15)
        before = o.fids.copy()
        new = aligned_registration(o, CONFIG["registration"])
        actual = edit_average(new.observed.fids)
        np.testing.assert_array_equal(o.fids, before)
        self.assertFalse(new.observed.fids.flags.writeable)
        self.assertGreater(np.linalg.norm(clean), 0)
        self.assertGreater(np.vdot(clean, actual).real, 0)
        self.assertLess(np.linalg.norm(actual - clean) / np.linalg.norm(clean), .01)

    def test_known_common_and_relative_offsets(self):
        o = observation()
        hz = 2.3 + np.tile([-.9, .9], 16) + np.repeat(np.linspace(-2., 2., 16), 2)
        phase = .43 + np.tile([.14, -.14], 16) + np.repeat(np.linspace(-.3, .3, 16), 2)
        altered = Observation(o.fids / transform(o.grid, hz, phase), o.edit, o.pair_index, o.grid)
        new = aligned_registration(altered, CONFIG["registration"])
        self.assertTrue(new.diagnostics["reference_usable"])
        np.testing.assert_allclose(new.frequency_hz, hz - 2.3, atol=.03)
        np.testing.assert_allclose(wrap(new.phase_rad - phase + .43), 0., atol=.015)
        expected = edit_average(o.fids) / transform(o.grid, np.array([2.3]), np.array([.43]))[0]
        self.assertLess(np.linalg.norm(edit_average(new.observed.fids) - expected) / np.linalg.norm(expected), .03)

    def test_receiver_fixed_and_co_modulated_periodic_regression(self):
        records = {(r["domain"], r["weights"]): r for r in periodic_fpc_fixture()}
        for row in records.values():
            self.assertLess(row["class_mass_residual"], 1e-15)
            self.assertAlmostEqual(row["ess"], 11.76470588235294, places=12)
        for label in ("stationary", "co_modulated"):
            for w in ("W1", "W2"):
                self.assertLess(records[label, w]["residual_added"], 1e-14)
        low, high = records["receiver_fixed", "W1"], records["receiver_fixed", "W2"]
        self.assertAlmostEqual(low["residual_equal"], .0596328328724743, places=12)
        self.assertAlmostEqual(low["residual_weighted"], .0238531331489897, places=12)
        self.assertAlmostEqual(high["residual_weighted"], .0954125325959588, places=12)
        self.assertAlmostEqual(high["residual_added"], .0357796997234845, places=12)

    def test_pair_validation_original_ids_and_faults(self):
        o = observation()
        use = np.arange(1, 32)[::-1]
        fids = o.fids[use].copy()
        fids[4, 0] = np.nan
        layout = validate_pairs(Observation(fids, o.edit[use], o.pair_index[use], o.grid))
        self.assertEqual(layout.incomplete, (10,))
        self.assertEqual(layout.nonfinite, (23,))
        self.assertEqual(layout.ids.tolist(), [i for i in range(11, 26) if i != 23])
        with self.assertRaisesRegex(ValueError, "Duplicate edit"):
            validate_pairs(Observation(o.fids, np.zeros_like(o.edit), o.pair_index, o.grid))
        with self.assertRaisesRegex(ValueError, "no complete"):
            validate_pairs(Observation(o.fids[:1], o.edit[:1], o.pair_index[:1], o.grid))

    def test_support_downgrade_real_ids_and_constraint(self):
        cfg = CONFIG["weighting"]
        for n, expected in ((16, 8), (32, 16), (64, 32), (160, 32)):
            ids = np.arange(5, 5 + n)
            scores = 1 + np.arange(n) % 11
            answer = choose_weights("A4", ids, scores, True, cfg)
            self.assertEqual(answer.diagnostics["period_pairs"], expected)
            self.assertLess(answer.diagnostics["class_mass_max_abs_error"], 1e-12)
            self.assertEqual(answer.diagnostics["free_weights"], n - expected)
            self.assertTrue(np.all(answer.weights >= 0))
            classes = ids % expected
            stationary = np.exp(2j * np.pi * classes / expected)
            self.assertAlmostEqual(abs(stationary @ answer.weights - np.mean(stationary)), 0., places=13)
        ids = np.delete(np.arange(64), [0, 32])
        self.assertEqual(support(ids, [8, 16, 32], 2)[0], 16)

    def test_no_support_and_invalid_reason_are_distinct(self):
        cfg = CONFIG["weighting"]
        ids = np.arange(10)
        scores = np.arange(10.) + 1.
        robust = choose_weights("A3", ids, scores, True, cfg)
        for method in ("A4", "PCARA"):
            result = choose_weights(method, ids, scores, True, cfg)
            self.assertEqual(result.diagnostics["weight_status"], "fallback_a3")
            self.assertIsNone(result.diagnostics["period_pairs"])
            np.testing.assert_array_equal(result.weights, robust.weights)
        invalid = choose_weights("A4", ids, np.full(len(ids), np.nan), True, cfg)
        self.assertEqual(invalid.diagnostics["fallback_reason"], "quality_unavailable")
        np.testing.assert_array_equal(invalid.weights, np.full(len(ids), .1))
        one = choose_weights("PCARA", ids[:1], np.zeros(1), True, cfg)
        np.testing.assert_array_equal(one.weights, np.ones(1))

    def test_weight_maps_share_pairs_and_quality(self):
        cfg = CONFIG["weighting"]
        o = observation()
        d = o.fids.copy()
        d[7] += .05 * peak(o.grid, 1.3, 40)
        d[13] += .015 * peak(o.grid, 1.3, 40)
        data = Observation(d, o.edit, o.pair_index, o.grid)
        scores = quality_scores(data, cfg["residual_points"])
        self.assertGreater(scores[3], scores[6])
        scores += max(scores) * .13
        a = choose_weights("A1", o.pair_index[::2], scores, True, cfg)
        b = choose_weights("A3", o.pair_index[::2], scores, True, cfg)
        self.assertLess(a.weights[3], b.weights[3])
        for result in (a, b):
            off, on, dif = pair_average(data, result.weights)
            np.testing.assert_allclose(result.weights @ (d[1::2] - d[::2]), dif, atol=1e-14)
            np.testing.assert_allclose(on - off, dif, atol=1e-14)

    def test_analytic_guard_keeps_class_mass(self):
        period = 8
        w = np.repeat([.98 / period, .02 / period], period)
        updated, shrink = guard(w, .90)
        self.assertGreater(shrink, 0.)
        self.assertAlmostEqual(1 / (updated @ updated), 16 * .90, places=12)
        np.testing.assert_allclose(updated[:period] + updated[period:], 1 / period)
        np.testing.assert_allclose(guard(w, 1.)[0], np.full(16, 1 / 16))
        self.assertEqual(guard(np.full(16, 1 / 16), .90)[1], 0.)
        np.testing.assert_allclose(simplex(np.array([2., -1.]), .3), [.3, 0.])

    def test_weights_unsupported_registration_is_equal(self):
        ids = np.arange(16)
        result = choose_weights("A3", ids, np.arange(16.), False, CONFIG["weighting"])
        self.assertEqual(result.diagnostics["fallback_reason"], "reference_unsupported")
        np.testing.assert_array_equal(result.weights, np.full(16, 1 / 16))

    def test_seed_guard_refuses_independent_config(self):
        with tempfile.TemporaryDirectory() as d:
            unexpected = Path(d) / "unexpected.json"
            unexpected.write_text('{"development_seed_start": 96000}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "only the exact frozen"):
                allowed_spec(unexpected)
        spec = {"scenarios": [{}] * 8}
        seeds = {r[2] for r in development_keys(spec, False)}
        reserved = {96000 + 200 * j + i for j in range(8) for i in range(100)}
        self.assertEqual(len(seeds), 160)
        self.assertTrue(seeds.isdisjoint(reserved))

    def test_paired_failure_keeps_denominator_explicit(self):
        methods = CONFIG["compare"]["methods"]
        rows = []
        for i in range(2):
            for method in methods:
                rows.append(dict(scenario="fixture", na=32, id=f"r{i}", seed=86000 + i, method=method,
                                 status="fit_failure" if i == 0 and method == "A3" else "success",
                                 truth_projection=1., estimated_projection=1.1, projection_absolute_error=.1,
                                 kish_pair_ess=10., diff_relative_l2=.1))
        summary, cases = paired_statistics(rows)
        a3 = next(r for r in summary if r["method"] == "A3" and r["comparator"] == "B3-new")
        self.assertEqual((a3["attempted_pairs"], a3["paired_successes"], a3["method_failures"]), (2, 1, 1))
        self.assertTrue(any(not case["paired_success"] for case in cases))


if __name__ == "__main__":
    unittest.main()
