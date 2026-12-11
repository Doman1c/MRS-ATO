"""Recompute persisted results and check pair weights independently of the runner."""
import argparse
from collections import defaultdict
import math
from pathlib import Path
import json

import numpy as np

from .analysis import read_rows
from .integrity import LEVELS, METHODS, SCENARIOS, load, save_new, sha


def audit(benchmark, analysis, stats):
    raw_path = benchmark / "independent_benchmark.csv"
    rows = read_rows(raw_path)
    results = load(benchmark / "run.json")
    spec = load(stats)
    schedule = load(benchmark / "pre_execution_lock.json")["terms"]
    assert sha(raw_path) == results["results_sha256"] and len(rows) == schedule["expected_rows"] == 16000
    assert sha(stats) == schedule["statistics_sha256"]
    assert {int(r["seed"]) for r in rows} == set(schedule["seeds"])
    windows = defaultdict(dict)
    by_cell = defaultdict(list)
    for row in rows:
        key = (row["scenario"], int(row["seed"]), int(row["na"]))
        assert row["method"] not in windows[key]
        windows[key][row["method"]] = row
    assert len(windows) == schedule["expected_windows"] == 3200
    shared_fields = ("truth_projection", "truth_gaba", "truth_mm30", "original_pair_ids", "registration_seconds_shared",
                     "relative_hz_applied", "relative_phase_rad_applied")
    constraints, guarded, equal_fallback, max_mass_error = 0, 0, 0, 0.
    for key, members in windows.items():
        scenario, seed, na = key
        start = 96000 + 200*SCENARIOS.index(scenario)
        assert start <= seed < start+100 and na in LEVELS and set(members) == set(METHODS)
        assert len({tuple(r.get(field) for field in shared_fields) for r in members.values()}) == 1
        by_cell[scenario, na].append(members)
        for m, row in members.items():
            if row["status"] == "registration_failure":
                continue
            w = json.loads(row["pair_weights"])
            ids = json.loads(row["original_pair_ids"])
            assert math.isclose(math.fsum(w), 1., abs_tol=1e-12)
            assert len(w) == len(set(ids)) == int(row["pair_count"]) and all(math.isfinite(x) and x >= 0 for x in w)
            assert math.isclose(float(row["kish_pair_ess"]), 1/math.fsum(x*x for x in w), rel_tol=1e-12)
            if row["weight_status"] == "fallback_equal":
                assert w == json.loads(members["B3-new"]["pair_weights"])
                equal_fallback += 1
            if row["period_pairs"]:
                period = int(row["period_pairs"])
                classes = [[i for i, pair_id in enumerate(ids) if pair_id % period == b] for b in range(period)]
                assert min(map(len, classes)) >= 2
                error = max(abs(math.fsum(w[i] for i in group) - len(group)/len(w)) for group in classes)
                assert error < 1e-12
                max_mass_error = max(max_mass_error, error)
                constraints += 1
                if m == "PCARA":
                    assert float(row["kish_pair_ess"]) + 1e-12 >= .90*len(w)
                    guarded += 1
    comparisons = read_rows(analysis / "paired_comparison.csv")
    ci = read_rows(analysis / "bootstrap_summaries.csv")
    cases = read_rows(analysis / "paired_realization_errors.csv")
    assert len(comparisons) == len(ci) == 128 and len(cases) == 12800
    max_nrmse_delta = 0.
    for row in comparisons:
        cohort = by_cell[row["scenario"], int(row["na"])]
        selected = [(w[row["method"]], w[row["comparator"]]) for w in cohort]
        valid = [(a,b) for a,b in selected if a["status"] == b["status"] == "success"]
        assert len(selected) == int(row["attempted_pairs"]) == 100 and len(valid) == int(row["paired_success"])
        assert sum(a["status"] != "success" for a,b in selected) == int(row["method_failures"])
        assert sum(b["status"] != "success" for a,b in selected) == int(row["comparator_failures"])
        truth_ss = math.fsum(float(a["truth_projection"])**2 for a,b in valid)
        for i, field in enumerate(("method_nrmse", "comparator_nrmse")):
            if truth_ss:
                errors = (float(t[i]["estimated_projection"]) - float(t[i]["truth_projection"]) for t in valid)
                expected = math.sqrt(math.fsum(e*e for e in errors)/truth_ss)
                max_nrmse_delta = max(max_nrmse_delta, abs(expected-float(row[field])))
    assert max_nrmse_delta < 1e-12
    for row in ci:
        assert int(row["attempted_draws"]) == spec["bootstrap"]["replicates"]
        assert int(row["valid_draws"]) + int(row["unusable_draws"]) == spec["bootstrap"]["replicates"]
    # Independent draw materialization for a preregistered comparison and populated cell.
    j, scenario, na = 4, "sparse", 32
    data = sorted(by_cell[scenario, na], key=lambda r: int(r["A3"]["seed"]))
    a, b = np.array([[float(item[m]["estimated_projection"] or np.nan) for item in data] for m in ("A3", "A1")])
    truth = np.array([float(item["A3"]["truth_projection"] or np.nan) for item in data])
    valid = np.array([item["A3"]["status"] == item["A1"]["status"] == "success" for item in data])
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([spec["bootstrap"]["seed"], j])))
    index = rng.integers(len(data), size=(spec["bootstrap"]["replicates"], len(data)))
    chosen = valid[index]
    den = np.where(chosen, truth[index]**2, 0).sum(axis=1)
    valid_draws = den > 0
    paired_delta = [(np.where(chosen, (x[index]-truth[index])**2, 0).sum(axis=1)[valid_draws]/den[valid_draws])**.5 for x in (a,b)]
    verified = np.percentile(paired_delta[0]-paired_delta[1], [2.5, 97.5])
    observed_ci = next(r for r in ci if (r["scenario"], r["na"], r["method"], r["comparator"]) == (scenario, str(na), "A3", "A1"))
    stored = [float(observed_ci["delta_nrmse_"+s]) for s in ("low", "high")]
    discrepancy = float(np.max(np.abs(verified-stored)))
    assert discrepancy < 1e-12
    return {"unique_realizations": len(schedule["seeds"]), "shared_windows": len(windows), "attempted_methods": len(rows),
            "constrained_method_windows": constraints, "verified_guard_windows": guarded, "equal_fallback_method_windows": equal_fallback,
            "max_period_class_mass_error": max_mass_error, "verified_nrmse_comparisons": len(comparisons),
            "max_nrmse_recalculation_difference": max_nrmse_delta, "paired_cases": len(cases), "bootstrap_cells": len(ci),
            "independent_bootstrap_recalculation": {"scenario": scenario, "na": na, "contrast": "A3 vs A1",
                                                   "max_absolute_interval_difference": discrepancy}}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("benchmark", "analysis", "statistics", "out"):
        p.add_argument("--"+name, required=True, type=Path)
    a = p.parse_args()
    verified = audit(a.benchmark, a.analysis, a.statistics)
    save_new(a.out, verified)
    print(json.dumps(verified))
