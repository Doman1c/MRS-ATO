"""Paired independent summaries and prespecified realization-level bootstrap."""
import argparse
from collections import Counter
import csv
from pathlib import Path
from time import perf_counter

import numpy as np

from simulation.benchmark_3b import write_csv
from simulation.benchmark_metrics import sample_errors

from .integrity import LEVELS, METHODS, SCENARIOS, load, save_new, sha


def read_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def number(row, name):
    value = row.get(name)
    return float(value) if value not in (None, "") else np.nan


def optional(x):
    return float(x) if np.isfinite(x) else None


def arrays(rows, field):
    return np.array([number(row, field) for row in rows])


def nrmse_pair(method, comparator, truth, valid, counts):
    """Return two estimates for each shared count vector, including invalid draws."""
    target_sq = np.where(valid, truth * truth, 0.)
    method_sq = np.where(valid, (method - truth) ** 2, 0.)
    comparator_sq = np.where(valid, (comparator - truth) ** 2, 0.)
    den = counts @ target_sq
    used = counts @ valid.astype(int)
    admitted = (used > 0) & (den > 0)
    ratios = np.full((2, len(counts)), np.nan)
    for i, error in enumerate((method_sq, comparator_sq)):
        ratios[i] = np.sqrt(np.divide(counts @ error, den, where=admitted, out=np.full(len(counts), np.nan)))
    return ratios


def draw_counts(n, scenario_index, cfg):
    rng = np.random.default_rng(np.random.SeedSequence([cfg["seed"], scenario_index]))
    samples = rng.integers(n, size=(cfg["replicates"], n))
    counts = np.zeros_like(samples, dtype=np.int16)
    np.add.at(counts, (np.arange(len(samples))[:, None], samples), 1)
    return counts


def times(rows, field):
    values = arrays(rows, field)
    valid = values[np.isfinite(values)]
    return {"count": len(valid), "sum": float(valid.sum()),
            "median": float(np.median(valid)) if len(valid) else None,
            "p90": float(np.quantile(valid, .90)) if len(valid) else None}


def metric_distribution(values):
    data = values[np.isfinite(values)]
    if not len(data):
        return {"median": None, "p90": None}
    return {"median": float(np.median(data)), "p90": float(np.quantile(data, .90))}


def cell_summary(rows, base):
    outcomes = Counter(r["status"] for r in rows)
    summary = base | {"attempts": len(rows), "successes": outcomes["success"], "failure_rate": (len(rows)-outcomes["success"])/len(rows)}
    for target in ("projection", "gaba", "mm30"):
        successful = [r for r in rows if r["status"] == "success"]
        truth, est = arrays(successful, "truth_"+target), arrays(successful, "estimated_"+target)
        stats = sample_errors(est, truth)
        residual = est - truth
        finite = np.isfinite(residual)
        chosen = finite & (truth != 0.)
        relative = residual[chosen] / np.abs(truth[chosen])
        mean_error = float(np.mean(np.abs(residual[finite]))) if finite.any() else None
        fields = stats | {"mean_absolute_error": mean_error, "mean_signed_relative_error": optional(np.mean(relative)) if len(relative) else None,
                          "mean_absolute_relative_error": optional(np.mean(np.abs(relative))) if len(relative) else None,
                          "relative_error_n": len(relative)}
        summary.update({f"{target}_{name}": value for name, value in fields.items()})
    fields = ("diff_relative_l2", "fitted_target_relative_l2", "within_hz_rmse", "within_phase_rad_rmse",
              "relative_state_hz_error", "relative_state_phase_rad_error", "reference_coherence",
              "pooled_input_median_hz", "pooled_input_median_phase_rad", "simulation_extra_linewidth_hz",
              "simulation_generator_gaba_mm_cosine", "kish_pair_ess", "osprey_off_peak_snr", "osprey_diff_peak_snr",
              "periodic_after_equal_l2", "periodic_after_weighted_l2", "periodic_after_weighting_added_l2")
    for field in fields:
        values = arrays(rows, field)
        if field.startswith("pooled_input_median"):
            field = "absolute_" + field
            values = np.abs(values)
        summary.update({field + "_" + name: value for name,value in metric_distribution(values).items()})
    normalized_ess = arrays(rows, "kish_pair_ess") / arrays(rows, "pair_count")
    summary["kish_ess_fraction_median"] = metric_distribution(normalized_ess)["median"]
    summary["fit_seconds_median"] = times(rows, "fit_seconds")["median"]
    summary["weight_seconds_median"] = times(rows, "weight_seconds")["median"]
    return summary


def failure_summary(rows, base):
    total = len(rows)
    flags = Counter(row["status"] for row in rows)
    reasons = Counter(row["fallback_reason"] for row in rows if row.get("fallback_reason"))
    counts = Counter(row["weight_status"] for row in rows if row.get("weight_status"))
    return base | {"attempts": total, "successes": flags["success"], "technical_or_fit_failures": total-flags["success"],
                   "failure_rate": (total-flags["success"])/total, "registration_failures": flags["registration_failure"],
                   "fit_failures": flags["fit_failure"], "fallbacks": sum(reasons.values()), "fallback_rate": sum(reasons.values())/total,
                   "fallback_equal": counts["fallback_equal"], "fallback_a3": counts["fallback_a3"],
                   "reference_unusable_windows": sum(r.get("reference_usable") == "False" for r in rows),
                   "reference_unsupported": reasons["reference_unsupported"], "quality_unavailable": reasons["quality_unavailable"],
                   "quality_weights_unavailable": reasons["quality_weights_unavailable"],
                   "period_support_unavailable": reasons["insufficient_period_support_use_a3"],
                   "invalid_weights": reasons["invalid_weights"], "class_mass_validation_failed": reasons["class_mass_validation_failed"],
                   "ess_guard_active": sum(number(r, "shrinkage_lambda") > 0 for r in rows),
                   "constrained": counts["constrained"]}


def paired_cell(a, b, base, counts, settings, rules):
    y, z = arrays(a, "estimated_projection"), arrays(b, "estimated_projection")
    t_a, t_b = arrays(a, "truth_projection"), arrays(b, "truth_projection")
    both_truth = np.isfinite(t_a) & np.isfinite(t_b)
    if not np.array_equal(t_a[both_truth], t_b[both_truth]):
        raise ValueError("The frozen projection truth differs within a pair.")
    truth = np.where(np.isfinite(t_a), t_a, t_b)
    ok_a = np.array([r["status"] == "success" for r in a]) & np.isfinite(y) & np.isfinite(truth)
    ok_b = np.array([r["status"] == "success" for r in b]) & np.isfinite(z) & np.isfinite(truth)
    paired = ok_a & ok_b
    observed = nrmse_pair(y, z, truth, paired, np.ones((1, len(a)), int))[:, 0]
    delta = observed[0] - observed[1]
    a_fail, b_fail = int((~ok_a).sum()), int((~ok_b).sum())
    material = rules["minimum_material_gain"]
    clean_cell = base["scenario"] == SCENARIOS[0] and (base["method"], base["comparator"]) == ("A3", "B3-new")
    clean_limit = max(rules["clean_absolute_margin"], rules["clean_relative_margin"] * observed[1]) if clean_cell and np.isfinite(observed[1]) else None
    point = base | {"attempted_pairs": len(a), "paired_success": int(paired.sum()), "method_failures": a_fail, "comparator_failures": b_fail,
                    "method_fallbacks": sum(bool(r.get("fallback_reason")) for r in a),
                    "comparator_fallbacks": sum(bool(r.get("fallback_reason")) for r in b),
                    "method_nrmse": optional(observed[0]), "comparator_nrmse": optional(observed[1]), "delta_nrmse": optional(delta),
                    "method_material_win": bool(delta <= -material and a_fail <= b_fail),
                    "comparator_material_win": bool(delta >= material and b_fail <= a_fail), "clean_margin": clean_limit,
                    "clean_margin_met": bool(delta <= clean_limit and a_fail <= b_fail) if clean_limit is not None else None}
    absolute_delta = np.abs(y[paired]-truth[paired]) - np.abs(z[paired]-truth[paired])
    point["mean_paired_delta_absolute_error"] = float(absolute_delta.mean()) if len(absolute_delta) else None
    point["method_lower_absolute_error_pairs"] = int(np.sum(absolute_delta < -1e-12))
    point["comparator_lower_absolute_error_pairs"] = int(np.sum(absolute_delta > 1e-12))
    measured = nrmse_pair(y, z, truth, paired, counts)
    retained = np.isfinite(measured).all(axis=0)
    alpha = (1 - settings["confidence"]) / 2
    uncertainty = base | {"paired_success": int(paired.sum()), "attempted_draws": len(counts), "valid_draws": int(retained.sum()),
                          "unusable_draws": int((~retained).sum()), "confidence": settings["confidence"],
                          "root_seed": settings["seed"], "description": "descriptive unadjusted scenario-stratified percentile"}
    for label, values in (("method_nrmse", measured[0]), ("comparator_nrmse", measured[1]), ("delta_nrmse", measured[0]-measured[1])):
        bounds = (np.quantile(values[retained], (alpha, 1-alpha), method=settings["quantile_method"])
                  if retained.any() else (None, None))
        uncertainty[label+"_low"], uncertainty[label+"_high"] = bounds
    cases = []
    for i, (left, right) in enumerate(zip(a, b)):
        if left["seed"] != right["seed"] or left["id"] != right["id"]:
            raise ValueError("The contrast contains differently indexed realizations.")
        e_a, e_b = y[i]-truth[i], z[i]-truth[i]
        cases.append(base | {"seed": left["seed"], "id": left["id"], "method_status": left["status"], "comparator_status": right["status"],
                             "paired_success": bool(paired[i]), "truth": optional(truth[i]), "method_error": optional(e_a),
                             "comparator_error": optional(e_b), "method_absolute_error": optional(abs(e_a)),
                             "comparator_absolute_error": optional(abs(e_b)),
                             "method_relative_error": optional(e_a/abs(truth[i])) if truth[i] else None,
                             "comparator_relative_error": optional(e_b/abs(truth[i])) if truth[i] else None,
                             "delta_absolute_error": optional(abs(e_a)-abs(e_b)) if paired[i] else None,
                             "method_fallback": left.get("fallback_reason"), "comparator_fallback": right.get("fallback_reason")})
    return point, uncertainty, cases


def analyze(benchmark, stats, development_settings, out):
    start = perf_counter()
    out.mkdir(parents=True, exist_ok=False)
    config = load(stats)
    boot = config["bootstrap"]
    rules = load(development_settings)["compare"]
    original = benchmark / "independent_benchmark.csv"
    run = load(benchmark / "run.json")
    frozen = load(benchmark / "pre_execution_lock.json")["terms"]
    if sha(stats) != frozen["statistics_sha256"] or sha(original) != run["results_sha256"]:
        raise ValueError("Statistics or input results changed relative to their freeze record.")
    rows = read_rows(original)
    keyed = {(x["scenario"], int(x["seed"]), int(x["na"]), x["method"]): x for x in rows}
    if len(keyed) != len(rows) or len(rows) != frozen["expected_rows"]:
        raise ValueError("Invalid evaluation grid; each scenario, seed, NA and method must be unique.")
    levels, methods = frozen["na"], frozen["methods"]
    tables, contrasts, bootstrap, pairs, fails = [], [], [], [], []
    for j, scenario in enumerate(SCENARIOS):
        seeds = frozen["seeds"][100*j:100*(j+1)]
        counts = draw_counts(len(seeds), j, boot)
        for na in levels:
            group = {m: [keyed[scenario, seed, na, m] for seed in seeds] for m in methods}
            for m, cases in group.items():
                header = {"scenario": scenario, "na": na, "method": m}
                tables.append(cell_summary(cases, header))
                fails.append(failure_summary(cases, header))
            for m, c in config["primary_comparisons"]:
                header = {"scenario": scenario, "na": na, "method": m, "comparator": c}
                point, interval, details = paired_cell(group[m], group[c], header, counts, boot, rules)
                contrasts.append(point)
                bootstrap.append(interval)
                pairs.extend(details)
    for m in methods:
        fails.append(failure_summary([r for r in rows if r["method"] == m], {"scenario": "all", "na": "all", "method": m}))
    runtime = {"benchmark_wall_seconds": run["stage_elapsed_seconds"], "sum_scenario_wall_seconds": run["scenario_elapsed_seconds"],
               "shared_registration_seconds": times([r for r in rows if r["method"] == "B3-new"], "registration_seconds_shared"),
               "shared_quality_seconds": times([r for r in rows if r["method"] == "B3-new"], "quality_seconds_shared"),
               "shared_window_seconds": times([r for r in rows if r["method"] == "B3-new"], "shared_window_seconds"), "methods": {}}
    for m in methods:
        group = [x for x in rows if x["method"] == m]
        runtime["methods"][m] = {"weight_and_average_seconds": times(group, "weight_seconds"), "fit_seconds": times(group, "fit_seconds")}
    for name, table in (("scenario_level_results", tables), ("paired_comparison", contrasts), ("bootstrap_summaries", bootstrap),
                        ("paired_realization_errors", pairs), ("failure_fallback_summary", fails)):
        write_csv(out / (name + ".csv"), table)
    runtime["analysis_and_bootstrap_wall_seconds"] = perf_counter() - start
    save_new(out / "runtime_summary.json", runtime)
    print(f"Summarized {len(contrasts)} comparisons and {len(pairs)} paired records in {runtime['analysis_and_bootstrap_wall_seconds']:.2f} s.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("benchmark", "stats", "development-settings", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    a = parser.parse_args()
    analyze(a.benchmark, a.stats, a.development_settings, a.out)
