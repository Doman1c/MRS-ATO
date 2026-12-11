"""Apply the predeclared descriptive selection criteria to the development CSV."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import statistics


def read_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def select(settings, ablation, detailed):
    config = json.loads(settings.read_bytes())["compare"]
    groups = read_rows(ablation)
    detail = read_rows(detailed)
    index = {(r["scenario"], int(r["na"]), r["method"], r["comparator"]): r for r in groups}
    levels = (32, 64, 128, 320)
    methods = config["methods"]
    expected_scenarios = {"clean_matched", "elevated_white", "correlated", "drift", "sparse", "periodic_lipid",
                          "mm_mismatch", "combined_adverse"}
    if len(detail) != 3200 or {r["scenario"] for r in detail} != expected_scenarios:
        raise ValueError("Selection requires the complete development grid.")

    def rows(scenario, candidate, comparator):
        return [index[scenario, n, candidate, comparator] for n in levels]

    def safe(reference_rows):
        return all(row["delta_nrmse"] and float(row["delta_nrmse"]) <= max(
            config["clean_absolute_margin"], config["clean_relative_margin"] * float(row["comparator_nrmse"]))
            and int(row["method_failures"]) <= int(row["comparator_failures"]) for row in reference_rows)

    def gains(scenario, method, comparator):
        return sum(bool(row["delta_nrmse"] and float(row["delta_nrmse"]) <= -config["minimum_material_gain"]
                        and int(row["method_failures"]) <= int(row["comparator_failures"]))
                   for row in rows(scenario, method, comparator))

    clean = {m: safe(rows("clean_matched", m, "B3-new")) for m in methods[1:]}
    wins = {"a3_sparse_vs_equal": gains("sparse", "A3", "B3-new"),
            "a4_periodic_vs_a3": gains("periodic_lipid", "A4", "A3"),
            "a4_periodic_vs_equal": gains("periodic_lipid", "A4", "B3-new"),
            "guard_periodic_vs_a4": gains("periodic_lipid", "PCARA", "A4"),
            "guard_sparse_vs_a4": gains("sparse", "PCARA", "A4")}
    guard = sum(float(row["shrinkage_lambda"] or 0) > 0 for row in detail if row["method"] == "PCARA")
    needed = config["repeatable_na_count"]
    candidate = "B3-new"
    if clean["A3"] and wins["a3_sparse_vs_equal"] >= needed:
        candidate = "A3"
    if clean["A4"] and min(wins["a4_periodic_vs_a3"], wins["a4_periodic_vs_equal"]) >= needed:
        candidate = "A4"
        if clean["PCARA"] and guard and max(wins["guard_periodic_vs_a4"], wins["guard_sparse_vs_a4"]) >= needed:
            candidate = "PCARA"
    counts = {}
    for method in methods:
        selected = [r for r in detail if r["method"] == method]
        finite = [float(r["kish_pair_ess"]) / int(r["pair_count"]) for r in selected if r.get("kish_pair_ess")]
        margins = [abs(float(r["class_mass_max_abs_error"])) for r in selected if r.get("class_mass_max_abs_error")]
        counts[method] = {"attempts": len(selected), "failures": sum(r["status"] != "success" for r in selected),
                          "fallbacks": dict(Counter(r["fallback_reason"] for r in selected if r.get("fallback_reason"))),
                          "selected_period_by_na": {str(na): dict(Counter(r["period_pairs"] for r in selected
                                                                 if int(r["na"]) == na and r.get("period_pairs"))) for na in levels},
                          "max_mass_error": max(margins, default=None),
                          "median_ess_fraction": statistics.median(finite) if finite else None,
                          "minimum_ess_fraction": min(finite, default=None)}
    return {"selected": candidate, "clean_screen": clean, "material_na_wins": wins, "ess_guard_active_windows": guard,
            "required_material_wins_of_four_na": needed, "minimum_material_nrmse_improvement": config["minimum_material_gain"],
            "method_diagnostics": counts}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("settings", "ablation", "detailed", "out"):
        p.add_argument("--" + name, required=True, type=Path)
    a = p.parse_args()
    decision = select(a.settings, a.ablation, a.detailed)
    with a.out.open("x", encoding="utf-8") as stream:
        json.dump(decision, stream, indent=2)
    print(json.dumps(decision, indent=2))
