"""Verify historical anchors and exact seed separation before simulation."""
from datetime import datetime, timezone
import csv
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile


PARENT_LOCK_SHA = "8a4821504b21b4c766da72f6726c1108a076a0cde91d8ffa9bd2a12913094f14"
ALGORITHM_LOCK_SHA = "98bbff0a833dcfcd33c2fb4490a1bcc2518d8671680bff96a179eb1e02dc8ea2"
METHODS = ("B3-new", "A1", "A3", "A4", "PCARA")
SCENARIOS = ("clean_matched", "elevated_white", "correlated", "drift", "sparse", "periodic_lipid", "mm_mismatch", "combined_adverse")
LEVELS = (32, 64, 128, 320)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def save_new(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, indent=2, ensure_ascii=False)
        stream.write("\n")


def audit(root, prior):
    checks = []

    def verify(group, relative, expected):
        p = root / relative
        actual = sha(p) if p.is_file() else None
        checks.append(dict(group=group, file=relative, expected_sha256=expected, actual_sha256=actual, passed=actual == expected))

    old_lock = "configs/phase4_independent_simulation.lock.json"
    new_lock = "configs/phase4a_algorithm_freeze.json"
    verify("lock", old_lock, PARENT_LOCK_SHA)
    verify("lock", new_lock, ALGORITHM_LOCK_SHA)
    if not all(x["passed"] for x in checks):
        return {"passed": False, "checks": checks, "reason": "Original lock differs."}
    parent, algorithm = load(root / old_lock), load(root / new_lock)
    for group, table in (("parent", parent["sha256"]), ("phase4a_source", algorithm["source_sha256"])):
        for name, expected in table.items():
            verify(group, name, expected)
    basis = "third_party/basis_siemens_megapress_gaba68.mat"
    package = "results/phase4a/MRS_ATO_Phase4A_Source_Candidate.zip"
    phase3b_truth = "results/phase3b/development/ground_truth_estimates.csv"
    verify("basis", basis, algorithm["basis_sha256"])
    verify("historical_truth", phase3b_truth, algorithm["parent_truth_csv_sha256"])
    verify("release_archive", package, algorithm["release_zip_sha256"])
    for group, names in {"development": ("development_benchmark.csv", "paired_ablation.csv", "paired_cases.csv",
                                           "periodic_fpc_decomposition.csv", "run.json"),
                         "evaluation": ("algorithm_selection.json", "delivery_audit.json", "registration_gate.json",
                                        "registration_gate.csv")}.items():
        for name in names:
            source = prior / group / name
            verify("phase4a_delivery_copy", f"results/phase4a/{group}/{name}", sha(source))
    if not all(x["passed"] for x in checks):
        return {"passed": False, "checks": checks, "reason": "One or more frozen files or prior results differ."}
    with ZipFile(root / package) as bundle:
        manifest = json.loads(bundle.read("MANIFEST.sha256.json"))
        assert bundle.testzip() is None and set(bundle.namelist()) == {*manifest, "MANIFEST.sha256.json"}
        for name, expected in manifest.items():
            actual = hashlib.sha256(bundle.read(name)).hexdigest()
            checks.append(dict(group="release_members", file=name, expected_sha256=expected, actual_sha256=actual, passed=actual == expected))
    hold = load(root / "configs/phase4_independent_simulation.json")
    generator = load(root / "configs/phase3b_development.json")
    settings = load(root / "configs/phase4a_development.json")
    run = load(root / "results/phase4a/development/run.json")
    assert parent["state"] == hold["execution_state"] == "FROZEN_NOT_RUN_REQUIRES_NEW_AUTHORIZATION"
    assert parent["reserved_count"] == algorithm["reserved_independent_count"] == 800
    assert algorithm["candidate"] == "A3" and algorithm["baseline"] == "B3-new" and algorithm["reserved_independent_executed"] == 0
    assert algorithm["diagnostic_comparators"] == list(METHODS) == settings["compare"]["methods"]
    assert algorithm["comparison"] == settings["compare"]
    assert algorithm["parent_independent_lock_sha256"] == settings["parent_independent_lock_sha256"] == PARENT_LOCK_SHA
    assert algorithm["parent_development_sha256"] == settings["parent_development_sha256"] == parent["sha256"]["configs/phase3b_development.json"]
    assert hold["repeat_count_per_scenario"] == 100 and hold["seed_formula"] == "96000 + 200 * zero_based_scenario_index + zero_based_repeat_index"
    assert hold["na"] == generator["na"] == algorithm["phase4a_na"] == list(LEVELS)
    assert hold["scenario_order"] == [x["name"] for x in generator["scenarios"]] == list(SCENARIOS)
    assert hold["development_config"] == "phase3b_development.json"
    seeds = [96000 + 200*j + i for j in range(len(SCENARIOS)) for i in range(100)]
    development = [86000 + 100*j + i for j in range(len(SCENARIOS)) for i in range(20)]
    assert run["seeds"] == algorithm["phase4a_development_seeds"] == development
    with (root / "results/phase4a/development/development_benchmark.csv").open(newline="", encoding="utf-8") as f:
        archived = list(csv.DictReader(f))
    assert len(archived) == 3200 and {int(x["seed"]) for x in archived} == set(development)
    assert len(set(seeds)) == 800 and not set(development) & set(seeds)
    assert not (set(range(83000, 86000)) & set(seeds))
    assert len(parent["sha256"]) == 11 and len(algorithm["source_sha256"]) == 35 and len(manifest) == 41
    assert algorithm["native_B0"] == "B0_SYNTHETIC_LIMITED" and algorithm["physical_rf_phase_cycle"] == "UNVERIFIED"
    return {"passed": all(c["passed"] for c in checks), "checks": checks, "checked_utc": datetime.now(timezone.utc).isoformat(),
            "historical_copy_note": "Phase 4A result files compared byte-for-byte by SHA-256 to the separately saved Phase 4A delivery copies. The Phase 3B truth has its own original frozen hash.",
            "methods": list(METHODS), "scenario_order": list(SCENARIOS), "na": list(LEVELS), "independent_seeds": seeds,
            "development_seed_count": len(development), "independent_seed_count": len(seeds), "development_overlap": 0,
            "expected_windows": len(seeds)*len(LEVELS), "expected_rows": len(seeds)*len(LEVELS)*len(METHODS)}


if __name__ == "__main__":
    import sys
    project, phase4a_delivery, output = map(Path, sys.argv[1:])
    result = audit(project, phase4a_delivery)
    save_new(output, result)
    print(f"Integrity {'PASS' if result['passed'] else 'FAIL'}; {len(result['checks'])} SHA-256 checks; {result.get('expected_rows')} expected rows.")
    raise SystemExit(0 if result["passed"] else 1)
