"""Resolve only historically qualified Phase 4C acquisitions and windows."""
import argparse
import hashlib
import json
from pathlib import Path


SUBJECTS = ("S01", "S02", "S03", "S04", "S05")
LEVELS = (32, 64, 128, 256, 320)


def load(path):
    return json.loads(path.read_bytes())


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def checked_path(project, value):
    path = (project / value).resolve(strict=True)
    if not path.is_relative_to(project):
        raise ValueError("An input resolves outside the local project.")
    return path


def subject(project, name):
    histories = project / "results"
    if name == "S01":
        run = histories / "gate0"
        config = load(project / "configs/experiment_config.example.json")
        pilot = histories / "phase1_s01_pilot"
    else:
        phase = "phase2a" if name in ("S02", "S03") else "phase2b"
        outcome = load(histories / phase / name / "subject_outcome.json")
        if outcome["status"] != "PASS_CONDITIONAL" or not outcome["full_replay_pass"]:
            raise ValueError("Historical conditional or numerical replay gate is closed.")
        run = checked_path(project, outcome["run_dir"])
        config = load(run / "experiment.local.json")
        pilot = run / "pilot"
    conditional = run / "conditional"
    gate = load(conditional / "conditional_outcome.json")
    if not gate["passed"] or config["subject_id"] != name:
        raise ValueError("Historical conditional gate or subject identity is inconsistent.")
    water = checked_path(project, config["water_file"])
    if water.name != f"{name}_GABA_68_H2O.dat" or sha(water) != config["water_sha256"]:
        raise ValueError("The archived subject-matched water reference differs.")
    jobs = [(f"prefix_{na:03d}", na, 0, pilot / f"n{na:03d}_prefix") for na in LEVELS]
    for offset, label in ((0, "half_first"), (160, "half_last")):
        ok = any(row["offset"] == offset and row["status"] == "success" and row["reference_and_sign_ok"]
                 and row["estimates_available"] for row in gate["windows"])
        if ok:
            jobs.append((label, 160, offset, conditional / f"n160_offset{offset:03d}"))
    rows = []
    for label, na, offset, win in jobs:
        selection_path = win / "selection.json"
        selection, result = load(selection_path), load(win / "window_result.json")
        check = (result["status"] == "success" and result["reference_and_sign_ok"] and result["orderswitched"]
                 and result["na"] == selection["selected_acquired_transients"] == na
                 and result["offset"] == selection["offset_records"] == offset
                 and selection["source_sha256"] == config["metabolite_sha256"]
                 and result["water_reference_sha256"] == config["water_sha256"])
        if not check:
            raise ValueError(f"The archived positional/spectral qualification differs for {name}/{label}.")
        checked_path(project, selection["source"])
        checked_path(project, selection["destination"])
        rows.append(dict(subject=name, window=label, na=na, offset=offset, selection=str(selection_path),
                         previous_result=str(win / "window_result.json"), previous_window=str(win),
                         water=str(water), water_sha256=config["water_sha256"],
                         basis=str(checked_path(project, config["basis_file"])), osprey=str(checked_path(project, config["osprey_root"]))))
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=lambda p: Path(p).resolve())
    p.add_argument("out", type=Path)
    p.add_argument("--smoke", action="store_true")
    a = p.parse_args()
    selected = subject(a.project, "S01") if a.smoke else [r for s in SUBJECTS for r in subject(a.project, s)]
    if a.smoke:
        selected = [next(r for r in selected if r["na"] == n) for n in (320, 32)]
    with a.out.open("x", encoding="utf-8") as f:
        json.dump(selected, f, indent=2)
    print(f"Historical eligibility verified for {len(selected)} windows.")
