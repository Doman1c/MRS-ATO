"""Execute the authorized seed list with the unmodified Phase 4A window runner."""
import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
import scipy

from phase4a.development import allowed_spec, run_window, verify_gate
from simulation.basis import osprey_basis
from simulation.benchmark_3b import write_csv
from simulation.fid import Grid
from simulation.realism import generate
from simulation.waveform_fit import WaveformFit

from .integrity import LEVELS, METHODS, SCENARIOS, audit, load, save_new, sha


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def execution_terms(project, prior, expected_audit, stats):
    verified = audit(project, prior)
    frozen = load(expected_audit)
    if not verified["passed"] or {k: v for k,v in verified.items() if k != "checked_utc"} != {
            k: v for k,v in frozen.items() if k != "checked_utc"}:
        raise ValueError("Freeze integrity did not match the saved authorization audit.")
    stats_record = load(stats)
    if stats_record["candidate"] != "A3" or stats_record["bootstrap"]["seed"] != 418724 or stats_record["bootstrap"]["replicates"] != 10000:
        raise ValueError("Unexpected independent analysis specification.")
    if (platform.python_version(), np.__version__, scipy.__version__) != ("3.12.14", "2.2.6", "1.15.3"):
        raise ValueError("The execution environment differs from the frozen Phase 4A environment.")
    folder = Path(__file__).resolve().parent
    return {"state": "AUTHORIZED_PHASE4B_INDEPENDENT_ONLY", "freeze_audit_sha256": sha(expected_audit),
            "statistics_sha256": sha(stats), "runner_sha256": sha(folder / "independent.py"),
            "integrity_verifier_sha256": sha(folder / "integrity.py"), "seed_count": verified["independent_seed_count"],
            "expected_windows": verified["expected_windows"], "expected_rows": verified["expected_rows"],
            "seeds": verified["independent_seeds"], "methods": list(METHODS), "na": list(LEVELS),
            "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}


def scenario_run(model, generator, config, scenario_index, scenario, seeds):
    rows, components = [], []
    for repeat, seed in enumerate(seeds):
        obs, truth = generate(model.basis, generator["coefficient_ranges"], scenario, seed, max(LEVELS))
        for na in LEVELS:
            packet = {"id": f"v{scenario_index}_r{repeat:03d}_n{na:03d}", "scenario": scenario["name"],
                      "repeat": repeat, "seed": seed, "na": na}
            start = perf_counter()
            windows, decomposition = run_window(obs, truth, model, na, packet, config, scenario, prior=None)
            elapsed = perf_counter() - start
            # The algorithm centers both states and splits their relative gauges.
            # These injected medians quantify the unaddressed shared input offset.
            # They never enter registration, averaging, fitting or the endpoint.
            gauge = {"shared_window_seconds": elapsed}
            if windows[0].get("original_pair_ids"):
                original_ids = np.asarray(json.loads(windows[0]["original_pair_ids"]))
                index = 2 * original_ids
                gauge |= {"pooled_input_median_hz": float((np.median(truth.frequency_hz[index]) + np.median(truth.frequency_hz[index+1])) / 2),
                          "pooled_input_median_phase_rad": float((np.median(truth.phase_rad[index]) + np.median(truth.phase_rad[index+1])) / 2),
                          "simulation_extra_linewidth_hz": truth.linewidth_extra_hz,
                          "simulation_generator_gaba_mm_cosine": truth.generator_gaba_mm_cosine}
            for row in windows:
                rows.append(row | gauge)
            if decomposition is not None:
                components.append(decomposition)
        if (repeat + 1) % 25 == 0:
            print(f"{scenario['name']}: {repeat+1}/100 realizations", flush=True)
    return rows, components


def main(project, prior, expected_audit, stats, output, resume):
    terms = execution_terms(project, prior, expected_audit, stats)
    if resume:
        indicator = load(output / "pre_execution_lock.json")
        if indicator["terms"] != terms:
            raise ValueError("Cannot resume with different statistics, frozen inputs or runner.")
    else:
        output.mkdir(parents=True, exist_ok=False)
        save_new(output / "pre_execution_lock.json", {"written_before_generation_utc": datetime.now(timezone.utc).isoformat(), "terms": terms})
    started = perf_counter()
    generator = allowed_spec(project / "configs/phase3b_development.json")
    settings = project / "configs/phase4a_development.json"
    config = load(settings)
    grid = Grid(**generator["grid"])
    basis = osprey_basis(project / "third_party/basis_siemens_megapress_gaba68.mat", grid)
    verify_gate(settings, project / "results/phase4a/evaluation/registration_gate.json", basis)
    model = WaveformFit(basis)
    chunks = output / "checkpoints"
    chunks.mkdir(exist_ok=True)
    all_rows, all_components, finished = [], [], []
    for j, scenario in enumerate(generator["scenarios"]):
        assert scenario["name"] == SCENARIOS[j]
        checkpoint = chunks / f"{j:02d}_{scenario['name']}"
        seeds = terms["seeds"][100*j:100*(j+1)]
        table, component_file = checkpoint / "windows.csv", checkpoint / "periodic.csv"
        receipt = checkpoint / "complete.json"
        if receipt.is_file():
            progress = load(receipt)
            if progress["seeds"] != seeds or progress["table_sha256"] != sha(table):
                raise ValueError("Checkpoint seeds or actual results differ from the completion receipt.")
            assert progress["periodic_sha256"] == (sha(component_file) if component_file.exists() else None)
        else:
            if checkpoint.exists():
                raise ValueError(f"Incomplete checkpoint preserved at {checkpoint.name}. Move it aside before resuming.")
            checkpoint.mkdir()
            begin = perf_counter()
            rows, detail = scenario_run(model, generator, config, j, scenario, seeds)
            write_csv(table, rows)
            if detail:
                write_csv(component_file, detail)
            progress = {"scenario": scenario["name"], "seeds": seeds, "rows": len(rows), "elapsed_seconds": perf_counter()-begin,
                        "table_sha256": sha(table), "periodic_sha256": sha(component_file) if detail else None}
            save_new(receipt, progress)
        rows = read(table)
        assert len(rows) == progress["rows"] == 100*len(LEVELS)*len(METHODS)
        all_rows.extend(rows)
        all_components.extend(read(component_file) if component_file.exists() else [])
        finished.append(progress)
    assert len(all_rows) == terms["expected_rows"]
    write_csv(output / "independent_benchmark.csv", all_rows)
    write_csv(output / "periodic_fpc_decomposition.csv", all_components)
    summary = {"state": "INDEPENDENT_COMPLETE", "results": len(all_rows), "unique_seeds": len({r["seed"] for r in all_rows}),
               "failed_rows": sum(r["status"] != "success" for r in all_rows), "resumed": resume,
               "stage_elapsed_seconds": perf_counter()-started, "scenario_elapsed_seconds": sum(x["elapsed_seconds"] for x in finished),
               "checkpoint_summary": [{k: v for k, v in r.items() if k != "seeds"} for r in finished],
               "basis_sha256": basis.metadata["sha256"], "results_sha256": sha(output / "independent_benchmark.csv")}
    save_new(output / "run.json", summary)
    print(f"Independent benchmark complete: {summary['results']} attempts, {summary['unique_seeds']} seeds, {summary['failed_rows']} failures, {summary['stage_elapsed_seconds']:.2f} s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "prior", "audit", "stats", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--resume", action="store_true")
    a = parser.parse_args()
    main(a.project, a.prior, a.audit, a.stats, a.out, a.resume)
