"""Run only the frozen Phase 3B development realizations with Phase 4A methods."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from simulation.basis import analytical_basis, osprey_basis
from simulation.benchmark_3b import edit_average, prefix, rms, write_csv
from simulation.benchmark_metrics import errors, osprey_ppm, peak_snr, ratio, registration_rmse, sample_errors, spectrum_at_water
from simulation.fid import Grid, band_projection, peak
from simulation.metrics import spectral_fidelity
from simulation.realism import generate
from simulation.waveform_fit import WaveformFit

from .registration import aligned_registration, transform
from .registration_gate import gauge_error
from .weighting import choose_weights, pair_average, quality_scores


PARENT_DEVELOPMENT_SHA = "25f981dee9cb6cb7e84f5b935e4dfba099d7727e6c34972281c462882865621d"
METHODS = ("B3-new", "A1", "A3", "A4", "PCARA")
CONTRASTS = (("A1", "B3-new"), ("A3", "B3-new"), ("A3", "A1"), ("A4", "A3"), ("PCARA", "A4"),
             ("A4", "B3-new"), ("PCARA", "B3-new"))
NUMERICAL_FAILURES = (ValueError, RuntimeError, np.linalg.LinAlgError)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def allowed_spec(path):
    if digest(path) != PARENT_DEVELOPMENT_SHA:
        raise ValueError("Phase 4A accepts only the exact frozen Phase 3B development configuration.")
    return json.loads(path.read_bytes())


def development_keys(spec, smoke):
    indices = (0, 3, 5, 7) if smoke else range(8)
    for j in indices:
        for i in range(1 if smoke else 20):
            yield j, i, 86000 + 100 * j + i, spec["scenarios"][j]


def historical_truth(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return {(r["id"], r["target"]): (int(r["seed"]), float(r["truth"])) for r in csv.DictReader(stream)
                if r["method"] == "B1" and r["target"] in ("fitted_waveform_projection", "GABA", "MM30")}


def verify_gate(config, gate_path, basis):
    if gate_path is None:
        raise ValueError("The completed actual-basis registration gate is required for the full development run.")
    gate = json.loads(gate_path.read_bytes())
    path = Path(__file__).parent
    checks = {"config_sha256": digest(config), "basis_sha256": basis.metadata.get("sha256"),
              "registration_sha256": digest(path / "registration.py"), "reference_sha256": digest(path / "reference.py"),
              "pair_validation_sha256": digest(path / "pairs.py")}
    if not gate["passed"] or not basis.metadata.get("sha256") or any(gate[k] != v for k, v in checks.items()):
        raise ValueError("The registration qualification does not match this implementation, basis or configuration.")


def difference(values):
    return values[1::2] - values[::2]


def dispersion(values, classes):
    residual = values.copy()
    for index in np.unique(classes):
        selected = classes == index
        residual[selected] -= np.mean(values[selected], axis=0)
    return float(np.linalg.norm(residual) / np.sqrt(len(values)))


def split_components(raw, observed, truth, indices, applied, periodic, original_period):
    grid = observed.grid
    ids = observed.pair_index[::2]
    clean_received = truth.clean_fids[indices] * truth.gain[indices, None] / transform(
        grid, truth.frequency_hz[indices], truth.phase_rad[indices])
    noise = truth.noise[indices]
    artifacts = raw - clean_received - noise
    recomposed = (clean_received * applied + artifacts * applied + noise * applied)
    original_diff = difference(periodic)
    aligned_diff = difference(periodic * applied)
    classes = ids % original_period
    count = np.bincount(classes, minlength=original_period)
    return {"diagnostic_injected_period_pairs": original_period, "actual_class_min_count": int(count.min()),
            "component_recomposition_l2": spectral_fidelity(recomposed, observed.fids),
            "periodic_pair_dispersion_before_l2": dispersion(original_diff, classes),
            "periodic_pair_dispersion_after_l2": dispersion(aligned_diff, classes)}


def run_window(obs, truth, model, na, key, config, scenario, prior):
    begin = perf_counter()
    data = prefix(obs, na)
    try:
        state = aligned_registration(data, config["registration"])
    except NUMERICAL_FAILURES as exc:
        return ([key | {"method": method, "status": "registration_failure", "error": str(exc)} for method in METHODS], None)
    alignment_seconds = perf_counter() - begin
    idx, aligned = state.input_indices, state.observed
    raw = data.fids[idx]
    grid = aligned.grid
    ids = aligned.pair_index[::2]
    clean = truth.clean_fids[idx]
    clean_off = clean[::2].mean(axis=0)
    clean_diff = edit_average(clean)
    target = edit_average(truth.gaba_mm_fids[idx])
    reference_projection = band_projection(target, model.components[-2], grid)
    if prior is not None:
        for label, value in (("fitted_waveform_projection", reference_projection), ("GABA", truth.coefficients["GABA"]),
                             ("MM30", truth.coefficients["MM30"])):
            old_seed, old = prior[key["id"], label]
            if old_seed != key["seed"] or not np.isclose(value, old, atol=1e-12, rtol=1e-12):
                raise ValueError(f"Frozen target or seed differs for {key['id']} and {label}.")
    qc_start = perf_counter()
    scores = quality_scores(aligned, config["weighting"]["residual_points"])
    quality_seconds = perf_counter() - qc_start
    carrier = transform(grid, state.frequency_hz, state.phase_rad)
    noise = truth.noise[idx] * carrier
    df, dp = registration_rmse(state.frequency_hz, state.phase_rad, truth.frequency_hz[idx], truth.phase_rad[idx], aligned.edit)
    rf, rp = gauge_error(state.frequency_hz, state.phase_rad, truth.frequency_hz[idx], truth.phase_rad[idx])
    registration = {"registration_seconds_shared": alignment_seconds, "quality_seconds_shared": quality_seconds,
                    "within_hz_rmse": df, "within_phase_rad_rmse": dp, "relative_state_hz_error": rf,
                    "relative_state_phase_rad_error": rp, **state.diagnostics}
    periodic = None
    components = None
    if np.any(truth.periodic[idx]):
        lipid = peak(grid, 1.3, 38) + .48 * peak(grid, .94, 29)
        periodic = truth.periodic[idx, None] * lipid
        before_periodic, after_periodic = difference(periodic), difference(periodic * carrier)
        pre_equal, post_equal = before_periodic.mean(axis=0), after_periodic.mean(axis=0)
        if key["repeat"] == 0 and na in (32, 320):
            components = key | split_components(raw, aligned, truth, idx, carrier, periodic, scenario["period_shots"] // 2)
    output = []
    pp = osprey_ppm(grid)
    for method in METHODS:
        start = perf_counter()
        result = choose_weights(method, ids, scores, state.diagnostics["reference_usable"], config["weighting"])
        weights = result.weights
        off, _, diff = pair_average(aligned, weights)
        weight_seconds = perf_counter() - start
        row = key | registration | {"method": method, "status": "success", "error": "",
                                     "truth_projection": reference_projection, "truth_gaba": truth.coefficients["GABA"],
                                     "truth_mm30": truth.coefficients["MM30"], "weight_seconds": weight_seconds,
                                     "osprey_off_peak_snr": peak_snr(spectrum_at_water(off, grid), pp, "OFF"),
                                     "osprey_diff_peak_snr": peak_snr(spectrum_at_water(diff, grid), pp, "DIFF"),
                                     "oracle_off_rms_snr": ratio(rms(clean_off), rms(weights @ noise[::2])),
                                     "oracle_diff_rms_snr": ratio(rms(clean_diff), rms(weights @ difference(noise))),
                                     "diff_relative_l2": spectral_fidelity(diff, clean_diff),
                                     "original_pair_ids": json.dumps(ids.tolist(), separators=(",", ":")),
                                     "pair_weights": json.dumps(weights.tolist(), separators=(",", ":")),
                                     **result.diagnostics}
        if periodic is not None:
            weighted = weights @ after_periodic
            row.update(periodic_before_equal_l2=float(np.linalg.norm(pre_equal)), periodic_after_equal_l2=float(np.linalg.norm(post_equal)),
                       periodic_after_weighted_l2=float(np.linalg.norm(weighted)),
                       periodic_after_weighting_added_l2=float(np.linalg.norm(weighted - post_equal)))
        start = perf_counter()
        try:
            fit = model.fit(diff)
            if not np.isfinite([fit.projection, *fit.coefficients]).all():
                raise ValueError("The frozen waveform fitter returned a nonfinite estimate.")
            for label, estimate, expected in (("projection", fit.projection, reference_projection),
                    ("gaba", fit.coefficients[-2], truth.coefficients["GABA"]), ("mm30", fit.coefficients[-1], truth.coefficients["MM30"])):
                row[f"estimated_{label}"] = estimate
                row.update({f"{label}_{name}": value for name, value in errors(estimate, expected).items()})
            row.update(fitted_target_relative_l2=spectral_fidelity(fit.target_waveform, target), fit_hz=fit.freq_hz,
                       fit_phase_rad=fit.phase_rad, fit_extra_linewidth_hz=fit.linewidth_hz)
        except NUMERICAL_FAILURES as exc:
            row.update(status="fit_failure", error=str(exc))
        row["fit_seconds"] = perf_counter() - start
        output.append(row)
    return output, components


def paired_statistics(rows):
    windows = {}
    for row in rows:
        windows.setdefault((row["scenario"], row["na"]), {}).setdefault(row["id"], {})[row["method"]] = row
    summary, cases = [], []
    for (scenario, na), group in windows.items():
        for method, comparator in CONTRASTS:
            pairs = [(window[method], window[comparator]) for window in group.values()]
            valid = [(a, b) for a, b in pairs if a["status"] == b["status"] == "success"]
            paired = {}
            for a, b in pairs:
                paired_success = a["status"] == b["status"] == "success"
                cases.append({"scenario": scenario, "na": na, "id": a["id"], "seed": a["seed"], "method": method,
                              "comparator": comparator, "method_status": a["status"], "comparator_status": b["status"],
                              "paired_success": paired_success, "delta_absolute_projection_error":
                              a["projection_absolute_error"] - b["projection_absolute_error"] if paired_success else None})
            if valid:
                a, b = zip(*valid)
                truths = [x["truth_projection"] for x in a]
                assert np.array_equal(truths, [x["truth_projection"] for x in b])
                first = sample_errors([x["estimated_projection"] for x in a], truths)
                second = sample_errors([x["estimated_projection"] for x in b], truths)
                signed_delta = np.array([x["projection_absolute_error"] - y["projection_absolute_error"] for x, y in valid])
                paired = {"method_nrmse": first["nrmse_rms_truth"], "comparator_nrmse": second["nrmse_rms_truth"],
                          "delta_nrmse": first["nrmse_rms_truth"] - second["nrmse_rms_truth"] if first["nrmse_rms_truth"] is not None else None,
                          "method_bias": first["bias"], "comparator_bias": second["bias"],
                          "mean_delta_absolute_projection_error": float(signed_delta.mean()),
                          "method_better": int(np.sum(signed_delta < -1e-12)), "method_worse": int(np.sum(signed_delta > 1e-12)),
                          "mean_delta_kish_pair_ess": float(np.mean([x["kish_pair_ess"] - y["kish_pair_ess"] for x, y in valid])),
                          "mean_delta_spectral_l2": float(np.mean([x["diff_relative_l2"] - y["diff_relative_l2"] for x, y in valid]))}
            summary.append({"scenario": scenario, "na": na, "method": method, "comparator": comparator,
                            "attempted_pairs": len(pairs), "paired_successes": len(valid),
                            "method_failures": sum(x["status"] != "success" for x, _ in pairs),
                            "comparator_failures": sum(x["status"] != "success" for _, x in pairs), **paired})
    return summary, cases


def main(dev, settings, out, basis_path, gate, history, smoke):
    spec = allowed_spec(dev)
    config = json.loads(settings.read_bytes())
    if not config.get("development_only") or config["compare"]["methods"] != list(METHODS):
        raise ValueError("Invalid development scope or method set.")
    grid = Grid(**spec["grid"])
    basis = osprey_basis(basis_path, grid) if basis_path else analytical_basis(grid)
    if not smoke:
        verify_gate(settings, gate, basis)
        if history is None:
            raise ValueError("The full development run requires comparison with the archived Phase 3B truth CSV.")
    prior = historical_truth(history) if history else None
    out.mkdir(parents=True, exist_ok=False)
    model = WaveformFit(basis)
    out.joinpath("settings.json").write_bytes(settings.read_bytes())
    metrics, diagnostics = [], []
    attempted_seeds = []
    start = perf_counter()
    for j, repeat, seed, scenario in development_keys(spec, smoke):
        attempted_seeds.append(seed)
        obs, truth = generate(basis, spec["coefficient_ranges"], scenario, seed, max(spec["na"]))
        for na in ((32, 320) if smoke else spec["na"]):
            case = {"id": f"s{j}_r{repeat:02d}_n{na:03d}", "scenario": scenario["name"], "repeat": repeat, "seed": seed, "na": na}
            rows, detail = run_window(obs, truth, model, na, case, config, scenario, prior)
            metrics.extend(rows)
            if detail is not None:
                diagnostics.append(detail)
        if repeat in (0, 4, 9, 14, 19):
            print(f"{scenario['name']}: realization {repeat + 1} complete", flush=True)
    summary, pairs = paired_statistics(metrics)
    for name, table in (("development_benchmark", metrics), ("paired_ablation", summary), ("paired_cases", pairs),
                        ("periodic_fpc_decomposition", diagnostics)):
        write_csv(out / (name + ".csv"), table)
    provenance = {"scope": "development_smoke" if smoke else "development_only", "elapsed_seconds": perf_counter() - start,
                  "settings_sha256": digest(settings), "phase3b_development_sha256": digest(dev),
                  "historical_truth_csv_sha256": digest(history) if history else None,
                  "basis": dict(basis.metadata), "seed_count": len(attempted_seeds), "seeds": attempted_seeds,
                  "observations": len(metrics), "phase4_independent_seeds_executed": 0,
                  "paired_ablation_rows": len(summary), "numpy": np.__version__,
                  "failed_observations": sum(row["status"] != "success" for row in metrics)}
    (out / "run.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print({k: v for k, v in provenance.items() if k not in ("basis", "seeds")}, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("dev", "settings", "out", "basis", "gate", "history"):
        parser.add_argument("--" + name, type=Path, required=name in {"dev", "settings", "out"})
    parser.add_argument("--smoke", action="store_true")
    parsed = parser.parse_args()
    main(parsed.dev, parsed.settings, parsed.out, parsed.basis, parsed.gate, parsed.history, parsed.smoke)
