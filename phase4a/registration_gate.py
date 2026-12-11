"""Validate common-reference registration before any weighting comparison."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from simulation.basis import analytical_basis, osprey_basis
from simulation.benchmark_3b import edit_average, prefix, write_csv
from simulation.benchmark_metrics import registration_rmse
from simulation.fid import Grid, band_projection, spectrum
from simulation.metrics import spectral_fidelity
from simulation.realism import Observation, generate
from simulation.waveform_fit import WaveformFit

from .fixtures import noiseless_scan
from .registration import aligned_registration, transform, wrap


def gauge_error(hz, phi, truth_hz, truth_phi):
    residual_hz = hz - truth_hz
    residual_phi = phi - truth_phi
    phi0 = np.angle(np.mean(np.exp(1j * residual_phi[::2])))
    phi1 = np.angle(np.mean(np.exp(1j * residual_phi[1::2])))
    return abs(float(np.mean(residual_hz[1::2]) - np.mean(residual_hz[::2]))), abs(float(wrap(phi1 - phi0)))


def measure(name, observation, clean, target, hz, phase, model, cfg, compare_gauge=None):
    result = aligned_registration(observation, cfg)
    grid = observation.grid
    diff = edit_average(result.observed.fids)
    clean_diff = edit_average(clean)
    pos = (grid.ppm >= 1.94) & (grid.ppm <= 2.08)
    direction = np.vdot(spectrum(clean_diff)[pos], spectrum(diff)[pos]).real > 0
    target_proj = band_projection(edit_average(target), model.components[-2], grid)
    fitted = model.fit(diff)
    expected = clean_diff if compare_gauge is None else compare_gauge * clean_diff
    spec0, spec1 = spectrum(clean_diff), spectrum(diff)
    cosmos = abs(np.vdot(spec0, spec1)) / (np.linalg.norm(spec0) * np.linalg.norm(spec1))
    df, dp = registration_rmse(result.frequency_hz, result.phase_rad, hz, phase, observation.edit)
    rf, rp = gauge_error(result.frequency_hz, result.phase_rad, hz, phase)
    return {"case": name, "truth_projection": target_proj, "fitted_projection": fitted.projection,
            "absolute_error": abs(fitted.projection - target_proj),
            "projection_relative_error": (fitted.projection - target_proj) / abs(target_proj),
            "diff_relative_l2": spectral_fidelity(diff, clean_diff),
            "diff_l2_against_retained_common_gauge": spectral_fidelity(diff, expected),
            "diff_phase_invariant_cosine": float(cosmos), "direction_preserved": bool(direction),
            "within_hz_rmse": df, "within_phase_rad_rmse": dp, "relative_state_hz_error": rf,
            "relative_state_phase_rad_error": rp, **result.diagnostics}


def run(dev, settings, basis_path):
    spec = json.loads(dev.read_bytes())
    config = json.loads(settings.read_bytes())
    assert hashlib.sha256(dev.read_bytes()).hexdigest() == config["parent_development_sha256"]
    grid = Grid(**spec["grid"])
    basis = osprey_basis(basis_path, grid) if basis_path else analytical_basis(grid)
    model = WaveformFit(basis)
    c = np.asarray([np.mean(spec["coefficient_ranges"][name]) for name in basis.names])
    acquisition = noiseless_scan(basis, c)
    full_target = c[-2:] @ basis.fid[:, -2:, :]
    targeted = full_target[acquisition.edit]
    true_hz = np.zeros(len(acquisition.edit))
    true_phase = true_hz.copy()
    cfg = config["registration"]
    results = [measure("identity", acquisition, acquisition.fids, targeted, true_hz, true_phase, model, cfg)]
    hz = 1.9 + np.tile([-.9, .9], 16) + np.repeat(np.linspace(-3.2, 3.2, 16), 2)
    phi = .38 + np.tile([-.12, .12], 16) + np.repeat(np.linspace(-.34, .34, 16), 2)
    perturbed = Observation(acquisition.fids / transform(grid, hz, phi), acquisition.edit, acquisition.pair_index, grid)
    common = 1 / transform(grid, np.array([1.9]), np.array([.38]))[0]
    results.append(measure("known_common_and_relative", perturbed, acquisition.fids, targeted, hz, phi, model, cfg, common))
    for j, name in ((1, "low_snr"), (3, "drift")):
        scenario = spec["scenarios"][j]
        obs, truth = generate(basis, spec["coefficient_ranges"], scenario, 86000 + 100 * j, 320)
        results.append(measure(name, prefix(obs, 32), truth.clean_fids[:32], truth.gaba_mm_fids[:32], truth.frequency_hz[:32],
                               truth.phase_rad[:32], model, cfg))
    gate = config["gate"]
    identity, known, *actual = results
    checks = {"noiseless_diff": identity["diff_relative_l2"] <= gate["noiseless_relative_diff_l2_max"],
              "noiseless_projection": abs(identity["projection_relative_error"]) <= gate["noiseless_fitted_projection_relative_error_max"],
              "known_within_hz": known["within_hz_rmse"] <= gate["known_within_hz_rmse_max"],
              "known_within_phase": known["within_phase_rad_rmse"] <= gate["known_within_phase_rad_rmse_max"],
              "known_relative_hz": known["relative_state_hz_error"] <= gate["known_relative_hz_error_max"],
              "known_relative_phase": known["relative_state_phase_rad_error"] <= gate["known_relative_phase_rad_error_max"],
              "known_retained_common_gauge": known["diff_l2_against_retained_common_gauge"] <= gate["known_common_gauge_diff_l2_max"],
              "diff_direction": all(row["direction_preserved"] for row in results),
              "development_signal": all(row["reference_coherence"] >= gate["development_band_min_cosine"]
                                        and np.isfinite(row["fitted_projection"]) for row in actual)}
    state = {"passed": all(checks.values()), "checks": checks, "basis_mode": basis.metadata["mode"],
             "basis_sha256": basis.metadata.get("sha256"), "config_sha256": hashlib.sha256(settings.read_bytes()).hexdigest(),
             "registration_sha256": hashlib.sha256(Path(__file__).with_name("registration.py").read_bytes()).hexdigest(),
             "reference_sha256": hashlib.sha256(Path(__file__).with_name("reference.py").read_bytes()).hexdigest(),
             "pair_validation_sha256": hashlib.sha256(Path(__file__).with_name("pairs.py").read_bytes()).hexdigest()}
    return results, state


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("dev", "settings", "out", "basis"):
        parser.add_argument("--" + key, type=Path, required=key != "basis")
    args = parser.parse_args()
    rows, status = run(args.dev, args.settings, args.basis)
    args.out.mkdir(parents=True, exist_ok=False)
    write_csv(args.out / "registration_gate.csv", rows)
    (args.out / "registration_gate.json").write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": status, "fixtures": rows}, indent=2))
    raise SystemExit(0 if status["passed"] else 1)
