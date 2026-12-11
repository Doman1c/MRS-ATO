"""Small deterministic fixtures, separate from the held-out simulation design."""

import numpy as np

from simulation.benchmark_3b import edit_average
from simulation.benchmark_preprocess import correction, estimate_registration
from simulation.fid import band_projection
from simulation.realism import Observation


def noiseless_scan(basis, coefficients, pairs=16):
    edit = np.tile([0, 1], pairs)
    pair = np.repeat(np.arange(pairs), 2)
    fids = np.asarray(coefficients) @ basis.fid
    return Observation(fids[edit], edit, pair, basis.grid)


def old_registration_failure(basis, coefficients):
    scan = noiseless_scan(basis, coefficients)
    hz, phi = estimate_registration(scan)
    diff = edit_average(scan.fids)
    after = edit_average(correction(scan, hz, phi).fids)
    gaba = basis.design("DIFF")[-2]
    return {"relative_diff_l2": float(np.linalg.norm(after - diff) / np.linalg.norm(diff)),
            "off_phase_rad": float(phi[0]), "on_phase_rad": float(phi[1]),
            "projection_truth": band_projection(diff, gaba, basis.grid),
            "projection_after_old": band_projection(after, gaba, basis.grid)}


def periodic_fpc_fixture():
    k, p = 16, 8
    t = np.arange(4096) / 4000
    classes = np.arange(k) % p
    template = np.exp((-np.pi * 25 + 2j * np.pi * 210) * t)
    stationary = np.exp(2j * np.pi * classes[:, None] / p) * template
    hz = np.r_[np.zeros(p), np.linspace(0, 4, p)]
    phi = np.r_[np.zeros(p), np.linspace(0, .4, p)]
    modulation = np.exp(1j * (2 * np.pi * hz[:, None] * t + phi[:, None]))
    equal = np.full(k, 1 / k)
    class_mass = np.bincount(classes, weights=equal)
    scale = np.linalg.norm(template)
    results = []
    for name, first_mass in (("W1", .8), ("W2", .2)):
        weights = np.repeat([first_mass / p, (1 - first_mass) / p], p)
        residual = np.max(np.abs(np.bincount(classes, weights=weights) - class_mass))
        for domain, artifact in (("stationary", stationary), ("receiver_fixed", stationary / modulation),
                                 ("co_modulated", modulation * stationary / modulation)):
            d_equal, d_weighted = equal @ artifact, weights @ artifact
            results.append(dict(domain=domain, weights=name, class_mass_residual=float(residual),
                                ess=float(1 / np.dot(weights, weights)),
                                residual_equal=float(np.linalg.norm(d_equal) / scale),
                                residual_weighted=float(np.linalg.norm(d_weighted) / scale),
                                residual_added=float(np.linalg.norm(d_weighted - d_equal) / scale)))
    return results
