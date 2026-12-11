"""Tapered-band complex matching for the observable ON/OFF reference."""

import numpy as np
from scipy.optimize import minimize_scalar

from simulation.fid import spectrum


def band_taper(grid, band):
    lo, hi = band
    if not np.isfinite(band).all() or not lo < hi:
        raise ValueError("Reference-band bounds must be finite and ascending.")
    ppm = grid.ppm
    mask = (ppm > lo) & (ppm < hi)
    if np.count_nonzero(mask) < 5:
        raise ValueError("Reference band requires at least five FFT bins.")
    return mask, np.sin(np.pi * (ppm[mask] - lo) / (hi - lo))


def match_band(off, on, grid, band, limit):
    """Estimate the relative ON shift, phase and phase-invariant coherence."""
    mask, taper = band_taper(grid, band)
    target = spectrum(off)[mask] * taper
    norm = np.linalg.norm(target)

    def score(hz):
        moved = spectrum(on * np.exp(-2j * np.pi * hz * grid.time))[mask] * taper
        denom = norm * np.linalg.norm(moved)
        return np.vdot(target, moved) / denom if denom > 0 else 0j

    candidates = np.linspace(-limit, limit, 9)
    index = int(np.argmax([abs(score(x)) for x in candidates]))
    if index in (0, len(candidates) - 1):
        estimate = candidates[index]
    else:
        bounds = (candidates[index - 1], candidates[index + 1])
        estimate = minimize_scalar(lambda x: -abs(score(x)), method="bounded", bounds=bounds,
                                   options={"xatol": 1e-5}).x
    inner = score(estimate)
    return float(estimate), float(np.angle(inner)), float(abs(inner))
