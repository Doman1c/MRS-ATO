"""Common-reference registration using only the current observed window."""
from dataclasses import dataclass

import numpy as np

from simulation.realism import Observation

from .pairs import validate_pairs
from .reference import match_band


@dataclass(frozen=True)
class Registration:
    observed: Observation
    input_indices: np.ndarray
    frequency_hz: np.ndarray
    phase_rad: np.ndarray
    diagnostics: dict


def complex_median(fids):
    return np.median(fids.real, axis=0) + 1j * np.median(fids.imag, axis=0)


def wrap(phase):
    return np.angle(np.exp(1j * phase))


def transform(grid, hz, phase):
    return np.exp(-1j * (2 * np.pi * hz[:, None] * grid.time + phase[:, None]))


def match_shots(values, reference, time, dwell, nfft, limit):
    products = values * reference.conj()
    bins = np.fft.fftfreq(nfft, dwell)
    indices = np.argsort(bins)
    indices = indices[np.abs(bins[indices]) <= limit]
    magnitude = np.abs(np.fft.fft(products, nfft, axis=-1)[:, indices])
    maxima = np.argmax(magnitude, axis=1)
    row = np.arange(len(values))
    left = magnitude[row, np.maximum(maxima - 1, 0)]
    right = magnitude[row, np.minimum(maxima + 1, len(indices) - 1)]
    center = magnitude[row, maxima]
    curvature = 2 * (left - 2 * center + right)
    inside = (maxima > 0) & (maxima < len(indices) - 1) & (curvature != 0)
    fraction = np.divide(left - right, curvature, out=np.zeros(len(values)), where=inside)
    hz = bins[indices[maxima]] + np.clip(fraction, -.5, .5) / (nfft * dwell)
    edge = ~inside & ((maxima == 0) | (maxima == len(indices) - 1))
    if not np.any(reference):
        return np.zeros(len(values)), np.zeros(len(values)), np.ones(len(values), dtype=bool)
    phase = np.angle(np.sum(products * np.exp(-2j * np.pi * hz[:, None] * time), axis=1))
    return hz, phase, edge


def aligned_registration(observed, config):
    """Center each edit's within-state corrections and split the inter-edit gauge."""
    layout = validate_pairs(observed)
    indices = layout.indices
    grid = observed.grid
    fids = observed.fids[indices]
    count = len(fids)
    width = min(grid.points, config["within_points"])
    time = grid.time[:width]
    hz, phase = np.zeros(count), np.zeros(count)
    edge_fraction = 0.
    for edit in (0, 1):
        raw = fids[edit::2, :width]
        state_hz, state_phase = np.zeros(len(raw)), np.zeros(len(raw))
        for _ in range(config["within_iterations"]):
            short = raw * np.exp(-1j * (2 * np.pi * state_hz[:, None] * time + state_phase[:, None]))
            delta_hz, delta_phase, edge = match_shots(short, complex_median(short), time, grid.dwell_s,
                                                     config["within_fft"], config["within_search_hz"])
            edge_fraction = max(edge_fraction, float(np.mean(edge)))
            state_hz += delta_hz
            state_phase = wrap(state_phase + delta_phase)
            state_hz -= np.median(state_hz)
            origin = np.angle(np.mean(np.exp(1j * state_phase)))
            state_phase = wrap(state_phase - origin - np.median(wrap(state_phase - origin)))
        hz[edit::2], phase[edit::2] = state_hz, state_phase
    within = fids * transform(grid, hz, phase)
    off, on = (complex_median(within[edit::2]) for edit in (0, 1))
    limit = config["relative_search_hz"]
    relative_hz, relative_phase, coherence = match_band(off, on, grid, config["band_ppm"], limit)
    usable = coherence >= config["minimum_coherence"] and abs(relative_hz) < limit and edge_fraction <= .25
    # A deadband accommodates small genuine edit differences in the shared band.
    applied_hz = relative_hz if usable and abs(relative_hz) > config["relative_hz_deadband"] else 0.
    applied_phase = relative_phase if usable and abs(relative_phase) > config["relative_phase_deadband_rad"] else 0.
    sign = np.tile([-.5, .5], len(layout.ids))
    hz += sign * applied_hz
    phase = wrap(phase + sign * applied_phase)
    aligned = fids * transform(grid, hz, phase)
    edit = observed.edit[indices]
    pair = observed.pair_index[indices]
    for array in (aligned, edit, pair, indices, hz, phase):
        array.setflags(write=False)
    diag = {"relative_hz_estimated": relative_hz, "relative_phase_rad_estimated": relative_phase,
            "relative_hz_applied": applied_hz, "relative_phase_rad_applied": applied_phase,
            "reference_coherence": coherence, "reference_usable": usable, "within_search_edge_fraction": edge_fraction,
            "incomplete_pairs": layout.incomplete, "nonfinite_pairs": layout.nonfinite}
    return Registration(Observation(aligned, edit, pair, grid), indices, hz, phase, diag)
