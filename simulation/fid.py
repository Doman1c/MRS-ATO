"""Time and spectral conventions for FID-A-compatible complex signals."""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Grid:
    points: int = 4096
    dwell_s: float = 0.00025
    hz_per_ppm: float = 123.20165874
    reference_ppm: float = 3.0
    te_ms: float = 68.0

    @property
    def time(self):
        return np.arange(self.points) * self.dwell_s

    @property
    def ppm(self):
        # Exact FFT-bin centers. Osprey's plotting coordinates add half a bin.
        return self.reference_ppm + np.fft.fftshift(np.fft.fftfreq(self.points, self.dwell_s)) / self.hz_per_ppm


def spectrum(fid):
    return np.fft.fftshift(np.fft.fft(fid, axis=-1), axes=-1)


def inverse(spec):
    return np.fft.ifft(np.fft.ifftshift(spec, axes=-1), axis=-1)


def peak(grid, ppm, linewidth_hz, gaussian=False):
    t = grid.time
    exponent = -np.square(np.pi * linewidth_hz * t)/(4*np.log(2)) if gaussian else -np.pi * linewidth_hz*t
    return np.exp(exponent + 2j*np.pi*(ppm-grid.reference_ppm)*grid.hz_per_ppm*t)


def lcmodel_fid(fid, grid):
    shift = 4.68 - grid.reference_ppm
    return (fid*np.exp(-2j*np.pi*shift*grid.hz_per_ppm*grid.time)).conj()


def band_projection(signal, reference, grid):
    mask = (grid.ppm >= 2.8) & (grid.ppm <= 3.2)
    b = spectrum(reference)[mask]
    denom = np.vdot(b, b).real
    if denom <= 0:
        raise ValueError("The GABA band reference is zero.")
    return float(np.vdot(b, spectrum(signal)[mask]).real/denom)
