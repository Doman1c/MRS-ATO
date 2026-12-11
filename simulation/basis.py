"""Verified local metabolite FIDs and independently generated analytical fixtures."""
import hashlib
from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType

import numpy as np
from scipy.io import loadmat

from .fid import Grid, band_projection, peak

OSPREY_SHA256 = "db832ccc2e088b5f130017accaa8fbf7d97a507d6ec9a3da8d26f7a4d32a6c80"
METABOLITES = ("Cr", "PCr", "NAA", "NAAG", "Glu", "Gln", "GABA")
COMPONENTS = (*METABOLITES, "MM30")


@dataclass(frozen=True)
class Basis:
    grid: Grid
    names: tuple
    fid: np.ndarray  # [edit state (OFF, ON), component, time]
    metadata: MappingProxyType

    def design(self, state):
        if state == "OFF":
            return self.fid[0]
        if state == "ON":
            return self.fid[1]
        if state == "DIFF":
            return self.fid[1] - self.fid[0]
        raise ValueError(f"Unknown edit state {state}.")


def analytical_basis(grid):
    lines = ((3.03, 0.97), (3.92, 0.90), (2.01, 0.80), (2.04, 0.82),
             (2.35, 1.28), (2.45, 1.38), (3.02, 0.76))
    off = []
    on = []
    for i, (ppm, partner) in enumerate(lines):
        base = 0.001*(peak(grid, ppm, 3)+0.22*peak(grid, partner, 5))
        edit = (-.15 if i in (2,3) else .55 if i in (4,5,6) else .02)
        off.append(base)
        on.append(base+0.001*edit*peak(grid, ppm, 4))
    stack = np.array([off, on])
    return with_mm(grid, stack, {"mode": "analytical", "source": "deterministic Lorentzian fixture"})


def osprey_basis(path, grid):
    path = Path(path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != OSPREY_SHA256:
        raise ValueError("Source is outside the verified Osprey TE68 basis release.")
    source = loadmat(path, simplify_cells=True)["BASIS"]
    if (source["fids"].shape != (8192, 37, 4) or not 1 <= grid.points <= 8192
            or not np.allclose([source["dwelltime"], source["Bo"]*42.577, source["te"], source["centerFreq"]],
                               [grid.dwell_s, grid.hz_per_ppm, grid.te_ms, grid.reference_ppm], rtol=1e-10)):
        raise ValueError("Grid is incompatible with the verified Osprey basis.")
    idx = [list(source["name"]).index(n) for n in METABOLITES]
    fids = source["fids"][:, idx, :]
    if not np.allclose(fids[:,:,1]-fids[:,:,0], fids[:,:,2], atol=1e-16, rtol=1e-10):
        raise ValueError("Stored difference does not satisfy the metabolite edit convention.")
    stack = fids[:grid.points,:,:2].transpose(2, 1, 0)
    return with_mm(grid, stack, {"mode": "osprey_metabolites_with_surrogate_mm", "sha256": digest,
                                 "source_points": 8192, "source_common_scale": source["scale"]})


def with_mm(grid, stack, info):
    gaba = stack[1,-1] - stack[0,-1]
    mm = peak(grid, 3.0, 12.0, gaussian=True)
    real = band_projection(mm, gaba, grid)
    imag = band_projection(1j*mm, gaba, grid)
    mm = mm * complex(real, imag) / (real*real + imag*imag)
    assert np.isclose(band_projection(mm, gaba, grid), 1)
    values = np.concatenate((stack, np.array([np.zeros_like(mm), mm])[:,None,:]), axis=1)
    values.setflags(write=False)
    return Basis(grid, COMPONENTS, values, MappingProxyType(info | {
        "mm30": "analytical Gaussian 3.0 ppm, 12 Hz, OFF=0, normalized by fixed GABA projection",
        "coefficients": "shared native metabolite basis scale, arbitrary signal units", "axis_order": ["edit_state", "component", "time"]}))
