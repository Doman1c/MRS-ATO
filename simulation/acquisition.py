"""Coil-combined edited transients, with explicit axes and immutable truth."""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from .artifacts import perturbations
from .fid import band_projection
from .noise import complex_noise


def immutable(array):
    array.setflags(write=False)
    return array


@dataclass(frozen=True)
class Acquisition:
    fids: np.ndarray  # [acquisition_order, time]
    ideal_edit_fids: np.ndarray  # [OFF, ON; time], before shot-specific perturbation
    time_s: np.ndarray
    ppm: np.ndarray
    edit_states: np.ndarray
    acquisition_order: np.ndarray
    coefficients: MappingProxyType
    gaba_model_projection: float
    frequency_hz: np.ndarray
    phase_rad: np.ndarray
    gain: np.ndarray
    periodic_amplitude: np.ndarray
    artifact_labels: tuple
    config: object
    basis_metadata: MappingProxyType

    def mean_fid(self, state, na):
        if type(na) is not int or not 2<=na<=len(self.edit_states) or na%2:
            raise ValueError("An edited prefix must have a valid even transient count.")
        if state == "DIFF":
            return self.mean_fid("ON",na)-self.mean_fid("OFF",na)
        if state not in {"ON","OFF"}:
            raise ValueError(f"Unknown edit state {state}.")
        return self.fids[:na][self.edit_states[:na]==state].mean(axis=0)


def acquire(basis, coefficients, config):
    if config.grid != basis.grid or set(coefficients) != set(basis.names):
        raise ValueError("The acquisition requires a matching grid and a coefficient per basis component.")
    amplitudes = np.array([coefficients[name] for name in basis.names], dtype=float)
    if not np.all(np.isfinite(amplitudes)) or np.any(amplitudes<0):
        raise ValueError("Coefficients must be nonnegative and finite.")
    a, grid = config.artifact, config.grid
    components = basis.fid.copy()
    amplitudes[-1] *= a.mm_amplitude_scale
    width = (12+a.mm_broadening_hz)**2-12**2
    components[:,-1] *= np.exp(-width*(np.pi*grid.time)**2/(4*np.log(2)))
    components *= np.exp(-np.pi*a.linewidth_extra_hz*grid.time)
    ideal = np.einsum("ect,c->et", components, amplitudes)
    targeted = components[1,-2:]-components[0,-2:]
    model_projection = band_projection(amplitudes[-2:] @ targeted,basis.design("DIFF")[-2],grid)
    states = np.tile(["OFF","ON"],config.transients//2)
    rngs = [np.random.default_rng(s) for s in np.random.SeedSequence(config.seed).spawn(4)]
    hz,phi,gain,additive,labels,periodic = perturbations(config,states,rngs[:3])
    phase_factor = np.exp(1j*(2*np.pi*hz[:,None]*grid.time+phi[:,None]))
    noisy = gain[:,None]*phase_factor*ideal[(states=="ON").astype(int)]
    noisy += additive+complex_noise(rngs[3],noisy.shape,config.noise.sigma,config.noise.rho)
    truth = MappingProxyType(dict(zip(basis.names, map(float,amplitudes))))
    return Acquisition(immutable(noisy),immutable(ideal),immutable(grid.time),immutable(grid.ppm),immutable(states),
                       immutable(np.arange(config.transients)),truth,model_projection,immutable(hz),immutable(phi),
                       immutable(gain),immutable(periodic),labels,config,basis.metadata)
