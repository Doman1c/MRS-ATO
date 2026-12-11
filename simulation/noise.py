"""Circular complex white noise and stationary within-FID AR(1) noise."""
import numpy as np
from scipy.signal import lfilter


def complex_noise(rng, shape, sigma, rho=0.0):
    white = (rng.standard_normal(shape) + 1j*rng.standard_normal(shape))*(sigma/np.sqrt(2))
    if rho:
        white[...,1:] *= np.sqrt(1-rho*rho)
        return lfilter([1.0], [1.0,-rho], white, axis=-1)
    return white
