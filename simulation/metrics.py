"""Metrics for independent repeated acquisitions and known simulated truth."""
import numpy as np


def errors(estimate, truth):
    if estimate is None:
        return dict(signed_error=None, absolute_error=None, relative_error=None)
    delta = float(estimate-truth)
    return dict(signed_error=delta, absolute_error=abs(delta), relative_error=delta/abs(truth) if truth else None)


def aggregate(estimates, truth):
    valid = np.array([float(x) for x in estimates if x is not None and np.isfinite(x)])
    delta = valid-truth
    return dict(n=len(valid), bias=float(delta.mean()) if len(valid) else None,
                variance=float(valid.var(ddof=1)) if len(valid)>1 else None,
                empirical_sd=float(valid.std(ddof=1)) if len(valid)>1 else None,
                rmse=float(np.sqrt(np.mean(delta**2))) if len(valid) else None)


def spectral_fidelity(observed, truth):
    denominator = np.linalg.norm(truth)
    return float(np.linalg.norm(observed-truth)/denominator) if denominator else None


def phase_error(estimate_rad, truth_rad):
    return np.angle(np.exp(1j*(np.asarray(estimate_rad)-np.asarray(truth_rad))))


def offset_errors(estimated_hz, truth_hz, estimated_rad, truth_rad):
    return np.asarray(estimated_hz)-np.asarray(truth_hz), phase_error(estimated_rad,truth_rad)


def native_absolute_sd(amplitude, pct_sd):
    if amplitude is None or not amplitude or pct_sd is None or not 0 <= pct_sd < 999:
        return None
    return abs(amplitude)*pct_sd/100
