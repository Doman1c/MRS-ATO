"""Shared pair weighting, conditional class-mass projection and ESS guard."""
from dataclasses import dataclass

import numpy as np

from .registration import complex_median


@dataclass(frozen=True)
class WeightedPairs:
    weights: np.ndarray
    diagnostics: dict


def quality_scores(observed, points):
    values = observed.fids[:, :points]
    per_state = np.stack([complex_median(values[edit::2]) for edit in (0, 1)])
    residuals = values - per_state[np.arange(len(values)) % 2]
    return np.sqrt(np.mean(np.abs(residuals.reshape(-1, 2, values.shape[-1])) ** 2, axis=(1, 2)))


def simplex(values, mass):
    """Euclidean projection onto a nonnegative simplex of known positive mass."""
    descending = np.sort(values)[::-1]
    offset = (np.cumsum(descending) - mass) / np.arange(1, len(values) + 1)
    cutoff = offset[np.flatnonzero(descending > offset)[-1]]
    return np.maximum(values - cutoff, 0.)


def support(pair_ids, candidates, minimum):
    checked = {}
    for option in sorted(candidates, reverse=True):
        classes = pair_ids % option
        counts = np.bincount(classes, minlength=option)
        checked[option] = int(counts.min())
        if checked[option] >= minimum:
            return option, classes, counts, checked
    return None, None, None, checked


def guard(weights, fraction):
    if not 0 < fraction <= 1:
        raise ValueError("ESS guard fraction must be in (0, 1].")
    size = len(weights)
    equal_mass = 1 / size
    difference = np.dot(weights, weights) - equal_mass
    threshold = (1 / fraction - 1) / size
    shrink = 0. if difference <= threshold else float(np.clip(1 - np.sqrt(threshold / difference), 0, 1))
    return (1 - shrink) * weights + shrink * equal_mass, shrink


def valid_weights(weights, k, tolerance):
    return bool(weights.shape == (k,) and np.isfinite(weights).all() and np.min(weights) >= 0
                and abs(weights.sum() - 1.) <= tolerance)


def choose_weights(method, pair_ids, scores, reference_usable, config):
    if method not in ("B3-new", "A1", "A3", "A4", "PCARA"):
        raise ValueError(f"Unknown method {method}.")
    k = len(pair_ids)
    if not k or np.any(np.diff(pair_ids) <= 0):
        raise ValueError("Weighting expects sorted unique original IDs for complete pairs.")
    equal = np.full(k, 1 / k)
    selected = equal
    period, counts, classes = None, None, None
    checked, shrink = {}, 0.
    status = "equal" if method == "B3-new" else "unconstrained"
    fallback = ""
    tolerance = config["mass_tolerance"]
    if method != "B3-new":
        if not reference_usable:
            fallback = "reference_unsupported"
        elif (scores.shape != (k,) or not np.isfinite(scores).all() or np.any(scores < 0)
              or (np.median(scores) == 0 and np.any(scores > 0))):
            fallback = "quality_unavailable"
        else:
            typical = np.median(scores)
            z = scores / typical if typical > 0 else np.zeros(k)
            if method == "A1":
                raw = np.reciprocal(np.maximum(z, config["mse_relative_floor"])) ** 2
            else:
                cutoff = config["huber_cutoff"]
                raw = cutoff / np.maximum(z, cutoff)
            if np.isfinite(raw).all() and raw.sum() > 0:
                selected = raw / raw.sum()
            else:
                fallback = "quality_weights_unavailable"
            if method in ("A4", "PCARA") and not fallback:
                period, classes, counts, checked = support(pair_ids, config["candidate_period_pairs"],
                                                           config["minimum_class_count"])
                if period is None:
                    fallback = "insufficient_period_support_use_a3"
                else:
                    for class_id, count in enumerate(counts):
                        use = classes == class_id
                        selected[use] = simplex(selected[use], count / k)
                    status = "constrained"
                    if method == "PCARA":
                        selected, shrink = guard(selected, config["ess_minimum_pair_fraction"])
    if not valid_weights(selected, k, tolerance):
        fallback, selected, period = "invalid_weights", equal, None
        shrink = 0.
    if fallback:
        status = "fallback_a3" if fallback == "insufficient_period_support_use_a3" else "fallback_equal"
    mass_error = None
    if period is not None:
        mass_error = float(np.max(np.abs(np.bincount(classes, weights=selected, minlength=period) - counts / k)))
        if mass_error > tolerance:
            selected, period, shrink = equal, None, 0.
            status, fallback = "fallback_equal", "class_mass_validation_failed"
    selected.setflags(write=False)
    diag = {"weight_status": status, "fallback_reason": fallback, "pair_count": k, "period_pairs": period,
            "constraint_rank": period, "free_weights": k - period if period else None,
            "tested_min_counts": checked, "class_counts": counts.tolist() if period else None,
            "class_mass_max_abs_error": mass_error, "shrinkage_lambda": shrink,
            "kish_pair_ess": float(1 / np.dot(selected, selected)), "max_weight": float(np.max(selected))}
    return WeightedPairs(selected, diag)


def pair_average(observed, weights):
    """The same normalized pair weight appears once in each edit state."""
    off = weights @ observed.fids[::2]
    on = weights @ observed.fids[1::2]
    return off, on, on - off
