"""Validate original acquisition pair IDs without renumbering them."""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class PairLayout:
    ids: np.ndarray
    off: np.ndarray
    on: np.ndarray
    incomplete: tuple
    nonfinite: tuple

    @property
    def indices(self):
        return np.stack([self.off, self.on], axis=1).ravel()


def validate_pairs(observed):
    fids, edit, pair = observed.fids, observed.edit, observed.pair_index
    if (fids.ndim != 2 or fids.shape != (len(edit), observed.grid.points) or not np.iscomplexobj(fids)
            or edit.shape != pair.shape or edit.ndim != 1 or not np.isin(edit, [0, 1]).all()
            or not np.issubdtype(pair.dtype, np.integer) or np.any(pair < 0)):
        raise ValueError("Malformed complex FID or edit/pair axes.")
    ids, inverse = np.unique(pair, return_inverse=True)
    counts = np.zeros((len(ids), 2), dtype=int)
    np.add.at(counts, (inverse, edit.astype(int)), 1)
    if np.any(counts > 1):
        raise ValueError("Duplicate edit state for an original pair ID.")
    indices = np.full((len(ids), 2), -1, dtype=int)
    indices[inverse, edit.astype(int)] = np.arange(len(edit))
    missing = np.any(indices < 0, axis=1)
    finite = np.isfinite(fids).all(axis=1)
    invalid = ~missing & ~np.all(finite[indices], axis=1) if len(finite) else missing
    valid = ~missing & ~invalid
    if not valid.any():
        raise ValueError("Window contains no complete finite ON/OFF pair.")
    return PairLayout(ids[valid], indices[valid, 0], indices[valid, 1],
                      tuple(ids[missing].tolist()), tuple(ids[invalid].tolist()))
