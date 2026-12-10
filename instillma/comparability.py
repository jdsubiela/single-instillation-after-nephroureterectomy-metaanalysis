"""Comparability of trials across baseline characteristics.

Each characteristic is rescaled to 0-1 across the trials that report it (min-max). A trial's
atypicality is the mean absolute deviation of its rescaled values from the cross-trial median,
averaged over the characteristics it reports. Higher values indicate a trial that departs more
from the others.
"""
import numpy as np


def atypicality(characteristics, n_trials):
    rows = [vals for vals in characteristics.values() if any(x is not None for x in vals)]
    m = np.array([[np.nan if x is None else x for x in vals] for vals in rows], float)
    scaled = np.full_like(m, np.nan)
    for r in range(m.shape[0]):
        ok = np.isfinite(m[r])
        lo, hi = np.min(m[r, ok]), np.max(m[r, ok])
        scaled[r, ok] = 0.5 if hi == lo else (m[r, ok] - lo) / (hi - lo)
    med = np.nanmedian(scaled, axis=1, keepdims=True)
    score = np.nanmean(np.abs(scaled - med), axis=0)
    assert len(score) == n_trials
    return [float(x) for x in score]


def ranges(characteristics):
    out = {}
    for key, vals in characteristics.items():
        present = [x for x in vals if x is not None]
        out[key] = {"reported_by": len(present),
                    "min": min(present) if present else None,
                    "max": max(present) if present else None}
    return out
