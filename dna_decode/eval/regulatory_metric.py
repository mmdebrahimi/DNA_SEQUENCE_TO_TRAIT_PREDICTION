"""Continuous regulatory-association metric with locus de-confounding."""
from __future__ import annotations

import numpy as np

from dna_decode.deconfound.deconfound import (
    group_centered_association,
    group_centered_spearman,
    permutation_null,
)


MIN_LOCUS_N = 30


def _as_arrays(signal, predicted, loci):
    y = np.asarray(signal, dtype=float)
    x = np.asarray(predicted, dtype=float)
    g = np.asarray(loci)
    if y.ndim != 1 or x.ndim != 1 or g.ndim != 1:
        raise ValueError("signal, predicted, and loci must be one-dimensional")
    if not (len(y) == len(x) == len(g)):
        raise ValueError("signal, predicted, and loci must have equal lengths")
    return y, x, g


def regulatory_association(
    signal,
    predicted,
    loci,
    *,
    min_n: int = MIN_LOCUS_N,
    permutation_draws: int = 200,
) -> dict:
    """Return pooled and within-locus Spearman plus a within-locus permutation null.

    The conditioned statistic is the primary measurement.  Pooled Spearman is retained
    because it is decision-relevant evidence of a locus-main-effect confound, but it is
    explicitly labelled inflated and can never become the primary headline.
    """
    y, x, g = _as_arrays(signal, predicted, loci)
    usable = ~np.isnan(y) & ~np.isnan(x)
    y, x, g = y[usable], x[usable], g[usable]

    group_counts = {str(v): int(np.sum(g == v)) for v in np.unique(g)}
    below = {k: n for k, n in group_counts.items() if n < min_n}
    if below:
        return {
            "status": "UNSCORABLE_GROUP_FLOOR",
            "primary": None,
            "pooled": None,
            "within_locus": None,
            "n_used": int(len(y)),
            "n_loci": len(group_counts),
            "n_loci_below_min": len(below),
            "min_n": int(min_n),
            "below_min": below,
            "permutation_null": None,
        }

    pooled, within, n_used = group_centered_association(y, x, g)
    _, _, x_resid = group_centered_spearman(y, x, g)
    null = permutation_null(y, x_resid, g, n=permutation_draws)

    return {
        "status": "SCORED",
        "primary": "within_locus",
        "pooled": float(pooled),
        "within_locus": float(within),
        "n_used": int(n_used),
        "n_loci": len(group_counts),
        "n_loci_below_min": 0,
        "min_n": int(min_n),
        "below_min": {},
        "permutation_null": null,
    }


def mean_profile_predictor(signal, loci):
    """Predict every row by the mean signal of its own locus."""
    y, g = np.asarray(signal, dtype=float), np.asarray(loci)
    if y.ndim != 1 or g.ndim != 1 or len(y) != len(g):
        raise ValueError("signal and loci must be one-dimensional and equal length")
    out = np.full(len(y), np.nan, dtype=float)
    for locus in np.unique(g):
        idx = g == locus
        vals = y[idx]
        if np.any(~np.isnan(vals)):
            out[idx] = np.nanmean(vals)
    return out
