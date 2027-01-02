"""Tests for the Markov-order curve.

The load-bearing one is test_the_sampler_LEARNS_CONTEXT_which_is_the_whole_premise: if the
resampler did not actually learn order-k structure, every rung of the curve would be measuring
nothing and the result would read as a finding about the judge.
"""
from __future__ import annotations

import random

from scripts.markov_order_recovers_the_ceiling import (
    BASES, CEILING_FRACTION, K0_EXPECTED, K0_TOL, ORDERS, PER_BAND, fit_markov, sample_markov,
)


def _planted_corpus(n=200, pairs=100):
    """Every A is followed by T. Order 1 can represent that rule; order 0 cannot."""
    return ["".join(random.Random(i).choice(["AT", "GC", "CC", "GG"]) for _ in range(pairs))
            for i in range(n)]


def _violation_rate(seqs):
    viol = sum(s[i] == "A" and s[i + 1] != "T" for s in seqs for i in range(len(s) - 1))
    tot = sum(s[i] == "A" for s in seqs for i in range(len(s) - 1))
    return viol / max(tot, 1)


def _draw(corpus, k, n=200, length=200, seed=1):
    trans, starts = fit_markov(corpus, k)
    rng, cums = random.Random(seed), {}
    return [sample_markov(trans, starts, cums, k, length, rng) for _ in range(n)]


def test_the_sampler_LEARNS_CONTEXT_which_is_the_whole_premise():
    corpus = _planted_corpus()
    assert _violation_rate(_draw(corpus, 1)) < 0.02, "order 1 failed to learn a planted rule"
    assert _violation_rate(_draw(corpus, 0)) > 0.50, "order 0 reproduced a rule it cannot represent"


def test_sampled_sequences_have_the_requested_length_and_alphabet():
    for k in ORDERS:
        for s in _draw(_planted_corpus(n=40), k, n=5, length=200):
            assert len(s) == 200
            assert set(s) <= set(BASES)


def test_a_single_letter_corpus_can_only_produce_that_letter():
    """Edge case: a degenerate corpus must not emit letters it never saw (beyond smoothing)."""
    out = _draw(["A" * 200] * 50, 1, n=20, length=200)
    frac_a = sum(c == "A" for s in out for c in s) / (20 * 200)
    assert frac_a > 0.99


def test_order_5_is_the_endpoint_because_the_judge_reads_6mers():
    assert max(ORDERS) == 5
    assert 0 in ORDERS


def test_the_k0_sanity_range_matches_the_arms_actually_measured():
    """K0_EXPECTED must be the independent-bases and shuffle arms, not invented numbers."""
    assert K0_EXPECTED == (0.0276, 0.0391)
    assert 0 < K0_TOL < 0.05
    assert 0.5 < CEILING_FRACTION < 1.0


def test_per_band_is_large_enough_to_resolve_the_curve():
    """rho noise at this n must be well under the gap between adjacent rungs (~0.02 smallest)."""
    assert PER_BAND >= 500
