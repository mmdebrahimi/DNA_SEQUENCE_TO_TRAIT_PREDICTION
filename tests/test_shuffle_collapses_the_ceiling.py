"""Tests for the within-sequence shuffle control."""
from __future__ import annotations

import random
from collections import Counter

from scripts.shuffle_collapses_the_ceiling import (
    CARRIES_FRACTION, COLLAPSE_BELOW, N_SHUFFLE_SEEDS, shuffled,
)


def test_shuffle_preserves_composition_EXACTLY_not_approximately():
    """The whole argument rests on this: it is a permutation, never a resample."""
    rng = random.Random(1)
    for s in ["ACGTACGTAC", "AAAAGGGGCC", "A" * 50 + "T" * 150]:
        out = shuffled(s, rng)
        assert Counter(out) == Counter(s)
        assert len(out) == len(s)


def test_shuffle_actually_destroys_order_on_a_sequence_that_has_order():
    """Non-vacuity: a shuffle that returned its input would make the control meaningless."""
    rng = random.Random(2)
    s = "A" * 100 + "G" * 100
    assert shuffled(s, rng) != s


def test_shuffle_cannot_change_gc_content():
    rng = random.Random(3)
    s = "".join(random.Random(9).choices("ACGT", k=200))
    gc = lambda x: sum(c in "GC" for c in x)
    assert gc(shuffled(s, rng)) == gc(s)


def test_a_homopolymer_is_its_own_only_permutation():
    """Edge case: the control is vacuous on a sequence with one letter, by construction."""
    assert shuffled("A" * 30, random.Random(4)) == "A" * 30


def test_thresholds_are_ordered_so_the_ladder_cannot_be_ambiguous():
    """COLLAPSE_BELOW must sit under CARRIES_FRACTION x any plausible ceiling (~0.49)."""
    assert COLLAPSE_BELOW < CARRIES_FRACTION * 0.49
    assert N_SHUFFLE_SEEDS >= 3
