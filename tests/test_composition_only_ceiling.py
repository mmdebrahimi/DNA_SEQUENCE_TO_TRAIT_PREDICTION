"""Tests for the composition-only ceiling probe.

The load-bearing one is test_ceiling_is_read_from_the_key_the_reconcile_dict_ACTUALLY_carries:
the first run read a key that does not exist, so the ladder's first branch could never fire.
"""
from __future__ import annotations

import io
import random
from pathlib import Path

import pytest

from scripts.composition_only_ceiling import (
    ELEMENT_NT, N_DRAWS, PER_BAND, REAL_GC_BY_BAND, draw, iid_sequence,
)
from scripts.score_generated_design_bar import N_BINS

SRC = Path(__file__).resolve().parents[1] / "scripts" / "composition_only_ceiling.py"


def _gc(s: str) -> float:
    return sum(c in "GC" for c in s) / len(s)


@pytest.mark.parametrize("target", [0.30, 0.50, 0.5666, 0.70])
def test_iid_sequence_hits_its_target_gc(target):
    rng = random.Random(7)
    pooled = "".join(iid_sequence(rng, target, 200) for _ in range(60))
    assert abs(_gc(pooled) - target) < 0.01


def test_iid_sequence_uses_only_the_four_bases_and_the_right_length():
    s = iid_sequence(random.Random(1), 0.5, ELEMENT_NT)
    assert len(s) == ELEMENT_NT
    assert set(s) <= set("ACGT")


def test_draw_returns_every_band_at_the_declared_count():
    d = draw(random.Random(3), REAL_GC_BY_BAND)
    assert sorted(d) == list(range(N_BINS))
    assert all(len(v) == PER_BAND for v in d.values())


def test_draw_reproduces_the_per_band_gradient_it_was_given():
    """Non-vacuity: the arm must actually carry the gradient, else it tests nothing."""
    d = draw(random.Random(5), REAL_GC_BY_BAND)
    got = [sum(_gc(s) for s in d[q]) / PER_BAND for q in range(N_BINS)]
    assert got[-1] - got[0] > 0.04, "the matched arm lost the gradient it was handed"
    for q in range(N_BINS):
        assert abs(got[q] - REAL_GC_BY_BAND[q]) < 0.01


def test_a_flat_gc_draw_carries_no_gradient():
    flat = tuple([0.52] * N_BINS)
    d = draw(random.Random(5), flat)
    got = [sum(_gc(s) for s in d[q]) / PER_BAND for q in range(N_BINS)]
    assert abs(got[-1] - got[0]) < 0.01


def test_ceiling_is_read_from_the_key_the_reconcile_dict_ACTUALLY_carries():
    """REGRESSION. reconcile carries 'committed'; it has no 'committed_ceiling'/'ceiling' key.

    Reading an absent key made ceiling None, so COMPOSITION_IS_NEARLY_ALL_OF_IT could never fire
    and the pre-registration silently covered one outcome fewer than it claimed.
    """
    src = io.open(SRC, encoding="utf-8").read()
    assert 'reconcile.get("committed")' in src
    assert 'reconcile.get("committed_ceiling")' not in src.split("# The key is")[-1]


def test_the_draw_count_matches_the_arms_it_is_compared_against():
    """Run A and the control were each measured at 8 draws; a different n is not a comparison."""
    assert N_DRAWS == 8


def test_every_preregistered_verdict_appears_in_the_module_docstring():
    import scripts.composition_only_ceiling as mod
    doc = mod.__doc__ or ""
    for v in ("COMPOSITION_IS_NEARLY_ALL_OF_IT", "GENERATOR_IS_AT_ITS_COMPOSITION_CEILING",
              "GENERATOR_IS_BELOW_ITS_OWN_COMPOSITION", "COMPOSITION_BUYS_NOTHING"):
        assert v in doc
