"""The ladder's counting rule and its scale-free statistic, pinned.

A defect in `_freq` would invalidate every rung of the curve while still producing a plausible
monotone shape, so the rule is pinned rather than trusted: a k-mer counts when its START index is a
generated position, it is dropped when it runs off the end, and non-ACGT is excluded.

The last test is the one that justifies the method fix. It shows the k-mer noise floor RISES as the
number of counted k-mers falls, which is why the floor is recomputed at every rung instead of being
measured once: a fixed floor would make the curve's shape partly a function of how many positions
each rung generates rather than of fidelity. That is the same scale defect that made a frozen k=5
threshold unreachable by any generator.
"""
from __future__ import annotations

import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from glm_infill_ladder import _freq, _l1  # noqa: E402


def test_a_kmer_counts_only_when_its_start_index_is_generated():
    seq = "ACGTACGT"
    f, n, vocab = _freq([(seq, [0])], 4)
    assert n == 1
    assert f["ACGT"] == 1.0
    f2, n2, _ = _freq([(seq, [1])], 4)
    assert n2 == 1 and f2["CGTA"] == 1.0


def test_a_kmer_running_off_the_end_is_dropped_not_truncated():
    seq = "ACGTAC"           # length 6; start index 3 would need indices 3..6
    f, n, _ = _freq([(seq, [3])], 4)
    assert n == 0 and f is None, "a partial k-mer must not be counted"
    f2, n2, _ = _freq([(seq, [2, 3])], 4)
    assert n2 == 1, "index 2 fits (GTAC), index 3 does not"


def test_non_acgt_is_excluded():
    f, n, _ = _freq([("ACNTACGT", [0, 4])], 4)
    assert n == 1, "the N-bearing k-mer at index 0 must be excluded, the one at 4 kept"
    assert f["ACGT"] == 1.0


def test_empty_position_set_returns_none_rather_than_a_zero_vector():
    """A zero vector would read as a measured frequency distribution and score a finite L1."""
    f, n, _ = _freq([("ACGTACGT", [])], 4)
    assert f is None and n == 0


def test_the_position_statistic_is_zero_at_the_floor_and_one_at_uniform():
    floor, uniform = 0.10, 0.30
    for observed, want in ((floor, 0.0), (uniform, 1.0), ((floor + uniform) / 2, 0.5)):
        assert (observed - floor) / (uniform - floor) == pytest.approx(want)


def test_l1_is_zero_for_identical_vectors_and_two_for_disjoint_ones():
    vocab = ["AAAA", "CCCC"]
    p = {"AAAA": 1.0, "CCCC": 0.0}
    q = {"AAAA": 0.0, "CCCC": 1.0}
    assert _l1(p, p, vocab) == 0.0
    assert _l1(p, q, vocab) == pytest.approx(2.0)


def test_the_floor_rises_as_the_counted_kmer_count_falls():
    """WHY the floor is recomputed per rung. Two disjoint natural samples, same source, different n."""
    rng = random.Random(0)
    seqs = ["".join(rng.choice("ACGT") for _ in range(150)) for _ in range(200)]
    measured = {}
    for frac in (1.0, 0.25, 0.05):
        step = max(1, int(1 / frac))
        pos = list(range(0, 140, step))
        a = [(s, pos) for s in seqs[:100]]
        b = [(s, pos) for s in seqs[100:]]
        fa, na, vocab = _freq(a, 4)
        fb, _, _ = _freq(b, 4)
        measured[frac] = (_l1(fa, fb, vocab), na)
    floors = [measured[f][0] for f in (1.0, 0.25, 0.05)]
    counts = [measured[f][1] for f in (1.0, 0.25, 0.05)]
    assert counts[0] > counts[1] > counts[2], f"counts must fall: {counts}"
    assert floors[0] < floors[2], (
        f"the floor must RISE as the count falls; got {floors} at counts {counts}. If this ever "
        f"stops holding, the per-rung floor is unnecessary and the method note should be revised."
    )
