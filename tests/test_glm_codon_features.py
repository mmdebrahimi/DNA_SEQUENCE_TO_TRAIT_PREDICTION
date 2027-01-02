"""The frame-sensitive discriminator feature.

The point of these tests is NON-VACUITY of the frame control: `codon` must separate a real CDS set
from a one-base-rotated one, and `kmer` must NOT. If `kmer` separated them the control would be
measuring composition; if `codon` did not, the CDS arm could not detect frame at all.
"""
from __future__ import annotations

import random

import pytest

from dna_decode.glm.falsifier import codon_features, kmer_features, build_features


def _cds_like(n: int, ncod: int, seed: int) -> list[str]:
    """Sequences with STRONG in-frame codon bias: a small preferred codon set, in frame."""
    rng = random.Random(seed)
    preferred = ["ATG", "AAA", "GAA", "CTG", "GTT", "TAA"]
    return ["".join(rng.choice(preferred) for _ in range(ncod)) for _ in range(n)]


def _rotate1(seqs: list[str]) -> list[str]:
    return [s[1:] + s[:1] for s in seqs]


def test_codon_features_have_the_documented_width():
    v = codon_features(["ATGAAA"])[0]
    assert len(v) == 64 + 12
    assert len(codon_features(["ATGAAA"], phase_composition=False)[0]) == 64


def test_in_frame_codons_only_are_counted():
    """ATG AAA -> exactly two in-frame codons, each at frequency 0.5."""
    v = codon_features(["ATGAAA"], phase_composition=False)[0]
    assert sum(v) == pytest.approx(1.0)
    assert sorted(x for x in v if x)[-2:] == [0.5, 0.5]


def test_a_one_base_rotation_changes_codon_features_a_lot():
    real = _cds_like(1, 40, seed=1)
    rot = _rotate1(real)
    a, b = codon_features(real)[0], codon_features(rot)[0]
    l1 = sum(abs(x - y) for x, y in zip(a, b))
    assert l1 > 0.5, f"codon features must move under a frame shift, moved {l1}"


def test_a_one_base_rotation_barely_changes_kmer_features():
    """The reason codon_features had to be added -- kmer is translation-invariant by design."""
    real = _cds_like(1, 40, seed=1)
    rot = _rotate1(real)
    a, b = kmer_features(real)[0], kmer_features(rot)[0]
    l1 = sum(abs(x - y) for x, y in zip(a, b))
    assert l1 < 0.1, f"kmer should be near-invariant to a frame shift, moved {l1}"


def test_codon_separates_real_from_frameshifted_while_kmer_does_not():
    """The decisive non-vacuity check, as a separability contrast rather than a bare distance."""
    real = _cds_like(60, 40, seed=7)
    rot = _rotate1(real)

    def mean_gap(fn):
        A, B = fn(real), fn(rot)
        ca = [sum(c) / len(c) for c in zip(*A)]
        cb = [sum(c) / len(c) for c in zip(*B)]
        return sum(abs(x - y) for x, y in zip(ca, cb))

    gap_codon = mean_gap(codon_features)
    gap_kmer = mean_gap(kmer_features)
    assert gap_codon > 10 * gap_kmer, (
        f"codon gap {gap_codon:.4f} must dominate kmer gap {gap_kmer:.4f}"
    )


def test_build_features_routes_the_new_modes_and_still_refuses_nonsense():
    seqs = _cds_like(3, 10, seed=2)
    assert len(build_features(seqs, mode="codon")[0]) == 76
    assert len(build_features(seqs, mode="kmer_codon", k=4)[0]) == 256 + 76
    for mode in ("kmer", "positional", "both"):
        assert build_features(seqs, mode=mode, k=4, bins=2)
    with pytest.raises(ValueError, match="codon"):
        build_features(seqs, mode="nope")
