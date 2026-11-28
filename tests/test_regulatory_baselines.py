from __future__ import annotations

import numpy as np

from dna_decode.eval.regulatory_baselines import (
    gc_content,
    kmer_counts,
    kmer_ridge_predictor,
    locus_label_shuffled_null,
    panel_is_complete,
    tissue_label_shuffled_null,
)


def test_gc_and_kmer_baselines_are_deterministic():
    assert gc_content("AAGGCC") == 4 / 6
    counts = kmer_counts("ACGT", k=2)
    assert counts.sum() == 1.0
    train = ["ACGT" * 10] * 20
    test = ["ACGT" * 10] * 5
    pred = kmer_ridge_predictor(train, np.arange(20), test, k=4)
    assert pred.shape == (5,)


def test_tissue_shuffle_preserves_locus_effect():
    signal = np.array([1.0, 2.0, 3.0, 10.0, 20.0, 30.0])
    loci = np.array(["A", "A", "A", "B", "B", "B"])
    tissues = np.array(["T1", "T2", "T3", "T1", "T2", "T3"])
    y, shuffled_tissue = tissue_label_shuffled_null(signal, loci, tissues, seed=3)
    assert np.array_equal(y, signal)
    for locus in np.unique(loci):
        idx = loci == locus
        assert set(shuffled_tissue[idx]) == set(tissues[idx])


def test_locus_shuffle_changes_labels_not_values():
    y, g = locus_label_shuffled_null([1.0, 2.0, 3.0], ["A", "A", "B"], seed=2)
    assert y.tolist() == [1.0, 2.0, 3.0]
    assert set(g) == {"A", "B"}


def test_panel_completion_requires_every_declared_member():
    assert not panel_is_complete({})
    complete = {name: object() for name in (
        "gc_content", "kmer_ridge", "mean_profile",
        "locus_label_shuffled", "tissue_label_shuffled",
    )}
    assert panel_is_complete(complete)
