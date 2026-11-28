from __future__ import annotations

import numpy as np

from dna_decode.eval.regulatory_metric import mean_profile_predictor, regulatory_association


def test_locus_main_effect_is_inflated_but_conditioned_is_zero():
    rng = np.random.default_rng(7)
    loci = np.repeat(np.arange(8), 40)
    locus_offset = np.repeat(rng.normal(0, 5, 8), 40)
    signal = locus_offset + rng.normal(0, 0.25, 320)
    predicted = locus_offset + rng.normal(0, 0.25, 320)

    result = regulatory_association(signal, predicted, loci)
    assert result["status"] == "SCORED"
    assert abs(result["pooled"]) > 0.8
    assert abs(result["within_locus"]) < 0.15
    assert result["n_loci_below_min"] == 0


def test_real_within_locus_signal_is_not_always_zero():
    rng = np.random.default_rng(11)
    loci = np.repeat(np.arange(6), 50)
    offset = np.repeat(rng.normal(0, 5, 6), 50)
    x = rng.normal(0, 1, 300)
    signal = offset + 2.0 * x + rng.normal(0, 0.25, 300)
    result = regulatory_association(signal, x, loci)
    assert result["status"] == "SCORED"
    assert abs(result["within_locus"]) > 0.5


def test_group_floor_refuses_below_30():
    loci = np.repeat(np.arange(4), [29, 30, 31, 32])
    signal = np.arange(len(loci), dtype=float)
    predicted = signal.copy()
    result = regulatory_association(signal, predicted, loci)
    assert result["status"] == "UNSCORABLE_GROUP_FLOOR"
    assert result["n_loci_below_min"] == 1
    assert result["within_locus"] is None


def test_mean_profile_predictor_captures_only_locus_mean():
    signal = np.array([1.0, 3.0, 10.0, 14.0])
    loci = np.array(["A", "A", "B", "B"])
    pred = mean_profile_predictor(signal, loci)
    assert np.allclose(pred, [2.0, 2.0, 12.0, 12.0])
