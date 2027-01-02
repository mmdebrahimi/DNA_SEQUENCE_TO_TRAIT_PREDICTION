"""The third readout: did longer training buy conditioning by collapsing diversity?"""
from __future__ import annotations

import random

import pytest

from scripts.diversity_did_not_collapse import (
    COLLAPSE_FRACTION, REAL_DISTINCT, REAL_HAMMING, REAL_HAMMING_BY_BAND, band_diversity,
    classify, summarise,
)

S = [54000, 72000, 90000, 108000]


def _pts(hams, distincts=None):
    d = distincts or [1.0] * len(hams)
    return {s: {"mean_pairwise_hamming": h, "min_distinct_fraction": x,
                "ratio_to_real_hamming": None if h is None else round(h / REAL_HAMMING, 4)}
            for s, h, x in zip(S, hams, d)}


def test_the_real_reference_is_measured_across_all_five_bands():
    """Not one band generalised to five. The bands agree to ~0.005, which is why a single
    band-independent constant is defensible here."""
    assert len(REAL_HAMMING_BY_BAND) == 5
    assert max(REAL_HAMMING_BY_BAND) - min(REAL_HAMMING_BY_BAND) < 0.01
    assert REAL_HAMMING == pytest.approx(0.7490, abs=5e-4)


def test_real_diversity_sits_at_the_four_letter_maximum():
    """0.75 is 1 - 1/4: real MPRA elements are mutually unrelated. If this drifts far below,
    the reference is no longer 'unrelated sequences' and the floor means something else."""
    assert REAL_HAMMING == pytest.approx(0.75, abs=0.01)
    assert REAL_DISTINCT == 1.0


def test_identical_sequences_score_zero_hamming_and_minimal_distinctness():
    out = band_diversity(["ACGT" * 50] * 100, random.Random(1))
    assert out["mean_pairwise_hamming"] == 0.0
    assert out["distinct_fraction"] == pytest.approx(0.01)


def test_unrelated_random_sequences_land_near_the_real_reference():
    """Sanity on the metric itself: i.i.d. uniform bases should reproduce ~0.75, the same place
    real sequences sit."""
    rng = random.Random(3)
    seqs = ["".join(rng.choice("ACGT") for _ in range(200)) for _ in range(200)]
    out = band_diversity(seqs, random.Random(4))
    assert out["mean_pairwise_hamming"] == pytest.approx(0.75, abs=0.02)
    assert out["distinct_fraction"] == 1.0


def test_a_single_sequence_band_is_unmeasurable_not_zero():
    """Reporting 0.0 for a one-sequence band would read as total collapse. It is no measurement."""
    out = band_diversity(["ACGT" * 50], random.Random(1))
    assert out["mean_pairwise_hamming"] is None
    assert out["distinct_fraction"] is None


def test_duplicates_are_named_before_any_threshold_is_consulted():
    """Real has exactly zero duplicates in 1966 sequences, so this reading needs no asserted bar
    and takes precedence over the one that does."""
    v, _ = classify(_pts([0.75, 0.75, 0.75, 0.74], [1.0, 1.0, 1.0, 0.98]))
    assert v == "DUPLICATES_PRESENT_REAL_SEQUENCES_HAVE_NONE"


def test_the_contradiction_verdict_fires_when_rho_rose_and_diversity_broke_the_floor():
    """The verdict that matters: the curve's rise was bought by narrowing."""
    # 0.66 and 0.60 are below the 0.6741 floor; 0.72 is not. (First draft used 0.68 and
    # expected it to count -- 0.68 > 0.6741, so the fixture was wrong, not the floor.)
    pts = _pts([0.75, 0.72, 0.66, 0.60])
    rho = {54000: 0.07, 72000: 0.10, 90000: 0.14, 108000: 0.20}
    v, f = classify(pts, rho)
    assert v == "RHO_ROSE_WHILE_DIVERSITY_FELL"
    assert f["below_floor"] == [90000, 108000]


def test_a_broken_floor_without_a_rising_rho_is_reported_as_itself():
    """Collapse is worth naming even when the primary did not rise -- it is a fact about the
    generator, not only a caveat on a win."""
    v, _ = classify(_pts([0.75, 0.72, 0.66, 0.60]),
                    {54000: 0.07, 72000: 0.06, 90000: 0.06, 108000: 0.05})
    assert v == "DIVERSITY_BELOW_THE_COLLAPSE_FLOOR"


def test_a_small_decline_above_the_floor_is_distinguished_from_collapse():
    """Not every downward drift is collapse; conflating them would cry wolf on a real win."""
    v, _ = classify(_pts([0.750, 0.748, 0.746, 0.744]),
                    {54000: 0.07, 72000: 0.10, 90000: 0.14, 108000: 0.20})
    assert v == "DIVERSITY_DRIFTED_DOWN_BUT_STAYED_ABOVE_THE_FLOOR"


def test_healthy_diversity_is_HELD():
    v, _ = classify(_pts([0.749, 0.750, 0.749, 0.751]),
                    {54000: 0.07, 72000: 0.10, 90000: 0.14, 108000: 0.20})
    assert v == "DIVERSITY_HELD"


def test_an_unmeasurable_checkpoint_is_inconclusive_not_a_pass():
    v, _ = classify(_pts([0.75, None, 0.75, 0.75]))
    assert v == "INCONCLUSIVE_A_CHECKPOINT_HAD_NO_MEASURABLE_DIVERSITY"


def test_this_readout_never_emits_a_primary_verdict():
    """It can contradict the duration verdict; it can never produce or rescue one. If a
    DURATION_* string could come out of here, the two readouts would be fusable by accident."""
    for pts, rho in [(_pts([0.75] * 4), None),
                     (_pts([0.75, 0.72, 0.66, 0.60]), {s: 0.1 * i for i, s in enumerate(S)}),
                     (_pts([0.75, 0.75, 0.75, 0.74], [1.0, 1.0, 1.0, 0.9]), None)]:
        v, _ = classify(pts, rho)
        assert not v.startswith("DURATION_")
        assert "CLOSES" not in v and "HELPS" not in v


def test_the_collapse_floor_is_a_fraction_of_the_measured_real_value():
    """The floor must move if the reference is ever re-measured, rather than being a free-standing
    constant that silently stops matching the data."""
    assert COLLAPSE_FRACTION == 0.90
    v, f = classify(_pts([REAL_HAMMING * 0.89] * 4))
    assert f["collapse_floor"] == pytest.approx(round(0.90 * REAL_HAMMING, 4))
    assert v == "DIVERSITY_BELOW_THE_COLLAPSE_FLOOR"


def test_summarise_reports_the_worst_band_not_the_average_distinctness():
    """One collapsed band inside four healthy ones must not be averaged away."""
    rng = random.Random(5)
    bands = {0: ["".join(rng.choice("ACGT") for _ in range(200)) for _ in range(50)],
             1: ["ACGT" * 50] * 50}
    out = summarise(bands, random.Random(6))
    assert out["min_distinct_fraction"] == pytest.approx(0.02)
