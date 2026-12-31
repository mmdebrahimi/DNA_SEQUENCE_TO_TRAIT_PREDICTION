"""Pins on the seed-spread rule, written in the same breath as the rule and BEFORE the results."""
from __future__ import annotations

import pytest

from dna_decode.glm.seed_spread import (
    CONTROL_NEAR_ZERO_ABS, MIN_SEEDS, OUTCOMES, SeedRun, SpreadError, grade_spread,
)

NULL = 0.2073        # committed stratified-null monotonicity, K562
CEIL = 0.4912        # committed all-held-out-records ceiling, K562


def _g(vals, control=0.01, null=NULL, ceiling=CEIL):
    return grade_spread(seeds=[SeedRun(i, v) for i, v in enumerate(vals)],
                        control_monotonicity=control,
                        null_monotonicity=null, ceiling_monotonicity=ceiling)


def test_an_unscored_control_raises_rather_than_passing():
    with pytest.raises(SpreadError, match="withhold"):
        grade_spread(seeds=[SeedRun(0, 0.3)], control_monotonicity=None,
                     null_monotonicity=NULL, ceiling_monotonicity=CEIL)


def test_a_failed_control_withholds_even_when_the_seeds_look_excellent():
    """The ordering is the point: a great-looking set with broken plumbing reports nothing."""
    v = _g([0.45, 0.46, 0.44], control=0.38)
    assert v.outcome == "CONTROL_FAILED_EVERYTHING_WITHHELD"
    assert v.reportable["real_seed_numbers_withheld"] is True
    assert "per_seed_monotonicity" not in v.reportable
    assert "0.45" not in str(v.reportable)


def test_the_control_band_is_declared_asserted_not_derived():
    v = _g([0.4, 0.4, 0.4], control=0.5)
    assert v.reportable["band_is_asserted_not_derived"] is True


def test_fewer_than_three_seeds_is_its_own_outcome():
    v = _g([0.4, 0.42])
    assert v.outcome == "INSUFFICIENT_SEEDS"
    assert v.reportable["seeds_required"] == MIN_SEEDS


def test_an_unscored_seed_does_not_count_toward_the_minimum():
    v = grade_spread(seeds=[SeedRun(0, 0.4), SeedRun(1, 0.4), SeedRun(2, None)],
                     control_monotonicity=0.01, null_monotonicity=NULL, ceiling_monotonicity=CEIL)
    assert v.outcome == "INSUFFICIENT_SEEDS"


def test_wide_scatter_beats_a_flattering_mean():
    """Imprecision larger than the whole question: the mean may look good and support nothing."""
    v = _g([0.05, 0.30, 0.55])          # mean 0.30, sd 0.25, 2*se 0.2887 > span 0.2839
    assert v.outcome == "SCATTERED_NEEDS_MORE_SEEDS"
    assert v.reportable["precision_needed_vs_available"]["two_se"] > \
        v.reportable["precision_needed_vs_available"]["span"]


def test_a_wildly_disagreeing_set_below_the_null_is_also_scattered_not_null():
    """gap is negative here; the old gap-ratio rule would have mis-filed this as a null result."""
    v = _g([-0.30, 0.20, 0.50])
    assert v.outcome == "SCATTERED_NEEDS_MORE_SEEDS"


def test_the_degenerate_case_that_killed_the_first_rule():
    """A tight set sitting ON the null is the tightest possible NULL result, never 'scattered'."""
    v = _g([0.2070, 0.2073, 0.2076])
    assert v.outcome == "INDISTINGUISHABLE_FROM_NULL_PROMOTES_DURATION_AND_SIZE"
    assert abs(v.reportable["gap_to_null"]) < 1e-3
    assert v.reportable["sd"] > abs(v.reportable["gap_to_null"])   # the old rule's trigger


def test_a_tight_set_above_the_null_beats_it():
    v = _g([0.33, 0.35, 0.34])
    assert v.outcome == "BEATS_NULL"
    assert v.reportable["gap_to_null"] > 0


def test_a_tight_set_at_the_null_promotes_the_expensive_arms():
    v = _g([0.205, 0.208, 0.209])
    assert v.outcome == "INDISTINGUISHABLE_FROM_NULL_PROMOTES_DURATION_AND_SIZE"
    assert "promoted by this outcome rather than cancelled" in v.reason


def test_a_tight_set_near_zero_is_also_the_null_outcome_not_a_crash():
    v = _g([-0.01, 0.00, 0.01])
    assert v.outcome == "INDISTINGUISHABLE_FROM_NULL_PROMOTES_DURATION_AND_SIZE"
    assert v.reportable["gap_to_null"] < 0


def test_above_ceiling_is_DISCLOSED_but_never_changes_the_outcome():
    """The tripwire is an unadopted user decision -- reporting it must not enact it."""
    v = _g([0.60, 0.61, 0.62])
    assert v.outcome == "BEATS_NULL"          # NOT invalidated
    assert "ABOVE_CEILING_DISCLOSURE" in v.reportable
    assert "NOT been adopted" in v.reportable["ABOVE_CEILING_DISCLOSURE"]


def test_below_ceiling_carries_no_disclosure():
    v = _g([0.33, 0.35, 0.34])
    assert "ABOVE_CEILING_DISCLOSURE" not in v.reportable


def test_a_borderline_control_is_flagged_not_silently_passed():
    v = _g([0.33, 0.35, 0.34], control=0.07)
    assert v.outcome == "BEATS_NULL"
    assert v.reportable["control_is_borderline"] is True
    v2 = _g([0.33, 0.35, 0.34], control=0.01)
    assert v2.reportable["control_is_borderline"] is False


def test_the_fraction_of_ceiling_ships_with_its_own_caveat():
    v = _g([0.33, 0.35, 0.34])
    assert v.reportable["fraction_of_ceiling"] == pytest.approx(0.34 / CEIL, abs=1e-3)
    assert "denominator-dependent" in v.reportable["fraction_of_ceiling_caveat"]


def test_every_returned_outcome_is_in_the_declared_tuple():
    for vals, ctrl in (([0.4, 0.4, 0.4], 0.9), ([0.4, 0.4], 0.01), ([0.05, 0.3, 0.55], 0.01),
                       ([0.33, 0.35, 0.34], 0.01), ([0.2, 0.21, 0.205], 0.01)):
        assert _g(vals, control=ctrl).outcome in OUTCOMES


def test_the_control_gate_sits_exactly_at_the_declared_constant():
    assert _g([0.3, 0.3, 0.3], control=CONTROL_NEAR_ZERO_ABS).outcome != \
        "CONTROL_FAILED_EVERYTHING_WITHHELD"
    assert _g([0.3, 0.3, 0.3], control=CONTROL_NEAR_ZERO_ABS + 1e-9).outcome == \
        "CONTROL_FAILED_EVERYTHING_WITHHELD"
