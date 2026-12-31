"""The design-bar ladder: every branch, every refusal, and transcription checked against the BAR.

The last one matters most. A ladder hand-copied from a frozen JSON can drift from it silently, and
then the code grades against a bar nobody agreed to. `test_outcomes_match_the_frozen_bar_in_order`
reads the artifact and compares, so the transcription is CHECKED rather than claimed.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from dna_decode.glm.design_bar_verdict import (
    COPYING_INVALIDATES, OUTCOMES, ArmScore, CellMeasurement, MissingMeasurement, grade, grade_cell,
)

ROOT = Path(__file__).resolve().parents[1]
BAR = ROOT / "wiki" / "human_design_bar_2026-11-22.json"


def _ok(**kw):
    """A measurement that passes every gate, so each test can break exactly one thing."""
    base = dict(cell="K562", oracle_gate_passed=True, targets_requested=5, targets_scored=5,
                copying_verdict="NO_COPYING_SIGNAL",
                sanity_arms=(ArmScore("uniform", 0.10, 0.0), ArmScore("generator", 0.40, 0.0)),
                monotonicity=0.50, top_target_lift=0.80, null_top_target_lift=0.30,
                lift_seed_spread=0.05)
    base.update(kw)
    return CellMeasurement(**base)


def test_outcomes_match_the_frozen_bar_in_order():
    bar = json.loads(BAR.read_text(encoding="utf-8"))
    assert tuple(bar["outcomes_ordered_first_match_wins"]) == OUTCOMES, (
        "the ladder's outcome set or ORDER has drifted from the frozen bar; first match wins, so "
        "order is part of the contract, not presentation")


def test_the_bar_still_freezes_no_numeric_tolerance():
    """If the bar ever gains a frozen tolerance, this module's no-default rule must be revisited."""
    bar = json.loads(BAR.read_text(encoding="utf-8"))
    assert "no_numeric_tolerance_is_frozen_here" in bar


def test_success_branch():
    v = grade_cell(_ok())
    assert v.outcome == "DESIGNS_TO_SPEC_BEYOND_4MERS"
    assert v.reportable["margin"] == pytest.approx(0.50)
    assert "not show the sequence is functional in vivo" in v.reason.lower()


def test_lift_inside_the_seed_spread_is_the_WEAKER_success_not_the_stronger():
    v = grade_cell(_ok(top_target_lift=0.32, null_top_target_lift=0.30, lift_seed_spread=0.05))
    assert v.outcome == "DESIGNS_TO_SPEC_NOT_BEYOND_4MERS"
    assert "do not quote the monotonicity alone" in v.reason.lower()


def test_margin_exactly_equal_to_the_spread_does_NOT_clear_it():
    """The bar says 'exceeds ... by more than', so equality is not exceeding."""
    v = grade_cell(_ok(top_target_lift=0.35, null_top_target_lift=0.30, lift_seed_spread=0.05))
    assert v.outcome == "DESIGNS_TO_SPEC_NOT_BEYOND_4MERS"


@pytest.mark.parametrize("mono", [None, 0.0, -0.3])
def test_unresolved_or_non_positive_monotonicity_is_NO_TARGET_CONTROL(mono):
    v = grade_cell(_ok(monotonicity=mono))
    assert v.outcome == "NO_TARGET_CONTROL"
    assert "plumbing, not a null result" in v.reason


def test_a_sub_chance_arm_fires_the_sanity_gate_FIRST():
    v = grade_cell(_ok(sanity_arms=(ArmScore("uniform", -0.02, 0.0),
                                    ArmScore("generator", 0.40, 0.0))))
    assert v.outcome == "INSTRUMENT_INVALID"
    assert "below chance" in v.reason
    assert v.reportable["monotonicity_withheld"] is True, "no design number may be reported"


def test_failed_oracle_gate_invalidates_the_instrument():
    assert grade_cell(_ok(oracle_gate_passed=False)).outcome == "INSTRUMENT_INVALID"


def test_a_missing_cell_by_target_cell_invalidates_and_is_not_averaged_over():
    v = grade_cell(_ok(targets_scored=4))
    assert v.outcome == "INSTRUMENT_INVALID"
    assert "1 of 5" in v.reason and "not averaged over" in v.reason


def test_verbatim_reproduction_invalidates_even_with_a_perfect_monotonicity():
    v = grade_cell(_ok(copying_verdict=COPYING_INVALIDATES, monotonicity=0.99))
    assert v.outcome == "INSTRUMENT_INVALID"
    assert COPYING_INVALIDATES in v.reason


def test_other_copying_states_do_NOT_invalidate():
    """Only VERBATIM_REPRODUCTION is named by the bar; widening it would redefine the bar."""
    for state in ("COPYING_DETECTED", "ELEVATED_NOT_CONCLUSIVE", "NO_COPYING_SIGNAL"):
        assert grade_cell(_ok(copying_verdict=state)).outcome == "DESIGNS_TO_SPEC_BEYOND_4MERS"


# ---- the refusals: an unmeasured quantity must never become an outcome --------------------

def test_unmeasured_lift_RAISES_rather_than_becoming_the_weaker_success():
    with pytest.raises(MissingMeasurement) as e:
        grade_cell(_ok(top_target_lift=None))
    assert "nobody computed" in str(e.value)


def test_missing_seed_spread_RAISES_because_no_tolerance_is_frozen():
    with pytest.raises(MissingMeasurement) as e:
        grade_cell(_ok(lift_seed_spread=None))
    assert "no default" in str(e.value).lower()


def test_a_NEGATIVE_seed_spread_RAISES_because_it_would_auto_pass():
    with pytest.raises(MissingMeasurement) as e:
        grade_cell(_ok(lift_seed_spread=-0.01))
    assert "sign error" in str(e.value)


def test_unstated_oracle_gate_or_copying_check_RAISES():
    with pytest.raises(MissingMeasurement):
        grade_cell(_ok(oracle_gate_passed=None))
    with pytest.raises(MissingMeasurement):
        grade_cell(_ok(copying_verdict=None))


def test_an_unscored_sanity_arm_RAISES_rather_than_passing_the_gate():
    with pytest.raises(MissingMeasurement) as e:
        grade_cell(_ok(sanity_arms=(ArmScore("uniform", None, 0.0),)))
    assert "sub-chance" in str(e.value)


def test_zero_targets_requested_RAISES_rather_than_reading_as_complete():
    with pytest.raises(MissingMeasurement) as e:
        grade_cell(_ok(targets_requested=0, targets_scored=0))
    assert "not filled in" in str(e.value)


# ---- pooling ------------------------------------------------------------------------------

def test_grade_reports_per_cell_and_REFUSES_a_pooled_headline():
    out = grade([_ok(cell="K562"), _ok(cell="HepG2", monotonicity=-0.1)])
    assert set(out["per_cell"]) == {"K562", "HepG2"}
    assert out["per_cell"]["K562"]["outcome"] == "DESIGNS_TO_SPEC_BEYOND_4MERS"
    assert out["per_cell"]["HepG2"]["outcome"] == "NO_TARGET_CONTROL"
    assert out["pooled_headline"] is None
    assert "contradicting" in out["why_no_pooled_headline"].lower()


def test_a_duplicated_cell_RAISES():
    with pytest.raises(MissingMeasurement):
        grade([_ok(cell="K562"), _ok(cell="K562")])
