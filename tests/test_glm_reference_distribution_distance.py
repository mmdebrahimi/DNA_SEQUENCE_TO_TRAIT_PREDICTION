"""Tests for the G-E reference-vs-reference triage.

The verdict ladder is PRE-REGISTERED and pure, so it is the part worth pinning: it was frozen
before any number was read, and the run then returned SATURATED. These tests pin that each branch
is reachable and that the ladder's ORDER is the committed one -- a reordering would let a saturated
measurement be reported as a distance, which is the one reading the artifact must never support.

The artifact-path test is a DRIFT GUARD, not a formality: MVP criterion 1 in the G-E ledger is a
`file-exists` predicate naming a literal path, so renaming the constant would leave that criterion
unsatisfiable forever while every test still passed.
"""
from __future__ import annotations

import re
from pathlib import Path

from scripts.glm_reference_distribution_distance import (
    ARTIFACT,
    CLEARLY_DIFFERENT_AT,
    MARGIN,
    PER_BACKGROUND_HOLDS_AT,
    SATURATED_AT,
    _summary,
    heldout_background_reading,
    verdict_for,
)


def _block(d, floor, pb):
    return {
        "designed_vs_tiles": {"median": d},
        "floor_max_of_both_substrates": floor,
        "per_background_vs_tiles": {"median": pb},
    }


def test_saturated_is_not_reported_as_a_distance():
    v, why = verdict_for(_block(1.0, 0.53, 1.0))
    assert v == "SATURATED"
    assert "NOT a distance" in why


def test_saturation_outranks_the_clearly_different_branch():
    """Order matters: a 1.0 also clears 0.80, so if the bar were checked first a saturated
    measurement would be published as CLEARLY_DISTINGUISHABLE with a number attached."""
    assert verdict_for(_block(1.0, 0.53, 1.0))[0] == "SATURATED"
    assert SATURATED_AT > CLEARLY_DIFFERENT_AT


def test_barely_distinguishable_falsifies_ge_h1():
    v, why = verdict_for(_block(0.55, 0.53, 0.54))
    assert v == "BARELY_DISTINGUISHABLE"
    assert "GE-H1" in why


def test_floor_plus_margin_is_the_boundary_not_the_floor():
    floor = 0.60
    assert verdict_for(_block(floor + MARGIN, floor, 0.6))[0] == "BARELY_DISTINGUISHABLE"
    just_over = floor + MARGIN + 0.01
    assert verdict_for(_block(just_over, floor, 0.6))[0] != "BARELY_DISTINGUISHABLE"


def test_clearly_distinguishable_requires_the_per_background_control():
    assert verdict_for(_block(0.85, 0.55, 0.80))[0] == "CLEARLY_DISTINGUISHABLE"


def test_high_pooled_with_weak_per_background_is_named_background_driven():
    v, why = verdict_for(_block(0.85, 0.55, 0.60))
    assert v == "DISTINGUISHABLE_BUT_BACKGROUND_DRIVEN"
    assert "memorisation" in why
    assert PER_BACKGROUND_HOLDS_AT == 0.75


def test_between_floor_and_bar_is_indeterminate_never_a_pass():
    v, _ = verdict_for(_block(0.70, 0.55, 0.70))
    assert v == "INDETERMINATE_BETWEEN_FLOOR_AND_BAR"


def test_a_missing_measurement_refuses_rather_than_defaulting():
    assert verdict_for(_block(None, 0.55, 0.7))[0] == "INDETERMINATE_NO_MEASUREMENT"
    assert verdict_for(_block(0.85, None, 0.7))[0] == "INDETERMINATE_NO_MEASUREMENT"


def test_every_branch_is_reachable_so_the_ladder_is_not_vacuous():
    got = {
        verdict_for(_block(1.0, 0.53, 1.0))[0],
        verdict_for(_block(0.55, 0.53, 0.54))[0],
        verdict_for(_block(0.85, 0.55, 0.80))[0],
        verdict_for(_block(0.85, 0.55, 0.60))[0],
        verdict_for(_block(0.70, 0.55, 0.70))[0],
        verdict_for(_block(None, 0.55, 0.7))[0],
    }
    assert len(got) == 6


def test_summary_reports_spread_and_survives_an_empty_list():
    s = _summary([0.5, 0.7, 0.9])
    assert s["median"] == 0.7 and s["spread"] == 0.4 and s["n"] == 3
    assert _summary([])["median"] is None


def test_artifact_path_still_matches_the_ledger_mvp_predicate():
    """If these drift apart, criterion 1 can never be satisfied by this script."""
    ledger = Path("project_state/glm-distribution-alignment-2026-10-07.md")
    text = ledger.read_text(encoding="utf-8")
    row = [l for l in text.splitlines()
           if "file-exists" in l and "reference_distribution_distance" in l]
    assert row, "the G-E ledger no longer carries a file-exists criterion for this artifact"
    named = re.findall(r"`([^`]*reference_distribution_distance[^`]*)`", row[0])
    assert named, f"could not extract the predicate path from: {row[0][:120]}"
    assert ARTIFACT.as_posix() == named[0], (ARTIFACT.as_posix(), named[0])


# --- the held-out-background control's reading, frozen before that control was first run ---

def _across(m):
    return {"median": m}


def test_near_the_floor_reads_as_scaffold_identity_not_a_substrate_distance():
    """The branch that would have overturned the first interpretation. It must exist and fire."""
    v, why = heldout_background_reading(_across(0.55), 0.52)
    assert v == "SCAFFOLD_IDENTITY"
    assert "re-read G-A's framing" in why


def test_high_on_an_unseen_scaffold_reads_as_designedness_generalising():
    v, why = heldout_background_reading(_across(0.85), 0.52)
    assert v == "DESIGNEDNESS_GENERALISES"
    assert "UNSEEN scaffold" in why


def test_the_middle_is_named_unexplained_rather_than_resolved_either_way():
    v, why = heldout_background_reading(_across(0.70), 0.52)
    assert v == "INDETERMINATE_BETWEEN_FLOOR_AND_BAR"
    assert "not explained" in why


def test_a_missing_control_value_refuses():
    assert heldout_background_reading(_across(None), 0.52)[0] == "INDETERMINATE_NO_MEASUREMENT"
    assert heldout_background_reading(_across(0.85), None)[0] == "INDETERMINATE_NO_MEASUREMENT"


def test_the_reading_is_relative_to_the_floor_not_an_absolute_number():
    """A measured 0.60 means opposite things against a 0.52 floor and a 0.58 one."""
    assert heldout_background_reading(_across(0.60), 0.58)[0] == "SCAFFOLD_IDENTITY"
    assert heldout_background_reading(_across(0.60), 0.40)[0] != "SCAFFOLD_IDENTITY"


def test_every_reading_branch_is_reachable():
    got = {heldout_background_reading(_across(m), f)[0]
           for m, f in ((0.55, 0.52), (0.85, 0.52), (0.70, 0.52), (None, 0.52))}
    assert len(got) == 4
