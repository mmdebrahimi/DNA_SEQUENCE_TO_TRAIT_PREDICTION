"""The Arm A acceptance bar, checked against the plan's Step 5 requirements.

The plan asks for two things a test can actually decide: that the bar names every outcome with its
consequence, and that its powering floor is traceable to a measurement rather than asserted as a
literal. It also asks for one negative: a bar that can read the result it grades is not frozen, so
the bar must name no Arm A output file.

The last test here is the sharpest and the easiest to lose. Two bars in this family were frozen
BEFORE the mechanism analysis that says what a correct fix could achieve, and both had to be
overridden; the plan records that explicitly. So the bar must say when it was frozen relative to the
result, and that claim must be checkable text rather than a mood.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_BAR = _ROOT / "wiki" / "glm_cds_cond_matched_bar_2026-12-13.json"
_SIZING = _ROOT / "wiki" / "glm_cds_sizing_probe_2026-12-10.json"
_DIRECTION = _ROOT / "wiki" / "glm_cds_capacity_direction_2026-12-08.json"


@pytest.fixture(scope="module")
def bar() -> dict:
    assert _BAR.exists(), f"the Arm A bar is missing at {_BAR}"
    return json.loads(_BAR.read_text(encoding="utf-8"))


def test_bar_parses_and_declares_its_ratification_status(bar):
    """An agent-drafted bar must SAY so. The sibling amendment carries a real user ratification."""
    assert bar["record"] == "glm-cds-cond-matched-bar-v1"
    assert bar["ratification_status"] == "AGENT_DRAFTED_AWAITING_USER_RATIFICATION", (
        "if this ever reads RATIFIED, a human said so -- do not let a drafting pass flip it"
    )


def test_bar_names_all_four_substantive_outcomes_each_with_an_arm_B_consequence(bar):
    """The plan: 'Name all four outcomes explicitly ... Each gets its consequence for whether Arm B runs.'"""
    required = {
        "CONDITIONING_EXPLAINS_THE_CONFOUND",
        "IMPROVES_BUT_CONTROL_FAILS",
        "NO_MOVEMENT",
        "WORSE_THAN_THE_CONFOUNDED_RUN",
    }
    outcomes = bar["outcomes"]
    missing = required - set(outcomes)
    assert not missing, f"the plan requires all four outcomes; missing {sorted(missing)}"

    # The indeterminate states are additional, not a substitute for one of the four.
    assert "INDETERMINATE_UNDERPOWERED" in outcomes
    assert "INDETERMINATE_PLUMBING" in outcomes

    for name, body in outcomes.items():
        assert body.get("criterion"), f"{name} has no criterion, so it cannot be decided"
        assert body.get("arm_B_consequence"), (
            f"{name} has no arm_B_consequence. An outcome whose consequence is decided after the "
            "fact is not pre-registered."
        )


def test_an_outcome_never_authorizes_arm_B_by_itself(bar):
    """Evidence can make Arm B WARRANTED; only the user can make it authorized. R6 / standing pin."""
    win = bar["outcomes"]["CONDITIONING_EXPLAINS_THE_CONFOUND"]["arm_B_consequence"]
    assert "NOT thereby become authorized" in win or "not authorize" in win.lower(), (
        "the winning branch must separate 'warranted on the evidence' from 'authorized to spend'"
    )
    for name in ("CONDITIONING_EXPLAINS_THE_CONFOUND", "NO_MOVEMENT"):
        text = bar["outcomes"][name]["arm_B_consequence"].lower()
        assert "user" in text, f"{name} must leave the spend decision with the user"


def test_the_powering_floor_is_traceable_to_the_step_4_measurement(bar):
    """The plan: the floor must be 'a number traceable to the Step 4 artifact rather than a literal'.

    Traceable means the derivation's inputs are findable in the artifact, not that a reader is told
    to trust the arithmetic. Both cited figures are checked against the sizing probe on disk.
    """
    powering = bar["powering"]
    assert powering["n_seeds_minimum_for_a_graded_outcome"] == 5
    derivation = powering["derivation_NOT_habit"]

    assert _SIZING.exists(), f"the Step 4 artifact is missing at {_SIZING}"
    sizing = json.loads(_SIZING.read_text(encoding="utf-8"))
    # NESTED under "summary", not top-level. The first version of this test assumed top-level and
    # KeyError'd -- which is the traceability check doing its job: it refused to confirm a number
    # against a schema that was remembered rather than read.
    fastest = sizing["summary"]["fastest_cell"]

    # The two numbers the budgetary route leans on must be the probe's own, not invented.
    assert str(fastest["sec_per_step"]) in derivation, (
        f"derivation does not cite the probe's measured sec_per_step {fastest['sec_per_step']}"
    )
    assert str(fastest["projected_min_6792_steps"]) in derivation, (
        "derivation does not cite the probe's projected per-arm minutes for 6792 steps"
    )

    # And the arithmetic it states must actually hold.
    per_arm = float(fastest["projected_min_6792_steps"])
    budget = 430.0
    left_for_scoring = budget - 2 * per_arm
    assert abs(left_for_scoring - 348.0) < 0.5, (
        f"the bar states 348.0 min left for scoring; recomputed {left_for_scoring}"
    )
    assert int(left_for_scoring / 11.8) == 29, (
        "the bar states the budget supports <=29.5 cells at <=11.8 min/cell"
    )


def test_the_statistical_half_of_the_floor_is_arithmetic_not_assertion(bar):
    """5 is the smallest n where a unanimous one-sided sign test clears 0.05. Check that claim."""
    derivation = bar["powering"]["derivation_NOT_habit"]
    assert "0.031" in derivation and "0.0625" in derivation, (
        "the sign-test figures should be stated so a reader can check them"
    )
    assert abs(1 / 32 - 0.03125) < 1e-9
    assert 1 / 32 < 0.05 <= 1 / 16, "the n=5-not-n=4 claim rests on this inequality"


def test_both_comparators_are_pre_committed_with_their_sources(bar):
    """The plan: read Arm A against BOTH the committed -0.28% and its own in-run base arm."""
    comps = bar["primary_readout"]["comparators_BOTH_pre_committed"]
    cross, in_run = comps["comparator_1_cross_run"], comps["comparator_2_in_run"]
    assert cross["value_percent"] == -0.28
    assert in_run["value_percent"] == 11.32

    assert _DIRECTION.exists(), f"the comparator artifact is missing at {_DIRECTION}"
    direction = json.loads(_DIRECTION.read_text(encoding="utf-8"))
    blob = json.dumps(direction)
    assert '"finetuned_mean_percent": -0.28' in blob, "the -0.28 comparator is not in its cited source"
    assert '"base_mean_percent": 11.32' in blob, "the 11.32 anchor is not in its cited source"


def test_the_null_identity_assertion_is_mandatory_and_fails_to_indeterminate(bar):
    """Three arms share one natural corpus; a differing null means the arms are not comparable."""
    assertion = bar["primary_readout"]["mandatory_integrity_assertion"]
    assert assertion["name"] == "null_identical_across_arms"
    assert "MUST" in assertion["requirement"]
    assert "INDETERMINATE" in assertion["if_violated"], (
        "a violated integrity assertion must not be reportable as a negative result"
    )


def test_the_bar_references_no_arm_A_output_file(bar):
    """A bar that can read the result it grades is not frozen.

    Checked as text over the WHOLE artifact rather than per-field, because a path smuggled into any
    prose field is just as readable as one in a dedicated key.
    """
    blob = json.dumps(bar)
    forbidden = (
        "cds_cond_results.json",
        "glm_cds_cond_manifest.json",
        "glm_cds_cond_matched_raw",
        "arm_base_", "arm_finetuned_",
        "/kaggle/working",
    )
    hits = [f for f in forbidden if f in blob]
    assert not hits, f"the bar names Arm A output artifacts: {hits}"


def test_the_bar_records_when_it_was_frozen_and_owns_its_ordering_deviation(bar):
    """Two bars in this family were frozen before the mechanism analysis. This one states its timing."""
    frozen = bar["frozen_before"]
    assert frozen["any_run_output_downloaded"] is False
    assert frozen["kernel_status_when_written"] == "RUNNING"
    # The deviation must be stated, not implied -- the plan put Step 5 before the push.
    assert "ORDERING_DEVIATION_STATED_PLAINLY" in frozen
    assert "NOT followed" in frozen["ORDERING_DEVIATION_STATED_PLAINLY"]
    assert "SLUG_DEVIATION" in frozen, "the slug diverges from the plan and a reader should find it"


def test_the_anti_patterns_cover_the_three_known_misreadings(bar):
    """Each of these is a specific error this run can make, not generic caution."""
    anti = bar["anti_patterns"]
    assert "do_not_mark_the_arm_measured_on_a_short_grid" in anti
    assert "do_not_read_a_low_allocated_gb_as_vindicating_the_vram_patch" in anti
    assert "do_not_trust_Kaggle_COMPLETE" in anti
    # The VRAM one is the subtlest: the patch shipped WITH the run, so there is no control.
    text = anti["do_not_read_a_low_allocated_gb_as_vindicating_the_vram_patch"]
    assert "CLEAN" in text and "NEEDED" in text, (
        "the distinction between a clean handoff and a needed guard is the whole point"
    )
