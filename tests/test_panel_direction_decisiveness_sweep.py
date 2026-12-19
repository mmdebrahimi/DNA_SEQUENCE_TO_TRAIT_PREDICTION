"""Tests for the decisiveness sweep -- the settling evidence on the fifth-gate question.

The sweep's whole value is that it can DETECT an unearned decisive verdict. A sweep that reports zero
because it cannot see the defect would be indistinguishable from a sweep reporting zero because the
defect is gone, so the non-vacuity test here carries more weight than the headline one.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "panel_direction_decisiveness_sweep.py"
ART = ROOT / "wiki" / "panel_direction_decisiveness_sweep_2026-12-06.json"


def _load():
    spec = importlib.util.spec_from_file_location("_sweep", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def sw():
    return _load()


@pytest.fixture(scope="module")
def fresh(sw):
    """One sweep, reused. Coarser grid than the committed run so the suite stays fast."""
    return sw.sweep(centre_step=0.02)


# ------------------------------------------------------------------------------------ the headline

def test_the_shipped_rule_issues_NO_unearned_decisive_verdict(fresh):
    assert fresh["shipped_rule"]["unearned"] == 0, fresh["shipped_rule"]["examples"]
    assert fresh["shipped_rule"]["decisive"] > 0, (
        "a rule that decides NOTHING would also report zero unearned; the sweep must exercise the "
        "decisive branches or it proves nothing")


# -------------------------------------------------------------------- the test that carries the weight

def test_the_sweep_CAN_SEE_the_defect_it_exists_to_detect(fresh):
    """Non-vacuity, against the pre-fix rule on IDENTICAL inputs.

    Without this, "0 unearned" is unfalsifiable: a broken sweep reports zero too. The pre-fix rule is
    reimplemented inside the script precisely so this comparison is possible after the real code
    stopped containing it.
    """
    old = fresh["pre_fix_rule_reference_implementation"]
    assert old["unearned"] > 0, (
        "the pre-fix rule MUST register unearned decisive verdicts on this grid, else the guard is "
        "blind and the shipped rule's zero means nothing")
    assert old["unearned"] > 10 * max(1, fresh["shipped_rule"]["unearned"])


def test_the_two_rules_are_measured_on_THE_SAME_grid(fresh):
    """A before/after on different inputs is not a before/after."""
    assert fresh["pre_fix_rule_reference_implementation"]["decisive"] > \
        fresh["shipped_rule"]["decisive"], (
        "the fix can only ever REMOVE decisive verdicts, so the pre-fix count must be higher")


# ------------------------------------------------------------- the guard is independent, not circular

def test_was_earned_never_consults_the_classifier(sw):
    """A guard that asks the thing under test whether it was right is not a guard."""
    import inspect

    src = inspect.getsource(sw.was_earned)
    body = "".join(ln for ln in src.splitlines(True) if not ln.strip().startswith(("#", '"""')))
    assert "classify_member_direction" not in src, "the guard must not call the thing it grades"
    assert "classify" not in body


def test_was_earned_measures_the_DRAWS_not_the_requested_parameters(sw):
    """The trap that produced a false accusation, pinned so it cannot come back.

    `_ramp(centre, spread)` returns draws whose mean and population sd only APPROXIMATE what was
    asked for. The first version of the guard recomputed nearness from the requested parameters, so
    at the nearness CLIFF the guard and the classifier disagreed and the sweep reported an unearned
    decisive verdict that was not one. This asserts the signature takes draws, and that a nominal
    recomputation really does differ -- the disagreement is the reason, so it must be real.
    """
    import inspect
    from statistics import fmean, pstdev

    params = list(inspect.signature(sw.was_earned).parameters)
    assert params[0] == "draws", "the guard must measure the draws it is handed"

    # The documented cell: 2.9850 actual sds from expected, just inside a 3.0 threshold.
    draws = sw._ramp(0.09, 0.03)
    assert pstdev(draws) != 0.03, "if the ramp were exact there would have been no trap to record"
    nominal = abs(0.09 - sw.EXPECTED) / 0.03
    actual = abs(fmean(draws) - sw.EXPECTED) / pstdev(draws)
    assert nominal != actual, (
        "the nominal and actual sd-distances must genuinely differ, or there was no trap")
    assert actual < sw.NEAR_SD <= nominal, (
        "this is the documented cell: EARNED when measured from the draws (%.4f < %s), and NOT "
        "earned when measured from the requested parameters (%.4f) -- which is why the guard "
        "must take the draws" % (actual, sw.NEAR_SD, nominal))
    assert sw.was_earned(draws, sw.EXPECTED, sw.FORBIDDEN, sw.ABS_TOL) is True


# ------------------------------------------------------------------- the reference impl is faithful

def test_the_pre_fix_reference_implementation_differs_EXACTLY_on_the_neither_near_case(sw):
    """It must reproduce the old behaviour, or the before/after measures the wrong thing."""
    from dna_decode.eval.panel_direction import (
        AMBIGUOUS_BETWEEN_REFERENCES,
        BETTER_IS_HIGHER,
        INVERTED_CONCENTRATES_ON_FORBIDDEN,
        classify_member_direction,
    )

    # Near NEITHER reference, lopsided ratio: the documented defect input.
    draws = sw._ramp(0.28, 0.002)
    now = classify_member_direction(draws, expected=sw.EXPECTED, forbidden=sw.FORBIDDEN,
                                    orientation=BETTER_IS_HIGHER)
    from statistics import fmean, pstdev
    then = sw.old_rule(fmean(draws), pstdev(draws), sw.EXPECTED, sw.FORBIDDEN)
    assert then == INVERTED_CONCENTRATES_ON_FORBIDDEN, "the reference impl must show the OLD answer"
    assert now["verdict"] == AMBIGUOUS_BETWEEN_REFERENCES
    assert now["concentration"] == "on_neither"


def test_the_two_rules_AGREE_where_a_reference_is_genuinely_near(sw):
    """The fix must be surgical: it may only touch the neither-near case."""
    from statistics import fmean, pstdev

    from dna_decode.eval.panel_direction import BETTER_IS_HIGHER, classify_member_direction

    for centre, spread in ((sw.FORBIDDEN, 0.002), (sw.EXPECTED, 0.002), (0.05, 0.2)):
        draws = sw._ramp(centre, spread)
        now = classify_member_direction(draws, expected=sw.EXPECTED, forbidden=sw.FORBIDDEN,
                                        orientation=BETTER_IS_HIGHER)
        then = sw.old_rule(fmean(draws), pstdev(draws), sw.EXPECTED, sw.FORBIDDEN)
        assert now["verdict"] == then, (
            "centre=%r spread=%r changed answer, but a reference is near here" % (centre, spread))


# ------------------------------------------------------------------------------- the committed record

def test_the_committed_artifact_exists_and_reports_zero_unearned():
    assert ART.exists(), "the sweep is the settling evidence; its artifact must be committed"
    rec = json.loads(ART.read_text(encoding="utf-8"))
    assert rec["schema"] == "panel-direction-decisiveness-sweep-v1"
    assert rec["shipped_rule"]["unearned"] == 0
    assert rec["pre_fix_rule_reference_implementation"]["unearned"] > 0


def test_the_artifact_does_NOT_claim_the_gate_question_is_settled():
    """A clean sweep removes an objection; it does not make the case. The record must say so."""
    rec = json.loads(ART.read_text(encoding="utf-8"))
    limits = " ".join(rec["honest_limits"]).lower()
    assert "synthetic" in limits
    assert "check_order" in limits or "pre-registration" in limits
    assert "does not make the case" in limits


def test_the_artifact_reports_the_sd_arm_caveat_rather_than_hiding_it():
    """Decisive does not imply a small absolute gap, and a gate-weigher must see that."""
    rec = json.loads(ART.read_text(encoding="utf-8"))
    far = rec["decisive_while_far_from_the_nearer_reference"]
    assert far["count"] > 0, (
        "if this were zero the caveat would be moot; it is reported because it is real")
    assert "not a defect" in far["note"].lower()
