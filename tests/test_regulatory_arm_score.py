"""Tests for the regulatory arm's acceptance scorer, written 2026-11-28 with the scorer.

The arm had NO scorer until today, which is why its bar could not be ratified: `primary_decision`
named two outcome branches that no code implemented. These tests pin the three things that make a
grader trustworthy rather than merely present -- it reads the order from the ARTIFACT, it REFUSES
what it cannot read, and its positive outcome is REACHABLE.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import regulatory_arm_score as S  # noqa: E402

from dna_decode.eval import regulatory_baselines as RB  # noqa: E402


def _bar():
    return S.load_bar()


def _scored(within=0.60, draws=None, n_below=0):
    """A metric record shaped like regulatory_association's SCORED return."""
    if draws is None:
        rng = np.random.default_rng(5)
        draws = (rng.normal(0, 0.05, 200)).tolist()
    return {
        "status": "SCORED",
        "primary": "within_locus",
        "pooled": 0.95,
        "within_locus": within,
        "n_used": 300,
        "n_loci": 6,
        "n_loci_below_min": n_below,
        "min_n": 30,
        "below_min": {"L1": 11} if n_below else {},
        "permutation_null": draws,
    }


def _panel(value=0.10):
    return {m: value for m in _bar()["panel_order"]}


# --- the drift guard -----------------------------------------------------------------------------

def test_an_unknown_check_in_the_bar_is_REFUSED_not_skipped():
    """The defect that already happened once in this repo, on a sibling arm.

    `glm.frame_verdict.CHECK_ORDER` grew a ninth outcome while its pre-registered bar still named
    eight, so the grader could return a verdict the bar gave no reading for. A scorer that SKIPS a
    check it does not implement passes it silently, which is how a grader comes to disagree with
    its own bar. This one refuses.
    """
    # The unknown check is the ONLY entry, so the refusal is isolated. A first draft appended it
    # after the real checks and the test failed to raise -- `panel_complete` is first in the live
    # check_order and short-circuits to INDETERMINATE_PANEL_INCOMPLETE before anything later runs.
    # That short-circuit is correct (first match wins), so the test was wrong, not the scorer.
    bar = _bar()
    bar["check_order"] = [["a_check_nobody_implemented", "WHATEVER"]]
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(bar, _scored(), _panel())
    assert exc.value.code == 3
    assert "a_check_nobody_implemented" in str(exc.value)


def test_a_fail_outcome_outside_the_bars_own_outcomes_list_is_REFUSED():
    bar = _bar()
    bar["check_order"] = [["group_floor", "AN_OUTCOME_NOT_DECLARED"]]
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(bar, _scored(n_below=1), _panel())
    assert exc.value.code == 3


def test_the_check_order_is_READ_FROM_THE_ARTIFACT_not_hardcoded():
    """Non-vacuity for the claim above: reordering the bar changes where the verdict is decided."""
    bar = _bar()
    reordered = [e for e in bar["check_order"] if e[0] == "group_floor"]
    bar["check_order"] = reordered
    out = S.score(bar, _scored(n_below=1), _panel())
    assert out["decided_at_check"] == "group_floor"
    assert [c["check"] for c in out["checks"]] == ["group_floor"], (
        "the scorer walked checks the bar did not list, so it is not reading the artifact"
    )


# --- refusals rather than confident wrong answers ------------------------------------------------

def test_a_metric_status_the_bar_has_no_outcome_for_is_REFUSED():
    """The degenerate-predictor case. The bar names FOUR outcomes and none covers it.

    `regulatory_association` now returns UNSCORABLE_ZERO_VARIANCE_PREDICTOR for a within-locus
    constant predictor. Inventing a fifth outcome for a pre-registered bar would not have been
    outcome-neutral, so the scorer refuses and says so instead.
    """
    rec = _scored()
    rec["status"] = "UNSCORABLE_ZERO_VARIANCE_PREDICTOR"
    rec["refusal_reason"] = "the predictor is constant within every locus"
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(_bar(), rec, _panel())
    assert exc.value.code == 4
    assert "constant within every locus" in str(exc.value)


def test_a_null_draw_count_that_disagrees_with_the_bar_is_REFUSED(monkeypatch):
    # Clears the unreachable-member declaration so execution gets PAST `panel_complete`, which is
    # first in the live check_order and would otherwise decide the verdict before the null is read.
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    rng = np.random.default_rng(1)
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(_bar(), _scored(draws=rng.normal(0, 0.05, 37).tolist()), _panel())
    assert exc.value.code == 3
    assert "pre-registers" in str(exc.value)


# --- the pre-registered outcomes ----------------------------------------------------------------

def test_the_group_floor_routes_to_its_own_pre_registered_outcome(monkeypatch):
    # Same reason as above: `panel_complete` precedes `group_floor`, so the panel gate has to be
    # cleared for this check to be the one that decides.
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    out = S.score(_bar(), _scored(n_below=1), _panel())
    assert out["verdict"] == "INDETERMINATE_GROUP_FLOOR"
    assert out["decided_at_check"] == "group_floor"


def test_an_absent_panel_member_is_PANEL_INCOMPLETE():
    panel = _panel()
    panel.pop("kmer_ridge")
    out = S.score(_bar(), _scored(), panel)
    assert out["verdict"] == "INDETERMINATE_PANEL_INCOMPLETE"
    assert "kmer_ridge" in out["checks"][0]["detail"]


def test_a_PRESENT_BUT_INERT_member_is_also_PANEL_INCOMPLETE_and_this_is_todays_real_state():
    """The measured state of the arm on 2026-11-28, and the point of the whole change.

    Every declared member is present, so a presence-only check calls the panel complete. But
    `tissue_label_shuffled` cannot reach the metric -- it permutes tissue labels and the metric has
    no tissue argument -- so it is a control that CANNOT FAIL, and counting it as satisfied is a
    false clean bill. It now routes to the bar's own INDETERMINATE_PANEL_INCOMPLETE.

    So the arm cannot currently reach REGULATORY_SIGNAL. That is deliberate and is a refusal, not
    a negative result about sequence models.
    """
    out = S.score(_bar(), _scored(within=0.9), _panel())
    assert out["verdict"] == "INDETERMINATE_PANEL_INCOMPLETE"
    assert "UNABLE to reach" in out["checks"][0]["detail"]
    assert "tissue_label_shuffled" in out["checks"][0]["detail"]


# --- non-vacuity: the positive outcome must be reachable ----------------------------------------

def test_REGULATORY_SIGNAL_IS_REACHABLE_once_the_panel_can_reach_the_statistic(monkeypatch):
    """Without this the suite could not tell a strict grader from a broken one.

    Every other test above ends in a refusal or an INDETERMINATE, because the live panel carries an
    unreachable member. A scorer that can NEVER return its positive outcome is not strict, it is
    broken -- so this clears the unreachable-member declaration and shows the full check_order runs
    to REGULATORY_SIGNAL on a strong result.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    out = S.score(_bar(), _scored(within=0.80), _panel(value=0.10))
    assert out["verdict"] == "REGULATORY_SIGNAL"
    assert out["decided_at_check"] == "primary_decision"
    assert all(c["passed"] for c in out["checks"])


def test_a_result_that_loses_to_a_panel_member_is_NO_CONDITIONED_SIGNAL(monkeypatch):
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    out = S.score(_bar(), _scored(within=0.20), _panel(value=0.55))
    assert out["verdict"] == "NO_CONDITIONED_SIGNAL"
    assert out["decided_at_check"] == "primary_decision"


def test_a_result_that_does_not_clear_its_own_null_is_NO_CONDITIONED_SIGNAL(monkeypatch):
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    rng = np.random.default_rng(9)
    out = S.score(_bar(), _scored(within=0.01, draws=rng.normal(0, 0.30, 200).tolist()), _panel())
    assert out["verdict"] == "NO_CONDITIONED_SIGNAL"
    assert out["decided_at_check"] == "permutation_null"


# --- the bar itself ------------------------------------------------------------------------------

def test_every_outcome_the_scorer_can_emit_is_declared_in_the_bar(monkeypatch):
    """A grader must not be able to emit a verdict its bar does not name."""
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    declared = set(_bar()["outcomes"])
    seen = set()
    rng = np.random.default_rng(3)
    for rec, panel in [
        (_scored(n_below=1), _panel()),
        (_scored(within=0.80), _panel(0.10)),
        (_scored(within=0.20), _panel(0.55)),
        (_scored(within=0.01, draws=rng.normal(0, 0.30, 200).tolist()), _panel()),
    ]:
        seen.add(S.score(_bar(), rec, panel)["verdict"])
    panel = _panel()
    panel.pop("gc_content")
    seen.add(S.score(_bar(), _scored(), panel)["verdict"])
    assert seen <= declared, "scorer emitted undeclared outcome(s): %s" % (seen - declared)
    assert len(seen) >= 3, "this test is too weak to be evidence: only reached %s" % seen


def test_the_amendment_left_every_decision_bearing_key_intact():
    """Pins the outcome-neutrality claim the amendment_record makes, so it cannot rot."""
    bar = _bar()
    rec = bar["amendment_record"]
    assert rec["pre_amendment_sha256"] == (
        "699ed14de1594297c6269b622cceccff2dea8b878b3e0661654c24b29a4cf463"
    )
    assert bar["frozen"] == "2026-11-26", "the original freeze date must not move"
    assert bar["amended"] == "2026-11-28"
    assert bar["thresholds_fixed_before_any_model_score"]["rule"].startswith(
        "No numeric effect-size tolerance"
    ), "the amendment must not have introduced an effect-size threshold"
    assert len(bar["outcomes"]) == 4, "the amendment must not have added an outcome"
    assert [e[0] for e in bar["check_order"]] == [
        "panel_complete", "group_floor", "permutation_null", "primary_decision",
    ], "the amendment must not have changed the check order"
