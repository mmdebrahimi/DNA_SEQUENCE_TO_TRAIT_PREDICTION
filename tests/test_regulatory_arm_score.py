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

# NOTE 2026-12-06. These fixtures used to hang their malformed-member cases on
# `locus_label_shuffled`, which was RETIRED from `panel_order` that day (it destroys the
# conditioning rather than the signal, so its contracted zero is unreachable by construction --
# `wiki/regulatory_panel_threshold_kind_2026-12-06.md`). A guard keyed on a member the scorer no
# longer reads passes VACUOUSLY: the scorer skips the bad value and the remaining members clear, so
# every one of these returned REGULATORY_SIGNAL instead of a refusal. They now target `kmer_ridge`,
# a LIVE member, which is what they were always meant to exercise -- the mechanism, not a name.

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
        # ADDED 2026-12-01 with the amendment. A scored record must now declare how many cell
        # types it covers, because the bar has a CONDITIONAL panel member that is required at 2+
        # and waived at 1. The scorer refuses when it is absent rather than defaulting to 1,
        # which would waive a mandatory control silently; these fixtures model a one-cell-type
        # substrate, which is what every substrate measured for this arm so far has been.
        "n_cell_types": 1,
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


def test_a_PRESENT_BUT_INERT_member_is_also_PANEL_INCOMPLETE(monkeypatch):
    """REWRITTEN 2026-12-01. The behaviour is unchanged; what changed is that it is no longer the
    arm's real state, so the test can no longer rely on the live panel to exercise it.

    Until the 2026-12-01 amendment this fired on the REAL panel: `tissue_label_shuffled` and
    `mean_profile` were both required and neither could reach the metric, so a presence-only check
    called the panel complete while two controls could not fail. The amendment retired one and made
    the other conditional, so no CURRENT member is inert -- which would leave this path untested
    and therefore decorative if the test were simply deleted.

    So the inertness is now INJECTED onto a live member. This is the honest shape: the guard must
    still demonstrably fire, because any future member can become inert the same way, and the
    original defect was invisible precisely because nobody had run it.
    """
    monkeypatch.setitem(
        RB.UNREACHABLE_MEMBERS, "gc_content",
        {"kind": "injected-for-test", "reason": "injected inertness, not a real property"},
    )
    out = S.score(_bar(), _scored(within=0.9), _panel())
    assert out["verdict"] == "INDETERMINATE_PANEL_INCOMPLETE"
    assert "UNABLE to reach" in out["checks"][0]["detail"]
    assert "gc_content" in out["checks"][0]["detail"]


def test_with_NO_member_inert_the_same_panel_now_grades(monkeypatch):
    """Non-vacuity for the test above: without the injection the same inputs reach a verdict.

    If this returned INDETERMINATE too, the test above would be passing for some unrelated reason
    and would be evidence of nothing.
    """
    assert not set(RB.PANEL_MEMBERS) & set(RB.UNREACHABLE_MEMBERS), (
        "a live panel member is declared inert, so the arm is ungradable and the amendment did not "
        "achieve what its record claims"
    )
    out = S.score(_bar(), _scored(within=0.9), _panel())
    assert out["verdict"] == "REGULATORY_SIGNAL"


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

    # EXTENDED 2026-11-29. `all(...)` above is true over an empty set, so on its own this test
    # could not tell a positive EARNED against five members from one passed over NONE -- which is
    # exactly how the vacuous-pass defect survived 13 green tests. Pin that every declared member
    # was actually in the comparison.
    decision = [c for c in out["checks"] if c["check"] == "primary_decision"][0]
    for member in _bar()["panel_order"]:
        assert member in decision["detail"], (
            "%s was not in the comparison, so this positive was not earned against the full "
            "panel: %s" % (member, decision["detail"])
        )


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


def test_both_amendments_left_every_decision_bearing_key_intact():
    """Pins what each amendment record CLAIMS, so neither claim can rot.

    EXTENDED 2026-12-01 for the second amendment. The two make DIFFERENT claims and must not be
    pinned as though they made the same one: 2026-11-28 claimed its additions could only
    CONSTRAIN, which was true of it; 2026-12-01 makes REGULATORY_SIGNAL reachable for the first
    time and says so in `this_amendment_is_NOT_outcome_neutral`. A test asserting
    outcome-neutrality across both would assert something the bar itself denies.
    """
    bar = _bar()
    rec = bar["amendment_record"]
    assert rec["pre_amendment_sha256"] == (
        "699ed14de1594297c6269b622cceccff2dea8b878b3e0661654c24b29a4cf463"
    )
    rec2 = bar["amendment_record_2026_12_01"]
    assert rec2["pre_amendment_sha256"] == (
        "5ea5e8edc40edfec492ac156cc85c1c9c183983e895e0d5d36c6fc1a099a58c2"
    )
    assert rec2["date"] == "2026-12-01"
    # Assert the SUBSTANCE of the non-neutrality claim, not the key name. A first version checked
    # for the phrase "NOT outcome neutral" and found it only in the key, so it would have passed on
    # a record whose text said the opposite.
    not_neutral = rec2["this_amendment_is_NOT_outcome_neutral"]
    assert "REGULATORY_SIGNAL reachable" in not_neutral, not_neutral
    assert "this one cannot" in not_neutral, (
        "the record must say plainly that the 2026-11-28 constrain-only claim does NOT carry over"
    )
    # And the narrower things that ARE true must be stated beside it, or the admission is unusable.
    true_instead = " ".join(rec2["what_is_true_instead"])
    assert "NO candidate model has been scored" in true_instead
    assert "set of numbers a primary must EXCEED is unchanged" in true_instead
    assert "Delegated user authority" in rec2["authority"]
    assert bar["frozen"] == "2026-11-26", "the original freeze date must not move"
    rec3 = bar["amendment_record_2026_12_02"]
    assert rec3["pre_amendment_sha256"] == (
        "325dafcaffbffb6bb958797e9ca180f7ac40081807fefaf86adfeb9c870226ae"
    )
    assert rec3["date"] == "2026-12-02"
    # The third amendment RETIRED a member, so the key assertion is that panel_order did NOT move:
    # that is what proves the set of figures a primary must exceed is unchanged.
    assert "panel_order" in " ".join(rec3["what_did_not_change"])

    # THE THIRD AMENDMENT, 2026-12-06 -- and it is the one that BREAKS the pattern the two above
    # share, so it is pinned on exactly that difference rather than by analogy.
    rec4 = bar["amendment_record_2026_12_06"]
    assert rec4["pre_amendment_sha256"] == (
        "a62c1af96d1b22d2620242c90d15e3b250dc81b6b634547d603b702e5d75914a"
    )
    assert rec4["date"] == "2026-12-06"
    # 12-01 and 12-02 both proved themselves by an UNCHANGED panel_order. This one MOVED it, so the
    # record must say so in those terms -- a retirement that lowered the bar while borrowing the
    # earlier legitimacy proof is precisely the bar-shopping shape this arm exists to prevent.
    not_neutral_4 = rec4["it_is_NOT_outcome_neutral_and_that_is_stated_first"]
    assert "LOWERS" in not_neutral_4, not_neutral_4
    assert "0.2976" in not_neutral_4 and "0.2884" in not_neutral_4, not_neutral_4
    assert "supersedes that proof" in not_neutral_4, (
        "the record must say it SUPERSEDES the unchanged-panel_order proof rather than relying on it"
    )
    assert "Delegated user authority" in rec4["authority"]
    # Decision 1 was NO, and check_order is the artifact of that answer.
    assert "ANSWERED NO" in rec4["decision_1_direction_gating"]
    assert [c[0] for c in bar["check_order"]] == [
        "panel_complete", "group_floor", "permutation_null", "primary_decision"]
    assert "locus_label_shuffled" not in bar["panel_order"]
    assert "locus_label_shuffled" in bar["retired_panel_members"]

    # The LIVE currency field. It read 2026-12-02 for part of 2026-12-06 because the amendment
    # script never touched it -- the one field a reader checks to ask whether what they are looking
    # at is current -- and was fixed forward by
    # scripts/fix_regulatory_bar_amended_key_2026-12-06.py. Pinned so it cannot go stale silently
    # again behind a fourth amendment.
    assert bar["amended"] == "2026-12-06", (
        "the bar's `amended` key is {!r} but its newest amendment record is dated {!r}. A stale "
        "currency field tells a reader the newest changes are not there."
        .format(bar["amended"], rec4["date"])
    )
    assert bar["thresholds_fixed_before_any_model_score"]["rule"].startswith(
        "No numeric effect-size tolerance"
    ), "the amendment must not have introduced an effect-size threshold"
    assert len(bar["outcomes"]) == 4, "the amendment must not have added an outcome"
    assert [e[0] for e in bar["check_order"]] == [
        "panel_complete", "group_floor", "permutation_null", "primary_decision",
    ], "the amendment must not have changed the check order"


# --- the adversarial cases that SHOULD have existed first (added 2026-11-29) -------------------
#
# Every test below reproduces a defect that shipped in this scorer on 2026-11-28 and was found by
# PROBING it rather than by reading it. The original suite passed 13/13 against code carrying two
# live false-positive paths, which is the measured cost of testing only the shapes you expect.
#
# Each was observed FAILING against the pre-fix scorer before being accepted; see
# `test_the_non_vacuity_proof_is_recorded` for where that evidence lives.


def _numeric_panel(value=0.10):
    return {m: value for m in _bar()["panel_order"]}


def test_an_ALL_NONE_panel_is_not_a_vacuous_pass(monkeypatch):
    """C1. Every declared KEY present, every VALUE None -- the vacuous universal quantifier.

    Pre-fix this returned REGULATORY_SIGNAL, because `_check_primary_decision` skipped None
    members and a universal quantifier over the resulting EMPTY set is trivially true. The detail
    string read "exceeds every scored member:" followed by nothing, which was the tell.

    An empty-set universal passing is not a quirk to work around -- it is the commonest shape of
    a check that cannot reject, which is the defect class this whole arm exists to catch.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    panel = {m: None for m in _bar()["panel_order"]}
    out = S.score(_bar(), _scored(within=0.80), panel)

    assert out["verdict"] == "INDETERMINATE_PANEL_INCOMPLETE", (
        "an unscored panel must never reach a positive verdict; got %r" % out["verdict"]
    )
    assert out["decided_at_check"] == "panel_complete"
    detail = out["checks"][0]["detail"]
    assert "PRESENT BUT UNSCORED" in detail, (
        "the refusal must distinguish present-but-unscored from ABSENT, or a reader goes looking "
        "for a missing key that is in fact there: %s" % detail
    )
    for member in _bar()["panel_order"]:
        assert member in detail, "every unscored member should be named: %s" % detail


def test_a_single_unscored_member_is_enough_to_block(monkeypatch):
    """The boundary, not just the all-None extreme. Four scored members do not carry a fifth."""
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    panel = _numeric_panel(0.10)
    # Was `mean_profile` until the 2026-12-01 amendment retired it. Any DECLARED member exercises
    # the same boundary; the point is that one unscored member of N blocks, not which one.
    panel["kmer_ridge"] = None
    out = S.score(_bar(), _scored(within=0.80), panel)

    assert out["verdict"] == "INDETERMINATE_PANEL_INCOMPLETE"
    detail = out["checks"][0]["detail"]
    assert "kmer_ridge" in detail
    assert "gc_content" not in detail, (
        "only the unscored member should be named, so the reader knows which one to fix: %s"
        % detail
    )


def test_a_NaN_panel_value_counts_as_unscored_too(monkeypatch):
    """NaN is not a usable figure, and every comparison against it answers False either way.

    Not raised in the review, but the same hole: `_member_value` treats NaN as unscored so a NaN
    member cannot pass `panel_complete` and then lose every comparison by accident.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    panel = _numeric_panel(0.10)
    panel["kmer_ridge"] = float("nan")
    out = S.score(_bar(), _scored(within=0.80), panel)

    assert out["verdict"] == "INDETERMINATE_PANEL_INCOMPLETE"
    assert "kmer_ridge" in out["checks"][0]["detail"]


def test_an_ANTI_PREDICTIVE_result_is_not_a_positive(monkeypatch):
    """C2. A conditioned Spearman of -0.80 against a 0.10 panel returned REGULATORY_SIGNAL.

    The bar's `primary_measurement` says "Spearman", not "|Spearman|", so wrapping the observed
    statistic in abs() was an unpre-registered liberty. Independently, this repo carries a
    HIGH-salience lesson that an inverted metric is a BUG SIGNATURE -- calibration, label column,
    row order, class mapping -- not an anti-predictive finding.

    Signed comparison routes it to the pre-registered NO_CONDITIONED_SIGNAL with no invented
    threshold, and the bug signature is surfaced as a non-verdict-bearing diagnostic.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    out = S.score(_bar(), _scored(within=-0.80), _numeric_panel(0.10))

    assert out["verdict"] == "NO_CONDITIONED_SIGNAL", (
        "a negative conditioned statistic must not read as the claimed regulatory signal; got %r"
        % out["verdict"]
    )
    notes = " ".join(out.get("diagnostics") or [])
    assert "bug signature" in notes, (
        "the inverted metric must be surfaced to the reader, not silently routed: %r" % notes
    )
    assert "did not affect the verdict" in notes, (
        "the diagnostic must state that it is not verdict-bearing"
    )


def test_the_negative_diagnostic_does_NOT_change_the_verdict(monkeypatch):
    """Non-vacuity for the separation itself: the note rides along, it does not decide.

    A clean POSITIVE must carry no diagnostic at all -- otherwise the field is just a second
    verdict wearing a different name, which is the conflation this repo separates on purpose.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    positive = S.score(_bar(), _scored(within=0.80), _numeric_panel(0.10))
    assert positive["verdict"] == "REGULATORY_SIGNAL"
    assert not (positive.get("diagnostics") or []), (
        "a clean positive must carry no diagnostic, or the field becomes noise"
    )


def test_the_comparison_set_must_cover_every_declared_member():
    """The belt-and-braces guard, tested DIRECTLY because `panel_complete` makes it unreachable.

    Unreachable code that is never exercised is decoration. This calls the helper past the gate
    to prove the guard fires, so a future caller that bypasses `panel_complete` cannot resurrect
    the vacuous pass.
    """
    bar = _bar()
    # Sized from the LIVE panel rather than a literal, so the 2026-12-01 amendment (5 members -> 3)
    # could not silently make this vacuous. A hardcoded [:3] became the WHOLE panel on that day and
    # the guard stopped having anything to refuse -- which is how a count literal rots.
    declared = bar["panel_order"]
    assert len(declared) >= 2, "this guard needs at least one member left out"
    short = {m: 0.10 for m in declared[:-1]}
    with pytest.raises(S.ScoreRefused) as exc:
        S._check_primary_decision(bar, _scored(within=0.80), short)
    assert exc.value.code == 4
    assert "covered %d of %d" % (len(declared) - 1, len(declared)) in str(exc.value)
    assert "compares nothing is not a comparison" in str(exc.value)


def test_the_three_null_refusals_each_name_their_own_cause(monkeypatch):
    """M1. One ambiguous message became three, each naming its own cause.

    Pre-fix, a 200-draw null carrying 7 NaNs refused with "the null carries 193 draws but the bar
    pre-registers 200" -- correct to fire, wrong about why. The count never was 193.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    bar = _bar()
    panel = _numeric_panel(0.10)
    rng = np.random.default_rng(5)
    good = rng.normal(0, 0.05, 200).tolist()

    seven_nan = good[:]
    for i in range(7):
        seven_nan[i] = float("nan")

    cases = {}
    for label, draws in [("short", good[:37]),
                         ("partial", seven_nan),
                         ("all_bad", [float("nan")] * 200),
                         ("infinite", [float("inf")] + good[1:])]:
        with pytest.raises(S.ScoreRefused) as exc:
            S.score(bar, _scored(within=0.80, draws=draws), panel)
        cases[label] = (exc.value.code, str(exc.value))

    # The count-mismatch case is the ONLY one allowed to blame the bar's draw count.
    assert cases["short"][0] == 3
    assert "pre-registers" in cases["short"][1]

    assert cases["partial"][0] == 4
    assert "pre-registers" not in cases["partial"][1], (
        "the NaN case must NOT blame the draw count -- that was the defect: %s"
        % cases["partial"][1]
    )
    assert "7 of 200" in cases["partial"][1], "name how many were unusable"

    assert cases["all_bad"][0] == 4
    assert "no usable draws at all" in cases["all_bad"][1]

    # An infinite draw slipped through the old NaN-only filter entirely and was scored silently.
    assert cases["infinite"][0] == 4
    assert "non-finite" in cases["infinite"][1]

    bodies = [body for _, body in cases.values()]
    assert len(set(bodies)) == len(bodies), "the refusals must be distinguishable by text alone"


def test_the_non_vacuity_proof_is_recorded():
    """Where the evidence lives that these tests fail against PRE-FIX code.

    A test written after a fix and never observed red is not evidence it would have caught
    anything. The plan required this proof, so the pointer is pinned here rather than left in a
    terminal scrollback: `wiki/regulatory_scorer_fix_nonvacuity_2026-11-29.json` records, per
    check, the pre-fix outcome and the post-fix one.
    """
    proof = Path(__file__).resolve().parents[1] / "wiki" / (
        "regulatory_scorer_fix_nonvacuity_2026-11-29.json"
    )
    assert proof.exists(), (
        "the non-vacuity proof artifact is missing: %s. Re-run the probe rather than deleting "
        "this test -- the proof is what makes the tests above evidence." % proof
    )
    rec = json.loads(proof.read_text(encoding="utf-8"))
    assert rec["all_new_checks_failed_pre_fix"] is True
    assert len(rec["checks"]) >= 4


# --- the two signed-comparison sites, pinned SEPARATELY (added 2026-11-29) ---------------------
#
# WHY THESE EXIST, and it is a measured gap rather than a tidiness one. The C2 fix replaced
# `abs(observed)` with a signed observed at TWO sites -- `_check_permutation_null` and
# `_check_primary_decision` -- and `test_an_ANTI_PREDICTIVE_result_is_not_a_positive` was the only
# test covering either. It cannot distinguish them: it asserts the VERDICT and not
# `decided_at_check`, and a conditioned statistic of -0.80 is caught by whichever of the two sites
# is still signed. Measured by reverting one site at a time against the 21-test suite:
#
#   revert abs() in `_check_primary_decision` only  -> 21 passed   (mutation SURVIVES)
#   revert abs() in `_check_permutation_null` only  -> 21 passed   (mutation SURVIVES)
#
# So C2 was pinned only against reverting BOTH at once, which is the one way the regression is
# least likely to come back. A single-site revert -- the realistic shape of the regression, e.g. a
# later reader "restoring symmetry" at one call site -- was invisible.
#
# Both are therefore pinned by DIRECT helper calls, for the same reason
# `test_the_comparison_set_must_cover_every_declared_member` is: routed through `score()` neither
# site can be isolated, because the two-sided ceiling `quantile(|draws|, 0.95)` is non-negative,
# so a negative observed ALWAYS fails `permutation_null` first and `_check_primary_decision` can
# never see one. Its signed comparison is belt-and-braces, and untested belt-and-braces is
# decoration.


def test_the_signed_observed_at_the_PERMUTATION_NULL_is_pinned_on_its_own():
    """A negative observed must FAIL this gate, not clear it on magnitude.

    Called directly because `score()` cannot isolate this site from the one below. -0.80 against a
    ceiling of about 0.094: signed it fails, and under `abs()` it would clear comfortably.
    """
    rng = np.random.default_rng(5)
    draws = rng.normal(0, 0.05, 200).tolist()
    ok, detail = S._check_permutation_null(_bar(), _scored(within=-0.80, draws=draws))

    assert ok is False, (
        "a conditioned statistic of -0.80 cleared the null, so the observed statistic is being "
        "compared on MAGNITUDE here. The bar says 'Spearman', not '|Spearman|': %s" % detail
    )
    assert "-0.8000" in detail, (
        "the detail must report the SIGNED observed value, or a reader cannot tell that an "
        "inverted metric was what failed: %s" % detail
    )


def test_the_signed_observed_at_PRIMARY_DECISION_is_pinned_on_its_own():
    """The same guarantee at the second site, which `score()` can never reach with a negative.

    An anti-predictive statistic must not out-rank a positive panel. Under the pre-fix `abs()` this
    returned True and the arm reported REGULATORY_SIGNAL for a conditioned Spearman of -0.80
    against a panel of 0.10.
    """
    ok, detail = S._check_primary_decision(_bar(), _scored(within=-0.80), _numeric_panel(0.10))

    assert ok is False, (
        "-0.80 exceeded a panel of 0.10, so this site is still comparing on magnitude: %s" % detail
    )
    assert "-0.8000" in detail
    assert "does not exceed" in detail


def test_a_strongly_ANTI_CORRELATED_panel_member_is_a_genuine_bar_to_clear():
    """The deliberate asymmetry: observed is SIGNED, panel members keep MAGNITUDE.

    This is a design choice the scorer's docstring states and nothing tested. A baseline at -0.80
    explains just as much within-locus variation as one at +0.80, so a model at +0.50 has NOT
    beaten it. Comparing the member signed instead would let 0.50 > -0.80 read as a win, which is
    the vacuous direction -- an anti-correlated baseline would become free to pass.
    """
    panel = _numeric_panel(0.10)
    panel["kmer_ridge"] = -0.80
    ok, detail = S._check_primary_decision(_bar(), _scored(within=0.50), panel)

    assert ok is False, (
        "0.50 beat an anti-correlated baseline of -0.80, so panel members are being compared "
        "signed. A shuffled-label null that explains 0.80 of the variance is a real bar: %s"
        % detail
    )
    assert "kmer_ridge 0.8000" in detail, (
        "the member should be reported at its magnitude, which is what it was compared at: %s"
        % detail
    )


# --- the accepted panel shapes and the mapped refusal status (added 2026-11-29) -----------------


def test_a_panel_member_may_carry_its_figure_as_a_DICT(monkeypatch):
    """`_member_value` documents two accepted shapes and only the bare number had coverage.

    A dict carrying `within_locus` is the shape `regulatory_association` itself returns, so this is
    the form a caller is most likely to hand over verbatim. Untested, it could have stopped working
    without any test noticing -- and because an unreadable member reads as UNSCORED, the failure
    mode is a silent INDETERMINATE rather than a crash.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    panel = {m: {"within_locus": 0.10, "pooled": 0.9} for m in _bar()["panel_order"]}
    out = S.score(_bar(), _scored(within=0.80), panel)

    assert out["verdict"] == "REGULATORY_SIGNAL"
    assert out["decided_at_check"] == "primary_decision"
    decision = [c for c in out["checks"] if c["check"] == "primary_decision"][0]
    for member in _bar()["panel_order"]:
        assert "%s 0.1000" % member in decision["detail"], (
            "the dict form's within_locus figure was not the one compared: %s" % decision["detail"]
        )


def test_a_DICT_member_carrying_no_figure_is_UNSCORED_not_silently_zero(monkeypatch):
    """The dict form's failure mode, which must route like any other unscored member.

    A dict with no `within_locus` key is a member that was reported but not scored. Defaulting it
    to 0.0 would be the worst case: a trivially-beaten member that makes the panel LOOK complete.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    panel = {m: {"within_locus": 0.10} for m in _bar()["panel_order"]}
    # Was `mean_profile` until the 2026-12-01 amendment retired it from `panel_order`; a dict
    # carrying no figure must route the same way whichever DECLARED member it belongs to.
    panel["kmer_ridge"] = {"pooled": 0.9, "status": "UNSCORABLE_ZERO_VARIANCE_PREDICTOR"}
    out = S.score(_bar(), _scored(within=0.80), panel)

    assert out["verdict"] == "INDETERMINATE_PANEL_INCOMPLETE"
    assert out["decided_at_check"] == "panel_complete"
    assert "PRESENT BUT UNSCORED" in out["checks"][0]["detail"]
    assert "kmer_ridge" in out["checks"][0]["detail"]


def test_a_REAL_refusal_record_routes_to_its_mapped_outcome_and_carries_no_note():
    """`_STATUS_TO_OUTCOME` has exactly one entry and it had no test.

    Built from the record `regulatory_metric.regulatory_association` ACTUALLY returns on its
    group-floor refusal, not from a SCORED fixture with the status swapped: the real one carries
    `within_locus: None` and `permutation_null: None`, and `_diagnostics` runs BEFORE the status
    branch, so it reads those Nones on every refusal. The property is that the mapped outcome is
    reached, no note is invented from a missing figure, and nothing raises on the way.
    """
    record = {
        "status": "UNSCORABLE_GROUP_FLOOR",
        "primary": None,
        "pooled": None,
        "within_locus": None,
        "n_used": 120,
        "n_loci": 6,
        "n_loci_below_min": 2,
        "min_n": 30,
        "below_min": {"L1": 11, "L2": 4},
        "permutation_null": None,
    }
    out = S.score(_bar(), record, _numeric_panel(0.10))

    assert out["verdict"] == "INDETERMINATE_GROUP_FLOOR", (
        "the bar's own outcome for a group-floor refusal was not reached; a status the scorer "
        "cannot map is a refusal, so losing this mapping turns a pre-registered outcome into an "
        "exit code"
    )
    assert out["decided_at_check"] == "metric_status"
    assert out["checks"] == [
        {"check": "metric_status", "passed": False, "detail": "UNSCORABLE_GROUP_FLOOR"}
    ]
    assert out["diagnostics"] == [], (
        "a refusal record carries within_locus=None, which is absent rather than negative; "
        "inventing a bug-signature note from it would cry wolf on every group-floor refusal: %s"
        % out["diagnostics"]
    )


def test_a_NON_NUMERIC_within_locus_does_not_crash_the_diagnostic_pass():
    """`_diagnostics` runs before every other branch, so a bad figure crashes the whole scorer.

    Found by mutation: replacing `isinstance(within, (int, float)) and within == within` with a
    plain `within is not None` survives every other test in this file, because the two predicates
    agree on EVERY numeric input -- None, negatives, positives, NaN and both infinities. The one
    input that separates them is a non-numeric one, where the loose version raises TypeError.

    That input is reachable: `main()` reads the result record from a JSON file named on the command
    line, so a hand-written or hand-edited record can carry `"within_locus": "-0.5"` as a string.
    Under the loose guard that is an unhandled traceback from the diagnostics pass -- before the
    scorer reaches any check, and bypassing the `ScoreRefused` contract entirely.
    """
    record = {
        "status": "SCORED",
        "within_locus": "-0.5",                      # a string, as a hand-edited record may be
        "n_loci_below_min": 0,
        "min_n": 30,
        "permutation_null": [0.0] * 200,
    }
    # The property is ONLY that it returns rather than raising. Whether a stringified negative
    # earns a note is incidental -- the checks go on to read it as -0.5 through `float()` -- and
    # pinning that either way would be pinning an accident.
    assert isinstance(S._diagnostics(record), list), (
        "a non-numeric figure must be survivable rather than a crash: the guard has to check the "
        "TYPE before comparing, not merely that the value is not None"
    )
    # The sibling shapes, pinned together so the guard's three clauses stay distinguishable.
    assert S._diagnostics({"within_locus": None}) == []
    assert S._diagnostics({}) == []
    assert S._diagnostics({"within_locus": float("nan")}) == [], (
        "NaN is not negative; a note claiming an inverted metric would be a false bug report"
    )
    assert len(S._diagnostics({"within_locus": -0.5})) == 1, (
        "non-vacuity: the pass must still fire on a genuinely negative statistic"
    )


# --- the diagnostic must reach a HUMAN, not only the JSON (added 2026-11-29) --------------------


def test_main_PRINTS_the_diagnostic_rather_than_only_serializing_it(tmp_path, capsys):
    """The standing lesson in this repo, applied to the field added yesterday.

    Two trust-surface disclosure layers once reached the artifact and never a human, because
    nothing rendered them -- `score()` can put a note in the dict and `main()` can still drop it
    silently. Nothing tested the rendering, so the `diagnostics` list was a disclosure only if the
    reader happened to open the JSON.

    Also pins that `--out` gates writing: the module docstring says it is read-only and writes
    nothing at all without it.
    """
    result = tmp_path / "result.json"
    panel = tmp_path / "panel.json"
    result.write_text(json.dumps(_scored(within=-0.80)), encoding="utf-8")
    panel.write_text(json.dumps(_numeric_panel(0.10)), encoding="utf-8")

    code = S.main(["--result", str(result), "--panel", str(panel)])
    printed = capsys.readouterr().out

    assert code == 0
    assert "DIAGNOSTIC:" in printed, (
        "the negative-statistic note never reached stdout. A block carried only in JSON is not a "
        "disclosure: %s" % printed
    )
    assert "bug signature" in printed
    assert "did not affect the verdict" in printed, (
        "the printed note must say it is not verdict-bearing, or a reader reads it as the verdict"
    )
    assert "wrote" not in printed, "nothing should be written without --out"
    # Both sides sorted: `glob` returns filesystem order, which is stable on NTFS and not on ext4.
    assert sorted(tmp_path.glob("*.json")) == sorted(
        [result, panel]
    ), "main() wrote a file despite --out being omitted"


def test_main_prints_NO_diagnostic_line_on_a_clean_record(tmp_path, capsys):
    """Non-vacuity for the test above: the line is conditional, not always printed.

    If `DIAGNOSTIC:` appeared unconditionally the previous test would pass against a scorer that
    had no diagnostic logic at all, and the field would be noise rather than a signal.
    """
    result = tmp_path / "result.json"
    panel = tmp_path / "panel.json"
    result.write_text(json.dumps(_scored(within=0.80)), encoding="utf-8")
    panel.write_text(json.dumps(_numeric_panel(0.10)), encoding="utf-8")

    code = S.main(["--result", str(result), "--panel", str(panel)])
    printed = capsys.readouterr().out

    assert code == 0
    assert "DIAGNOSTIC:" not in printed, (
        "a clean record printed a diagnostic, so the line is unconditional and carries no "
        "information: %s" % printed
    )
    assert "VERDICT" in printed


def test_main_returns_the_refusal_exit_code_rather_than_zero(tmp_path, capsys):
    """A refusal that exits 0 is a silent pass to any caller that checks the exit status.

    `main()` catches `ScoreRefused` and must propagate its code -- 3 for a disagreement with the
    bar, 4 for a data fault. Pinned on the draw-count mismatch, which is the exit-3 case.
    """
    result = tmp_path / "result.json"
    panel = tmp_path / "panel.json"
    rng = np.random.default_rng(1)
    result.write_text(
        json.dumps(_scored(within=0.80, draws=rng.normal(0, 0.05, 37).tolist())), encoding="utf-8"
    )
    panel.write_text(json.dumps(_numeric_panel(0.10)), encoding="utf-8")

    # The live bar stops at `panel_complete` before the null is read, so the refusal is reached
    # through a bar whose check_order is the null alone. The bar FILE is never touched: it is
    # loaded, edited in memory and written to tmp_path.
    bar = _bar()
    bar["check_order"] = [["permutation_null", "NO_CONDITIONED_SIGNAL"]]
    bar_path = tmp_path / "bar.json"
    bar_path.write_text(json.dumps(bar), encoding="utf-8")

    code = S.main(["--result", str(result), "--panel", str(panel), "--bar", str(bar_path)])
    printed = capsys.readouterr().out

    assert code == 3, "a refusal must not exit 0; a caller checking the status would read it as a pass"
    assert printed.startswith("REFUSED:")
    assert "pre-registers" in printed


def test_an_INFINITE_panel_value_counts_as_unscored_too(monkeypatch):
    """The NaN/inf asymmetry this plan's own Step 1 introduced, found by mutation testing.

    `_member_value` is meant to be the SINGLE definition of "scored", so rejecting NaN while
    admitting +/-inf was a contradiction inside the helper written to end that disagreement. An
    infinite member passed `panel_complete` and then beat every comparison, so the run landed on
    NO_CONDITIONED_SIGNAL -- a wrong verdict reached for a plausible-looking reason, which is
    harder to catch than a crash.

    Reachable from the CLI, not hypothetical: `main()` parses --panel with plain `json.loads`,
    which accepts the bare literals `Infinity` and `-Infinity` unless `parse_constant` is set.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    for bad in (float("inf"), float("-inf")):
        panel = _numeric_panel(0.10)
        panel["kmer_ridge"] = bad
        out = S.score(_bar(), _scored(within=0.80), panel)
        assert out["verdict"] == "INDETERMINATE_PANEL_INCOMPLETE", (
            "an infinite panel member must be UNSCORED, not compared; got %r for %r"
            % (out["verdict"], bad)
        )
        assert "kmer_ridge" in out["checks"][0]["detail"]
    assert S._member_value({"m": float("inf")}, "m") is None
    assert S._member_value({"m": float("-inf")}, "m") is None
    assert S._member_value({"m": 0.10}, "m") == 0.10, "a finite figure must still pass through"
