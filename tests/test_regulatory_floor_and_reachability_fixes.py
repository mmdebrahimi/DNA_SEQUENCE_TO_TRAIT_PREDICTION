"""The two 2026-11-29 fixes, each shown to FIRE rather than merely to pass.

Both changes left the existing 54-test regulatory suite green, which is exactly why these exist: a
test that passes before and after a fix is evidence of nothing. Each test below names the wrong
behaviour it would have accepted beforehand.

FIX C-2 -- the locus floor is enforced at GRADE TIME.
`_check_group_floor` did not read `bar` at all. `regulatory_association` takes `min_n` as an
ordinary keyword argument, so a record produced with `min_n=2` was graded as a pass whose own
detail string read "every locus meets the 2-row floor". The only guard,
`test_the_group_floor_the_bar_names_matches_the_metrics_own_floor`, pins the bar's number to the
module DEFAULT `MIN_LOCUS_N` -- and a default is not the value a run used, so it stayed green.

FIX M-2 -- `mean_profile` is DECLARED unreachable.
`UNREACHABLE_MEMBERS` named one blocker while the panel had two. `mean_profile` was unscorable only
as a runtime consequence of the metric's refusal, so it was invisible to any reader who had not run
it, and the composition that follows -- two of five required members permanently unscorable, so the
bar's first check can never pass -- went unnoticed for that reason.
"""

from __future__ import annotations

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


def _scored(min_n=30, n_below=0, within=0.60):
    rng = np.random.default_rng(5)
    rec = {
        "status": "SCORED",
        "primary": "within_locus",
        "pooled": 0.95,
        "within_locus": within,
        "n_used": 300,
        "n_loci": 6,
        "n_loci_below_min": n_below,
        "min_n": min_n,
        "below_min": {"L1": 11} if n_below else {},
        "permutation_null": rng.normal(0, 0.05, 200).tolist(),
        # ADDED 2026-12-01 with the amendment. A scored record must now declare how many cell
        # types it covers, because the bar has a CONDITIONAL panel member that is required at 2+
        # and waived at 1. The scorer refuses when it is absent rather than defaulting to 1,
        # which would waive a mandatory control silently; these fixtures model a one-cell-type
        # substrate, which is what every substrate measured for this arm so far has been.
        "n_cell_types": 1,
    }
    if min_n is None:
        del rec["min_n"]
    return rec


def _panel(value=0.10):
    return {m: value for m in _bar()["panel_order"]}


# --- FIX C-2: the floor the RUN used, not the default it declares -------------------------------


def test_a_record_produced_under_a_smaller_floor_is_REFUSED(monkeypatch):
    """The live defect. `regulatory_association(min_n=2)` returned SCORED and the scorer passed it.

    This is the only one of the probed wrong-verdict paths reachable from the REAL producer with no
    hand-written file: `min_n` is a plain kwarg on the shipped function.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(_bar(), _scored(min_n=2), _panel())
    assert exc.value.code == 3
    message = str(exc.value)
    assert "2" in message and "30" in message, message


def test_the_old_PASSING_detail_string_can_no_longer_be_produced(monkeypatch):
    """Verify by what should no longer be there, not by what should now be there.

    Before the fix this exact input produced a PASSED group_floor check whose detail read
    "every locus meets the 2-row floor" -- a sentence that states the defect and reads as a pass.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    try:
        out = S.score(_bar(), _scored(min_n=2), _panel())
    except S.ScoreRefused as exc:
        assert "2-row floor" not in str(exc)
        return
    rendered = str(out)
    raise AssertionError(
        "scoring a min_n=2 record should refuse; it returned %r" % rendered[:200]
    )


def test_a_record_carrying_no_floor_at_all_is_REFUSED(monkeypatch):
    """An unstated floor is not a floor. Absence must not read as agreement."""
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    with pytest.raises(S.ScoreRefused, match="no `min_n`"):
        S.score(_bar(), _scored(min_n=None), _panel())


def test_a_non_integral_floor_is_REFUSED_rather_than_truncated(monkeypatch):
    """30.7 must not pass by truncating to the 30 the bar names."""
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(_bar(), _scored(min_n=30.7), _panel())
    assert exc.value.code == 3


def test_a_boolean_floor_is_REFUSED_because_bool_subclasses_int(monkeypatch):
    """`True` arrives as 1 through int(), so it must be caught by the comparison, not admitted."""
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    with pytest.raises(S.ScoreRefused):
        S.score(_bar(), _scored(min_n=True), _panel())


def test_a_non_numeric_floor_is_REFUSED_with_its_own_wording(monkeypatch):
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    with pytest.raises(S.ScoreRefused, match="not a row count"):
        S.score(_bar(), _scored(min_n="thirty"), _panel())


def test_the_MATCHING_floor_still_grades_the_control_that_proves_non_vacuity(monkeypatch):
    """The guard must admit the right record, or it is refusing everything and proving nothing."""
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    out = S.score(_bar(), _scored(min_n=30), _panel())
    floor_checks = [c for c in out["checks"] if c["check"] == "group_floor"]
    assert floor_checks and floor_checks[0]["passed"] is True
    assert "30-row floor" in floor_checks[0]["detail"]


def test_thin_loci_under_the_RIGHT_floor_still_route_to_the_substrate_outcome(monkeypatch):
    """The substrate meaning is preserved: a correct floor with thin loci is NOT a refusal.

    This is the distinction the fix exists to keep. "loci are too thin" is a claim about the DATA
    and keeps its pre-registered outcome; "the run used a floor the bar never named" is a claim
    about PROVENANCE and raises. Collapsing them would publish a provenance error as a substrate
    finding.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    out = S.score(_bar(), _scored(min_n=30, n_below=1), _panel())
    assert out["verdict"] == "INDETERMINATE_GROUP_FLOOR"
    assert out["decided_at_check"] == "group_floor"


def test_the_floor_check_now_actually_reads_the_bar(monkeypatch):
    """Directly pins that `bar` is consulted -- the function used to ignore its own first argument.

    A bar whose floor is moved must change the verdict on an unchanged record. If the check still
    ignored `bar`, this record would pass against both.
    """
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})
    bar = _bar()
    bar["primary_measurement"]["minimum_rows_per_locus"] = 99
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(bar, _scored(min_n=30), _panel())
    assert "99" in str(exc.value)


# --- FIX M-2: mean_profile is declared, and the two mechanisms stay distinct --------------------


def test_the_mechanism_that_retired_mean_profile_is_STILL_RECORDED():
    """REWRITTEN 2026-12-01. The member left the panel; the reason it had to must not leave too.

    It was required and permanently unscorable for five days, which is why the bar was ungradable.
    `UNREACHABLE_MEMBERS` is deliberately NOT pruned by the amendment, so a reader who finds the
    shorter panel can still find out why it is shorter. Pruning it would make the amendment look
    like a free simplification.
    """
    entry = RB.UNREACHABLE_MEMBERS["mean_profile"]
    assert "zero" in entry["reason"].lower() or "constant" in entry["reason"].lower()
    assert "mean_profile" in RB.RETIRED_PANEL_MEMBERS
    assert "mean_profile" not in RB.PANEL_MEMBERS


def test_NO_live_panel_member_is_inert_which_is_what_the_amendment_bought():
    """The amendment's whole purpose, asserted rather than assumed.

    Before it, 2 of 5 required members could never carry a figure, so check_order's first row
    returned INDETERMINATE_PANEL_INCOMPLETE on every possible run. If a live member were inert
    again the bar would be ungradable again and every verdict artifact would be a refusal.
    """
    status = RB.panel_reachability({m: 1.0 for m in RB.PANEL_MEMBERS})
    assert sorted(m for m, v in status.items() if not v["reachable"]) == []
    # `locus_label_shuffled` left this list on 2026-12-06 -- RETIRED from panel_order, not found
    # unreachable. Reachability and MEMBERSHIP are different properties, and it was always reachable:
    # that is precisely why it carried the binding figure and why retiring it lowered the threshold.
    assert sorted(m for m, v in status.items() if v["reachable"]) == [
        "gc_content",
        "kmer_ridge",
    ]


def test_the_two_historical_blockers_still_carry_DIFFERENT_kinds():
    """One mechanism per member, read from the RECORD now that neither is in the live panel.

    `tissue_label_shuffled` awaits a metric argument and is CONDITIONAL; `mean_profile` is
    undefined by construction and is RETIRED. A reader who cannot tell these apart will think the
    same fix applies to both -- and will think acquiring data fixes the second one, which nothing
    can.
    """
    kinds = {m: RB.UNREACHABLE_MEMBERS[m]["kind"]
             for m in ("mean_profile", "tissue_label_shuffled")}
    assert kinds["mean_profile"] != kinds["tissue_label_shuffled"]
    assert kinds["mean_profile"] == "metric-refuses-predictor"
    assert kinds["tissue_label_shuffled"] == "undefined-under-the-pinned-locus-definition", (
        "the kind was CORRECTED 2026-12-02: 'perturbation-not-consumed' blamed the metric for "
        "having no tissue argument, which was wrong when written"
    )
    assert "mean_profile" in RB.RETIRED_PANEL_MEMBERS
    assert "tissue_label_shuffled" in RB.RETIRED_PANEL_MEMBERS, (
        "retired 2026-12-02; it was CONDITIONAL for one day and that call was reversed"
    )


def test_panel_reachability_keeps_the_shape_its_two_consumers_read():
    """`reachable` and `reason` are consumed by the scorer and by the contract test; `kind` is additive."""
    status = RB.panel_reachability({"gc_content": 1.0})
    for member, entry in status.items():
        assert set(entry) == {"present", "reachable", "kind", "reason"}, member
        assert isinstance(entry["present"], bool)
        assert isinstance(entry["reachable"], bool)
    assert status["gc_content"]["present"] is True
    assert status["kmer_ridge"]["present"] is False


def test_a_RETIRED_member_carrying_a_NUMBER_is_IGNORED_and_never_rejoins_the_comparison():
    """REPLACES the pre-amendment version, which asserted that such a number blocked the panel.

    `mean_profile_predictor` can never legitimately produce a figure, so a panel presenting one is
    a hand-written or mis-wired input. Before 2026-12-01 it was a DECLARED member, so the number
    made the panel look complete and the comparison ran against it; the fix then was to block.
    Now it is retired, and the risk inverts: a stale caller still emitting the key must not be able
    to re-admit it to the comparison, where a low value would be a free member for the primary to
    beat.
    """
    panel = _panel(value=0.10)
    panel["mean_profile"] = 0.0001
    out = S.score(_bar(), _scored(min_n=30), panel)
    assert out["verdict"] == "REGULATORY_SIGNAL", (
        "a retired member carrying a number should change nothing; got %s" % out["verdict"]
    )
    comparison = out["checks"][-1]["detail"]
    assert "mean_profile" not in comparison, (
        "the retired member re-entered the primary comparison: %s" % comparison
    )
    for member in _bar()["panel_order"]:
        assert member in comparison, "declared member %s missing from the comparison" % member


def test_a_malformed_unreachable_entry_is_REFUSED_not_rendered_as_a_dict(monkeypatch):
    """A legacy bare-string entry would otherwise be formatted into the scorer's reason text."""
    monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {"gc_content": "a bare string"})
    with pytest.raises(TypeError, match="must be a dict carrying"):
        RB.panel_reachability({})


# --- the 2026-11-29 constraint expiry: the reason must not outlive its evidence ------------------


def test_the_tissue_reason_no_longer_claims_the_substrate_is_ABSENT():
    """R9 constraint expiry, pinned where it can fire.

    The 2026-11-28 entry gave TWO grounds: the metric takes no tissue argument, and no scored
    multi-tissue substrate exists to add one against. The second was measured FALSE on 2026-11-29
    (30 ENCODE tracks over 23 tissue terms, every probed locus at the bar's 30-row floor). A reason
    string the scorer RENDERS is a live claim, not a comment, so leaving the expired half in place
    would tell every reader to go acquire data that is already measured.

    This guard is one-directional on purpose: it pins that the expired CLAIM is gone and that the
    surviving one is still stated. It does not pin the whole sentence, which would turn any honest
    rewording into a failure.
    """
    reason = RB.UNREACHABLE_MEMBERS["tissue_label_shuffled"]["reason"]
    assert "no scored multi-tissue substrate exists" not in reason, reason
    # CORRECTED 2026-12-02. This used to require that "takes no tissue argument" still be stated as
    # the SURVIVING blocker. That claim was itself wrong: a null reaches the statistic by perturbing
    # something the metric already consumes, so the metric was never the obstacle. Both of the
    # 2026-11-28 grounds are now expired -- one measured false on 11-29, one mis-diagnosed -- and
    # the live reason is the locus-definition incompatibility.
    assert "takes no tissue argument" not in reason, (
        "the MIS-DIAGNOSED blocker is back: a null does not need a tissue argument to reach the "
        "statistic, and saying so sends the next reader to change the metric for nothing"
    )
    assert "cannot both hold" in reason.lower(), (
        "the live blocker -- the contracted control and the pinned locus definition are mutually "
        "exclusive -- must be stated, or the member "
        "reads as unexplained"
    )


def test_the_two_blockers_do_not_both_read_as_PERMANENT():
    """One awaits non-frozen code; the other is undefined by construction. Collapsing them misleads.

    `kind` already separates the mechanisms. This pins the consequence a reader acts on: only
    `mean_profile` may be described as unfixable, because a tissue argument is reachable work while
    a within-locus-constant predictor has no within-locus residual at any substrate size.
    """
    tissue = RB.UNREACHABLE_MEMBERS["tissue_label_shuffled"]["reason"].lower()
    mean_profile = RB.UNREACHABLE_MEMBERS["mean_profile"]["reason"].lower()
    assert "no substrate can make it scorable" in mean_profile, mean_profile
    assert "no substrate" not in tissue, (
        "tissue_label_shuffled must NOT carry a no-substrate-can-fix-this claim: a substrate was "
        "measured, so its blocker is reachable work"
    )
