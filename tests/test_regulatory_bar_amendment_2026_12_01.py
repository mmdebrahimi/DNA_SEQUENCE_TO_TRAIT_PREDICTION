"""The 2026-12-01 three-item amendment, pinned on its own terms.

WHY A SEPARATE FILE. The amendment makes `REGULATORY_SIGNAL` reachable for the first time, so the
things worth pinning are not the things the pre-amendment suite pins. They are: that the set of
numbers a primary must EXCEED did not change; that the new conditional gate cannot be waived
silently; that the bar and the code agree about which members are conditional and which retired;
and that the pinned locus rule still returns the bin size the already-measured threshold belongs to.

THE PROOF THAT MATTERS IS THE COMPARISON SET, and it is taken from the COMMITTED 2026-11-30 record
rather than asserted. A first draft of this file planned to prove outcome-neutrality by scoring the
committed panel and showing the verdict is NO_CONDITIONED_SIGNAL. That proof is VACUOUS: on that
run the primary WAS `kmer_ridge`, which is also a panel member, and a member compared against
itself fails the strict `>` in `_check_primary_decision` whatever the amendment did. So the verdict
would have come out negative for a reason that has nothing to do with the amendment.

NOTHING HERE SCORES A CANDIDATE MODEL, and nothing here writes a verdict artifact. Observed values
are synthetic fixtures chosen to sit either side of the measured threshold.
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

BAR_PATH = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"
FIRST_SCORE = ROOT / "wiki" / "regulatory_arm_first_score_2026-11-30.json"

#: The locus-label-shuffled figure measured 2026-11-30. It is the BINDING member -- the largest of
#: the three -- so it is the threshold a primary has to clear. Lives here as the value this file
#: checks the scorer AGAINST, never as something written into the bar.
#: The largest figure a primary must EXCEED, read from the committed 2026-11-30 panel cache.
#:
#: MOVED 2026-12-06, and this line is the mechanical proof that the retirement was NOT
#: outcome-neutral. It was 0.29756785525266455 (`locus_label_shuffled`) from this bar's freezing
#: until 2026-12-06, when that member was retired from `panel_order` for being the wrong KIND of
#: quantity -- a locus-label shuffle destroys the conditioning rather than the signal, so its
#: conditioned figure converges on the POOLED statistic by construction and was never comparable
#: with a primary's conditioned one (`wiki/regulatory_panel_threshold_kind_2026-12-06.md`).
#: The binding member is now `kmer_ridge`, and the threshold LOWERED by 0.009185.
MEASURED_BINDING_THRESHOLD = 0.2883829383056572
MEASURED_BINDING_THRESHOLD_BEFORE_2026_12_06 = 0.29756785525266455


def _bar():
    return json.loads(BAR_PATH.read_text(encoding="utf-8"))


def _committed_panel():
    if not FIRST_SCORE.exists():  # pragma: no cover - the artifact is tracked
        pytest.skip("the 2026-11-30 first-score artifact is absent")
    return json.loads(FIRST_SCORE.read_text(encoding="utf-8"))["panel"]


def _scored(within, n_cell_types=1, draws=None):
    """A metric record shaped like regulatory_association's SCORED return."""
    if draws is None:
        draws = np.random.default_rng(5).normal(0, 0.05, 200).tolist()
    return {
        "status": "SCORED",
        "primary": "within_locus",
        "pooled": 0.95,
        "within_locus": within,
        "n_used": 51620,
        "n_loci": 1251,
        "n_loci_below_min": 0,
        "min_n": 30,
        "below_min": {},
        "n_cell_types": n_cell_types,
        "permutation_null": draws,
    }


def _real_panel():
    """LIVE panel members that carried a number on 2026-11-30, at their measured values.

    Scoped to `panel_order` as of 2026-12-06. Reading every member that carried a figure would put
    the RETIRED `locus_label_shuffled` back into the comparison set and silently restore the
    threshold the retirement removed -- a fixture quietly contradicting the bar it tests.
    """
    panel = set(_bar()["panel_order"])
    return {m: v["within_locus"] for m, v in _committed_panel().items()
            if v.get("within_locus") is not None and m in panel}


# --- the comparison set did not change -----------------------------------------------------------

def test_the_amended_panel_is_EXACTLY_the_set_that_carried_a_number_on_2026_11_30():
    """THE load-bearing check on the amendment's central claim.

    `what_is_true_instead` says "the set of numbers a primary must EXCEED is unchanged". That is
    checkable against the committed record rather than arguable: the members the amendment kept
    must be precisely those that carried a usable figure before it, so no threshold was dropped and
    none was added.
    """
    carried_a_number = {m for m, v in _committed_panel().items()
                        if v.get("within_locus") is not None}
    panel = set(_bar()["panel_order"])
    retired = _bar()["retired_panel_members"]

    # HALF ONE, UNCHANGED AND STILL STRICT: nothing in the panel may have failed to carry a figure.
    # A member with no number cannot be exceeded, so it would block check_order's first row forever.
    assert not (panel - carried_a_number), (
        "these panel members carried no figure on 2026-11-30: %s"
        % sorted(panel - carried_a_number))

    # HALF TWO, RE-SCOPED 2026-12-06. The 12-01 claim was that the panel is EXACTLY the set that
    # carried a figure. The 12-06 amendment SUPERSEDES that: it retired `locus_label_shuffled`,
    # which did carry one -- the binding one. The equality cannot hold and should not be asserted.
    #
    # What this test still protects is the thing that mattered: a figure may not leave the
    # comparison set SILENTLY. A member that carried a number and is no longer in the panel must be
    # in `retired_panel_members` WITH A REASON, so a quiet deletion still turns this red.
    dropped = carried_a_number - panel
    for name in sorted(dropped):
        assert name in retired, (
            "%s carried a figure on 2026-11-30 and is no longer in panel_order, but is not recorded "
            "in retired_panel_members. A threshold may not leave the comparison set silently."
            % name)
        assert retired[name].get("reason"), "%s is retired with no reason recorded" % name


def test_the_members_the_amendment_removed_are_exactly_those_that_carried_NO_number():
    """The complement, so the check above cannot pass by both sides being wrong together."""
    carried_nothing = {m for m, v in _committed_panel().items()
                       if v.get("within_locus") is None}
    removed = (set(_bar()["retired_panel_members"])
               | set(_bar().get("conditional_panel_members", {})))

    # Every member that carried NO number must have been removed. This direction is the original
    # claim and is untouched: leaving an unscored member in the panel is what made the bar
    # ungradable for five days.
    assert carried_nothing <= removed, (
        "these carried no figure and are still live: %s" % sorted(carried_nothing - removed))

    # The converse is no longer equality, by design. The 12-06 amendment removed a member that DID
    # carry a figure, so any extra removal must declare a retirement date LATER than 2026-12-01 --
    # which is what distinguishes a recorded supersession from the 12-01 amendment having quietly
    # dropped a threshold it claimed not to touch.
    for name in sorted(removed - carried_nothing):
        entry = _bar()["retired_panel_members"].get(name)
        assert entry is not None, "%s removed but not recorded as retired" % name
        assert entry.get("retired", "") > "2026-12-01", (
            "%s carried a figure and was removed, but its retirement is dated %r -- on or before "
            "2026-12-01, which would mean the 12-01 amendment dropped a threshold while claiming "
            "the comparison set was unchanged." % (name, entry.get("retired")))
    # And each removed member must say WHY in the bar, not merely be absent from the panel.
    # Every retirement must state a REASON. The subsumption key is specific to mean_profile,
    # whose constraint moved into the primary; tissue_label_shuffled's constraint did not move
    # anywhere -- it is lost, which its own entry and honest limit 7 both say.
    for name, entry in _bar()["retired_panel_members"].items():
        assert entry["reason"], name
    assert _bar()["retired_panel_members"]["mean_profile"]["where_the_constraint_now_LIVES"]
    for name, entry in _bar().get("conditional_panel_members", {}).items():
        assert entry["required_when"] and entry["waived_when"], name


def test_the_verdict_FLIPS_either_side_of_the_measured_threshold():
    """The amendment is only meaningful if the bar now DECIDES, and decides on the right number.

    Both halves matter. If nothing cleared the panel the amendment would have bought nothing; if
    everything cleared it, the panel would not be a bar. The threshold is the largest member
    measured on 2026-11-30, and it is read from the committed artifact rather than restated.
    """
    panel = _real_panel()
    assert max(panel.values()) == pytest.approx(MEASURED_BINDING_THRESHOLD), (
        "the binding member moved; re-read this test's premise before changing the constant"
    )

    below = S.score(_bar(), _scored(MEASURED_BINDING_THRESHOLD - 0.001), panel)
    above = S.score(_bar(), _scored(MEASURED_BINDING_THRESHOLD + 0.001), panel)
    assert below["verdict"] == "NO_CONDITIONED_SIGNAL", below
    assert above["verdict"] == "REGULATORY_SIGNAL", above
    assert below["decided_at_check"] == "primary_decision"
    assert above["decided_at_check"] == "primary_decision"


def test_a_primary_that_IS_a_panel_member_fails_against_itself():
    """Pins why the obvious proof of outcome-neutrality was vacuous, so nobody re-derives it.

    On the 2026-11-30 run the primary was `kmer_ridge`, which is also a panel member. The
    comparison is a strict `>`, so a member cannot exceed itself and the verdict is negative
    regardless of the amendment. Scoring that record proves nothing about this amendment, and this
    test exists so that reasoning is recorded rather than rediscovered.
    """
    panel = _real_panel()
    out = S.score(_bar(), _scored(panel["kmer_ridge"]), panel)
    assert out["verdict"] == "NO_CONDITIONED_SIGNAL"
    assert "kmer_ridge" in out["checks"][-1]["detail"]


# --- the conditional gate: RETIRED 2026-12-02, and the mechanism kept provable ------------------
#
# This section used to pin a LIVE conditional member. `tissue_label_shuffled` was made conditional
# on 2026-12-01 and retired on 2026-12-02, because the contracted control is unsatisfiable under
# the locus definition the bar pins -- so the gate could never fire on anything it could also
# grade. See wiki/tissue_null_infeasible_2026-12-02.md.
#
# The MECHANISM is still in the scorer with no declared members, on the doubt-layer precedent: do
# not ship speculative output, but make its absence detectable when it starts mattering. So the
# tests below run it against a SIMULATED bar. Deleting them would leave the cell-type-count
# requirement unproven, and a future bar that declares a conditional member would get it silently
# waived -- which is the single failure the requirement exists to prevent.


def _bar_with_a_conditional_member():
    """A COPY of the live bar carrying one conditional member. The real bar is never written."""
    bar = _bar()
    bar["conditional_panel_members"] = {
        "__simulated_member__": {
            "required_when": "the substrate carries 2 or more cell types",
            "waived_when": "the substrate carries exactly 1 cell type",
        }
    }
    return bar


def test_the_bar_now_declares_NO_conditional_members():
    """The retirement, asserted on the artifact rather than taken from the memo."""
    bar = _bar()
    assert "conditional_panel_members" not in bar, (
        "the key must be REMOVED, not emptied: the schema test requires every declared key to be "
        "non-empty, so an empty dict would turn it red"
    )
    assert RB.CONDITIONAL_PANEL_MEMBERS == ()
    # Three as of 2026-12-06: `locus_label_shuffled` joined them, for the wrong-KIND-of-quantity
    # reason rather than the never-carried-a-figure reason the first two share.
    assert set(bar["retired_panel_members"]) == {
        "locus_label_shuffled", "mean_profile", "tissue_label_shuffled"}


def test_with_no_conditional_member_the_gate_is_INERT_and_the_count_is_NOT_required():
    """A record with no cell-type count must now grade, where yesterday it refused.

    This is the one behavioural consequence of the retirement, and it is asserted rather than
    assumed: the required-input refusal was correct while a conditional member existed and would be
    dead weight now.
    """
    record = _scored(0.95)
    del record["n_cell_types"]
    out = S.score(_bar(), record, _real_panel())
    assert out["verdict"] == "REGULATORY_SIGNAL"
    assert "no conditional panel members" in out["checks"][0]["detail"]


def test_TRIPWIRE_a_bar_that_declares_a_conditional_member_REQUIRES_the_count():
    """The mechanism must still fire. Run against a simulated bar, never the real one.

    If this ever goes red, the cell-type-count requirement has rotted and any future conditional
    member would be waived silently on every run -- reported identically to the control passing.
    """
    record = _scored(0.95)
    del record["n_cell_types"]
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(_bar_with_a_conditional_member(), record, _real_panel())
    assert exc.value.code == 4
    assert "n_cell_types" in str(exc.value)
    assert "WAIVE" in str(exc.value)


@pytest.mark.parametrize("bad", [0, -1, "two", None, 1.5])
def test_TRIPWIRE_a_nonsensical_count_is_REFUSED_rather_than_coerced(bad):
    """1.5 is the load-bearing case: int() truncates it to 1, which BUYS the waiver."""
    record = _scored(0.95)
    record["n_cell_types"] = bad
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(_bar_with_a_conditional_member(), record, _real_panel())
    assert exc.value.code == 4


def test_TRIPWIRE_one_cell_type_WAIVES_and_says_so_while_two_REQUIRE_and_refuse():
    """Both arms of the mechanism, on the simulated bar. An invisible waiver is the defect."""
    sim = _bar_with_a_conditional_member()

    waived = S.score(sim, _scored(0.95, n_cell_types=1), _real_panel())
    assert waived["verdict"] == "REGULATORY_SIGNAL"
    assert "WAIVED" in waived["checks"][0]["detail"]
    assert "NO tissue-specificity claim" in waived["checks"][0]["detail"]

    required = S.score(sim, _scored(0.95, n_cell_types=2), _real_panel())
    assert required["verdict"] == "INDETERMINATE_PANEL_INCOMPLETE"
    assert required["decided_at_check"] == "panel_complete"
    assert "ABSENT" in required["checks"][0]["detail"]


def test_the_retired_members_carry_DIFFERENT_reasons_and_neither_is_the_metric():
    """Two retirements, two mechanisms, and the second one's first diagnosis was WRONG.

    `mean_profile` is vacuous by construction and its constraint is subsumed by the primary.
    `tissue_label_shuffled` is undefined under the pinned locus reading. Neither is blocked by the
    metric lacking a tissue argument, which is what the 2026-12-01 record claimed -- a null reaches
    the statistic by perturbing something the metric already consumes.
    """
    retired = _bar()["retired_panel_members"]
    mp, ts = retired["mean_profile"], retired["tissue_label_shuffled"]
    assert mp["reason"] != ts["reason"]
    assert "subsumed" in mp["where_the_constraint_now_LIVES"].lower()
    assert "cannot both hold" in ts["reason"].lower()
    assert "wrong when written" in ts["the_2026_12_01_record_NAMED_THE_WRONG_BLOCKER"].lower()
    assert RB.UNREACHABLE_MEMBERS["tissue_label_shuffled"]["kind"] == (
        "undefined-under-the-pinned-locus-definition"
    ), "the corrected kind must not drift back to naming the metric"


def test_the_bar_records_what_the_retirement_COSTS():
    """The loss must be in the bar, not only in a memo nobody is required to open."""
    limits = " ".join(_bar()["honest_limits_fixed_in_advance"])
    assert "NO TISSUE CONTROL" in limits
    assert "does not answer it" in limits


# --- bar and code must agree, and the ties must be shown to fire ---------------------------------

def test_the_bar_and_the_code_agree_on_conditional_and_retired_members():
    """Set equality in BOTH directions, like the panel_order tie in test_regulatory_bar_contract.

    `conditional_panel_members` is ABSENT from the bar since 2026-12-02, so the bar side is the
    empty set and the code side must match. Reading it with `.get(..., {})` rather than `[...]` is
    deliberate: the category is legitimately absent, not missing.
    """
    bar = _bar()
    assert set(bar.get("conditional_panel_members", {})) == set(RB.CONDITIONAL_PANEL_MEMBERS) == set()
    assert set(bar["retired_panel_members"]) == set(RB.RETIRED_PANEL_MEMBERS)
    assert set(bar["panel_order"]) == set(RB.PANEL_MEMBERS)
    # No member may be in two categories at once.
    assert not set(RB.PANEL_MEMBERS) & set(RB.CONDITIONAL_PANEL_MEMBERS)
    assert not set(RB.PANEL_MEMBERS) & set(RB.RETIRED_PANEL_MEMBERS)
    assert not set(RB.CONDITIONAL_PANEL_MEMBERS) & set(RB.RETIRED_PANEL_MEMBERS)


def _categories_agree(bar, code_panel, code_conditional, code_retired):
    """Pure predicate, so the tie can be run against a SIMULATED disagreement.

    Written as a function because the first version of the non-vacuity check below asserted
    `declared != declared | {"x"}` -- true for any set, so it could not fail and proved nothing
    about the tie it claimed to guard.
    """
    return (
        set(bar["panel_order"]) == set(code_panel)
        and set(bar.get("conditional_panel_members", {})) == set(code_conditional)
        and set(bar["retired_panel_members"]) == set(code_retired)
    )


def test_the_category_tie_is_NON_VACUOUS():
    """Show the tie can FAIL. A check that cannot reject anything is not a control."""
    bar = _bar()
    assert _categories_agree(
        bar, RB.PANEL_MEMBERS, RB.CONDITIONAL_PANEL_MEMBERS, RB.RETIRED_PANEL_MEMBERS
    ), "precondition: the real bar and the real code should agree"

    # Each mutation is the real drift shape: one side gains or loses a member.
    assert not _categories_agree(
        bar, tuple(RB.PANEL_MEMBERS) + ("__sixth__",),
        RB.CONDITIONAL_PANEL_MEMBERS, RB.RETIRED_PANEL_MEMBERS
    ), "a panel member declared only in CODE was not caught"
    assert not _categories_agree(
        bar, RB.PANEL_MEMBERS, ("__ghost__",), RB.RETIRED_PANEL_MEMBERS
    ), "a conditional member declared only in CODE was not caught"
    assert not _categories_agree(
        bar, RB.PANEL_MEMBERS, RB.CONDITIONAL_PANEL_MEMBERS, ()
    ), "a retired member dropped from CODE was not caught"


def test_the_CLI_grades_WITHOUT_a_cell_type_count_and_still_accepts_one(tmp_path):
    """The CLI seam, after the retirement left no conditional member to gate on.

    The flag is KEPT rather than removed. It costs nothing, it is the only way an operator can state
    a substrate property the metric cannot report, and a future bar declaring a conditional member
    needs it on the day it lands rather than a release later.
    """
    record = _scored(0.95)
    del record["n_cell_types"]
    rp = tmp_path / "result.json"
    pp = tmp_path / "panel.json"
    rp.write_text(json.dumps(record), encoding="utf-8")
    pp.write_text(json.dumps(_real_panel()), encoding="utf-8")
    argv = ["--result", str(rp), "--panel", str(pp)]

    assert S.main(argv) == 0, "with no conditional member the count must not be required"
    assert S.main(argv + ["--n-cell-types", "1"]) == 0, "stating it anyway must still grade"


def test_the_CLI_REFUSES_when_the_flag_and_the_record_DISAGREE(tmp_path):
    """Two sources disagreeing about the substrate is not something to resolve silently.

    Still live after the retirement: the contradiction check runs on the stamping path, which does
    not depend on whether any conditional member is declared.
    """
    rp = tmp_path / "result.json"
    pp = tmp_path / "panel.json"
    rp.write_text(json.dumps(_scored(0.95, n_cell_types=1)), encoding="utf-8")
    pp.write_text(json.dumps(_real_panel()), encoding="utf-8")
    assert S.main(["--result", str(rp), "--panel", str(pp), "--n-cell-types", "4"]) == 4


def test_the_LADDER_lives_in_two_places_and_they_agree():
    """The amendment copied the ladder into the bar, so it now exists twice.

    Two copies that agree by coincidence is the exact defect `test_regulatory_bar_contract` was
    written for (the panel membership list in three places). This ties them.
    """
    import regulatory_arm_first_score as F

    locus = _bar()["primary_measurement"]["locus_definition"]
    assert tuple(locus["ladder_bp"]) == tuple(F.BIN_LADDER_BP), (
        "the bar's ladder %s disagrees with the script's %s"
        % (locus["ladder_bp"], list(F.BIN_LADDER_BP))
    )
    assert locus["coverage_rule"] == pytest.approx(F.COVERAGE_RULE)


def test_the_pinned_rule_still_RETURNS_500_kb_on_the_committed_coverage_table():
    """So the already-measured 0.2976 threshold stands without a re-score.

    The amendment pins a RULE, not a bin size. If the rule applied to the committed coverage table
    returned anything other than 500 kb, every panel figure would belong to a different grouping
    and would have to be re-measured before any predictor could be graded.
    """
    record = json.loads(FIRST_SCORE.read_text(encoding="utf-8"))
    grouping = record["grouping_rule_fixed_before_any_score"]
    locus = _bar()["primary_measurement"]["locus_definition"]

    table = sorted(grouping["ladder_measurements"], key=lambda e: e["bin_bp"])
    selected = next(e["bin_bp"] for e in table if e["coverage"] > locus["coverage_rule"])
    assert selected == locus["returns_on_the_k562_lentimpra_substrate"] == 500000
    assert selected == grouping["selected_bin_bp"], (
        "the pinned rule selects a different bin than the run that measured the panel"
    )


def test_the_rule_is_SENSITIVE_to_the_coverage_table_it_reads():
    """Non-vacuity for the check above: a different table must select a different bin."""
    locus = _bar()["primary_measurement"]["locus_definition"]
    fake = [{"bin_bp": 50000, "coverage": 0.9}, {"bin_bp": 500000, "coverage": 0.99}]
    selected = next(e["bin_bp"] for e in fake if e["coverage"] > locus["coverage_rule"])
    assert selected == 50000, "the rule ignored its input, so the test above proves nothing"


# --- the amendment's own discipline --------------------------------------------------------------

def test_honest_limit_index_3_still_means_what_every_other_artifact_cites():
    """`honest_limits[3]` is cited BY INDEX across this arm's memos and in the bar's own new text.

    The amendment appends, so indices 0-3 keep their meaning. Inserting instead would silently
    repoint every citation at a different sentence.
    """
    limits = _bar()["honest_limits_fixed_in_advance"]
    assert limits[3] == "Cell types are reported separately and are never pooled."
    assert len(limits) == 9, (
        "three limits were appended 2026-12-01, one more 2026-12-02 and one more 2026-12-06; "
        "got {}".format(len(limits))
    )
    appended = " ".join(limits[4:])
    assert "NO tissue-specificity claim" in appended
    assert "ENCODE tiled" in appended and "distinct donor" in appended
    assert "0.0074" in appended


def test_the_settleability_criterion_no_longer_names_the_gates_the_bar_dropped():
    """It defined the criterion as clearing the tissue null and the mean-profile baseline.

    Those are the two members the amendment retired and made conditional, so left alone the bar
    would have defined its own criterion in terms of gates it no longer requires.
    """
    stmt = _bar()["thresholds_fixed_before_any_model_score"]["settleability"]["statement"]
    criterion = stmt.split("AMENDED 2026-12-01")[0]
    assert "tissue-label-shuffled null" not in criterion
    assert "mean-profile baseline" not in criterion
    assert "permutation null" in criterion and "baseline panel" in criterion
    # The two tokens the schema test checks for must survive the rewrite.
    assert "0.926" in stmt and "epoch" in stmt.lower()


def test_the_amendment_introduced_NO_numeric_effect_size_tolerance():
    """The one thing that would make this bar-shopping outright."""
    th = _bar()["thresholds_fixed_before_any_model_score"]
    assert th["rule"].startswith("No numeric effect-size tolerance")
    blob = json.dumps(_bar()["primary_measurement"])
    assert "0.2976" not in blob and "0.2884" not in blob, (
        "a measured panel figure was written into the primary measurement, which would freeze a "
        "threshold the bar says it does not freeze: {}".format(blob)
    )


# --- the input-validation paths the amendment made REACHABLE ------------------------------------
#
# These were all LATENT before 2026-12-01 and none of them was a test. `panel_complete` failed
# first on a permanently inert panel member, so no malformed record could reach a verdict however
# badly formed it was. Making the bar gradable removed that shield, so every one of these became a
# live false-positive path to REGULATORY_SIGNAL -- the project's headline outcome -- and they were
# hardened in the same change. `scripts/regulatory_scorer_airtightness_probe.py` enumerates them by
# RUNNING them; it is a diagnostic and not a gate, which is why they are pinned here too.

@pytest.mark.parametrize("bad,why", [
    (float("inf"), "json.loads accepts the bare literal Infinity"),
    (float("-inf"), "and -Infinity"),
    (float("nan"), "and NaN"),
    (True, "bool subclasses int, so float(True) is 1.0 and exceeds every member"),
    ("0.80", "a string coerces through float()"),
    (1.5, "above the Spearman range"),
    (-1.5, "below the Spearman range"),
    (None, "absent"),
])
def test_a_malformed_OBSERVED_statistic_is_REFUSED_not_coerced(bad, why):
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(_bar(), _scored(bad), _real_panel())
    assert exc.value.code == 4, why


def test_a_panel_of_BOOLEANS_reads_as_UNSCORED_rather_than_scored_at_zero():
    """`float(False)` is 0.0, so a panel of JSON `false` used to read as fully scored at zero --
    which ANY positive observed exceeds. It must read as unscored instead."""
    out = S.score(_bar(), _scored(0.80), {m: False for m in _bar()["panel_order"]})
    assert out["verdict"] == "INDETERMINATE_PANEL_INCOMPLETE"
    assert "UNSCORED" in out["checks"][0]["detail"]


def test_an_ABSENT_thin_locus_count_is_REFUSED_rather_than_read_as_zero():
    """A missing count is the single value that makes any substrate look clean."""
    record = _scored(0.80)
    del record["n_loci_below_min"]
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(_bar(), record, _real_panel())
    assert exc.value.code == 3
    assert "n_loci_below_min" in str(exc.value)


def test_a_record_that_CONTRADICTS_ITSELF_about_thin_loci_is_REFUSED():
    """0 thin loci claimed while `below_min` enumerates two. Only the summary used to be read."""
    record = _scored(0.80)
    record["below_min"] = {"locusA": 3, "locusB": 7}
    with pytest.raises(S.ScoreRefused) as exc:
        S.score(_bar(), record, _real_panel())
    assert exc.value.code == 3
    assert "contradicts itself" in str(exc.value)
    assert "locusA" in str(exc.value)


def test_the_hardening_did_NOT_make_a_WELL_FORMED_record_unscoreable():
    """Non-vacuity for all of the above. Validation that rejects everything is not validation.

    A clean record at each end of the decision must still reach the verdict it should.
    """
    panel = _real_panel()
    assert S.score(_bar(), _scored(0.95), panel)["verdict"] == "REGULATORY_SIGNAL"
    assert S.score(_bar(), _scored(0.05), panel)["verdict"] == "NO_CONDITIONED_SIGNAL"
    assert S.score(_bar(), _scored(-0.90), panel)["verdict"] == "NO_CONDITIONED_SIGNAL"
    # The boundaries of the Spearman range are VALID, not malformed.
    for edge in (1.0, -1.0, 0.0):
        assert S.score(_bar(), _scored(edge), panel)["verdict"] in (
            "REGULATORY_SIGNAL", "NO_CONDITIONED_SIGNAL"
        )
