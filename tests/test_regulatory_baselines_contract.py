"""Step 2's unmet contracted test-strategy items, written 2026-11-28.

Three gaps in the 2026-11-26 tests, and the second is the serious one.

(a) "Each baseline runs on the Step 1 fixtures and returns both figures" -- the existing tests
    exercise the baselines IN ISOLATION and never score one through Step 1's metric, so the
    pooled-versus-conditioned pair the panel exists to expose was visible for no member.
(b) "The tissue-label-shuffled null must drive the CONDITIONED statistic to approximately 0 while
    leaving the POOLED figure substantially intact" -- never computed, and MEASURED HERE TO BE
    UNSATISFIABLE against the current API.
(c) "the test enumerates the panel from the module's own declared list rather than a hand-copied
    one, so adding a member cannot leave the guard stale" -- the existing
    test_panel_completion_requires_every_declared_member hand-copies all five names, making it the
    FOURTH copy of that list, which is exactly the staleness that clause forbade.

Kept in its own file so the lane owner's tests/test_regulatory_baselines.py stays byte-untouched.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from dna_decode.eval.regulatory_baselines import (
    gc_baseline_predictor,
    gc_content,
    kmer_ridge_predictor,
    locus_label_shuffled_null,
    panel_is_complete,
    panel_reachability,
    tissue_label_shuffled_null,
)
from dna_decode.eval.regulatory_metric import mean_profile_predictor, regulatory_association

BAR_PATH = Path(__file__).resolve().parents[1] / "wiki" / "regulatory_activity_acceptance_bar.json"


def _declared_panel():
    """The panel as DECLARED, never hand-copied here.

    `panel_is_complete` keeps its member tuple LOCAL to the function, so the module exposes no list
    to enumerate. The frozen bar's `panel_order` is the declared list, and
    tests/test_regulatory_bar_contract.py separately pins that it matches what the code enforces, so
    reading it here introduces no fifth copy.
    """
    return list(json.loads(BAR_PATH.read_text(encoding="utf-8"))["panel_order"])


def _locus_main_effect_only(seed=7, n_loci=8, per_locus=40):
    rng = np.random.default_rng(seed)
    loci = np.repeat(np.arange(n_loci), per_locus)
    offset = np.repeat(rng.normal(0, 5, n_loci), per_locus)
    signal = offset + rng.normal(0, 0.25, n_loci * per_locus)
    tissues = np.tile(np.arange(per_locus), n_loci).astype(str)
    return signal, loci, tissues


# --- (a) every member scored THROUGH the metric ---------------------------------------------------

def test_the_mean_profile_baseline_scored_THROUGH_the_metric_returns_BOTH_figures():
    """The calibration weight of the whole instrument, read through the instrument.

    mean_profile_predictor captures the entire locus main effect and nothing else, so its
    pooled-versus-conditioned split is the most diagnostic in the panel: near-perfect POOLED and
    ~0 CONDITIONED. If the metric ever reported pooled as primary, this member alone would look
    like a triumph.
    """
    signal, loci, _ = _locus_main_effect_only()
    pred = mean_profile_predictor(signal, loci)
    result = regulatory_association(signal, pred, loci, permutation_draws=100)

    # UPDATED 2026-11-28 (later, same day) TO PIN THE FIX THIS TEST'S FIRST VERSION DISCOVERED.
    # It originally asserted status SCORED with a NaN `within_locus`, recording the defect as the
    # expectation. The metric now REFUSES that case instead, so the expectation moves with it.
    # Keeping the original reasoning visible below rather than deleting it.
    #
    # Step 1 contracts "mean_profile_predictor on that fixture: pooled approximately 1, conditioned
    # approximately 0". The conditioned figure is not 0 -- it is UNDEFINED.
    # mean_profile_predictor returns one value per locus BY CONSTRUCTION (verified below),
    # so residualizing it by the locus mean leaves x_resid identically zero and Spearman has no
    # defined value. The old behaviour returned SCORED and propagated NaN, so a reader branching on
    # SCORED would publish NaN and a NaN threshold comparison reads as "no signal" rather than
    # "undefined".
    assert result["status"] == "UNSCORABLE_ZERO_VARIANCE_PREDICTOR", (
        "a within-locus-constant predictor must be REFUSED, not scored; got {!r}".format(
            result["status"]
        )
    )
    assert result["within_locus"] is None, (
        "a refused statistic must carry NO number -- not NaN, which arithmetic silently propagates"
    )
    assert result["primary"] is None, "a refusal names no primary measurement"
    assert result["permutation_null"] is None, "a refusal runs no null"
    assert "constant within every locus" in result["refusal_reason"], (
        "the refusal must say WHY, so a reader need not re-derive it"
    )

    # POOLED is still reported, because it is still DEFINED -- and it is the diagnostic this member
    # exists for: near-perfect pooled against a refused conditioned figure is the clearest possible
    # statement that pooled Spearman measures the locus main effect and nothing else.
    assert result["pooled"] is not None, "pooled is defined here and must still be reported"
    assert abs(result["pooled"]) > 0.8, "mean-profile should be near-perfect POOLED"

    # MEASURED CONSEQUENCE FOR STEP 2'S CONTRACT, recorded rather than quietly dropped: that step
    # requires BOTH figures for every panel member. This member STRUCTURALLY cannot supply the
    # conditioned one, so the item is unsatisfiable as worded for mean_profile -- not unwritten.
    for locus in np.unique(loci)[:3]:
        assert len(np.unique(pred[loci == locus])) == 1, (
            "mean_profile_predictor is meant to be constant within a locus"
        )


def test_the_gc_and_kmer_baselines_scored_THROUGH_the_metric_return_BOTH_figures():
    """The two learned members. The point is not their score but that each reports a pooled AND a
    conditioned figure, so no panel member can ship with a single number."""
    rng = np.random.default_rng(3)
    n_loci, per_locus = 6, 40
    loci = np.repeat(np.arange(n_loci), per_locus)
    seqs = ["".join(rng.choice(list("ACGT"), 60)) for _ in range(n_loci * per_locus)]
    offset = np.repeat(rng.normal(0, 5, n_loci), per_locus)
    signal = offset + np.asarray([gc_content(s) for s in seqs]) * 2.0

    for name, pred in (
        ("gc_content", gc_baseline_predictor(seqs, signal, seqs)),
        ("kmer_ridge", kmer_ridge_predictor(seqs, signal, seqs, k=3)),
    ):
        result = regulatory_association(signal, pred, loci, permutation_draws=50)
        assert result["status"] == "SCORED", "{} did not score".format(name)
        assert result["pooled"] is not None, "{} returned no pooled figure".format(name)
        assert result["within_locus"] is not None, "{} returned no conditioned figure".format(name)
        assert result["primary"] == "within_locus"


# --- (b) the load-bearing control, and what it actually does --------------------------------------

def test_the_locus_label_shuffled_null_DOES_reach_the_conditioned_statistic():
    """The locus-shuffle null is wired correctly, which is what makes the tissue-shuffle result
    below a specific defect rather than a general complaint about the panel.

    Shuffling locus labels destroys the grouping the metric conditions on, so it MUST move the
    conditioned statistic. This is the non-vacuity control for the test that follows.
    """
    signal, loci, _ = _locus_main_effect_only()
    pred = mean_profile_predictor(signal, loci)
    real = regulatory_association(signal, pred, loci, permutation_draws=50)

    y, shuffled_loci = locus_label_shuffled_null(signal, loci, seed=2)
    nulled = regulatory_association(y, pred, shuffled_loci, permutation_draws=50)

    assert nulled["status"] == "SCORED"
    assert nulled["within_locus"] != real["within_locus"], (
        "shuffling LOCUS labels left the conditioned statistic bit-identical; the null is inert"
    )


def test_the_tissue_shuffled_null_IS_INERT_THROUGH_THE_METRIC_and_this_is_the_defect():
    """MEASURED 2026-11-28. The panel's load-bearing control cannot affect what it controls.

    The plan calls the tissue-label-shuffled null "the load-bearing addition" with "no analogue in
    the shipped panel ... the control that isolates exactly what the conditioned statistic claims to
    measure". But `tissue_label_shuffled_null` returns `(values, shuffled_tissue_labels)` while
    `regulatory_association(signal, predicted, loci)` has NO TISSUE PARAMETER -- verified from its
    signature. The shuffled labels therefore have nowhere to go: the value vector comes back
    unchanged and the loci are untouched, so the metric returns a BIT-IDENTICAL result whether or
    not the shuffle happened.

    This asserts that inertness as the measured fact it is, so the gap is pinned rather than merely
    described. It is NOT a defect in the null's own logic -- the function permutes correctly within
    each locus, which the existing lane test checks. What is missing is a tissue axis in the metric,
    or a predictor re-derived from the shuffled labels before scoring. Either is a design change to
    a preserved-not-ratified arm, so it is reported.
    """
    # REBUILT 2026-11-28 (later, same day) ON A PREDICTOR THAT ACTUALLY SCORES. The first version
    # used mean_profile_predictor, which is within-locus constant -- so once the metric learned to
    # REFUSE that case, both sides of the comparison became the same refusal and "nothing moved"
    # would have been true of two non-results. Demonstrating inertness requires a LIVE statistic to
    # be inert ABOUT: this fixture carries genuine within-locus signal, the precondition below
    # asserts the metric really scores it, and the shuffle is then shown to leave that live number
    # bit-identical.
    rng = np.random.default_rng(23)
    n_loci, per_locus = 6, 50
    loci = np.repeat(np.arange(n_loci), per_locus)
    tissues = np.tile(np.arange(per_locus), n_loci).astype(str)
    offset = np.repeat(rng.normal(0, 5, n_loci), per_locus)
    tissue_effect = rng.normal(0, 1, n_loci * per_locus)
    signal = offset + 2.0 * tissue_effect + rng.normal(0, 0.2, n_loci * per_locus)
    pred = tissue_effect

    before = regulatory_association(signal, pred, loci, permutation_draws=50)
    y, shuffled_tissue = tissue_label_shuffled_null(signal, loci, tissues, seed=3)
    after = regulatory_association(y, pred, loci, permutation_draws=50)

    # PRECONDITION: there must be something for the control to destroy.
    assert before["status"] == "SCORED", (
        "fixture is degenerate, so this test could pass on two non-results: {!r}".format(
            before["status"]
        )
    )
    assert before["within_locus"] > 0.5, (
        "the conditioned statistic is already low before any shuffle, so 'the null collapsed it' "
        "would be vacuous; got {!r}".format(before["within_locus"])
    )
    assert not np.array_equal(tissues, shuffled_tissue), "the shuffle did not change any label"
    assert np.array_equal(signal, y), "the null altered the value vector, which it must not"

    assert after["status"] == before["status"], "the shuffle changed the metric's STATUS"
    assert after["within_locus"] == before["within_locus"], (
        "the tissue shuffle MOVED the conditioned statistic. That would mean the metric gained a "
        "tissue axis, which is the fix this test documents the absence of -- update it rather than "
        "deleting it."
    )
    assert after["pooled"] == before["pooled"], "pooled moved -- re-read this test's premise"

    # And the inertness is DECLARED in code, not merely measured here, so the acceptance scorer
    # can refuse on it instead of every reader re-deriving it. READ FROM UNREACHABLE_MEMBERS since
    # 2026-12-01: the amendment made this member CONDITIONAL, so it left `panel_order` and
    # `PANEL_MEMBERS` and `panel_reachability` no longer reports it. The declaration is what this
    # test cares about, and it did not move.
    from dna_decode.eval.regulatory_baselines import (
        CONDITIONAL_PANEL_MEMBERS,
        RETIRED_PANEL_MEMBERS,
        UNREACHABLE_MEMBERS,
    )

    assert "tissue_label_shuffled" in UNREACHABLE_MEMBERS
    # KIND CORRECTED 2026-12-02. It read "perturbation-not-consumed", which blamed the metric for
    # having no tissue argument. That diagnosis was WRONG WHEN WRITTEN: a null reaches the statistic
    # by perturbing something the metric already consumes, and a within-locus permutation of the
    # PREDICTOR drives the conditioned statistic +0.9929 -> -0.0098 with the metric untouched. The
    # real obstacle is that the contracted control is undefined under the pinned locus definition.
    assert UNREACHABLE_MEMBERS["tissue_label_shuffled"]["kind"] == (
        "undefined-under-the-pinned-locus-definition"
    )
    assert "tissue_label_shuffled" in RETIRED_PANEL_MEMBERS, (
        "the member is RETIRED as of 2026-12-02 -- unsatisfiable under the pinned locus reading, "
        "not merely unreachable today. If it is neither retired nor required, the control has "
        "silently vanished instead of being recorded as lost"
    )
    assert CONDITIONAL_PANEL_MEMBERS == (), (
        "the conditional category must be empty; a live conditional member here would mean the "
        "retirement was reverted without this test being re-read"
    )


@pytest.mark.xfail(
    strict=True,
    reason="UNSATISFIABLE AGAINST THE CURRENT API, not merely unwritten. Step 2 contracts that 'the "
           "tissue-label-shuffled null must drive the CONDITIONED statistic to approximately 0 while "
           "leaving the POOLED figure substantially intact -- the control's defining behaviour, and a "
           "test that fails if the shuffle is applied to the wrong axis'. regulatory_association takes "
           "(signal, predicted, loci) and no tissue argument, so the shuffled labels cannot reach any "
           "statistic; the test above measures the resulting inertness bit-for-bit. Satisfying this "
           "needs a tissue axis in the metric or a predictor re-derived from the shuffled labels, a "
           "design change to a preserved-not-ratified arm. strict=True so that wiring it up turns "
           "this into a failure and forces the contract to be re-read rather than silently resolved.",
)
def test_the_tissue_shuffled_null_drives_the_CONDITIONED_statistic_to_zero():
    """CORRECTED 2026-11-28, same day: the first version of this test PASSED VACUOUSLY.

    It used the raw tissue index as the predictor, which carries no within-locus association with
    the signal, so the conditioned statistic was already ~0 before any shuffle. The assertion "the
    null drove it to 0" was satisfied by there having been nothing to destroy -- a control that
    cannot fail is not a control, which is the exact trap this arm exists to catch.

    The fixture below builds a predictor with GENUINE within-locus signal (conditioned statistic
    well above 0.5 before the shuffle, asserted as a precondition). A working tissue-shuffle null
    must then collapse it. Because the metric has no tissue axis, the shuffle cannot reach it and
    the statistic stays high -- so this now fails for the RIGHT reason.
    """
    rng = np.random.default_rng(23)
    n_loci, per_locus = 6, 50
    loci = np.repeat(np.arange(n_loci), per_locus)
    tissues = np.tile(np.arange(per_locus), n_loci).astype(str)
    offset = np.repeat(rng.normal(0, 5, n_loci), per_locus)
    # The predictor IS the tissue-specific component, so signal and predictor share real
    # within-locus structure.
    tissue_effect = rng.normal(0, 1, n_loci * per_locus)
    signal = offset + 2.0 * tissue_effect + rng.normal(0, 0.2, n_loci * per_locus)
    pred = tissue_effect

    before = regulatory_association(signal, pred, loci, permutation_draws=50)
    assert abs(before["within_locus"]) > 0.5, (
        "PRECONDITION FAILED: the fixture carries no within-locus signal, so this test would pass "
        "vacuously again. Observed {!r}".format(before["within_locus"])
    )

    y, _shuffled = tissue_label_shuffled_null(signal, loci, tissues, seed=3)
    after = regulatory_association(y, pred, loci, permutation_draws=50)

    assert abs(after["within_locus"]) < 0.15, (
        "the null did not drive the conditioned statistic to 0; it is {:.4f} against {:.4f} before "
        "the shuffle".format(after["within_locus"], before["within_locus"])
    )
    assert abs(after["pooled"] - before["pooled"]) < 0.1, "the null did not leave POOLED intact"


# --- (c) completeness checked against the declared list, not a hand copy ---------------------------

def test_panel_completeness_is_checked_against_the_DECLARED_list_not_a_hand_copy():
    """The clause the existing lane test actively violates by hand-copying all five names."""
    panel = _declared_panel()
    assert panel, "the declared panel is empty"

    assert panel_is_complete({name: object() for name in panel}), (
        "a record holding every DECLARED member was refused: {}".format(panel)
    )

    unenforced = []
    for omitted in panel:
        partial = {n: object() for n in panel if n != omitted}
        if panel_is_complete(partial):
            unenforced.append(omitted)
    assert not unenforced, (
        "panel_is_complete accepts a record missing {}, which the bar declares. The completeness "
        "guard cannot fire for those members.".format(unenforced)
    )


def test_the_omission_probe_is_NON_VACUOUS_against_a_simulated_sixth_member():
    """Show the guard above FIRES. A declared member the code never checks must be reported."""
    panel = _declared_panel() + ["__simulated_sixth_baseline__"]
    unenforced = [o for o in panel
                  if panel_is_complete({n: object() for n in panel if n != o})]
    assert "__simulated_sixth_baseline__" in unenforced, (
        "the omission probe did not flag a member declared only in the panel; it is vacuous"
    )
