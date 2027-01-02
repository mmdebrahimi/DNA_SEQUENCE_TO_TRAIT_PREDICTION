"""The bar's `locus_label_shuffled` member is anti-correlated with the primary it gates.

Found 2026-12-05 and recorded in `wiki/regulatory_control_direction_2026-12-05.md`. The member
shuffles the GROUPING and leaves the predictor alone, while the primary residualizes both variables
by locus mean -- so under a random grouping the conditioned statistic converges on the POOLED one,
and "observed must EXCEED this member" reduces to "conditioning must RAISE the statistic".

These tests are offline, synthetic and fast. They pin the MECHANISM rather than the dataset's
numbers, because the dataset's numbers need a 56 MB workbook and a ridge fit while the direction is
structural. The real-substrate figures live in the artifact.

Third member of a family: a vacuous PASS (empty comparison set) was fixed by hardening panel
COMPLETENESS; a vacuous FAIL (primary among its own baselines) was a MEMBERSHIP problem that fix
could not reach; this is a DIRECTION problem neither can see.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from dna_decode.eval.regulatory_baselines import locus_label_shuffled_null  # noqa: E402
from dna_decode.eval.regulatory_metric import group_centered_association  # noqa: E402


def _substrate(seed=7, n_loci=200, per=40, regional_sd=2.0):
    """A substrate with BOTH a real regional (locus-level) confound and real within-locus signal.

    That combination is the regime the bar targets: conditioning is supposed to strip the regional
    part and leave the within-locus part. A substrate with no regional structure would make the two
    groupings agree and the test vacuous, which is why the confound is explicit.
    """
    rng = np.random.default_rng(seed)
    g = np.repeat(np.arange(n_loci), per)
    regional = rng.normal(0, regional_sd, n_loci)[g]
    x = regional + rng.normal(0, 1.0, len(g))
    y = regional + 0.5 * (x - regional) + rng.normal(0, 1.0, len(g))
    return y, x, g


def test_the_member_shuffles_the_grouping_and_leaves_the_predictor_alone():
    """The mechanism, pinned at the source. If this ever changes, the rest of this file is moot."""
    y, x, g = _substrate()
    y_out, g_out = locus_label_shuffled_null(y, g, seed=0)

    assert np.array_equal(y_out, y), "the value vector must be preserved in row order"
    assert not np.array_equal(g_out, g), "the grouping must actually be permuted"
    assert sorted(g_out.tolist()) == sorted(g.tolist()), \
        "the permutation must preserve the multiset of locus labels"


def test_shuffling_the_grouping_moves_the_conditioned_statistic_TOWARD_pooled():
    """The direction claim: a random grouping makes residualization near-identity."""
    y, x, g = _substrate()
    pooled, within_true, _ = group_centered_association(y, x, g)
    _, g_sh = locus_label_shuffled_null(y, g, seed=0)
    _, within_shuffled, _ = group_centered_association(y, x, g_sh)

    assert within_true < pooled, \
        "conditioning on the TRUE grouping must COST something, else there is no confound to remove"
    assert abs(within_shuffled - pooled) < abs(within_true - pooled), \
        ("the shuffled grouping must land CLOSER to pooled than the true grouping does -- that is "
         "what makes this member a proxy for pooled rather than a null")


def test_the_member_exceeds_the_true_conditioned_statistic_across_every_seed():
    """Unsatisfiable, not merely failed: no seed rescues `observed > member`."""
    y, x, g = _substrate()
    _, within_true, _ = group_centered_association(y, x, g)

    exceeded = 0
    n_seeds = 25
    for seed in range(n_seeds):
        _, g_sh = locus_label_shuffled_null(y, g, seed=seed)
        _, within_sh, _ = group_centered_association(y, x, g_sh)
        if within_sh > within_true:
            exceeded += 1
    assert exceeded == n_seeds, (
        "every seed must exceed the true conditioned statistic; got %d of %d. If this fails the "
        "direction argument has changed and the artifact must be re-measured." % (exceeded, n_seeds))


def test_the_correct_null_shape_destroys_signal_and_lands_near_zero():
    """Permuting the PREDICTOR within TRUE loci is the shape a null should have.

    Contrast with the member above: this preserves the conditioning and destroys the signal, which is
    what `regulatory_metric.regulatory_association` already runs internally as `permutation_null`.
    """
    y, x, g = _substrate()
    _, within_true, _ = group_centered_association(y, x, g)

    rng = np.random.default_rng(11)
    xp = x.copy()
    for locus in np.unique(g):
        idx = np.flatnonzero(g == locus)
        v = xp[idx].copy()
        rng.shuffle(v)
        xp[idx] = v
    _, within_null, _ = group_centered_association(y, xp, g)

    assert abs(within_null) < 0.05, \
        "a signal-destroying null must land near zero, got %.4f" % within_null
    assert within_true > 10 * abs(within_null), \
        ("the observed conditioned statistic must clear its own null decisively; got observed "
         "%.4f vs null %.4f" % (within_true, within_null))


def test_the_two_shapes_point_in_OPPOSITE_directions():
    """The whole finding in one assertion, so a reader sees it without reading the others."""
    y, x, g = _substrate()
    pooled, within_true, _ = group_centered_association(y, x, g)

    _, g_sh = locus_label_shuffled_null(y, g, seed=0)
    _, grouping_shuffled, _ = group_centered_association(y, x, g_sh)

    rng = np.random.default_rng(3)
    xp = x.copy()
    for locus in np.unique(g):
        idx = np.flatnonzero(g == locus)
        v = xp[idx].copy()
        rng.shuffle(v)
        xp[idx] = v
    _, predictor_permuted, _ = group_centered_association(y, xp, g)

    assert grouping_shuffled > within_true > predictor_permuted, (
        "expected grouping-shuffled ABOVE the observed statistic (it approximates pooled) and "
        "predictor-permuted BELOW it (it destroys signal); got %.4f / %.4f / %.4f"
        % (grouping_shuffled, within_true, predictor_permuted))


# -------------------------------------------- the shared classifier against the REAL committed draws
#
# The five tests above pin the MECHANISM on a synthetic substrate. This one closes the loop: it runs
# the shipped classifier over the 200 real seeds in the committed artifact and asserts the verdicts
# the memo quotes. Offline -- it reads the committed JSON and recomputes nothing expensive.

def test_the_shared_classifier_calls_the_real_member_INVERTED_and_its_control_ORIENTED():
    """One function, opposite answers, from the same references on the same substrate.

    Scoring the two through DIFFERENT code paths would not have tested anything: the claim is that a
    single direction rule separates a correct null from an inverted one, so both must go through the
    same call with the same `expected` and `forbidden`.
    """
    import json

    from dna_decode.eval.panel_direction import (
        BETTER_IS_HIGHER,
        INVERTED_CONCENTRATES_ON_FORBIDDEN,
        ORIENTED,
        classify_member_direction,
        verdict_is_a_problem,
    )
    from dna_decode.eval.regulatory_baselines import MEMBER_DIRECTIONS

    art = Path(__file__).resolve().parents[1] / "wiki" / "regulatory_control_direction_2026-12-05.json"
    rec = json.loads(art.read_text(encoding="utf-8"))
    pooled = rec["observed"]["pooled"]
    primary = rec["observed"]["conditioned_true_grouping"]
    raw = rec["raw_values"]
    # ONE mapping for both calls. The member resolves it BY NAME through its declaration; the control
    # carries no declaration and so names the same two values directly. Passing raw references
    # alongside a declaration is refused, which is what closed the order-swap.
    refs = {"signal_destroyed_zero": 0.0, "primary_pooled_statistic": pooled}
    kw = dict(orientation=BETTER_IS_HIGHER, primary=primary, abs_tol=abs(primary - pooled))

    member = classify_member_direction(
        raw["shuffled_grouping"], declaration=MEMBER_DIRECTIONS["locus_label_shuffled"],
        references=refs, **kw)
    control = classify_member_direction(
        raw["predictor_permuted"], expected=refs["signal_destroyed_zero"],
        forbidden=refs["primary_pooled_statistic"], **kw)

    assert member["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN
    assert control["verdict"] == ORIENTED
    assert verdict_is_a_problem(member["verdict"]) and not verdict_is_a_problem(control["verdict"])

    # The separation, not the tolerance, is what decides it: the member is nearer the FORBIDDEN
    # reference by more than two orders of magnitude, and the control nearer the EXPECTED one.
    assert member["sds_from_forbidden"] < member["sds_from_expected"] / 100.0
    assert control["sds_from_expected"] < control["sds_from_forbidden"] / 100.0

    # And the side check fires in OPPOSITE directions for the two, independently of concentration.
    assert member["side_check"]["sits_on_worse_side_of_primary"] is False
    assert control["side_check"]["sits_on_worse_side_of_primary"] is True


def test_the_artifact_stamps_the_verdict_so_the_memo_is_not_the_only_record():
    """A verdict quoted only in prose drifts. The probe writes it into the artifact."""
    import json

    from dna_decode.eval.panel_direction import INVERTED_CONCENTRATES_ON_FORBIDDEN, ORIENTED

    art = Path(__file__).resolve().parents[1] / "wiki" / "regulatory_control_direction_2026-12-05.json"
    rec = json.loads(art.read_text(encoding="utf-8"))
    assert rec["schema"] == "regulatory-control-direction-v3", (
        "wiring the classifier in changed the record's shape, so the schema must have been bumped")
    # v2 -> v3 on 2026-12-06: the classifier's nearness RULE changed (two tests, either sufficient)
    # and a centre near neither reference stopped being decided on a ratio. The record gained
    # `concentration` / `distance_from_*` / `abs_tol` and its `rule` text is different. `spread_is_
    # degenerate` was added WITHOUT a bump because it only annotated units; this one changes what a
    # verdict MEANS, so a reader comparing two records must be able to tell which rule produced each.
    dv = rec["direction_verdict"]
    assert dv["member_locus_label_shuffled"]["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN
    assert dv["paired_control_predictor_permuted"]["verdict"] == ORIENTED
    # The references are NAMED in the declaration and RESOLVED here; both must be recorded.
    assert dv["references_resolved_here"]["primary_pooled_statistic"] == rec["observed"]["pooled"]
    assert dv["references_resolved_here"]["signal_destroyed_zero"] == 0.0


def test_the_stamped_verdict_block_RE_DERIVES_from_the_committed_draws():
    """A stamped number is only a record while the shipped code still produces it.

    The test above pins the stamped VERDICT STRINGS and the two resolved reference values. Nothing
    pinned the stamped STATISTICS, so a change to the classifier's arithmetic would leave the
    committed artifact asserting figures the code no longer produces -- and the memo quotes exactly
    those figures (`0.001027 above pooled with sd 0.000786`). The draws themselves are committed in
    `raw_values`, so re-deriving is offline and costs nothing.

    MEASURED while writing this, and reported rather than back-filled: the stamped blocks were
    produced BEFORE the fix that added `spread_is_degenerate` to the classifier's output, so that
    one key is absent from them. Every key the record DOES carry re-derives exactly. This test is
    written over the record's own keys, so regenerating the artifact (a producer run, not a test's
    business) keeps it green rather than turning it red.
    """
    import json

    from dna_decode.eval.panel_direction import BETTER_IS_HIGHER, classify_member_direction
    from dna_decode.eval.regulatory_baselines import MEMBER_DIRECTIONS

    art = Path(__file__).resolve().parents[1] / "wiki" / "regulatory_control_direction_2026-12-05.json"
    rec = json.loads(art.read_text(encoding="utf-8"))
    pooled = float(rec["observed"]["pooled"])
    primary = float(rec["observed"]["conditioned_true_grouping"])
    refs = {"signal_destroyed_zero": 0.0, "primary_pooled_statistic": pooled}
    kw = dict(orientation=BETTER_IS_HIGHER, primary=primary, abs_tol=abs(primary - pooled))

    fresh = {
        "member_locus_label_shuffled": classify_member_direction(
            rec["raw_values"]["shuffled_grouping"],
            declaration=MEMBER_DIRECTIONS["locus_label_shuffled"], references=refs, **kw),
        "paired_control_predictor_permuted": classify_member_direction(
            rec["raw_values"]["predictor_permuted"], expected=refs["signal_destroyed_zero"],
            forbidden=refs["primary_pooled_statistic"], **kw),
    }
    for name, recomputed in fresh.items():
        stamped = rec["direction_verdict"][name]
        assert stamped, "the artifact must carry a %s block" % name
        for key, value in stamped.items():
            assert key in recomputed, (
                "%s stamps %r, which the current classifier no longer returns" % (name, key))
            assert recomputed[key] == value, (
                "%s.%s drifted: artifact %r, recomputed %r" % (name, key, value, recomputed[key]))


def test_the_REAL_member_stays_INVERTED_across_a_fifty_fold_near_sd_SWEEP():
    """The headline claim, on the committed draws, with a committed assertion.

    This claim is quoted in CLAUDE.md, in two memos, in the ledger and in a commit message -- and
    until now it was verified only by a scratchpad script. The integration tests above run at the
    DEFAULT near_sd of 3, where the distributional test alone already resolves the member (1.31 <= 3),
    so they cannot see the claim at all.

    The sweep is where the absolute arm becomes load-bearing: at near_sd=1.0 the member is 1.31 of its
    own spreads from the forbidden reference and is decisive ONLY because it is one thousandth away
    from it in absolute terms. This test fires under either of the two ways the rule could regress --
    changing OR to AND, or dropping abs_tol -- which is verified by injection, not assumed.
    """
    import json

    from dna_decode.eval.panel_direction import (
        BETTER_IS_HIGHER,
        INVERTED_CONCENTRATES_ON_FORBIDDEN,
        classify_member_direction,
    )
    from dna_decode.eval.regulatory_baselines import MEMBER_DIRECTIONS

    art = Path(__file__).resolve().parents[1] / "wiki" / "regulatory_control_direction_2026-12-05.json"
    rec = json.loads(art.read_text(encoding="utf-8"))
    pooled = float(rec["observed"]["pooled"])
    primary = float(rec["observed"]["conditioned_true_grouping"])
    refs = {"signal_destroyed_zero": 0.0, "primary_pooled_statistic": pooled}
    abs_tol = abs(primary - pooled)

    seen = []
    for near_sd in (1.0, 2.0, 3.0, 5.0, 10.0, 50.0):
        r = classify_member_direction(
            rec["raw_values"]["shuffled_grouping"],
            orientation=BETTER_IS_HIGHER, primary=primary, abs_tol=abs_tol, near_sd=near_sd,
            declaration=MEMBER_DIRECTIONS["locus_label_shuffled"], references=refs)
        seen.append((near_sd, r["verdict"], r["concentration"]))
        assert r["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN, seen
        assert r["concentration"] == "on_forbidden", seen

    # The rung that makes this non-vacuous: below it the sd arm does NOT resolve the member, so the
    # absolute arm is the only thing holding the verdict up.
    low = classify_member_direction(
        rec["raw_values"]["shuffled_grouping"], orientation=BETTER_IS_HIGHER, primary=primary,
        abs_tol=abs_tol, near_sd=1.0, declaration=MEMBER_DIRECTIONS["locus_label_shuffled"],
        references=refs)
    assert low["sds_from_forbidden"] > 1.0, (
        "at near_sd=1.0 the distributional test must FAIL on this member, or the absolute arm is not "
        "being exercised and this sweep reduces to the default case already covered above")
    assert low["distance_from_forbidden"] <= abs_tol, (
        "and the absolute test must PASS, which is what keeps the verdict decisive")
