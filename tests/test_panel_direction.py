"""Unit tests for the panel-direction contract.

Offline and synthetic: no substrate, no network, no model. The real-data integration lives in
`tests/test_regulatory_control_direction.py`, which runs the classifier against the committed
200-seed artifact; this file pins the mechanism.
"""
from __future__ import annotations

import ast
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from dna_decode.eval.panel_direction import (  # noqa: E402
    AMBIGUOUS_BETWEEN_REFERENCES,
    CONCENTRATIONS,
    BETTER_IS_HIGHER,
    BETTER_IS_LOWER,
    INDETERMINATE_TOO_FEW_DRAWS,
    INVERTED_CONCENTRATES_ON_FORBIDDEN,
    MIN_DRAWS,
    MIN_SEPARATION_RATIO,
    NEAR_SD,
    NOT_RANDOMIZED_DECLARATION_ONLY,
    ORIENTED,
    VERDICTS,
    DirectionError,
    MemberDirection,
    assert_declarations_cover,
    classify_member_direction,
    verdict_is_a_problem,
    worse_side_of,
)

EXPECTED = 0.0          # where a correct null concentrates: signal destroyed
FORBIDDEN = 0.30        # the primary's inflated statistic, which an inverted member proxies


def _draws(centre, spread, n=200):
    """Deterministic synthetic draws with a known centre and spread. No RNG, so no seed to pin."""
    step = spread * 1.7320508075688772  # uniform over +-sqrt(3)*spread has population sd == spread
    return [centre - step + (2.0 * step) * (i / (n - 1)) for i in range(n)]


# --------------------------------------------------------------------- concentration drives verdict

def test_draws_at_the_expected_reference_are_oriented():
    r = classify_member_direction(_draws(EXPECTED, 0.002), expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["verdict"] == ORIENTED
    assert r["sds_from_expected"] < r["sds_from_forbidden"]


def test_draws_at_the_forbidden_reference_are_inverted():
    r = classify_member_direction(_draws(FORBIDDEN, 0.002), expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN
    assert r["sds_from_forbidden"] < r["sds_from_expected"]


def test_draws_midway_between_the_references_are_ambiguous_not_a_pass():
    """Neither reference wins by the required margin. AMBIGUOUS must NOT read as ORIENTED."""
    r = classify_member_direction(_draws((EXPECTED + FORBIDDEN) / 2, 0.002),
                                  expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["verdict"] == AMBIGUOUS_BETWEEN_REFERENCES
    assert verdict_is_a_problem(r["verdict"])


def test_a_wide_distribution_touching_both_references_is_ambiguous():
    """Spread so large that both references are within reach: the honest answer is not a verdict."""
    r = classify_member_direction(_draws((EXPECTED + FORBIDDEN) / 2, 0.5),
                                  expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["verdict"] == AMBIGUOUS_BETWEEN_REFERENCES


def test_the_verdict_is_invariant_over_a_wide_nearness_threshold():
    """The tolerance must not be what decides a clearly separated case.

    This is the test for the plan's own Risk Flag: a free parameter that could be tuned to produce
    the expected answer. On a well-separated case the verdict holds across a 50x sweep.
    """
    inverted = _draws(FORBIDDEN, 0.002)
    oriented = _draws(EXPECTED, 0.002)
    for near_sd in (1.0, 2.0, 3.0, 5.0, 10.0, 50.0):
        assert classify_member_direction(inverted, expected=EXPECTED, forbidden=FORBIDDEN,
                                         orientation=BETTER_IS_HIGHER,
                                         near_sd=near_sd)["verdict"] == \
            INVERTED_CONCENTRATES_ON_FORBIDDEN
        assert classify_member_direction(oriented, expected=EXPECTED, forbidden=FORBIDDEN,
                                         orientation=BETTER_IS_HIGHER,
                                         near_sd=near_sd)["verdict"] == ORIENTED


def test_a_zero_spread_distribution_does_not_divide_by_zero():
    """Every draw identical: the seed does not move the member. Decide on raw distance and say so."""
    r = classify_member_direction([FORBIDDEN] * 100, expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["spread"] == 0.0
    assert r["spread_is_degenerate"] is True
    assert r["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN


def test_an_INERT_null_is_AMBIGUOUS_not_confidently_INVERTED():
    """Regression. The first implementation returned INVERTED here, on no evidence whatsoever.

    Every draw identical AND midway between the two references -- an inert null. The old code mapped
    every non-zero distance to inf, so both distances were inf, inf/inf was nan, `nan < ratio` was
    False, and execution fell through to `z_exp < z_forb` (inf < inf, also False) and returned
    INVERTED. Confidently wrong is the dangerous direction and this is the input that produces it.
    """
    midway = (EXPECTED + FORBIDDEN) / 2
    r = classify_member_direction([midway] * 100, expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["spread_is_degenerate"] is True
    assert r["verdict"] == AMBIGUOUS_BETWEEN_REFERENCES
    assert verdict_is_a_problem(r["verdict"])
    # Equidistant in RAW units, and neither is reported as an infinity.
    assert r["sds_from_expected"] == r["sds_from_forbidden"] == midway


def test_a_degenerate_spread_exactly_ON_the_expected_reference_is_still_ORIENTED():
    r = classify_member_direction([EXPECTED] * 100, expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["verdict"] == ORIENTED and r["spread_is_degenerate"] is True


# ------------------------------------------------------------------------------- orientation is real

def test_worse_side_flips_with_orientation():
    assert worse_side_of(0.5, BETTER_IS_HIGHER) == "below"
    assert worse_side_of(0.5, BETTER_IS_LOWER) == "above"


def test_swapping_the_orientation_flips_the_side_check_on_identical_draws():
    """The check that makes the orientation parameter load-bearing rather than ceremony.

    Same draws, same references, same primary -- only the convention differs, and the side verdict
    must invert. A guard written for one convention would silently pass the other.
    """
    draws = _draws(0.297, 0.0008)          # a member sitting ABOVE the primary
    primary = 0.288
    kw = dict(expected=EXPECTED, forbidden=FORBIDDEN, primary=primary)
    hi = classify_member_direction(draws, orientation=BETTER_IS_HIGHER, **kw)["side_check"]
    lo = classify_member_direction(draws, orientation=BETTER_IS_LOWER, **kw)["side_check"]

    assert hi["member_actually_sits"] == lo["member_actually_sits"] == "above"
    assert hi["a_null_must_sit"] == "below" and lo["a_null_must_sit"] == "above"
    assert hi["sits_on_worse_side_of_primary"] is False
    assert lo["sits_on_worse_side_of_primary"] is True


def test_the_side_check_is_absent_without_a_primary_and_never_folded_into_the_verdict():
    draws = _draws(EXPECTED, 0.002)
    without = classify_member_direction(draws, expected=EXPECTED, forbidden=FORBIDDEN,
                                        orientation=BETTER_IS_HIGHER)
    assert "side_check" not in without
    # A member on the BETTER side of the primary still gets its concentration verdict unchanged.
    with_primary = classify_member_direction(draws, expected=EXPECTED, forbidden=FORBIDDEN,
                                             orientation=BETTER_IS_HIGHER, primary=-1.0)
    assert with_primary["side_check"]["sits_on_worse_side_of_primary"] is False
    assert with_primary["verdict"] == without["verdict"] == ORIENTED


def test_an_unknown_orientation_is_refused():
    with pytest.raises(DirectionError):
        classify_member_direction(_draws(0.0, 0.1), expected=0.0, forbidden=1.0,
                                  orientation="whatever_is_better")


# ------------------------------------------------------------------------------------- the refusals

def test_too_few_draws_is_refused_not_answered():
    r = classify_member_direction(_draws(FORBIDDEN, 0.002, n=MIN_DRAWS - 1),
                                  expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["verdict"] == INDETERMINATE_TOO_FEW_DRAWS
    assert r["n_draws"] == MIN_DRAWS - 1
    assert "centre" not in r, "a refusal must not ship a statistic that reads as a measurement"


def test_a_non_randomized_declaration_cannot_be_reported_as_a_measurement():
    """A deterministic member has nothing to redraw; its direction is DECLARED."""
    decl = MemberDirection(role="baseline", randomized=False, why="a deterministic fit, no seed")
    r = classify_member_direction(_draws(FORBIDDEN, 0.002), expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER, declaration=decl)
    assert r["verdict"] == NOT_RANDOMIZED_DECLARATION_ONLY
    assert "centre" not in r


def test_a_randomized_declaration_still_measures():
    decl = MemberDirection(role="null", randomized=True, why="seeded null",
                           expected_reference="zero", forbidden_reference="pooled")
    r = classify_member_direction(_draws(FORBIDDEN, 0.002), orientation=BETTER_IS_HIGHER,
                                  declaration=decl,
                                  references={"zero": EXPECTED, "pooled": FORBIDDEN})
    assert r["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN


# ------------------------------------------------- the references are resolved BY NAME, not by order
#
# The declaration has always NAMED its references, because both are runtime quantities of whichever
# substrate is scored. Until the resolver existed those names were read only for `.randomized`, so a
# caller could pass `expected=`/`forbidden=` the wrong way round and the verdict would invert with
# nothing able to notice -- measured on the real committed draws, where the swap turned INVERTED into
# ORIENTED. These pin the refusals that close it, and the one hole that remains.

def test_a_declaration_plus_RAW_references_is_REFUSED_because_that_is_the_swap():
    decl = MemberDirection(role="null", randomized=True, why="seeded", expected_reference="zero",
                           forbidden_reference="pooled")
    with pytest.raises(DirectionError, match="governed by a declaration"):
        classify_member_direction(_draws(FORBIDDEN, 0.002), expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER, declaration=decl,
                                  references={"zero": EXPECTED, "pooled": FORBIDDEN})


def test_a_governing_declaration_without_references_is_REFUSED_not_guessed():
    decl = MemberDirection(role="null", randomized=True, why="seeded", expected_reference="zero",
                           forbidden_reference="pooled")
    with pytest.raises(DirectionError, match="`references` is"):
        classify_member_direction(_draws(FORBIDDEN, 0.002), orientation=BETTER_IS_HIGHER,
                                  declaration=decl)


def test_references_missing_a_NAME_the_declaration_uses_is_REFUSED():
    decl = MemberDirection(role="null", randomized=True, why="seeded", expected_reference="zero",
                           forbidden_reference="pooled")
    with pytest.raises(DirectionError, match="does not carry"):
        classify_member_direction(_draws(FORBIDDEN, 0.002), orientation=BETTER_IS_HIGHER,
                                  declaration=decl, references={"zero": EXPECTED})


def test_no_declaration_and_no_values_is_REFUSED_rather_than_defaulted():
    """`expected=0.0` is a real reference value, so absent must not collapse into zero."""
    with pytest.raises(DirectionError, match="both `expected` and `forbidden`"):
        classify_member_direction(_draws(FORBIDDEN, 0.002), orientation=BETTER_IS_HIGHER)


def test_resolution_closes_a_ROLE_swap_and_NOT_a_mis_VALUED_name():
    """The honest scope of the fix, pinned so the claim cannot quietly widen.

    Resolving by name means the DECLARATION decides which reference is the expected one, so a caller
    can no longer hand them over in the wrong order. It does not and cannot check that a name was
    mapped to the right QUANTITY: bind `signal_destroyed_zero` to the pooled statistic and the answer
    inverts, confidently. "Impossible by construction" would over-claim, and this is why.
    """
    decl = MemberDirection(role="null", randomized=True, why="seeded",
                           expected_reference="zero", forbidden_reference="pooled")
    draws = _draws(FORBIDDEN, 0.002)
    right = classify_member_direction(draws, orientation=BETTER_IS_HIGHER, declaration=decl,
                                      references={"zero": EXPECTED, "pooled": FORBIDDEN})
    mis_valued = classify_member_direction(draws, orientation=BETTER_IS_HIGHER, declaration=decl,
                                           references={"zero": FORBIDDEN, "pooled": EXPECTED})
    assert right["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN
    assert mis_valued["verdict"] == ORIENTED, (
        "if this ever stops inverting, the scope note in `_resolve_references` is wrong")


# ---------------------------------------------------------------------------- declaration integrity

def test_a_randomized_member_must_name_both_references():
    with pytest.raises(DirectionError):
        MemberDirection(role="null", randomized=True, why="seeded", expected_reference="zero")


def test_a_declaration_needs_a_role_and_a_reason():
    with pytest.raises(DirectionError):
        MemberDirection(role="controlgroup", randomized=False, why="x")
    with pytest.raises(DirectionError):
        MemberDirection(role="null", randomized=False, why="   ")


def test_coverage_refuses_a_missing_or_an_extra_declaration():
    decl = {"a": MemberDirection(role="null", randomized=False, why="x")}
    with pytest.raises(DirectionError):
        assert_declarations_cover(("a", "b"), decl)       # missing b
    with pytest.raises(DirectionError):
        assert_declarations_cover((), decl)               # extra a
    assert_declarations_cover(("a",), decl)               # exact cover: no raise


def test_verdict_is_a_problem_covers_every_declared_verdict():
    for v in VERDICTS:
        assert isinstance(verdict_is_a_problem(v), bool)
    with pytest.raises(DirectionError):
        verdict_is_a_problem("PROBABLY_FINE")


# -------------------------------------------------------- the contract must not know its consumers

def test_the_contract_imports_nothing_from_either_panel():
    """The one real cycle risk: the shared contract learning its consumers' member names.

    Source-level via the AST, so it catches a deferred import inside a function body too, which a
    runtime `sys.modules` check after a plain import would miss.
    """
    src = (ROOT / "dna_decode" / "eval" / "panel_direction.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    forbidden = ("regulatory_baselines", "regulatory_metric", "glm_baseline_panel_ce",
                 "regulatory_arm", "scripts")
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            found += [a.name for a in node.names]
        elif isinstance(node, ast.ImportFrom):
            found.append(node.module or "")
    for mod in found:
        for bad in forbidden:
            assert bad not in mod, "panel_direction must not import %r (found %r)" % (bad, mod)


def test_importing_the_contract_pulls_in_nothing_heavy():
    """It is consumed by a script that asserts a torch-free environment, so this is a real contract.

    Runs in a clean subprocess with -I, because an in-process check is contaminated by whatever the
    rest of the suite has already imported.
    """
    code = (
        "import sys;"
        "import dna_decode.eval.panel_direction;"
        "heavy=[m for m in ('torch','sklearn','numpy','transformers','scipy') if m in sys.modules];"
        "print(','.join(heavy))"
    )
    out = subprocess.run([sys.executable, "-I", "-c", code], cwd=str(ROOT),
                         capture_output=True, text=True, timeout=120)
    assert out.returncode == 0, out.stderr[-600:]
    assert out.stdout.strip() == "", "expected no heavy imports, got %r" % out.stdout.strip()


# ----------------------------------------- the SEPARATION arm decides, and it is where the bug lived
#
# The two `near_*` branches are pinned above, and so is the AMBIGUOUS escape. What had NO committed
# verdict assertion is the line the 07635660 defect lived on -- `ORIENTED if z_exp < z_forb else
# INVERTED`, reached only when BOTH references are near or NEITHER is. Measured while writing these:
# every decisive verdict asserted above comes from a `near_*` branch, both existing cases that reach
# the separation arm return AMBIGUOUS, and the one case that reaches it decisively (centre 0.297,
# z_forb 3.73) asserts only its `side_check`. The real committed draws do not reach it either (member
# z_forb 1.31 near / z_exp 378 far; control 0.42 near / 61.9 far). So the rule that resolves a
# genuinely ambiguous-looking input was live and unasserted.
#
# Each case asserts its distances against NEAR_SD, so the test proves which arm it landed in rather
# than trusting arithmetic done at writing time.

def test_near_NEITHER_reference_is_AMBIGUOUS_however_lopsided_the_ratio():
    """The defect these two tests used to assert, now pinned as the fix.

    Both cases below reach the old separation arm with NEITHER reference near, and the old rule
    returned a decisive verdict on the RATIO of two large distances -- so a member concentrating on
    nothing was reported as concentrating on whichever reference it was relatively closer to. The
    ratio here is lopsided in OPPOSITE directions, and neither is decisive any more: "relatively
    closer to" is not "concentrates on".
    """
    for centre in (0.28, 0.02):
        r = classify_member_direction(_draws(centre, 0.002), expected=EXPECTED, forbidden=FORBIDDEN,
                                      orientation=BETTER_IS_HIGHER)
        assert r["sds_from_expected"] > NEAR_SD and r["sds_from_forbidden"] > NEAR_SD, (
            "this case must reach the neither-near branch, not a nearness branch")
        lo, hi = sorted((r["sds_from_expected"], r["sds_from_forbidden"]))
        assert hi / lo >= MIN_SEPARATION_RATIO, (
            "the ratio must be wide enough that the OLD rule would have been decisive, or this "
            "proves nothing")
        assert r["verdict"] == AMBIGUOUS_BETWEEN_REFERENCES
        assert r["concentration"] == "on_neither"


def test_the_ABSOLUTE_arm_resolves_what_the_sd_arm_cannot_see():
    """A tiny spread puts a member many of its own spreads from a reference it sits almost ON.

    This is the case that makes the absolute arm necessary rather than decorative, and it is the real
    member's own shape: 99 spreads from the forbidden reference, yet one thousandth away from it in
    the units that matter. Without this arm the previous test's refusal would also swallow this, and
    the committed finding would lose its threshold invariance.
    """
    r = classify_member_direction(_draws(FORBIDDEN + 0.001, 1e-5), expected=EXPECTED,
                                  forbidden=FORBIDDEN, orientation=BETTER_IS_HIGHER, abs_tol=0.0074)
    assert r["sds_from_forbidden"] > NEAR_SD, "the sd arm must NOT be what resolves this"
    assert r["distance_from_forbidden"] <= 0.0074
    assert r["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN
    assert r["concentration"] == "on_forbidden"


def test_the_absolute_arm_only_ever_ADDS_nearness_it_never_removes_it():
    """OR, not AND -- and the distinction is outcome-determinative, not stylistic.

    Under AND a member would have to pass BOTH tests, which would have cost the real finding its
    invariance (at near_sd=1.0 it is 1.31 spreads from the forbidden reference and decisive only via
    its absolute distance). So a case the sd arm alone resolves must stay resolved when a tolerance
    far TIGHTER than its gap is supplied.
    """
    kw = dict(expected=EXPECTED, forbidden=FORBIDDEN, orientation=BETTER_IS_HIGHER)
    # The centre must sit OFF the reference. An earlier version of this test used the reference
    # itself, where the absolute gap is ~0 and therefore inside ANY tolerance -- so it passed under
    # AND too and could not tell the two rules apart. Here the gap is 0.003, far outside the 1e-12
    # tolerance, so only OR keeps the verdict.
    draws = _draws(FORBIDDEN + 0.003, 0.002)
    without = classify_member_direction(draws, **kw)
    with_tight = classify_member_direction(draws, abs_tol=1e-12, **kw)
    assert without["sds_from_forbidden"] <= NEAR_SD, "the sd arm must be what resolves this"
    assert without["distance_from_forbidden"] > 1e-12, (
        "the gap must be OUTSIDE the tolerance, else AND and OR agree and this proves nothing")
    assert without["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN
    assert with_tight["verdict"] == without["verdict"], (
        "a tolerance tighter than the gap must not REMOVE nearness -- that is the OR, and under AND "
        "this call returns AMBIGUOUS")


def test_both_references_near_still_RESOLVES_when_the_separation_is_wide_enough():
    """Both within the nearness threshold is not automatically AMBIGUOUS.

    The wide-distribution test above shows both-near collapsing to AMBIGUOUS at a ratio of 1. This
    is the other half of that branch: both near, but one of them five times closer, which the
    separation rule is supposed to resolve.
    """
    r = classify_member_direction(_draws(0.05, 0.2), expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["sds_from_expected"] <= NEAR_SD and r["sds_from_forbidden"] <= NEAR_SD
    assert r["sds_from_forbidden"] / r["sds_from_expected"] >= MIN_SEPARATION_RATIO
    assert r["verdict"] == ORIENTED


def test_a_degenerate_spread_OFF_both_references_resolves_on_RAW_distance():
    """Zero spread AND off both references -- the other half of the 07635660 defect's input family.

    The inert-null regression above covers zero spread EQUIDISTANT between the references. This is
    zero spread sitting much nearer one of them: under the old inf/inf arithmetic it was
    indistinguishable from the equidistant case, and raw distance separates the two cleanly. Both
    halves are needed -- a rule that returned AMBIGUOUS for every degenerate spread would pass the
    regression test above while refusing a perfectly readable input.
    """
    r = classify_member_direction([0.01] * 100, expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER, abs_tol=0.02)
    assert r["spread_is_degenerate"] is True
    assert r["sds_from_expected"] == pytest.approx(0.01)
    assert r["sds_from_forbidden"] == pytest.approx(0.29)
    assert r["verdict"] == ORIENTED
    assert r["concentration"] == "on_expected"


def test_a_degenerate_spread_off_both_references_needs_abs_tol_to_RESOLVE_at_all():
    """What `abs_tol=None` costs in the degenerate branch, stated rather than left to be discovered.

    With no absolute scale, "near" in the degenerate branch can only mean EXACTLY ON a reference --
    comparing a raw distance to a threshold expressed in sd units would be meaningless. So the same
    input the test above resolves is AMBIGUOUS without a tolerance. That is the honest answer (a
    zero-spread member 0.01 from a reference is only "on" it relative to a scale nobody supplied),
    but it is a real narrowing of what the degenerate branch can decide, and it is the reason
    `abs_tol` exists rather than a default being invented inside a pure contract.
    """
    r = classify_member_direction([0.01] * 100, expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["abs_tol"] is None
    assert r["verdict"] == AMBIGUOUS_BETWEEN_REFERENCES
    assert r["concentration"] == "on_neither"


# --------------------------------------------------------------------------- refusal boundary checks

def test_worse_side_of_refuses_an_unknown_orientation_on_its_OWN():
    """It is public and reachable without going through the classifier's own orientation check."""
    with pytest.raises(DirectionError):
        worse_side_of(0.5, "bigger_is_nicer")


def test_EXACTLY_the_minimum_number_of_draws_is_ANSWERED_not_refused():
    """The floor is `< min_draws`, so MIN_DRAWS itself must produce a verdict.

    The refusal test above pins MIN_DRAWS - 1. Pinning only the refusing side leaves an off-by-one
    free to turn measurable members into refusals, which reads as 'nothing is wrong'.
    """
    r = classify_member_direction(_draws(FORBIDDEN, 0.002, n=MIN_DRAWS), expected=EXPECTED,
                                  forbidden=FORBIDDEN, orientation=BETTER_IS_HIGHER)
    assert r["n_draws"] == MIN_DRAWS
    assert r["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN
    assert "centre" in r, "an answered call must carry its statistic"


# ------------------------------------------------- `concentration`: the field, not a fifth verdict
#
# Four situations collapse into three verdicts, so one of them would be LOST if the enum carried this
# alone: `on_neither` and `between` are both AMBIGUOUS and are different findings. It is a FIELD
# rather than a new verdict deliberately -- a new refusal state breaks every consumer written against
# the old enum, and `verdict_is_a_problem` already flags AMBIGUOUS, so folding them there is the safe
# direction at no cost to honesty.

def test_every_concentration_value_in_the_closed_set_is_REACHABLE():
    """Exhaustiveness, so a declared value is never dead vocabulary.

    A constant in a module nobody can make the code emit is a claim about behaviour that does not
    exist. Each of the four is produced here by a real call.
    """
    produced = {
        classify_member_direction(_draws(FORBIDDEN, 0.002), expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)["concentration"],
        classify_member_direction(_draws(EXPECTED, 0.002), expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)["concentration"],
        # wide enough to touch both references at a ratio under the separation floor
        classify_member_direction(_draws(FORBIDDEN / 2, 0.4), expected=EXPECTED,
                                  forbidden=FORBIDDEN, orientation=BETTER_IS_HIGHER)["concentration"],
        # near neither, with no absolute scale supplied
        classify_member_direction(_draws(0.15, 1e-5), expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)["concentration"],
    }
    assert produced == set(CONCENTRATIONS), (
        "declared %r but only %r are reachable" % (set(CONCENTRATIONS), produced))


def test_the_two_AMBIGUOUS_situations_are_DISTINGUISHABLE_from_each_other():
    """The reason the field exists. Same verdict, different finding, different next action.

    `between` means the draws straddle both references and the rule declines to pick. `on_neither`
    means they describe neither reference at all -- which is a statement about the member, not about
    the rule's confidence, and a reader deciding what to do needs to tell them apart.
    """
    between = classify_member_direction(_draws(FORBIDDEN / 2, 0.4), expected=EXPECTED,
                                        forbidden=FORBIDDEN, orientation=BETTER_IS_HIGHER)
    neither = classify_member_direction(_draws(0.15, 1e-5), expected=EXPECTED, forbidden=FORBIDDEN,
                                        orientation=BETTER_IS_HIGHER)
    assert between["verdict"] == neither["verdict"] == AMBIGUOUS_BETWEEN_REFERENCES
    assert between["concentration"] == "between"
    assert neither["concentration"] == "on_neither"
    assert between["concentration"] != neither["concentration"]


def test_a_decisive_verdict_and_its_concentration_can_never_disagree():
    """The field annotates the verdict; a reader must not have to reconcile two answers."""
    cases = [(_draws(c, s), t) for c, s, t in ((FORBIDDEN, 0.002, 0.0074), (EXPECTED, 0.002, 0.0074),
                                               (0.28, 0.002, None), (0.15, 1e-5, 0.0074),
                                               (FORBIDDEN / 2, 0.4, None), (0.05, 0.2, None))]
    for draws, tol in cases:
        r = classify_member_direction(draws, expected=EXPECTED, forbidden=FORBIDDEN,
                                      orientation=BETTER_IS_HIGHER, abs_tol=tol)
        assert r["concentration"] in CONCENTRATIONS
        if r["verdict"] == ORIENTED:
            assert r["concentration"] == "on_expected"
        elif r["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN:
            assert r["concentration"] == "on_forbidden"
        elif r["verdict"] == AMBIGUOUS_BETWEEN_REFERENCES:
            assert r["concentration"] in ("between", "on_neither")


def test_a_refused_verdict_carries_no_concentration_at_all():
    """A refusal must not ship a field that reads like a finding."""
    thin = classify_member_direction([0.1] * 5, expected=EXPECTED, forbidden=FORBIDDEN,
                                     orientation=BETTER_IS_HIGHER)
    assert thin["verdict"] == INDETERMINATE_TOO_FEW_DRAWS
    assert "concentration" not in thin

    decl = MemberDirection(role="baseline", randomized=False, why="deterministic fit, no seed")
    det = classify_member_direction(_draws(FORBIDDEN, 0.002), orientation=BETTER_IS_HIGHER,
                                    declaration=decl)
    assert det["verdict"] == NOT_RANDOMIZED_DECLARATION_ONLY
    assert "concentration" not in det
