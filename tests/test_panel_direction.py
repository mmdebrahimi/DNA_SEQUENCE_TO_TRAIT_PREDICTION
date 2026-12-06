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
    r = classify_member_direction(_draws(FORBIDDEN, 0.002), expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER, declaration=decl)
    assert r["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN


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

def test_neither_reference_near_but_clearly_closer_to_FORBIDDEN_is_inverted():
    r = classify_member_direction(_draws(0.28, 0.002), expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["sds_from_expected"] > NEAR_SD and r["sds_from_forbidden"] > NEAR_SD, (
        "this case must land in the separation arm, not in a nearness branch")
    assert r["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN


def test_neither_reference_near_but_clearly_closer_to_EXPECTED_is_oriented():
    """The same arm, the opposite answer. One direction alone would pass a rule stuck on a constant."""
    r = classify_member_direction(_draws(0.02, 0.002), expected=EXPECTED, forbidden=FORBIDDEN,
                                  orientation=BETTER_IS_HIGHER)
    assert r["sds_from_expected"] > NEAR_SD and r["sds_from_forbidden"] > NEAR_SD
    assert r["verdict"] == ORIENTED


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
                                  orientation=BETTER_IS_HIGHER)
    assert r["spread_is_degenerate"] is True
    assert r["sds_from_expected"] == pytest.approx(0.01)
    assert r["sds_from_forbidden"] == pytest.approx(0.29)
    assert r["verdict"] == ORIENTED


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
