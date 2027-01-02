"""The census must not depend on 1e-7 solver drift.

MEASURED 2026-12-29 on server2. Scoring the SAME 975 candidates TWICE in ONE process gave different
ranks -- max absolute drift 3.4e-07, but capacities cluster so densely that this reorders neighbours:
`ALCD2x` ranked 72 in one trial and 73 in the other, swapping with `LDH_D`. `ALCD2x` is a member of
the best lactate design, so a hard top-N cut can silently drop a winning candidate and the census
would miss a design NON-DETERMINISTICALLY.

Two separate guarantees are needed and they are NOT the same thing:
  * the SET of searched candidates must be stable  -> the tolerance-extended cut
  * the REPORTED best design must be deterministic -> the lexicographic tie representative
Order itself CANNOT be preserved: the measured drift (3.4e-07) exceeds the spacing between adjacent
capacities, so no rule can keep two near-equal candidates in a fixed order. Membership can be kept.
"""
import importlib.util
from pathlib import Path

_SRC = Path(__file__).resolve().parents[1] / "scripts" / "fba_designability_census.py"
_SPEC = importlib.util.spec_from_file_location("census_mod", _SRC)
census = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(census)

DRIFT = 3.4e-07          # the measured maximum, not a guess


def _cut(scored, cap):
    """Reproduce the module's cut exactly, without needing a solver."""
    s = sorted(scored, key=lambda t: (-t[0], t[1]))
    if len(s) <= cap:
        return [rid for _, rid in s]
    boundary = s[cap - 1][0]
    return [rid for c, rid in s if c >= boundary - census._CUT_TOL]


def _jitter(scored):
    return [(c + (DRIFT if i % 2 else -DRIFT), r) for i, (c, r) in enumerate(scored)]


def test_the_searched_SET_is_stable_under_the_measured_drift():
    """The guarantee that matters: jitter must not change WHICH candidates get searched."""
    base = [(10.0 - i * 1e-7, "R%03d" % i) for i in range(10)]     # denser than the drift, as real ones are
    assert set(_cut(base, 5)) == set(_cut(_jitter(base), 5)), "jitter still changes pool membership"


def test_a_hard_top_N_cut_WOULD_have_dropped_a_member():
    """Non-vacuity: show the old behaviour actually fails on the same input."""
    def hard_top(scored, cap):
        return [rid for _, rid in sorted(scored, key=lambda t: (-t[0], t[1]))[:cap]]
    base = [(10.0 - i * 1e-7, "R%03d" % i) for i in range(10)]
    assert set(hard_top(base, 5)) != set(hard_top(_jitter(base), 5)), (
        "the hard cut no longer fails here, so this test proves nothing -- re-derive it")


def test_cut_tol_sits_well_above_the_measured_drift():
    assert census._CUT_TOL > 10 * DRIFT, (
        "_CUT_TOL (%g) must sit well above the measured %g same-process drift" % (census._CUT_TOL, DRIFT))


def test_the_cut_only_ever_GROWS_the_pool():
    """A tolerance cut must never return fewer than the requested cap."""
    scored = [(100.0 - i, "R%03d" % i) for i in range(20)]          # widely spaced: no ties to absorb
    assert len(_cut(scored, 5)) == 5
    clustered = [(10.0, "A"), (10.0, "B"), (10.0, "C"), (1.0, "D")]  # three-way tie at the boundary
    assert set(_cut(clustered, 2)) == {"A", "B", "C"}, "a tie at the boundary must be kept whole"


def test_genuine_capacity_differences_still_order_correctly():
    assert _cut([(5.0, "LOW"), (50.0, "HIGH"), (0.5, "TINY")], 2) == ["HIGH", "LOW"]


def test_reported_best_breaks_exact_ties_deterministically():
    """Two runs over an IDENTICAL pool reported different reactions at the same flux; pin the fix."""
    src = _SRC.read_text(encoding="utf-8")
    assert "cur = tuple(sorted(sub))" in src, "search() no longer canonicalises the knockout tuple"
    assert 'cur < tuple(best["knockouts"])' in src, "the lexicographic tie representative is gone"
    assert 'lo > best["min_product"]' not in src, "the raw-vs-rounded comparison is back"
