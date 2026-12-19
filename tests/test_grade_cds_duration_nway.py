"""Guards for `scripts/grade_cds_duration_nway.py` -- the n != 5 duration/base grader.

Two defects are pinned here, both found 2026-12-19 while preparing to grade a base-vs-l3 contrast
with the same script that had only ever graded l3-vs-l1.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_GRADER = _ROOT / "scripts" / "grade_cds_duration_nway.py"


def _grader():
    spec = importlib.util.spec_from_file_location("_dur_grader", _GRADER)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_signed_rank_passes_method_exact_rather_than_trusting_scipys_auto_switch():
    """scipy's `auto` silently becomes the NORMAL APPROXIMATION above n=50.

    Measured on scipy 1.17.1: auto and exact agree at n=23/45/46/50 and diverge at n=51 and n=68.
    This grader is generic over --minuend/--subtrahend and any seed count, and the amended standard
    names an EXACT test -- so leaving the choice to scipy means a large pooled run would quietly
    change which test ran while the output field still read `signed_rank_p_one_sided`.
    """
    stats = pytest.importorskip("scipy.stats")
    src = _GRADER.read_text(encoding="utf-8")
    assert 'method="exact"' in src, (
        "signed_rank_p must pass method='exact'; scipy's auto switches to the normal approximation "
        "above n=50 and the field name would not change"
    )

    # Non-vacuity: the switch is REAL on this scipy, so the pin is guarding something.
    import numpy as np
    d = list(np.random.default_rng(7).normal(4.5, 4.48, 51))
    auto = stats.wilcoxon(d, alternative="greater", zero_method="wilcox").pvalue
    exact = stats.wilcoxon(d, alternative="greater", zero_method="wilcox", method="exact").pvalue
    assert abs(auto - exact) > 1e-12, (
        "auto and exact agree at n=51 on this scipy, so this guard is dormant -- re-measure before "
        "trusting it (it was a 30x difference on scipy 1.17.1)"
    )
    # And the function itself returns the exact value.
    assert _grader().signed_rank_p(d) == pytest.approx(exact, rel=1e-12)


def test_the_direction_and_scope_prose_is_derived_from_the_arm_labels_not_hardcoded():
    """These two strings were hardcoded to l3-vs-l1 ("longer training is BETTER").

    The script already accepted --minuend/--subtrahend, so a base-vs-l3 invocation would have
    shipped a confident sentence about training DURATION for a contrast with no duration axis, and
    would have repeated the duration run's "says nothing about whether either beats NO training"
    caveat about the very contrast that DOES answer it. The standard is sign-blind, so this prose
    is the only thing that says which way the result points -- it has to name the real arms.
    """
    m = _grader()

    # The duration pair must not claim to settle the untrained question.
    dur = m._scope("l3_88287", "l1_6792")
    assert "NEITHER is the untrained arm" in dur and "l3_88287" in dur and "l1_6792" in dur

    # The base pair must say the opposite, and must name the trained arm it is scoped to.
    base = m._scope("base", "l3_88287")
    assert "DOES speak to whether training beats no training" in base
    assert "l3_88287" in base, "the scope must name which checkpoint base was compared against"
    assert "l1_6792" not in base, "the base scope must not mention an arm that is not in the contrast"

    # Direction follows the sign for whichever pair, and never asserts "longer training".
    assert m._direction("base", "l3_88287", +2.0).startswith("base is BETTER")
    assert m._direction("base", "l3_88287", -2.0).startswith("l3_88287 is BETTER")
    assert m._direction("base", "l3_88287", 0) == "exactly zero"
    for mean in (+2.0, -2.0):
        assert "longer training" not in m._direction("base", "l3_88287", mean), (
            "the hardcoded duration wording must not reappear on a pair with no duration axis"
        )
