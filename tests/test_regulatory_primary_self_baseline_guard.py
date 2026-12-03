"""The primary must not be a member of the panel it is required to beat.

`regulatory_arm_score._check_primary_decision` demands `observed > abs(value)` for EVERY member of
`panel_order`. When the producer's primary is itself in that list, the comparison set contains
`observed > observed`, which no dataset satisfies -- so the bar can never return REGULATORY_SIGNAL
and any verdict it returns is forced by the wiring. That is the MIRROR of the vacuous PASS closed on
2026-11-29 (an empty comparison set, where "exceeds every member" is trivially true); the earlier fix
hardened the panel's COMPLETENESS and so never reached its MEMBERSHIP.

These tests exist to show the guard DISCRIMINATES. The first shows it fires on the real shipped
configuration that motivated it; the second shows it stays silent when the primary sits outside the
panel, which is what makes the first informative rather than a guard that always says no.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from regulatory_arm_grade_from_cache import (  # noqa: E402
    PRIMARY_MEMBER, primary_is_its_own_baseline,
)

BAR = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"


def test_it_fires_on_the_real_shipped_bar():
    """The configuration that motivated the guard must be rejected by it."""
    bar = json.loads(BAR.read_text(encoding="utf-8"))
    assert PRIMARY_MEMBER in bar["panel_order"], (
        "premise of this test: the shipped bar lists the producer's primary among its baselines. "
        "If this ever stops being true the guard should go silent and the next test proves it does."
    )
    detail = primary_is_its_own_baseline(bar, PRIMARY_MEMBER)
    assert detail is not None
    assert PRIMARY_MEMBER in detail
    assert "cannot return REGULATORY_SIGNAL" in detail


def test_it_stays_silent_when_the_primary_is_outside_the_panel():
    """Non-vacuity: a guard that fires on everything discriminates nothing."""
    bar = {"panel_order": ["gc_content", "kmer_ridge", "locus_label_shuffled"]}
    assert primary_is_its_own_baseline(bar, "a_learned_predictor") is None


@pytest.mark.parametrize("order", [None, [], ["gc_content"]])
def test_absent_or_narrow_panel_does_not_fire(order):
    bar = {} if order is None else {"panel_order": order}
    assert primary_is_its_own_baseline(bar, "kmer_ridge") is None


def test_the_detail_names_the_actual_panel_so_a_reader_can_check_it():
    bar = {"panel_order": ["alpha", "beta"]}
    detail = primary_is_its_own_baseline(bar, "beta")
    assert detail is not None
    assert "alpha" in detail and "beta" in detail
