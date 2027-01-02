"""Tests for the duration-curve scorer, written before its data existed.

The load-bearing one is test_the_bars_match_the_FROZEN_artifact: if a constant here drifts from the
pre-registration, the scorer would compute a different verdict while still claiming to implement the
registered reading.
"""
from __future__ import annotations

import io
import json
from pathlib import Path

import pytest

from scripts.score_duration_curve import (
    BASELINE_36K, DRAWS_REQUIRED, EXPECTED_STEPS, FOURMER_NULL, RESOLVABLE, SLOPE_REACHABLE,
    fit_slope_per_1000, is_monotone, primary_verdict, secondary_verdict,
)

ROOT = Path(__file__).resolve().parents[1]
FROZEN = ROOT / "wiki" / "duration_curve_preregistration_2026-12-31.json"
S = (36000, 54000, 72000, 90000, 108000)


def _pts(vals):
    return dict(zip(S, vals))


def test_the_bars_match_the_FROZEN_artifact():
    """REGRESSION: the scorer must implement the registered numbers, not re-derived ones."""
    text = io.open(FROZEN, encoding="utf-8").read()
    assert "0.2073" in text, "the 4-mer null must appear in the frozen artifact"
    assert "0.0308" in text, "the resolvable change must appear in the frozen artifact"
    assert "0.00045" in text, "the reachable slope must appear in the frozen artifact"
    assert FOURMER_NULL == 0.2073
    assert RESOLVABLE == 0.0308
    assert SLOPE_REACHABLE == 0.00045
    assert BASELINE_36K == 0.0631
    assert tuple(EXPECTED_STEPS) == S


@pytest.mark.parametrize("label,vals,expected", [
    ("closes",   [0.0631, 0.10, 0.14, 0.18, 0.2100], "DURATION_CLOSES_THE_GAP"),
    ("reaches",  [0.0631, 0.080, 0.100, 0.120, 0.1400],
     "DURATION_HELPS_AND_EXTRAPOLATES_TO_REACHABLE"),
    ("not_enough", [0.0631, 0.0640, 0.0650, 0.0660, 0.0960],
     "DURATION_HELPS_BUT_NOT_ENOUGH"),
    ("flat",     [0.0631, 0.0700, 0.0560, 0.0680, 0.0600], "DURATION_IS_FLAT"),
    ("hurts",    [0.0631, 0.050, 0.040, 0.030, 0.0200], "DURATION_HURTS"),
])
def test_every_registered_outcome_can_actually_fire(label, vals, expected):
    """A ladder with an unreachable rung is a pre-registration covering fewer outcomes than claimed."""
    assert primary_verdict(_pts(vals))[0] == expected


def test_the_gap_in_the_preregistration_is_named_not_snapped():
    """A monotone rise under the resolvable bar matches NO registered condition."""
    v, f = primary_verdict(_pts([0.0631, 0.0650, 0.0670, 0.0690, 0.0710]))
    assert v == "UNCLASSIFIED_BY_THE_PREREGISTRATION"
    assert f["monotone"] is True
    assert 0 < f["delta"] < RESOLVABLE


def test_closes_the_gap_wins_even_when_a_later_condition_also_holds():
    """Ordered, first match wins: a curve that closes the gap also satisfies HELPS."""
    v, f = primary_verdict(_pts([0.0631, 0.10, 0.14, 0.18, 0.2100]))
    assert v == "DURATION_CLOSES_THE_GAP"
    assert f["delta"] >= RESOLVABLE and f["slope_per_1000_steps"] >= SLOPE_REACHABLE


def test_slope_is_per_1000_steps_not_per_step():
    """A 0.072 rise over 72,000 steps is 0.001 per 1000, not 0.000001."""
    s = fit_slope_per_1000(list(S), [0.0, 0.018, 0.036, 0.054, 0.072])
    assert abs(s - 0.001) < 1e-6


def test_monotone_requires_strictness_in_one_direction():
    assert is_monotone([1, 2, 3]) and is_monotone([3, 2, 1])
    assert not is_monotone([1, 2, 2, 3])
    assert not is_monotone([1, 3, 2])


def test_the_secondary_CANNOT_change_the_primary():
    """Honesty rail: a moving distance must not rescue a flat score."""
    flat = _pts([0.0631, 0.0700, 0.0560, 0.0680, 0.0600])
    v_before = primary_verdict(flat)[0]
    moving = {s: 0.143 - 0.01 * i for i, s in enumerate(S)}
    ratios = {s: 1.40 for s in S}
    sec = secondary_verdict(flat, moving, ratios)[0]
    assert primary_verdict(flat)[0] == v_before == "DURATION_IS_FLAT"
    assert sec in ("INSTRUMENTS_DIVERGE", "TWO_INSTRUMENTS_AGREE", "BOTH_FLAT")


def test_secondary_reports_saturation_rather_than_a_good_reading():
    rho = _pts([0.0631, 0.08, 0.10, 0.12, 0.14])
    dist = {s: 0.10 for s in S}
    ratios = {s: (1.40 if s != 108000 else 1.01) for s in S}
    v, f = secondary_verdict(rho, dist, ratios)
    assert v == "SECONDARY_SATURATED_AT_SOME_CHECKPOINTS"
    assert f["saturated_checkpoints"] == [108000]


def test_two_instruments_agree_requires_opposite_directions():
    """rho up and distance DOWN is agreement; both up is divergence."""
    rho = _pts([0.0631, 0.08, 0.10, 0.12, 0.14])
    down = {s: 0.143 - 0.008 * i for i, s in enumerate(S)}
    up = {s: 0.143 + 0.008 * i for i, s in enumerate(S)}
    ratios = {s: 1.40 for s in S}
    assert secondary_verdict(rho, down, ratios)[0] == "TWO_INSTRUMENTS_AGREE"
    assert secondary_verdict(rho, up, ratios)[0] == "INSTRUMENTS_DIVERGE"


def test_draws_required_matches_the_addendum_invalidator():
    assert DRAWS_REQUIRED == 8


# --- the withdrawal must stay attached to the surfaces that assert the claim (2027-01-02) ---

def test_the_scored_artifact_carries_the_secondary_withdrawal():
    """A correction that does not reach the surface restating the claim has not landed. The
    headline artifact asserts TWO_INSTRUMENTS_AGREE; a reader of it must find the control result
    that withdrew the conditioning reading of that verdict."""
    import json, io
    for p in ("wiki/duration_curve_scored_2026-12-31.json",
              "wiki/duration_curve_preregistration_2026-12-31.json"):
        s = json.dumps(json.load(io.open(p, encoding="utf-8")))
        assert "control_arm_result_2027-01-02.json" in s, p
        assert "does_NOT_mean" in s, p


def test_the_scorer_itself_warns_where_the_verdict_is_produced():
    """The artifact can be read without the scorer and the scorer without the artifact, so the
    note lives at the return statement, not only in the JSON."""
    src = open("scripts/score_duration_curve.py", encoding="utf-8").read()
    i = src.index('return "TWO_INSTRUMENTS_AGREE"')
    assert "0.1620" in src[:i] and "control_arm_result_2027-01-02" in src[:i]


def test_the_primary_verdict_was_NOT_rewritten_by_the_withdrawal():
    """Only the secondary reading was withdrawn. If a future edit weakens the primary too, that is
    a different claim and must not ride in on this one."""
    import json, io
    d = json.load(io.open("wiki/duration_curve_scored_2026-12-31.json", encoding="utf-8"))
    assert d["primary_verdict"] == "DURATION_HELPS_AND_EXTRAPOLATES_TO_REACHABLE"
    assert d["secondary_verdict"] == "TWO_INSTRUMENTS_AGREE"
