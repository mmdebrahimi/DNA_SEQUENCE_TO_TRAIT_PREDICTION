"""Tests for the temperature sweep's verdict rule.

The rule exists to stop a curve being read as a trend when the difference along it is smaller than the
noise between seeds at a single point. An improvement of 0.02 means opposite things depending on
whether the seed spread is 0.01 or 0.05, and the raw numbers look the same either way.

HISTORY WORTH KEEPING, because one of these tests was WRONG and asserted a defect as the contract.
The first version gated every comparison on the widest within-temperature spread ANYWHERE in the grid,
and a test here justified that: a quiet reference point must not manufacture a lever out of scatter the
grid has already shown to exist. That reasoning is sound, but the symmetric failure is what happened on
the real run. T=0.5 produces garbage whose positions scatter 6.13 to 7.64, and that spread of 1.5051 --
2.7 times the reference's own 0.5521 -- became the bar for judging rungs whose own spreads are about
0.28 and 0.55. One pathological rung vetoed every comparison in the grid, and the test that would have
caught it was instead pinning the behaviour in place.

The gate is now PER-COMPARISON: each candidate is judged against max(its own spread, the reference's).
That keeps the original protection, because the candidate's own scatter still counts, while denying any
single distant rung a veto. `test_a_pathological_rung_does_not_veto_an_unrelated_comparison` is the
replacement, and it is the inverse of the test it replaces.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "glm_temperature_sweep.py"


def _load():
    spec = importlib.util.spec_from_file_location("_temp_sweep", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_temp_sweep"] = mod
    spec.loader.exec_module(mod)
    return mod


def _cell(t: float, mean: float, spread: float = 0.004) -> dict:
    return {"temperature": t, "n_seeds": 3, "position_mean": mean,
            "position_min": mean - spread / 2, "position_max": mean + spread / 2,
            "position_spread": spread, "gc_mean": 0.45}


GRID = (0.5, 0.7, 0.85, 1.0, 1.2)


def test_a_real_lever_is_called_a_lever():
    """T=0.7 beats the reference by 0.08 against spreads of 0.004 -- twenty times the noise."""
    by_t = {str(t): _cell(t, m) for t, m in zip(GRID, [0.52, 0.41, 0.46, 0.49, 0.55])}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["verdict"] == "TEMPERATURE_IS_A_LEVER_ON_SAMPLE_FIDELITY"
    # BOTH 0.7 (by 0.08) and 0.85 (by 0.03) clear a 0.004 bar. My first version asserted [0.7]
    # alone and failed: the code was right and the assertion was arithmetic I had not done.
    assert out["temperatures_better_than_reference"] == [0.7, 0.85]
    assert out["improvement_over_reference"] == pytest.approx(0.08), "best, not merely better"


def test_an_improvement_smaller_than_the_seed_spread_is_not_a_lever():
    """THE LOAD-BEARING CASE. T=0.85 is nominally best by 0.003 while seeds vary by 0.02 everywhere.

    The means form a clean-looking curve and the eye reads a trend; the rule must not.
    """
    by_t = {str(t): _cell(t, m, spread=0.02) for t, m in
            zip(GRID, [0.495, 0.492, 0.487, 0.490, 0.496])}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["verdict"] == "FLAT_WITHIN_SEED_SPREAD_TEMPERATURE_IS_NOT_A_LEVER_HERE"
    assert out["temperatures_better_than_reference"] == []
    assert out["best_temperature"] == 0.85, "still reported as nominally best"
    assert out["improvement_over_reference"] == pytest.approx(0.003)


def test_a_pathological_rung_does_not_veto_an_unrelated_comparison():
    """REPLACES the test that asserted the defect. This is the real run's shape, in miniature.

    T=0.7 beats the reference by 0.03 against spreads of 0.004 on both sides -- readable. T=0.5 is
    catastrophic and scatters by 1.5, exactly as the real run's worst rung did. Under the old global
    gate that 1.5 became the bar for the T=0.7 comparison and suppressed it. Per-comparison, the
    T=0.5 scatter is irrelevant to judging T=0.7, because neither side of THAT comparison is noisy.
    """
    by_t = {"0.5": _cell(0.5, 6.96, spread=1.5051), "0.7": _cell(0.7, 0.46),
            "0.85": _cell(0.85, 0.48), "1.0": _cell(1.0, 0.49), "1.2": _cell(1.2, 0.53)}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["verdict"] == "TEMPERATURE_IS_A_LEVER_ON_SAMPLE_FIDELITY"
    assert 0.7 in out["temperatures_better_than_reference"]
    assert 0.5 in out["temperatures_worse_than_reference"]
    assert out["gate_is_per_comparison"] is True


def test_the_original_protection_survives_a_quiet_reference():
    """The old global gate existed for a reason and the new one must not lose it.

    The reference is quiet (spread 0.004) and the candidate is noisy (spread 0.30) with a mean 0.05
    better. Judged against the reference's spread alone that would clear; against the candidate's own
    it must not. A quiet reference still cannot manufacture a lever out of a noisy candidate.
    """
    by_t = {str(t): _cell(t, 0.52) for t in GRID}
    by_t["1.0"] = _cell(1.0, 0.49, spread=0.004)
    by_t["0.85"] = _cell(0.85, 0.44, spread=0.30)
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["temperatures_better_than_reference"] == [], (
        "the candidate's own scatter must still count against it"
    )


def test_only_hurts_gets_its_own_verdict_distinct_from_flat():
    """The real run's shape: two settings catastrophic, two indistinguishable, none better.

    EVERY_NON_DEFAULT_WORSE requires ALL of them to be worse and only two of four are, so without
    this branch the grid falls through to 'flat' -- and calling temperature 'not a lever' is false
    about a model where it moves the output by seven times the whole natural-to-uniform range.
    """
    by_t = {"0.5": _cell(0.5, 6.96, 1.5051), "0.7": _cell(0.7, 1.81, 0.71),
            "0.85": _cell(0.85, 0.23, 0.28), "1.0": _cell(1.0, -0.0995, 0.5521),
            "1.2": _cell(1.2, 0.22, 0.59)}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["verdict"] == "TEMPERATURE_ONLY_HURTS_SOME_SETTINGS_CATASTROPHICALLY_NONE_HELP"
    assert out["temperatures_worse_than_reference"] == [0.5, 0.7]
    assert out["temperatures_indistinguishable_from_reference"] == [0.85, 1.2]
    assert out["temperatures_better_than_reference"] == []


def test_every_non_default_worse_still_has_its_own_verdict():
    """Kept distinct from ONLY_HURTS: when nothing is indistinguishable, the stronger name applies."""
    by_t = {str(t): _cell(t, m) for t, m in zip(GRID, [0.60, 0.58, 0.55, 0.49, 0.62])}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["verdict"] == "EVERY_NON_DEFAULT_TEMPERATURE_IS_WORSE"
    assert out["temperatures_indistinguishable_from_reference"] == []


def test_worse_than_uniform_random_is_flagged_separately_from_worse_than_default():
    """Position above 1.0 means farther from natural than random DNA -- a different claim entirely."""
    by_t = {"0.5": _cell(0.5, 6.96, 1.5051), "0.7": _cell(0.7, 1.81, 0.71),
            "0.85": _cell(0.85, 0.23, 0.28), "1.0": _cell(1.0, -0.0995, 0.5521),
            "1.2": _cell(1.2, 0.22, 0.59)}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["temperatures_WORSE_THAN_UNIFORM_RANDOM"] == [0.5, 0.7]

    # control: scale every position below 1.0 and the flag must empty while the verdict is unchanged
    tame = {k: _cell(v["temperature"], min(v["position_mean"], 0.9), v["position_spread"])
            for k, v in by_t.items()}
    assert _load().compute_verdict(tame, 1.0, GRID)["temperatures_WORSE_THAN_UNIFORM_RANDOM"] == []


def test_the_reference_being_best_is_not_a_lever():
    by_t = {str(t): _cell(t, m) for t, m in zip(GRID, [0.52, 0.51, 0.50, 0.49, 0.53])}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["best_temperature"] == 1.0
    assert out["verdict"] != "TEMPERATURE_IS_A_LEVER_ON_SAMPLE_FIDELITY"


def test_a_missing_reference_temperature_raises_instead_of_picking_one():
    """Substituting another reference would change what the improvement is measured against."""
    by_t = {str(t): _cell(t, 0.5) for t in (0.5, 0.7, 0.85)}
    with pytest.raises(KeyError, match="reference temperature"):
        _load().compute_verdict(by_t, 1.0, (0.5, 0.7, 0.85))


def test_the_script_declares_the_knob_liveness_gate_before_any_sweep_result():
    """The plan's own test strategy: the swept variable must be shown to move the output first.

    Checked structurally -- a gate that runs after the measurement cannot stop it being reported.
    """
    src = SCRIPT.read_text(encoding="utf-8")
    assert "REFUSED_KNOB_IS_DEAD" in src
    assert src.index("TEMPERATURE_IS_DEAD") < src.index("# ---- the sweep"), (
        "the liveness gate must precede the sweep loop"
    )
    # Target the CALL SITE, not the definition: `compute_verdict` is defined above main(), so
    # matching on "compute_verdict(by_t" alone hits the def line and the assertion can never hold.
    call_site = "compute_verdict(by_t, REFERENCE_T"
    assert src.count(call_site) == 1, "call site not found; this check would be vacuous"
    assert src.index('"REFUSED_KNOB_IS_DEAD"') < src.index(call_site)


def test_the_script_discloses_what_it_can_and_cannot_resolve():
    """The sweep DISCLOSES rather than refuses, unlike the ladder's power guard, and must say so.

    It resolves the catastrophic rungs by a wide margin while being blind to one-span differences, so
    an 'indistinguishable' result at that scale is a property of the instrument. That has to ship
    beside the verdict or the verdict overstates itself.
    """
    src = SCRIPT.read_text(encoding="utf-8")
    assert "resolves_small_differences" in src
    assert "span_over_reference_spread" in src
    # Anchor on the field that CARRIES resolution. `"record": "glm-temperature-sweep"` occurs
    # TWICE -- the dead-knob refusal writes its own small artifact earlier in main() -- so indexing
    # on it finds the refusal and the ordering assertion becomes meaningless. That is how this test
    # first failed, against correct code.
    assert src.count('"record": "glm-temperature-sweep"') == 2, (
        "if the refusal artifact stops carrying this key, re-check the anchor below"
    )
    assert src.index("resolution = {") < src.index('"resolution": resolution'), (
        "resolution must be computed before the artifact field that carries it"
    )
