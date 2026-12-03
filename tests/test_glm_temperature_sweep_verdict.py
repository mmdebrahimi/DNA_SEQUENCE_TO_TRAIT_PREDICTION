"""Tests for the temperature sweep's verdict rule.

The rule exists to stop a curve being read as a trend when the difference along it is smaller than
the noise between seeds at a single point. Every test below is about that boundary, because an
improvement of 0.02 means opposite things depending on whether the seed spread is 0.01 or 0.05 -- and
the raw numbers look the same either way.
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
    """T=0.7 beats the reference by 0.08 against a 0.004 spread -- twenty times the noise."""
    by_t = {str(t): _cell(t, m) for t, m in
            zip(GRID, [0.52, 0.41, 0.46, 0.49, 0.55])}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["verdict"] == "TEMPERATURE_IS_A_LEVER_ON_SAMPLE_FIDELITY"
    assert out["best_temperature"] == 0.7
    assert out["improvement_over_reference"] == pytest.approx(0.08)


def test_an_improvement_smaller_than_the_seed_spread_is_reported_as_flat():
    """THE LOAD-BEARING CASE. T=0.85 is 'best' by 0.003 while seeds vary by 0.02 at every point.

    The means form a clean-looking curve and the eye reads a trend; the rule must not. Without this
    gate the sweep would report a lever worth three thousandths of the axis.
    """
    by_t = {str(t): _cell(t, m, spread=0.02) for t, m in
            zip(GRID, [0.495, 0.492, 0.487, 0.490, 0.496])}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["verdict"] == "FLAT_WITHIN_SEED_SPREAD_TEMPERATURE_IS_NOT_A_LEVER_HERE"
    assert out["best_temperature"] == 0.85, "it is still reported as nominally best"
    assert out["improvement_over_reference"] == pytest.approx(0.003)
    assert out["gate_spread_widest_within_temperature"] == pytest.approx(0.02)


def test_the_gate_uses_the_WIDEST_spread_in_the_grid_not_the_references_own():
    """A noisy point elsewhere must suppress a claim here, and that is deliberate.

    T=0.7 beats the reference by 0.03. The reference's own spread is a tight 0.004, so judged against
    that alone this would pass. But T=1.2 scatters by 0.05 across seeds, which says this generator's
    position estimate at this N is worth about +/-0.05 -- so a 0.03 gap is not resolvable, wherever in
    the grid the scatter showed up. Using the reference's own spread would let a quiet reference
    manufacture a lever.
    """
    by_t = {"0.5": _cell(0.5, 0.52), "0.7": _cell(0.7, 0.46), "0.85": _cell(0.85, 0.48),
            "1.0": _cell(1.0, 0.49), "1.2": _cell(1.2, 0.53, spread=0.05)}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["gate_spread_widest_within_temperature"] == pytest.approx(0.05)
    assert out["improvement_over_reference"] == pytest.approx(0.03)
    assert out["verdict"] == "FLAT_WITHIN_SEED_SPREAD_TEMPERATURE_IS_NOT_A_LEVER_HERE"

    # control: with that one noisy point tightened, the SAME means now clear the gate
    by_t["1.2"] = _cell(1.2, 0.53)
    tight = _load().compute_verdict(by_t, 1.0, GRID)
    assert tight["verdict"] == "TEMPERATURE_IS_A_LEVER_ON_SAMPLE_FIDELITY", (
        "the suppression must come from the spread, not from the means"
    )


def test_every_non_default_worse_gets_its_own_verdict():
    """Distinct from flat: the knob works and every setting of it hurts, which is a finding."""
    by_t = {str(t): _cell(t, m) for t, m in
            zip(GRID, [0.60, 0.58, 0.55, 0.49, 0.62])}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["verdict"] == "EVERY_NON_DEFAULT_TEMPERATURE_IS_WORSE"
    assert out["temperatures_worse_than_reference_beyond_spread"] == [0.5, 0.7, 0.85, 1.2]


def test_the_reference_being_best_is_flat_not_a_lever():
    by_t = {str(t): _cell(t, m) for t, m in
            zip(GRID, [0.52, 0.51, 0.50, 0.49, 0.53])}
    out = _load().compute_verdict(by_t, 1.0, GRID)
    assert out["best_temperature"] == 1.0
    assert out["verdict"] != "TEMPERATURE_IS_A_LEVER_ON_SAMPLE_FIDELITY"


def test_a_missing_reference_temperature_raises_instead_of_picking_one():
    """Silently substituting another reference would change what the improvement is measured against."""
    by_t = {str(t): _cell(t, 0.5) for t in (0.5, 0.7, 0.85)}
    with pytest.raises(KeyError, match="reference temperature"):
        _load().compute_verdict(by_t, 1.0, (0.5, 0.7, 0.85))


def test_the_script_declares_the_knob_liveness_gate_before_any_sweep_result():
    """The plan's own test strategy: the swept variable must be shown to move the output first.

    Checked structurally -- the refusal must exist and must sit before the sweep loop, because a gate
    that runs after the measurement cannot stop the measurement being reported.
    """
    src = SCRIPT.read_text(encoding="utf-8")
    assert "REFUSED_KNOB_IS_DEAD" in src
    assert src.index("TEMPERATURE_IS_DEAD") < src.index("# ---- the sweep"), (
        "the liveness gate must precede the sweep loop"
    )
    # Target the CALL SITE, not the definition. `compute_verdict` is a module-level pure function
    # defined above main(), so comparing against "compute_verdict(by_t" matches the def line and the
    # assertion can never hold however correct the script is -- which is how this test first failed.
    call_site = "compute_verdict(by_t, REFERENCE_T"
    assert src.count(call_site) == 1, "call site not found; this check would be vacuous"
    assert src.index('"REFUSED_KNOB_IS_DEAD"') < src.index(call_site), (
        "the dead-knob refusal must short-circuit before any verdict is computed"
    )
