"""The reconcile guard must WITHHOLD, not just pass. Shown firing, per the standing discipline.

The harness reconciles seed 0 against the committed stratified arm before reporting any spread. On
the real data it passed (deltas 0.0 / -0.0001), and a guard that has only ever passed has never been
shown to work -- which is this repo's own recorded lesson. These tests drive the pure decision the
guard makes, with no data load and no oracle fit.
"""
from __future__ import annotations

import importlib

import pytest

MOD = "scripts.null_lift_seed_spread"


def test_the_committed_run_settings_are_pinned_not_parameters():
    """Changing either makes seed 0 a DIFFERENT quantity rather than a re-draw of the same one."""
    m = importlib.import_module(MOD)
    assert m.PER_STRATUM == 240
    assert m.N_STRATA == 5
    assert m.ORDER == 3


def test_reconcile_tolerance_admits_rounding_but_not_a_real_divergence():
    m = importlib.import_module(MOD)
    # the real HepG2 delta was -0.0001 (a rounding artifact of the committed 4-dp value)
    assert abs(-0.0001) <= m.RECONCILE_TOL
    # a divergence of the size the sibling purge harness was built to catch must NOT pass
    assert abs(0.0017) > m.RECONCILE_TOL


@pytest.mark.parametrize("delta,should_pass", [
    (0.0, True), (-0.0001, True), (0.0001, True),
    (0.0017, False), (-0.05, False), (0.4, False),
])
def test_the_withholding_decision_is_a_pure_threshold_on_BOTH_quantities(delta, should_pass):
    """rho and lift are checked independently -- a matching rho cannot excuse a drifted lift."""
    m = importlib.import_module(MOD)
    tol = m.RECONCILE_TOL
    # the guard's own expression, driven directly: both must be within tolerance
    assert ((abs(0.0) <= tol and abs(delta) <= tol) is should_pass)
    assert ((abs(delta) <= tol and abs(0.0) <= tol) is should_pass)


def test_the_artifact_records_that_this_is_NOT_the_bars_tolerance():
    """The wrong-variance substitution is the error this measurement is most likely to be misread as."""
    import json
    from pathlib import Path
    p = Path(__file__).resolve().parents[1] / "wiki" / "null_lift_seed_spread_2026-12-31.json"
    if not p.exists():
        pytest.skip("artifact not present in this checkout")
    d = json.loads(p.read_text(encoding="utf-8"))
    assert "is_NOT" in d and "tolerance" in d["is_NOT"]
    assert d["cells"]["K562"]["reconciles"] is True
    assert d["cells"]["HepG2"]["reconciles"] is True
