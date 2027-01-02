"""The cross-protein combiner's plumbing, driven on BOTH synthetic substrates.

This runs the real `run()` path. It is NOT evidence about the arm -- the real substrate
(95 ProteinGym assays, 963 MB) lives only on server2. What it pins is that the decision
rule discriminates: a built-in linear signal clears the CI rule, and a null substrate
where the response is independent of every feature does NOT.
"""
import importlib.util
import pathlib

import numpy as np
import pytest

_SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "crossprotein_combiner.py"


def _mod():
    spec = importlib.util.spec_from_file_location("crossprotein_combiner", _SRC)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_self_test_passes_both_substrates():
    assert _mod().self_test() == 0


def test_the_ci_rule_refuses_on_a_null_substrate():
    """The guard must FIRE, not merely exist: no budget may exclude zero on pure noise."""
    cc = _mod()
    rep = cc.run(cc._synth("null", 11), [f"c{i}" for i in range(12)])
    for k, v in rep["by_budget"].items():
        lo, hi = v["ci95"]
        assert lo <= 0.0 <= hi, f"k={k} excluded zero on a null substrate: {v['ci95']}"


def test_a_built_in_signal_clears_the_same_rule():
    """Non-vacuity for the test above -- otherwise 'always spans zero' would pass it."""
    cc = _mod()
    rep = cc.run(cc._synth("signal", 7), [f"c{i}" for i in range(12)])
    cleared = [k for k, v in rep["by_budget"].items() if not (v["ci95"][0] <= 0.0 <= v["ci95"][1])]
    assert cleared, "no budget cleared the CI rule on data built with real signal"


def test_split_is_by_protein_and_cannot_place_one_on_both_sides():
    cc = _mod()
    assert cc.protein_of("BLAT_ECOLX_Stiffler_2015") == "BLAT_ECOLX"
    assert cc.protein_of("BLAT_ECOLX_Firnberg_2014") == "BLAT_ECOLX"
    assert cc.protein_of("single") == "single"


def test_captured_fraction_is_not_zero_centred():
    """Pins the measured trap: a below-median pick scores NEGATIVE, so the shuffled arm is
    not a zero baseline and must never be compared against the fitted mean as if it were."""
    cc = _mod()
    dms = np.array([0.0, 1.0, 2.0, 3.0, 10.0])
    assert cc.captured_fraction(dms, np.array([4])) == pytest.approx(1.0)
    assert cc.captured_fraction(dms, np.array([0])) < 0.0
