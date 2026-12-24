"""Pin Stage B's two load-bearing properties, because both look like removable friction.

A later reader sees `MIN_REPLICATES = 3` refusing a usable-looking pair, and sees a script that
computes three means and prints none of them, and both read as over-caution. They are not: n=2 yields
the pair's half-difference dressed as a noise floor (the state this arm exists to leave), and the
per-replicate means ARE the values the blind window protects.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SEEDS = (37, 41, 43, 47, 53, 59, 61, 67, 71, 73)


def _mod():
    s = importlib.util.spec_from_file_location("sb", ROOT / "scripts" / "glm_cds_retrain_stage_b.py")
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def _grid(tmp_path: Path, name: str, pc: float) -> Path:
    """null=1.0, ceiling=0.5 -> denom 0.5, so model = 1.0 - 0.005*pc gives exactly `pc`."""
    g = {"finetuned|cds|%d" % s: {"codon": {"null": 1.0, "ceiling": 0.5, "model": 1.0 - 0.005 * pc}}
         for s in SEEDS}
    p = tmp_path / (name + ".json")
    p.write_text(json.dumps({"record": "synthetic-for-test", "grid": g}), encoding="utf-8")
    return p


def test_the_quantity_reproduces_both_published_figures():
    """The self-check is the whole provenance of the measured quantity -- run it, don't trust it."""
    assert _mod().self_check() == 0


def test_the_sd_is_over_trajectories_with_df_n_minus_1(tmp_path):
    m = _mod()
    vals = [m.trajectory_value(m.load_grid(_grid(tmp_path, n, pc)))
            for n, pc in (("a", 4.0), ("b", 7.0), ("c", 10.0))]
    assert vals == pytest.approx([4.0, 7.0, 10.0])
    out = m.between_replicate_sd(vals)
    assert out["sd"] == pytest.approx(3.0)          # sample sd of 4/7/10, NOT the population sd
    assert out["df"] == 2 and out["n_replicates"] == 3


def test_two_replicates_are_refused(tmp_path):
    m = _mod()
    with pytest.raises(SystemExit) as e:
        m.between_replicate_sd([4.0, 7.0])
    assert "at least 3" in str(e.value)


def test_a_zero_sd_is_refused_rather_than_reported(tmp_path):
    """Training is unseeded, so identical trajectory means mean NON-INDEPENDENCE, not quiet news."""
    m = _mod()
    with pytest.raises(SystemExit) as e:
        m.between_replicate_sd([4.0, 4.0, 4.0])
    assert "EXACTLY 0" in str(e.value)


def test_a_missing_primary_seed_is_refused_not_averaged_over_what_landed(tmp_path):
    m = _mod()
    p = _grid(tmp_path, "short", 4.0)
    d = json.loads(p.read_text(encoding="utf-8"))
    d["grid"].pop("finetuned|cds|73")
    p.write_text(json.dumps(d), encoding="utf-8")
    with pytest.raises(SystemExit) as e:
        m.trajectory_value(m.load_grid(p))
    assert "finetuned|cds|73" in str(e.value)


def test_the_pin_seed_is_not_in_the_primary_set():
    m = _mod()
    assert m.PIN_SEED == 11 and m.PIN_SEED not in m.PRIMARY_SEEDS, (
        "seed 11 is the reconcile PIN. Including it in the primary mean lets the instrument check "
        "and the measurement share a cell, which is the thing the spec names and forbids.")


def test_the_reported_output_does_NOT_carry_the_per_replicate_means(tmp_path, capsys, monkeypatch):
    """The blind property, checked on the REAL printed output rather than on intent."""
    m = _mod()
    paths = [_grid(tmp_path, n, pc) for n, pc in (("a", 4.0), ("b", 7.0), ("c", 10.0))]
    monkeypatch.setattr("sys.argv", ["x", "--skip-preconditions"]
                        + [arg for p in paths for arg in ("--replicate", str(p))])
    assert m.main() == 0
    printed = capsys.readouterr().out
    assert "3.0000" in printed                      # the sd IS reported
    for mean in ("4.0", "7.0", "10.0"):
        assert mean not in printed, (
            "a per-replicate mean (%s) reached the output. Those are the values Stage A/B is "
            "specified to keep from the operator; printing them while calling the run value-blind "
            "is the failure this test exists for." % mean)
