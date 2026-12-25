"""The Kaggle run ledger + the pre-push duplicate check.

The motivating near-miss: on 2026-12-24 a base-arm scoring run was one command from a FRESH slug
while its configuration had already been measured under glm-cds-base-n45. These tests pin that the
check refuses THAT case, and -- just as important -- that it does NOT refuse the run that was
legitimately wanted, whose overlap with a published arm is a deliberate instrument control.
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_MOD = _ROOT / "scripts" / "kaggle" / "run_ledger.py"


def _rl():
    spec = importlib.util.spec_from_file_location("_run_ledger", _MOD)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_run_ledger"] = mod
    spec.loader.exec_module(mod)
    return mod


# ---- the near-miss, and its non-vacuity companion ---------------------------------------------

def test_the_base_arm_rerun_is_REFUSED_because_it_is_already_measured():
    """glm_cds_scoreonly_base_kernel.py's defaults are exactly glm-cds-base-n45's run."""
    m = _rl()
    rep = m.check(str(_ROOT / "scripts" / "kaggle" / "glm_cds_scoreonly_base_kernel.py"))
    assert rep["verdict"] == "REFUSE_ALREADY_MEASURED", rep
    assert rep["n_novel"] == 0 and rep["n_covered"] > 0
    assert m.EXIT[rep["verdict"]] == 3


def test_the_chunk1_run_is_NOT_refused_so_the_check_is_not_vacuous():
    """One arm published (a deliberate reconcile control), one genuinely new.

    A check that refused everything would pass the test above and block every real run.
    """
    m = _rl()
    rep = m.check(str(_ROOT / "scripts" / "kaggle" / "glm_cds_scoreonly_chunk1_kernel.py"))
    assert rep["verdict"] == "WARN_PARTIAL_OVERLAP", rep
    assert rep["n_novel"] > 0 and rep["n_covered"] > 0
    assert m.EXIT[rep["verdict"]] == 1


# ---- coverage must read BOTH on-disk shapes ---------------------------------------------------

def test_coverage_reads_the_PER_ARM_DIRECTORY_shape_not_only_assembled_grids(tmp_path):
    """The duration curve lives as arm_<label>_<set>_s<seed>.json files, never as one grid.

    Scanning only assembled grids would report those cells as never-run -- a false NEGATIVE, which
    is the direction that costs a duplicate run.
    """
    wiki = tmp_path / "wiki"
    (wiki / "somerun_raw").mkdir(parents=True)
    (wiki / "somerun_raw" / "arm_l9_999_cds_s23.json").write_text("{}", encoding="utf-8")
    cov = _rl().scan_coverage(str(wiki))
    assert ("l9_999", "cds", 23) in cov, cov


def test_coverage_reads_the_ASSEMBLED_GRID_shape_too(tmp_path):
    wiki = tmp_path / "wiki"
    wiki.mkdir(parents=True)
    (wiki / "g.json").write_text(json.dumps({"grid": {"l9_999|cds|29": {"model": 1.0}}}),
                                 encoding="utf-8")
    cov = _rl().scan_coverage(str(wiki))
    assert ("l9_999", "cds", 29) in cov, cov


def test_an_unrelated_cell_is_NOT_claimed_as_covered(tmp_path):
    """Non-vacuity for the scanner itself: it must not report coverage it has no evidence for."""
    wiki = tmp_path / "wiki"
    wiki.mkdir(parents=True)
    (wiki / "g.json").write_text(json.dumps({"grid": {"l9_999|cds|29": {}}}), encoding="utf-8")
    cov = _rl().scan_coverage(str(wiki))
    assert ("l9_999", "cds", 31) not in cov


# ---- the ledger itself ------------------------------------------------------------------------

def test_a_slug_already_in_the_ledger_is_refused_even_when_the_cells_are_novel(tmp_path):
    m = _rl()
    led = tmp_path / "led.json"
    m.save_ledger({"schema": m.SCHEMA, "runs": [
        {"slug": "taken-a", "date": "2026-12-24", "kernel": "", "did": "x", "status": "COMPLETE",
         "produces": ""}]}, str(led))
    rep = m.check(str(_ROOT / "scripts" / "kaggle" / "glm_cds_scoreonly_chunk1_kernel.py"),
                  slug="taken-a", ledger_path=str(led))
    assert rep["verdict"] == "REFUSE_SLUG_ALREADY_USED"
    assert m.EXIT[rep["verdict"]] == 3


def test_add_run_refuses_a_duplicate_slug(tmp_path):
    m = _rl()
    led = tmp_path / "led.json"
    m.add_run("a", "2026-12-24", "first", "COMPLETE", path=str(led))
    with pytest.raises(SystemExit) as e:
        m.add_run("a", "2026-12-24", "again", "COMPLETE", path=str(led))
    assert "already in the ledger" in str(e.value)


def test_a_ledger_of_another_schema_is_refused_rather_than_appended_to(tmp_path):
    m = _rl()
    led = tmp_path / "led.json"
    led.write_text(json.dumps({"schema": "something-else", "runs": []}), encoding="utf-8")
    with pytest.raises(SystemExit) as e:
        m.load_ledger(str(led))
    assert "schema" in str(e.value)


# ---- reading a kernel's own defaults -----------------------------------------------------------

def test_defaults_are_read_from_the_kernel_rather_than_supplied():
    """The config checked must be the config that will be pushed, so it is read from the file."""
    m = _rl()
    d = m.kernel_defaults(str(_ROOT / "scripts" / "kaggle" / "glm_cds_scoreonly_chunk1_kernel.py"))
    assert d["SCORE_ADAPTERS"] == ("l3_88287:88287:0b8abe1b68981ad2,"
                                   "l4_118786:118786:a26b9e79edb891b2")
    assert d["RECONCILE"] == "l3_88287:11:0.92400:0.99770:0.62260"
    cells, _ = m.intended_cells(d)
    assert len(cells) == 46, len(cells)


def test_a_training_kernel_yields_no_cells_and_SAYS_SO_rather_than_reading_as_clean():
    """A kernel that trains rather than scores has no cells; that is INDETERMINATE, not OK."""
    m = _rl()
    cells, notes = m.intended_cells({"SEED_LIST": "1,2", "SET_LIST": "cds"})
    assert cells == set()
    assert any("TRAINS rather than scores" in n for n in notes), notes


def test_the_committed_ledger_parses_and_every_run_has_the_five_fields():
    m = _rl()
    led = m.load_ledger()
    assert led["runs"], "the committed ledger is empty"
    for r in led["runs"]:
        for f in ("slug", "date", "kernel", "did", "status"):
            assert f in r, (r, f)
        assert r["did"].strip(), r
    slugs = [r["slug"] for r in led["runs"]]
    assert len(slugs) == len(set(slugs)), "duplicate slug in the committed ledger"
