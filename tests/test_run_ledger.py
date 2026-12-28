"""The Kaggle run ledger + the pre-push duplicate check.

The motivating near-miss: on 2026-12-24 a base-arm scoring run was one command from a FRESH slug
while its configuration had already been measured under glm-cds-base-n45. These tests pin that the
check refuses THAT case, and -- just as important -- that it does NOT refuse everything, which a
vacuous checker would also do. The second half is proved against SYNTHETIC coverage: it was once
proved against the live chunk1 run, and running that run is what falsified it.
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


def test_the_checker_DISCRIMINATES_across_all_three_coverage_states(tmp_path):
    """The non-vacuity control: a checker that refused everything would pass the test above.

    ANCHORED TO SYNTHETIC COVERAGE ON PURPOSE. The first version asserted that the LIVE chunk1
    kernel came back WARN_PARTIAL_OVERLAP against the LIVE wiki -- true when written on 2026-12-25
    and false by 2026-12-27, because RUNNING that kernel is exactly what made its cells covered.
    A non-vacuity control anchored to a live artifact is consumed by the work succeeding, so it is
    guaranteed to expire the moment it does its job. The asymmetry is the mechanism: "already
    measured" is MONOTONE and stays true, while "still novel" is not. Arm labels are DERIVED from
    the kernel here, never hard-coded, so repurposing it again cannot break this either.
    """
    m = _rl()
    k = str(_ROOT / "scripts" / "kaggle" / "glm_cds_scoreonly_chunk1_kernel.py")
    cells = sorted(m.intended_cells(m.kernel_defaults(k))[0])
    assert len(cells) > 2, cells                     # a STRICT subset branch needs room to exist
    empty_ledger = str(tmp_path / "absent.json")     # load_ledger returns an empty one for this

    def _wiki(covered):
        d = tmp_path / ("wiki_%d" % len(covered))
        d.mkdir()
        grid = {"%s|%s|%d" % c: {"model": 1.0} for c in covered}
        (d / "g.json").write_text(json.dumps({"grid": grid}), encoding="utf-8")
        return str(d)

    none = m.check(k, wiki=_wiki([]), ledger_path=empty_ledger)
    assert none["verdict"] == "OK_NO_OVERLAP_FOUND", none
    assert (none["n_covered"], none["n_novel"]) == (0, len(cells))

    part = m.check(k, wiki=_wiki(cells[:1]), ledger_path=empty_ledger)
    assert part["verdict"] == "WARN_PARTIAL_OVERLAP", part
    assert (part["n_covered"], part["n_novel"]) == (1, len(cells) - 1)
    assert m.EXIT[part["verdict"]] == 1

    full = m.check(k, wiki=_wiki(cells), ledger_path=empty_ledger)
    assert full["verdict"] == "REFUSE_ALREADY_MEASURED", full
    assert (full["n_covered"], full["n_novel"]) == (len(cells), 0)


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

def test_defaults_are_read_from_the_kernel_rather_than_supplied(tmp_path):
    """The config checked must be the config that will be pushed, so it is read from the file.

    The exact-value proof sits on a FIXTURE kernel. The first version pinned the live chunk1
    kernel's own SCORE_ADAPTERS string, which commit ff45c580 legitimately changed when that
    kernel was repurposed for the final duration point -- so the test had become a change-detector
    for a file that is MEANT to change. Pinning a live file's contents tests the file, not the
    reader. These values cannot be guessed, so matching them still proves the file was read.
    """
    m = _rl()
    f = tmp_path / "fixture_kernel.py"
    f.write_text(
        'import os\n'
        'SCORE_ADAPTERS = os.environ.get("SCORE_ADAPTERS", "aX:11:deadbeef,bY:22:cafef00d")\n'
        'SEED_LIST = os.environ.get("SEED_LIST", "7,11")\n'
        'SET_LIST = os.environ.get("SET_LIST", "cds")\n'
        'RECONCILE = os.environ.get("RECONCILE", "aX:11:0.1:0.2:0.3")\n',
        encoding="utf-8")
    d = m.kernel_defaults(str(f))
    assert d["SCORE_ADAPTERS"] == "aX:11:deadbeef,bY:22:cafef00d"
    assert d["RECONCILE"] == "aX:11:0.1:0.2:0.3"
    cells, _ = m.intended_cells(d)
    assert cells == {("aX", "cds", 7), ("aX", "cds", 11),
                     ("bY", "cds", 7), ("bY", "cds", 11)}, cells


def test_the_live_scoring_kernel_still_parses_to_a_well_formed_cell_set():
    """Decay-proof invariants on the REAL file: it parses, every adapter is a triple, and the cell
    count is exactly arms x sets x seeds. No literal copied out of the kernel appears here -- a
    copied literal is what made the previous version fail on a legitimate edit.
    """
    m = _rl()
    k = str(_ROOT / "scripts" / "kaggle" / "glm_cds_scoreonly_chunk1_kernel.py")
    d = m.kernel_defaults(k)
    arms = [x.strip() for x in str(d["SCORE_ADAPTERS"]).split(",") if x.strip()]
    assert arms, d
    for a in arms:
        assert len(a.split(":")) == 3, a
    seeds = [x for x in str(d["SEED_LIST"]).split(",") if x.strip()]
    sets_ = [x for x in str(d["SET_LIST"]).split(",") if x.strip()]
    cells, _ = m.intended_cells(d)
    assert len(cells) == len(arms) * len(sets_) * len(seeds), (len(cells), arms, sets_, seeds)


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
