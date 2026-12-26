"""Tests for scripts/merge_score_grids.py.

Every fixture here is SYNTHETIC. No real base-arm cell value is read, written or asserted on
anywhere in this file -- the n=45 base values are ungraded and no reporting spec is frozen, so
a test that embedded one would be reading the result before the bar exists. The one real file
touched is the probe-a grid, and only its MARKER KEY is read (not a single cell value), to
prove the marker refusal fires against the real artifact rather than a fixture that merely
looks like it.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "merge_score_grids", Path(__file__).resolve().parents[1] / "scripts" / "merge_score_grids.py")
msg = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(msg)

REAL_MARKED_GRID = (Path(__file__).resolve().parents[1]
                    / "wiki" / "glm_cds_base_probe_a_grid_2026-12-19.json")


def _cell(model: float) -> dict:
    """A structurally valid cell. Values are invented and mean nothing."""
    return {"kmer": {"null": 0.9, "ceiling": 0.5, "ceiling_values": [0.5] * 5,
                     "uniform": 0.99, "model": model}}


def _grid(path: Path, arm: str, seeds, marker: str | None = None) -> str:
    doc = {"record": "synthetic", "grid": {f"{arm}|cds|{s}": _cell(0.9) for s in seeds}}
    if marker:
        doc[marker] = "synthetic marker"
    path.write_text(json.dumps(doc), encoding="utf-8")
    return str(path)


# ---------------------------------------------------------------- the refusals

def test_refuses_a_marked_grid_reading_the_marker_from_the_real_file():
    """The real probe-a grid forbids merge. Read its marker key; assert no cell value."""
    doc = json.loads(REAL_MARKED_GRID.read_text(encoding="utf-8"))
    marks = msg.marker_keys(doc)
    assert marks == ["EVERY_CELL_IN_THIS_GRID_IS_A_CPU_ARTIFACT_DO_NOT_MERGE"], marks
    with pytest.raises(SystemExit) as e:
        msg.load_grid_file(str(REAL_MARKED_GRID))
    assert "DO_NOT_MERGE" in str(e.value)


def test_marker_detection_is_substring_based_not_an_exact_name_list(tmp_path):
    """A future grid may name its marker differently; the check must not be a hardcoded list."""
    p = _grid(tmp_path / "m.json", "base", [23], marker="THIS_IS_A_DRAFT_DO_NOT_MERGE_YET")
    with pytest.raises(SystemExit) as e:
        msg.load_grid_file(p)
    assert "THIS_IS_A_DRAFT_DO_NOT_MERGE_YET" in str(e.value)


@pytest.mark.parametrize("pattern", ["wiki/*.json", "wiki/grid_?.json", "wiki/[ab].json"])
def test_refuses_a_glob(pattern):
    with pytest.raises(SystemExit) as e:
        msg.load_grid_file(pattern)
    assert "glob" in str(e.value)


def test_refuses_conflicting_shared_key(tmp_path):
    a = tmp_path / "a.json"
    b = tmp_path / "b.json"
    a.write_text(json.dumps({"grid": {"base|cds|23": _cell(0.11)}}), encoding="utf-8")
    b.write_text(json.dumps({"grid": {"base|cds|23": _cell(0.99)}}), encoding="utf-8")
    with pytest.raises(SystemExit) as e:
        msg.merge([str(a), str(b)], set(), None, None)
    assert "DIFFERENT values" in str(e.value)


def test_identical_shared_key_is_not_a_conflict(tmp_path):
    a = tmp_path / "a.json"
    b = tmp_path / "b.json"
    same = {"grid": {"base|cds|23": _cell(0.5)}}
    a.write_text(json.dumps(same), encoding="utf-8")
    b.write_text(json.dumps(same), encoding="utf-8")
    out = msg.merge([str(a), str(b)], set(), None, None)
    assert out["n_cells"] == 1


def test_refuses_seed_set_mismatch_and_NAMES_the_missing_seeds(tmp_path):
    """A count is not a diagnosis: the refusal must say WHICH seeds differ."""
    a = _grid(tmp_path / "a.json", "base", [23, 29, 31])
    b = _grid(tmp_path / "b.json", "l3_88287", [23, 29])
    with pytest.raises(SystemExit) as e:
        msg.merge([a, b], set(), None, ("base", "l3_88287"))
    text = str(e.value)
    assert "31" in text and "Only in base" in text


def test_refuses_drop_seed_without_reason_BEFORE_opening_any_file(tmp_path):
    """The guard must sit before the data work, or a later failure pre-empts it."""
    with pytest.raises(SystemExit) as e:
        msg.merge(["definitely/missing/one.json", "definitely/missing/two.json"],
                  {11}, None, None)
    assert "--drop-reason" in str(e.value)  # not 'no such grid file'


def test_refuses_a_file_with_no_grid_key(tmp_path):
    p = tmp_path / "x.json"
    p.write_text(json.dumps({"record": "not a grid"}), encoding="utf-8")
    with pytest.raises(SystemExit) as e:
        msg.load_grid_file(str(p))
    assert "not a score grid" in str(e.value)


@pytest.mark.parametrize("bad", ["base|cds", "base|cds|x|1", "base|cds|notanint"])
def test_refuses_a_malformed_grid_key(bad):
    with pytest.raises(SystemExit):
        msg.parse_key(bad)


# ---------------------------------------------------------------- the happy path

def test_merges_two_arms_and_records_provenance(tmp_path):
    a = _grid(tmp_path / "a.json", "base", [23, 29, 31])
    b = _grid(tmp_path / "b.json", "l3_88287", [23, 29, 31])
    out = msg.merge([a, b], set(), None, ("base", "l3_88287"))
    assert out["arms"] == ["base", "l3_88287"]
    assert out["n_cells"] == 6
    inputs = out["merge_provenance"]["inputs"]
    assert len(inputs) == 2
    for rec in inputs:
        assert len(rec["sha256"]) == 64
        assert rec["n_cells_taken"] == 3


def test_declared_seed_drop_is_applied_and_logged(tmp_path):
    """l3 covers the reconcile seed and a base run does not; the drop is declared, not inferred."""
    a = _grid(tmp_path / "a.json", "base", [23, 29])
    b = _grid(tmp_path / "b.json", "l3_88287", [11, 23, 29])
    out = msg.merge([a, b], {11}, "seed 11 is the published reconcile pin", ("base", "l3_88287"))
    assert msg.seeds_for(out["grid"], "l3_88287") == {23, 29}
    assert out["merge_provenance"]["dropped_seeds"] == [11]
    assert "reconcile pin" in out["merge_provenance"]["drop_reason"]


def test_merge_carries_values_through_unchanged(tmp_path):
    a = tmp_path / "a.json"
    b = _grid(tmp_path / "b.json", "l3_88287", [23])
    original = _cell(0.1234)
    a.write_text(json.dumps({"grid": {"base|cds|23": original}}), encoding="utf-8")
    out = msg.merge([str(a), b], set(), None, None)
    assert out["grid"]["base|cds|23"] == original


def test_output_states_it_is_not_a_grade(tmp_path):
    a = _grid(tmp_path / "a.json", "base", [23])
    b = _grid(tmp_path / "b.json", "l3_88287", [23])
    out = msg.merge([a, b], set(), None, None)
    assert "Not a grade" in out["merge_provenance"]["WHAT_THIS_IS_NOT"]
