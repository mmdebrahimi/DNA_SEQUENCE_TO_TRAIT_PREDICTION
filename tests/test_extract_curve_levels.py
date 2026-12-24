"""Pin the curve-level extractor. It is the only link between the raw grid and the verdict."""
import importlib.util
import json
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "extract_curve_levels", _ROOT / "scripts" / "kaggle" / "extract_curve_levels.py")
ecl = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(ecl)


def _grid(seeds_by_arm, model_by_arm, null=10.0, ceiling=5.0):
    g = {}
    for arm, seeds in seeds_by_arm.items():
        for s in seeds:
            g["%s|cds|%d" % (arm, s)] = {"codon": {"model": model_by_arm[arm],
                                                   "null": null, "ceiling": ceiling}}
    return g


def test_it_uses_the_graders_own_percent_closed_not_a_second_copy():
    """The levels must come from the SAME code that produced the published 5.8291 / 10.3364."""
    assert ecl._G.percent_closed({"null": 10.0, "model": 9.4, "ceiling": 5.0}) == pytest.approx(12.0)
    assert ecl.levels(
        _grid({"l1_6792": [23], "l2_61198": [23], "l3_88287": [23]},
              {"l1_6792": 9.4, "l2_61198": 8.9, "l3_88287": 8.6}),
        ecl.CURVE_ARMS)["l1_6792"]["mean_percent_closed"] == pytest.approx(12.0)


def test_levels_come_back_ordered_by_step_count_with_their_seed_counts():
    out = ecl.levels(_grid({"l1_6792": [23, 29], "l2_61198": [23, 29], "l3_88287": [23, 29]},
                           {"l1_6792": 9.4, "l2_61198": 8.9, "l3_88287": 8.6}), ecl.CURVE_ARMS)
    assert [v["steps"] for v in out.values()] == [6792, 61198, 88287]
    assert {v["n_seeds"] for v in out.values()} == {2}


def test_a_DIFFERENT_SEED_SET_is_refused_even_at_an_equal_count():
    """Equal counts are not enough -- two arms can hold the same NUMBER of different seeds.

    percent_closed is per-seed against that seed's own chain and ceiling, so unequal seed SETS make
    the levels incomparable and the curve would measure the seeds.
    """
    g = _grid({"l1_6792": [23, 29], "l2_61198": [23, 37], "l3_88287": [23, 29]},
              {"l1_6792": 9.4, "l2_61198": 8.9, "l3_88287": 8.6})
    with pytest.raises(SystemExit) as exc:
        ecl.levels(g, ecl.CURVE_ARMS)
    msg = str(exc.value)
    assert "DIFFERENT seed set" in msg
    assert "37" in msg          # names the symmetric difference, not just "mismatch"


def test_a_missing_arm_refuses_rather_than_grading_two_points_as_three():
    g = _grid({"l1_6792": [23], "l3_88287": [23]}, {"l1_6792": 9.4, "l3_88287": 8.6})
    with pytest.raises(SystemExit):
        ecl.levels(g, ecl.CURVE_ARMS)


def test_the_emitted_next_command_is_runnable_and_carries_the_seed_count(tmp_path):
    p = tmp_path / "grid.json"
    p.write_text(json.dumps({"grid": _grid(
        {"l1_6792": [23], "l2_61198": [23], "l3_88287": [23]},
        {"l1_6792": 9.4, "l2_61198": 8.9, "l3_88287": 8.6})}), encoding="utf-8")
    import contextlib
    import io as _io
    buf = _io.StringIO()
    with contextlib.redirect_stdout(buf):
        assert ecl.main([str(p)]) == 0
    cmd = json.loads(buf.getvalue())["next_command"]
    for token in ("duration_curve_verdict.py", "--l1=", "--l2=", "--l3=", "--n-seeds=1"):
        assert token in cmd, token
