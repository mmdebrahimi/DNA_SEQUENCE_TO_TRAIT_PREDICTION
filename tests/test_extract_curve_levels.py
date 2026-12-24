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


def test_the_kernel_SUMMARY_is_refused_by_naming_the_converter_to_run(tmp_path):
    """Handing this the summary is the natural mistake; the refusal must say what to run.

    `cds_cond_results.json` is a whole-STATE dump whose `arms` is a LIST, and it DROPS
    control_self_natural_vs_natural_max -- percent_closed's denominator -- so it cannot be graded by
    any parser. The old message ("grid holds no cell for arm 'l1_6792'") was true and useless.
    """
    p = tmp_path / "cds_cond_results.json"
    p.write_text(json.dumps({
        "arms": [{"arm": "l1_6792", "natural_set": "cds", "seed": 23,
                  "result": {"model": {"codon": 9.4}, "null": {"codon": 10.0}}}],
        "scoring_cell_minutes": {"median": 4.33},
    }), encoding="utf-8")
    with pytest.raises(SystemExit) as exc:
        ecl.main([str(p)])
    msg = str(exc.value)
    assert "kernel summary" in msg
    assert "build_cds_grid_from_arms.py" in msg          # names the OWNER to run
    assert "control_self_natural_vs_natural_max" in msg  # says WHY it cannot be rescued


def test_a_real_built_grid_is_NOT_refused(tmp_path):
    """Non-vacuity: the guard must pass a genuine grid, or it would block the real pipeline."""
    p = tmp_path / "grid.json"
    p.write_text(json.dumps({"grid": _grid(
        {"l1_6792": [23], "l2_61198": [23], "l3_88287": [23]},
        {"l1_6792": 9.4, "l2_61198": 8.9, "l3_88287": 8.6})}), encoding="utf-8")
    ecl.refuse_if_not_a_grid(ecl._G.load_grid(str(p)), str(p))   # must not raise


def test_a_VACUOUS_reconcile_is_refused_not_read_as_a_pass():
    """all_reproduced=None means cells were declared and NONE compared -- absence of evidence.

    A truthiness test reads null as "not True"; an `is not False` test reads it as fine. Both are
    wrong, and the second is how an unverified instrument gets graded.
    """
    with pytest.raises(SystemExit) as exc:
        ecl.refuse_unless_instrument_verified(
            {"status": "COMPLETE",
             "reconcile": {"all_reproduced": None, "cells": [],
                           "VACUOUS": "3 cell(s) were declared and NONE was compared"}}, "s.json")
    msg = str(exc.value)
    assert "VACUOUS" in msg
    assert "NONE was compared" in msg


def test_a_missing_reconcile_block_is_refused():
    with pytest.raises(SystemExit) as exc:
        ecl.refuse_unless_instrument_verified({"status": "COMPLETE"}, "s.json")
    assert "no `reconcile` block" in str(exc.value)


def test_a_failed_reconcile_is_refused_and_names_the_non_fix():
    with pytest.raises(SystemExit) as exc:
        ecl.refuse_unless_instrument_verified(
            {"status": "COMPLETE", "reconcile": {"all_reproduced": False, "cells": [{}]}}, "s.json")
    assert "Widening the tolerance is not the fix" in str(exc.value)


def test_a_reproduced_reconcile_PASSES_and_reports_how_many_cells_it_compared():
    """Non-vacuity: the guard must let a genuine pass through, with its denominator."""
    out = ecl.refuse_unless_instrument_verified(
        {"status": "COMPLETE",
         "reconcile": {"all_reproduced": True, "tolerance": 1e-9,
                       "cells": [{"ok": True}, {"ok": True}, {"ok": True}]}}, "s.json")
    assert out["all_reproduced"] is True
    assert out["n_cells_compared"] == 3        # a pass over zero cells would be the vacuous case


def test_an_explicit_seed_restriction_DROPS_non_curve_cells_but_never_invents_coverage():
    """The grid legitimately holds reconcile cells that are not curve points.

    Restricting must drop them; it must NOT paper over a genuinely missing curve cell, which a
    silent intersection would do.
    """
    g = _grid({"l1_6792": [11, 23, 29], "l2_61198": [23, 29], "l3_88287": [11, 23, 29]},
              {"l1_6792": 9.4, "l2_61198": 8.9, "l3_88287": 8.6})
    with pytest.raises(SystemExit):                       # unrestricted: sets differ -> refuse
        ecl.levels(g, ecl.CURVE_ARMS)
    out = ecl.levels(g, ecl.CURVE_ARMS, restrict_to={23, 29})   # restricted: comparable
    assert {v["n_seeds"] for v in out.values()} == {2}
    with pytest.raises(SystemExit) as exc:                # asking for a seed no arm scored -> refuse
        ecl.levels(g, ecl.CURVE_ARMS, restrict_to={23, 29, 9999})
    assert "missing requested seed" in str(exc.value)
    assert "never INVENT coverage" in str(exc.value)
