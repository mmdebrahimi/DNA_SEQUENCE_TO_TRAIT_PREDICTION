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


def _wrapped(tmp_path, arms, seeds, name="grid.json"):
    """A grid file in the PRODUCER's shape: cells under 'grid', arms declared at top level.

    load_grid() is obj.get("grid", obj) -- it UNWRAPS and discards 'arms' -- so the arm-drop guard
    re-reads the raw file. A test that passed only the inner dict could never exercise it.
    """
    cells = _grid({a: seeds for a in arms}, {a: 9.4 for a in arms})
    p = tmp_path / name
    p.write_text(json.dumps({"record": "cds-duration-grid", "arms": list(arms),
                             "n_cells": len(cells), "grid": cells}), encoding="utf-8")
    return p


def test_a_grid_carrying_a_FOURTH_curve_arm_refuses_rather_than_dropping_it_silently(tmp_path):
    """The failure this exists to stop is SILENT: main() iterating a hardcoded three-arm dict
    would emit a three-point curve from a four-point grid and say nothing."""
    p = _wrapped(tmp_path, ["l1_6792", "l2_61198", "l3_88287", "l4_118840"], [23, 29])
    with pytest.raises(SystemExit) as e:
        ecl.main([str(p), "--seeds=23,29"])
    msg = str(e.value)
    assert "l4_118840" in msg and "silently DROP" in msg
    # and it must say WHY a fourth point is not a config bump
    assert "--l1/--l2/--l3" in msg and "optional" in msg


def test_a_three_arm_grid_is_NOT_refused_so_the_guard_is_not_vacuous(tmp_path, capsys):
    p = _wrapped(tmp_path, ["l1_6792", "l2_61198", "l3_88287"], [23, 29])
    assert ecl.main([str(p), "--seeds=23,29"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert sorted(out["levels"]) == ["l1_6792", "l2_61198", "l3_88287"]
    assert out["curve_arms_declared_explicitly"] is False
    # the inversion regression: this field once listed every arm that was USED
    assert out["curve_arms_excluded_by_declaration"] is None


def test_an_EXPLICIT_triple_may_exclude_an_arm_but_the_exclusion_is_RECORDED(tmp_path, capsys):
    """--arms is the declared-choice escape hatch; refusing its own exclusion made it unusable."""
    p = _wrapped(tmp_path, ["l1_6792", "l2_61198", "l3_88287", "l4_118840"], [23, 29])
    assert ecl.main([str(p), "--arms=l2_61198,l3_88287,l4_118840", "--seeds=23,29"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert sorted(out["levels"]) == ["l2_61198", "l3_88287", "l4_118840"]
    assert out["curve_arms_declared_explicitly"] is True
    assert out["curve_arms_excluded_by_declaration"] == ["l1_6792"]
    # steps are parsed from the LABEL, never a hand-kept table
    assert out["levels"]["l4_118840"]["steps"] == 118840


def test_a_label_that_is_not_a_curve_arm_is_refused_rather_than_coerced():
    with pytest.raises(SystemExit) as e:
        ecl.arms_from_labels(["l2_61198", "base_arm"])
    assert "base_arm" in str(e.value)


def test_a_grid_with_NO_arms_field_still_works_so_older_artifacts_are_not_broken(tmp_path):
    cells = _grid({a: [23] for a in ecl.CURVE_ARMS}, {a: 9.4 for a in ecl.CURVE_ARMS})
    p = tmp_path / "old.json"
    p.write_text(json.dumps({"grid": cells}), encoding="utf-8")
    assert ecl.refuse_if_grid_declares_a_curve_arm_we_would_DROP(str(p), ecl.CURVE_ARMS) is None
