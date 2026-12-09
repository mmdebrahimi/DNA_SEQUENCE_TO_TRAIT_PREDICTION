"""The sizing probe's arithmetic, checked offline against a point that was actually measured.

A projection that cannot reproduce a KNOWN measurement is not a projection. The comparator run
recorded sec_per_step 1.709 over total_steps 88317 and projected 2515.9 min; the probe refuses to
report any unknown grid cell until it can re-derive that number, and these tests pin both the
constants and the refusal.
"""
from __future__ import annotations

import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PROBE = ROOT / "scripts" / "kaggle" / "cds_sizing_probe_template.py"


def _consts(path):
    out = {}
    for node in ast.parse(path.read_text(encoding="utf-8")).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            try:
                out[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                pass
    return out


def test_the_anchor_constants_are_the_measured_ones():
    c = _consts(PROBE)
    assert c["ANCHOR_SEC_PER_STEP"] == 1.709
    assert c["ANCHOR_TOTAL_STEPS"] == 88317
    assert c["ANCHOR_PROJECTED_MIN"] == 2515.9


def test_the_projection_reproduces_the_comparators_own_measured_wallclock():
    c = _consts(PROBE)
    got = c["ANCHOR_TOTAL_STEPS"] * c["ANCHOR_SEC_PER_STEP"] / 60.0
    assert abs(got - c["ANCHOR_PROJECTED_MIN"]) < 0.5, (got, c["ANCHOR_PROJECTED_MIN"])


def test_the_calibration_is_not_vacuous():
    """A wrong per-step time must fail the same tolerance the probe uses."""
    c = _consts(PROBE)
    wrong = c["ANCHOR_TOTAL_STEPS"] * (c["ANCHOR_SEC_PER_STEP"] * 1.05) / 60.0
    assert abs(wrong - c["ANCHOR_PROJECTED_MIN"]) >= 0.5


def test_the_full_run_really_does_exceed_the_kaggle_cap():
    """The premise that makes Arm B need a chain at all."""
    c = _consts(PROBE)
    assert c["ANCHOR_PROJECTED_MIN"] / 60.0 > 9.0


def test_the_grid_covers_both_levers_and_more_than_one_point_each():
    c = _consts(PROBE)
    assert c["GRID_BATCH"] == [2, 4, 8] and 2 in c["GRID_BATCH"], "must include the comparator's bs=2"
    assert set(c["GRID_PADDING"]) == {"max_length", "longest"}
    assert len(c["GRID_BATCH"]) > 1 and len(c["GRID_PADDING"]) > 1


def test_the_probe_keeps_the_comparator_max_seq_so_the_question_is_answerable():
    c = _consts(PROBE)
    assert c["MAX_SEQ"] == 512, "the probe measures whether 512 fits a 600 bp pair; it must not pre-raise it"
    assert c["CONTEXT"] + c["LENGTH"] == 600


def test_an_oom_cell_is_reported_not_retried_smaller():
    """Pinned as source text: a silent fallback would make the sizing table a fiction."""
    src = PROBE.read_text(encoding="utf-8")
    assert '"OOM" if "out of memory"' in src
    assert "never silently retried" in src


def test_the_probe_trains_nothing_and_saves_no_adapter():
    src = PROBE.read_text(encoding="utf-8")
    assert "merge_and_unload" not in src and "save_pretrained" not in src
    assert "TRAINS NOTHING AND SAVES NO ADAPTER" in src
