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


_PERSIST = ("save_pretrained", "merge_and_unload")


def test_the_probe_trains_nothing_and_saves_no_adapter():
    """Rewritten 2026-12-12 to read the AST rather than grep the source text.

    The substring form was RIGHT about the invariant and WRONG about where to check it, and it cost
    two rounds to see that. Removing the two methods from this template left a comment explaining
    their absence -- which NAMED them, so the grep stayed red and the explanation re-broke the thing
    it explained. The reflex that follows is to keep rephrasing until the grep goes quiet, and that
    is precisely the reflex this repo already has on record twice over: prose about a forbidden
    token is still an occurrence of it, so a source-text search cannot distinguish "this file can
    persist an adapter" from "this file discusses not persisting one".

    The invariant that actually matters is behavioural: nothing here DEFINES either method and
    nothing CALLS either one. Both are structural facts, so they are asserted against the parse
    tree, where a comment cannot reach them.
    """
    import ast as _a
    tree = _a.parse(PROBE.read_text(encoding="utf-8"))

    defined = [n.name for n in _a.walk(tree)
               if isinstance(n, (_a.FunctionDef, _a.AsyncFunctionDef)) and n.name in _PERSIST]
    assert not defined, (
        "the sizing probe defines %r -- it trains nothing and must not be able to persist an "
        "adapter at all" % (defined,))

    called = sorted({
        n.func.attr if isinstance(n.func, _a.Attribute) else n.func.id
        for n in _a.walk(tree)
        if isinstance(n, _a.Call)
        and ((isinstance(n.func, _a.Attribute) and n.func.attr in _PERSIST)
             or (isinstance(n.func, _a.Name) and n.func.id in _PERSIST))
    })
    assert not called, "the sizing probe calls %r" % (called,)

    assert "TRAINS NOTHING AND SAVES NO ADAPTER" in PROBE.read_text(encoding="utf-8")


def test_the_no_adapter_check_reads_structure_and_not_prose():
    """Two directions, because the point is that the two differ.

    A comment naming the methods must NOT fail the check (that is the regression this rewrite
    fixes), and a real definition or call MUST fail it (that is the invariant it still has to
    enforce). A check that only satisfies one of those is either theatre or a tripwire.
    """
    import ast as _a

    prose_only = _a.parse(
        '"""A docstring mentioning save_pretrained and merge_and_unload."""\n'
        "# save_pretrained, merge_and_unload\n"
        "X = 1\n")
    assert not [n for n in _a.walk(prose_only)
                if isinstance(n, _a.FunctionDef) and n.name in _PERSIST]
    assert not [n for n in _a.walk(prose_only) if isinstance(n, _a.Call)]

    real = _a.parse("class M:\n    def save_pretrained(self, p):\n        pass\n"
                    "m = M()\nm.save_pretrained('/tmp/x')\n")
    assert [n.name for n in _a.walk(real)
            if isinstance(n, _a.FunctionDef) and n.name in _PERSIST] == ["save_pretrained"]
    assert [n.func.attr for n in _a.walk(real)
            if isinstance(n, _a.Call) and isinstance(n.func, _a.Attribute)
            and n.func.attr in _PERSIST] == ["save_pretrained"]
