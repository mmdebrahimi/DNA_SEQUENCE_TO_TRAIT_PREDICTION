"""The score-only power repair: the pure parsers, the step-aware resolver, and the reconcile gate.

WHY THESE ARE WORTH PINNING. The score-only mode exists because the Arm B duration contrast came
back INDETERMINATE_UNDERPOWERED at five scoring seeds, and the repair is more seeds on the SAME two
saved adapters. Every guard here protects one way that can be quietly wrong:

  * both mounted checkpoints record arm `cond`, so selecting by arm alone leaves two and the
    pre-existing refusal fires -- the STEP is what tells them apart
  * a step is a recorded integer, so the DIGEST is what proves the weights belong to that step
  * the default path must stay byte-equivalent to Arm A, because the chain's whole safety argument
    (bar AMENDMENT_7) is a code-identity gate on the defaults

The local stub dry-run cannot reach the real adapter reload, so these tests plus the on-Kaggle
reconcile gate are the only cover it gets.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pathlib
import pytest

_ROOT = Path(__file__).resolve().parents[1]
_TEMPLATE = _ROOT / "scripts" / "kaggle" / "cds_cond_kernel_template.py"


def _template():
    """Import the TEMPLATE, not an emitted kernel: the template is the single source and an emitted
    kernel would also drag its payload. The module-level code runs, which is itself part of the
    test -- the knob block must resolve without an environment."""
    spec = importlib.util.spec_from_file_location("_cds_tmpl", _TEMPLATE)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_cds_tmpl"] = mod
    spec.loader.exec_module(mod)
    return mod


# ---- the default path is Arm A's, which is the chain's whole safety argument -------------------

def test_the_defaults_are_arm_as_values_so_the_code_identity_gate_still_holds():
    m = _template()
    assert m.SCORE_ONLY is False
    assert m.SCORE_ADAPTERS == ""
    assert m.RECONCILE == ""
    assert m.SEEDS == [7, 11, 13, 17, 19]
    assert m.SCORE_SETS == ("cds", "cds_frameshift1")


def test_an_empty_or_duplicated_seed_list_is_refused():
    """A duplicated seed scores the SAME deterministic cell twice. Because scoring is
    bit-deterministic given the seed, that is not a second draw -- it is the first one counted
    again, and it would inflate n against the bar's own t-test."""
    import os
    m = _template()
    for bad in ("", "7,7,11", "11,11"):
        os.environ["CDS_SEEDS"] = bad
        try:
            with pytest.raises(SystemExit):
                _template()
        finally:
            os.environ.pop("CDS_SEEDS", None)


# ---- parse_score_adapters ----------------------------------------------------------------------

def test_parse_score_adapters_accepts_the_shipped_recipe():
    m = _template()
    got = m.parse_score_adapters(
        "l1_6792:6792:5ff26561b3a78e09,l3_88287:88287:0b8abe1b68981ad2")
    assert got == [
        {"label": "l1_6792", "expected_step": 6792, "digest": "5ff26561b3a78e09"},
        {"label": "l3_88287", "expected_step": 88287, "digest": "0b8abe1b68981ad2"},
    ]


@pytest.mark.parametrize("spec", [
    "",                                   # nothing to score at all
    "l1:6792",                            # no digest -- a step alone does not identify weights
    "l1:6792:5ff2",                       # digest too short to discriminate
    "l1:6792:zzzzzzzz",                   # not hex
    "l1:0:5ff26561b3a78e09",              # non-positive step
    ":6792:5ff26561b3a78e09",             # empty label
    "l1:6792:5ff26561b3a78e09,l1:88287:0b8abe1b68981ad2",   # duplicate LABEL
    "l1:6792:5ff26561b3a78e09,l2:6792:0b8abe1b68981ad2",    # duplicate STEP
    "l1:6792:5ff26561b3a78e09,l2:88287:5ff26561b3a78e09",  # duplicate DIGEST (added 2026-12-24)
])
def test_parse_score_adapters_refuses_rather_than_dropping(spec):
    """Every one of these REFUSES. A silently dropped adapter would score fewer arms than the run's
    own plan names and report the shortfall nowhere -- and a duplicate step makes the step-based
    selection ambiguous, which is the one thing it exists to resolve."""
    m = _template()
    with pytest.raises(SystemExit):
        m.parse_score_adapters(spec)


# ---- parse_reconcile -----------------------------------------------------------------------

def test_parse_reconcile_accepts_the_shipped_pins_and_refuses_a_short_entry():
    m = _template()
    got = m.parse_reconcile(
        "l1_6792:11:0.98030:0.99770:0.62260,l3_88287:11:0.92400:0.99770:0.62260")
    assert got[0] == {"label": "l1_6792", "seed": 11, "model": 0.98030,
                      "null": 0.99770, "ceiling": 0.62260}
    assert got[1]["model"] == 0.92400
    assert m.parse_reconcile("") == []
    with pytest.raises(SystemExit):
        m.parse_reconcile("l1_6792:11:0.98030")
    with pytest.raises(SystemExit):
        m.parse_reconcile("l1_6792:x:0.98030:0.99770:0.62260")


def test_the_reconcile_pins_match_the_committed_grids_rather_than_this_file():
    """The gate is only meaningful if its pinned numbers ARE the published ones. Comparing against a
    hand-typed literal here would let a typo define the expectation, so they are re-read from the
    committed grids -- the same files scripts/grade_cds_cond_arm_b.py grades from."""
    import json
    m = _template()
    grids = {
        "l1_6792": _ROOT / "wiki" / "glm_cds_chain_link1_grid_2026-12-14.json",
        "l3_88287": _ROOT / "wiki" / "glm_cds_cond_l3_raw_grid_2026-12-15.json",
    }
    builder = _ROOT / "scripts" / "kaggle" / "build_glm_cds_capacity_kernel.py"
    import ast
    tree = ast.parse(builder.read_text(encoding="utf-8"))
    recipes = next(ast.literal_eval(n.value) for n in tree.body
                   if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "LINK_RECIPES")
    for block in ("scoreonly-a", "scoreonly-b"):
        for pin in m.parse_reconcile(recipes[block]["CDS_RECONCILE"]):
            g = json.loads(grids[pin["label"]].read_text(encoding="utf-8"))
            cell = g.get("grid", g)["finetuned|cds|%d" % pin["seed"]][m.PRIMARY_MODE]
            for field in ("model", "null", "ceiling"):
                assert abs(cell[field] - pin[field]) <= 1e-9, (block, pin["label"], field)


def test_the_pinned_digests_are_the_ones_the_two_runs_actually_recorded():
    """6792 -> 5ff26561b3a78e09 is from glm-cds-chain-l1's own `chain_checkpoint_written` note and
    88287 -> 0b8abe1b68981ad2 from glm-cds-chain-l3's committed result artifact. A wrong digest here
    would refuse a CORRECT adapter, which is the safe direction but still a burned session."""
    import ast
    import json
    m = _template()
    tree = ast.parse((_ROOT / "scripts" / "kaggle"
                      / "build_glm_cds_capacity_kernel.py").read_text(encoding="utf-8"))
    recipes = next(ast.literal_eval(n.value) for n in tree.body
                   if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "LINK_RECIPES")
    specs = m.parse_score_adapters(recipes["scoreonly-a"]["CDS_SCORE_ADAPTERS"])
    by_step = {s["expected_step"]: s["digest"] for s in specs}
    assert by_step[6792] == "5ff26561b3a78e09"
    l3 = json.loads((_ROOT / "wiki" / "glm_cds_chain_l3_result_2026-12-15.json")
                    .read_text(encoding="utf-8"))
    recorded = [s for s in l3["steps"]
                if s.get("step") == "chain_checkpoint_written" and s.get("arm") == "cond"]
    assert len(recorded) == 1, "l3 should have written exactly one cond checkpoint"
    assert recorded[0]["at_step"] == 88287
    assert by_step[88287] == recorded[0]["trainable_digest"]


# ---- cell_from_arm_file --------------------------------------------------------------------

def _raw(mode="codon", model_cand="hf:glm_cds_merged", model=0.9803, null=0.9977, ceil=0.6226):
    return {"results": [
        {"feature_mode": mode, "candidate": model_cand,
         "distinguishability_auroc_LOWER_IS_BETTER": model,
         "control_self_natural_vs_natural_max": ceil},
        {"feature_mode": mode, "candidate": "markov-k3",
         "distinguishability_auroc_LOWER_IS_BETTER": null,
         "control_self_natural_vs_natural_max": ceil},
        {"feature_mode": mode, "candidate": "uniform",
         "distinguishability_auroc_LOWER_IS_BETTER": 0.99,
         "control_self_natural_vs_natural_max": ceil},
    ]}


def test_cell_from_arm_file_identifies_the_model_candidate_by_exclusion():
    m = _template()
    assert m.cell_from_arm_file(_raw(), "codon") == {
        "model": 0.9803, "null": 0.9977, "ceiling": 0.6226}


def test_cell_from_arm_file_refuses_zero_or_two_model_candidates():
    """Identification is BY EXCLUSION because the model candidate's name carries the checkpoint
    path. Guessing would compare the Markov null against a pinned model number and send the
    reconcile diagnosis to the adapter instead of to the parse."""
    m = _template()
    d = _raw()
    d["results"].append({"feature_mode": "codon", "candidate": "hf:another",
                         "distinguishability_auroc_LOWER_IS_BETTER": 0.5,
                         "control_self_natural_vs_natural_max": 0.6226})
    with pytest.raises(SystemExit):
        m.cell_from_arm_file(d, "codon")
    with pytest.raises(SystemExit):
        m.cell_from_arm_file(_raw(), "a_mode_that_is_not_present")


def test_cell_from_arm_file_refuses_a_missing_ceiling():
    """The ceiling is percent-closed's DENOMINATOR, so a missing one must refuse rather than
    default -- a cell with no denominator cannot be graded and must not look gradable."""
    m = _template()
    d = _raw()
    for r in d["results"]:
        r.pop("control_self_natural_vs_natural_max")
    with pytest.raises(SystemExit):
        m.cell_from_arm_file(d, "codon")


# ---- the step-aware resolver -----------------------------------------------------------------

def test_resolve_resume_root_passes_an_explicit_spec_through_untouched():
    m = _template()
    assert m.resolve_resume_root("/some/dir", "cond") == "/some/dir"
    assert m.resolve_resume_root("/some/dir", "cond", expected_step=6792) == "/some/dir"


def test_the_resolver_signature_defaults_expected_step_to_none():
    """Every chain link calls the resolver without this argument, so the default MUST be None or
    the chain's behaviour changes -- which is exactly what bar AMENDMENT_7's code-identity gate
    forbids."""
    import inspect
    m = _template()
    sig = inspect.signature(m.resolve_resume_root)
    assert sig.parameters["expected_step"].default is None


def test_the_two_shipped_blocks_are_seed_disjoint_from_the_published_five():
    """Both the amended rule and the sample size were chosen after seeing 7/11/13/17/19, so the
    confirmatory seeds must not overlap them. Disjointness is checked here rather than trusted."""
    import ast
    m = _template()
    tree = ast.parse((_ROOT / "scripts" / "kaggle"
                      / "build_glm_cds_capacity_kernel.py").read_text(encoding="utf-8"))
    recipes = next(ast.literal_eval(n.value) for n in tree.body
                   if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "LINK_RECIPES")
    a = [int(x) for x in recipes["scoreonly-a"]["CDS_SEEDS"].split(",")]
    b = [int(x) for x in recipes["scoreonly-b"]["CDS_SEEDS"].split(",")]
    assert len(a) == 23 and len(b) == 22 and len(a) + len(b) == 45
    assert not set(a) & set(b), "the two blocks must not share a seed"
    assert not (set(a) | set(b)) & {7, 11, 13, 17, 19}
    assert all(n > 19 and all(n % p for p in range(2, int(n ** 0.5) + 1)) for n in a + b), \
        "the seed list is 'the first 45 primes greater than 19', so every member must be one"
    assert sorted(a + b) == a + b, "the blocks must partition the list in order"


# ---- THE TWO NEW GUARDS, SHOWN TO FIRE ------------------------------------------------------
# A guard that has never rejected anything is a guard nobody has tested. Both of these are the
# load-bearing additions -- the step filter is what makes a two-adapter run possible at all, and the
# reconcile gate is the ONLY cover the real adapter reload gets, because the stub dry-run cannot
# reach it. So both are exercised against data they must reject.

def _template_with_env(**env):
    import importlib.util
    import os
    old = {k: os.environ.get(k) for k in env}
    os.environ.update({k: str(v) for k, v in env.items()})
    try:
        spec = importlib.util.spec_from_file_location("_cds_tmpl_env", _TEMPLATE)
        mod = importlib.util.module_from_spec(spec)
        sys.modules["_cds_tmpl_env"] = mod
        spec.loader.exec_module(mod)
        return mod
    finally:
        for k, v in old.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def _fake_checkpoint(root, name, arm, step, digest="deadbeefdeadbeef"):
    """A real torch-serialised chain_state.pt beside a real adapter/ directory, so the resolver's
    own torch.load path is exercised rather than mocked."""
    import torch
    d = root / name
    (d / "adapter").mkdir(parents=True)
    torch.save({"contract": "cds-chain-resume-v1", "arm": arm, "step": step,
                "corpus_digest": "x", "context_bp": 300, "trainable_digest": digest},
               str(d / "chain_state.pt"))
    return str(d).replace("\\", "/")


def test_the_step_filter_separates_two_checkpoints_that_share_an_arm(tmp_path):
    """THE DEFECT THIS EXISTS FOR, reproduced: l1 and l3 both record arm `cond`, so with both
    mounted the arm filter leaves two and the pre-existing refusal fires. The step separates them."""
    m = _template_with_env(CDS_INPUT_ROOT=str(tmp_path))
    _fake_checkpoint(tmp_path, "l1_mount/chain_ck", "cond", 6792)
    _fake_checkpoint(tmp_path, "l3_mount/chain_ck", "cond", 88287)
    # without the step, the arm filter leaves two and it must REFUSE rather than pick
    with pytest.raises(SystemExit) as exc:
        m.resolve_resume_root("AUTO", "cond", input_root=str(tmp_path))
    assert "match arm" in str(exc.value)
    # with the step, each resolves to exactly one -- and to the RIGHT one
    assert m.resolve_resume_root("AUTO", "cond", input_root=str(tmp_path),
                                 expected_step=6792).endswith("l1_mount/chain_ck")
    assert m.resolve_resume_root("AUTO", "cond", input_root=str(tmp_path),
                                 expected_step=88287).endswith("l3_mount/chain_ck")


def test_the_step_filter_refuses_an_absent_step_rather_than_falling_back(tmp_path):
    """A missing attachment must not quietly resolve to the other duration point. That is the one
    substitution that would produce a confident, completely wrong duration contrast."""
    m = _template_with_env(CDS_INPUT_ROOT=str(tmp_path))
    _fake_checkpoint(tmp_path, "l1_mount/chain_ck", "cond", 6792)
    with pytest.raises(SystemExit) as exc:
        m.resolve_resume_root("AUTO", "cond", input_root=str(tmp_path), expected_step=88287)
    assert "no mounted checkpoint records arm" in str(exc.value)
    assert "88287" in str(exc.value)


def test_the_step_filter_is_inert_when_no_step_is_named(tmp_path):
    """Every chain link calls the resolver without a step, so a single mounted checkpoint must
    still resolve exactly as it did before this change."""
    m = _template_with_env(CDS_INPUT_ROOT=str(tmp_path))
    _fake_checkpoint(tmp_path, "only/chain_ck", "cond", 61198)
    assert m.resolve_resume_root("AUTO", "cond", input_root=str(tmp_path)).endswith("only/chain_ck")


def _write_arm_file(out_dir, label, seed, model, null, ceiling):
    import json
    p = out_dir / ("arm_%s_cds_s%d.json" % (label, seed))
    p.write_text(json.dumps({"results": [
        {"feature_mode": "codon", "candidate": "hf:glm_cds_merged",
         "distinguishability_auroc_LOWER_IS_BETTER": model,
         "control_self_natural_vs_natural_max": ceiling},
        {"feature_mode": "codon", "candidate": "markov-k3",
         "distinguishability_auroc_LOWER_IS_BETTER": null,
         "control_self_natural_vs_natural_max": ceiling},
    ]}), encoding="utf-8")
    return p


@pytest.mark.parametrize("perturb,expect_pass", [
    ({}, True),                                  # reproduces exactly -> passes
    ({"model": 1e-3}, False),                    # the adapter is not the pinned one
    ({"model": 1e-5}, False),                    # even a small drift fails: scoring is EXACT
    ({"null": 1e-3}, False),                     # the corpus or the natural set moved
    ({"ceiling": 1e-3}, False),                  # percent-closed's DENOMINATOR moved
    # THE TWO BOUNDARY CASES, added 2026-12-25 from a MEASUREMENT of the committed artifacts.
    # Every case above expects a FAILURE, so with `tol = 0` all five would still pass and the
    # tolerance would be untested in the only direction it exists for. The gate's docstring says
    # the tolerance absorbs "float serialisation, not disagreement" -- that first half had no test.
    ({"model": 1e-7}, True),                     # BELOW tolerance -> PASSES. Pins that `tol` is
                                                 # load-bearing and not effectively zero.
    ({"model": 1e-4}, False),                    # the smallest delta seen in RAW arm values.
                                                 # EVIDENCE CORRECTED 2026-12-25: first sourced
                                                 # from 280 values in the assembled grid/result
                                                 # artifacts -- the WRONG FILES, since the gate
                                                 # reads the RAW arm file via cell_from_arm_file
                                                 # and an assembler could have rounded. The right
                                                 # evidence is the two committed OFF-STUB gate
                                                 # records (glm_cds_base_n45_gate_record_
                                                 # 2026-12-19.json, glm_cds_base_probe_result_
                                                 # 2026-12-19.json): `observed` there IS the raw
                                                 # read, and both reproduced their pinned literal
                                                 # with delta EXACTLY 0.0 at 4 dp. Six raw values,
                                                 # not 280 -- far fewer, but from the code path
                                                 # that actually runs.
])
def test_the_reconcile_gate_fires_on_every_number_it_pins(tmp_path, perturb, expect_pass):
    """Shown to fire, on each of the three pinned numbers separately. `null` and `ceiling` are
    checked as well as `model` precisely because they are SHARED across arms at a seed -- a
    model-only check would miss a corpus or natural-set drift that moves both arms together and
    cancels out of the contrast's numerator while still invalidating the pooling."""
    m = _template_with_env(CDS_OUT=str(tmp_path), CDS_STUB_MODEL="")
    assert m.STUB_MODEL is False, "the comparison branch must be live for this to test anything"
    base = {"model": 0.98030, "null": 0.99770, "ceiling": 0.62260}
    vals = {k: v + perturb.get(k, 0.0) for k, v in base.items()}

    def fake_run_arm(cli, label, path, device, natural_set, seed):
        _write_arm_file(tmp_path, label, seed, **vals)
        return {}

    m.run_arm = fake_run_arm
    m.RECONCILE = "l1_6792:11:0.98030:0.99770:0.62260"
    m.STATE.setdefault("arms", [])
    if expect_pass:
        assert m._reconcile_gate(None, {"l1_6792": "/merged/l1"}, "cpu") is True
    else:
        # IT MUST RAISE, NOT RETURN FALSE. A returned False only made step6_score return, after
        # which main() ran step7_verdict() and set status COMPLETE -- overwriting the REFUSED the
        # gate had written, so a run whose reconcile FAILED filed as a completed one with 45 seeds
        # of unverified numbers. Asserting the raise is asserting that main()'s handler owns it.
        with pytest.raises(SystemExit) as exc:
            m._reconcile_gate(None, {"l1_6792": "/merged/l1"}, "cpu")
        assert "reconcile gate failed" in str(exc.value)
        assert "Widening the tolerance is NOT the fix" in str(exc.value)
    rec = m.STATE["reconcile"]
    assert rec["all_reproduced"] is expect_pass
    assert len(rec["cells"]) == 1, "the gate must have actually compared a cell, not skipped it"


def test_the_reconcile_gate_refuses_an_arm_it_does_not_score(tmp_path):
    """A gate that silently skips its own cell verifies nothing -- the vacuous-pass shape."""
    m = _template_with_env(CDS_OUT=str(tmp_path), CDS_STUB_MODEL="")
    m.RECONCILE = "an_arm_not_in_this_run:11:0.9:0.9:0.6"
    with pytest.raises(SystemExit) as exc:
        m._reconcile_gate(None, {"l1_6792": "/merged/l1"}, "cpu")
    assert "does not score" in str(exc.value)


def test_no_note_call_collides_with_notes_own_positional_parameter():
    """STATIC guard for the class of bug that killed glm-cds-scoreonly-a 1.5 min into a paid session.

    `note(step, **kw)` takes `step` POSITIONALLY, so `note("x", step=1)` raises
    `TypeError: note() got multiple values for argument 'step'`. The dry-run could not catch it
    because the stub path returned before that line -- a boundary this repo's own harness added --
    so a GREEN local run said nothing about a line that executes on every real run.

    Checking the whole template statically catches every call site at once, including any added
    later and any the stub happens not to reach. That is the right shape here: runtime coverage of
    a kernel is partial by construction, because the expensive half cannot run locally at all.
    """
    import ast
    tree = ast.parse(_TEMPLATE.read_text(encoding="utf-8"))
    reserved = next([a.arg for a in n.args.args] for n in ast.walk(tree)
                    if isinstance(n, ast.FunctionDef) and n.name == "note")
    assert reserved == ["step"], "note()'s signature moved; update this guard"
    bad = [(n.lineno, kw.arg) for n in ast.walk(tree)
           if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "note"
           for kw in n.keywords if kw.arg in reserved]
    assert not bad, ("note() call sites pass a keyword that collides with its own positional "
                     "parameter %r: %r" % (reserved, bad))


def test_the_adapter_verified_note_is_reachable_from_the_stub_path():
    """The stub must execute the REAL note call, not skip it.

    This is the specific repair for the blindness above: `_note_adapter_verified` is shared, so the
    dry-run runs the same argument list the Kaggle run does. Calling it here with stub-shaped values
    is the unit-level version of that.
    """
    m = _template()
    m.STATE.setdefault("steps", [])
    m._note_adapter_verified("l1_6792", "(stub)", 6792, "(stub)", "5ff26561b3a78e09", 0, True)
    last = m.STATE["steps"][-1]
    assert last["step"] == "score_only_adapter_verified"
    assert last["at_step"] == 6792 and last["SYNTHETIC_STUB_VALUES"] is True


# --- the base arm's own pin (added 2026-12-19) ---------------------------------------------------
#
# WHY THESE EXIST. `glm-cds-base-at-blocka-seeds` REFUSED at its reconcile gate because it was
# pinned at the CHAIN-shaped base value (0.9571) while running in SCORE-ONLY shape, where base
# scores 0.97500. That is a 4.77-point gap in percent-closed -- the size of the whole duration
# effect -- so the pin is not a formality. These guards stop it drifting back.


def test_parse_reconcile_accepts_a_base_labelled_pin():
    """The base arm is pinned like any other arm. `parse_reconcile` must not special-case labels:
    the score-only probe's entire design depends on being able to pin `base`."""
    m = _template()
    got = m.parse_reconcile("base:11:0.975:0.9977:0.6226")
    assert len(got) == 1
    e = got[0]
    assert e["label"] == "base"
    assert isinstance(e["seed"], int) and e["seed"] == 11
    assert isinstance(e["model"], float) and abs(e["model"] - 0.97500) < 1e-9
    assert isinstance(e["null"], float) and abs(e["null"] - 0.99770) < 1e-9
    assert isinstance(e["ceiling"], float) and abs(e["ceiling"] - 0.62260) < 1e-9


def test_the_base_probe_recipe_pins_the_score_only_value_and_not_the_chain_value():
    """The defect this guards is EXACTLY the one that burned a Kaggle session: pinning base at the
    value three committed CHAIN-shaped grids agree on, while running in score-only shape.

    The expected number is read from the committed reference artifact, never typed here -- a pin
    asserted against a literal in its own test file verifies nothing.
    """
    import json

    ref = json.loads(
        (_ROOT / "wiki" / "glm_cds_base_scoreonly_reference_2026-12-16.json").read_text(
            encoding="utf-8"
        )
    )
    expected_model = ref["THE_CELL"]["model"]
    chain_model = ref["THE_VALUE_IT_DISAGREES_WITH"]["chain_shaped_model"]
    assert abs(expected_model - chain_model) > 1e-3, (
        "the reference no longer records two DIFFERENT values, so this test has nothing to "
        "discriminate and the pin it protects has lost its purpose"
    )

    builder = (_ROOT / "scripts" / "kaggle" / "build_glm_cds_capacity_kernel.py").read_text(
        encoding="utf-8"
    )
    import re

    block = re.search(
        r'"base-scoreonly-probe":\s*\{(.*?)\n    \},', builder, re.S
    )
    assert block, "the base-scoreonly-probe recipe is gone; update or delete this guard"
    pin = re.search(r'"CDS_RECONCILE":\s*"([^"]+)"', block.group(1))
    assert pin, "the probe recipe no longer bakes a reconcile pin"
    parts = pin.group(1).split(":")
    assert parts[0] == "base" and int(parts[1]) == 11
    assert abs(float(parts[2]) - expected_model) < 1e-9, (
        "the probe's pin is %s but the committed score-only reference is %s" % (parts[2], expected_model)
    )
    assert abs(float(parts[2]) - chain_model) > 1e-3, (
        "the probe's pin has drifted back to the CHAIN value, which is what caused the refusal"
    )


def test_an_empty_adapter_spec_is_refused_by_default_and_allowed_only_for_a_base_only_run():
    """`allow_empty` exists so a base-only score-only run has one arm and no adapters. The DEFAULT
    must keep refusing, because in the ordinary shape (base dropped) no adapters means no arms at
    all -- a run that would load the model, score nothing, and report COMPLETE."""
    m = _template()
    assert m.parse_score_adapters("", allow_empty=True) == []
    with pytest.raises(SystemExit) as e:
        m.parse_score_adapters("")
    assert "CDS_SCORE_BASE" in str(e.value), (
        "the refusal should name the flag that legitimately permits an empty spec"
    )


def test_run_arm_refuses_a_non_string_device_instead_of_silently_scoring_on_cpu():
    """THE 2026-12-19 DEFECT, pinned at the seam every arm goes through.

    `dev` started at None and was assigned only inside the score-only ADAPTER loop, so a base-ONLY
    run passed None to run_arm. Nothing downstream complained: argparse accepts a None in argv,
    HFGenerator skips its GPU-selection branch because None != "auto", and `.to(None)` is a no-op
    that leaves the model on CPU -- while device_report() keeps printing the host GPU, so the log
    looks clean. The run cost 2.36 h and returned 0.97500 instead of the GPU value 0.95710.

    The guard has to be a REFUSAL rather than a coercion: silently rewriting None to "auto" would
    hide the caller bug that produced it, and the caller is what actually needs fixing.
    """
    m = _template()
    for bad in (None, "", 0):
        with pytest.raises(SystemExit) as e:
            m.run_arm(object(), "base", "auto", bad, "cds", 11)
        msg = str(e.value)
        assert "REFUSE" in msg and "device" in msg, (
            "a non-string device must be refused by name, got: %s" % msg
        )
        assert "cpu" in msg.lower(), (
            "the refusal should say what goes wrong -- the model stays on CPU -- so the next reader "
            "does not have to re-derive it from an 8x slowdown"
        )


def test_the_score_only_base_path_starts_dev_at_auto_and_never_none():
    """Non-vacuity for the test above: the guard would be dead code if the caller still passed None.

    Read as source rather than executed, because reaching the assignment needs a real GPU run. The
    assignment sits in main() under the SCORE_ONLY branch and is the ONLY initialiser of `dev` that
    a base-only run reaches -- `tok, model, dev = step4_model()` lives inside the per-adapter loop,
    which a run with zero adapters never enters.
    """
    src = _TEMPLATE.read_text(encoding="utf-8")
    assert "\n        dev = None\n" not in src, (
        "dev is initialised to None again; a base-only score-only run would pass it to run_arm and "
        "score a 1.2B model in fp16 emulated on CPU, which is what produced 0.97500"
    )
    assert "\n        dev = \"auto\"\n" in src, (
        "the score-only path must hand run_arm a real device string so HFGenerator selects cuda and "
        "keeps its VRAM guard"
    )


# ---- the duplicate-DIGEST guard (added 2026-12-24) ---------------------------------------------

def test_two_arms_sharing_a_trainable_digest_are_refused_not_scored():
    """Labels and steps were guarded from the start; the DIGEST was not, and it is the only one of
    the three whose duplication nothing downstream can catch.

    Identical digests mean the SAME trainable weights under two labels -- a chain link that
    advanced zero steps and saved the weights it resumed from, or one checkpoint mounted twice.
    The per-arm digest PIN cannot see it, because both pins carry that same value and both verify.
    What would ship is a dead-flat leg of the duration curve, indistinguishable from a measured
    one. Found by running the parsers on the planned l3+l4 configuration before pushing it."""
    m = _template()
    with pytest.raises(SystemExit) as e:
        m.parse_score_adapters(
            "l3_88287:88287:3f1c9a0b7e2d4a81,l4_118760:118760:3f1c9a0b7e2d4a81")
    assert "trainable_digest" in str(e.value)


def test_distinct_digests_are_accepted_so_the_digest_guard_is_not_vacuous():
    """The companion to the test above: without this, a guard that refused EVERY two-arm spec
    would pass the refusal test and silently make every duration run unconfigurable."""
    m = _template()
    got = m.parse_score_adapters(
        "l3_88287:88287:3f1c9a0b7e2d4a81,l4_118760:118760:aa11bb22cc33dd44")
    assert [d["label"] for d in got] == ["l3_88287", "l4_118760"]
    assert [d["expected_step"] for d in got] == [88287, 118760]


def _pinned_record_kernels():
    """Kernel filenames that are PINNED HISTORICAL RECORDS, read from the pin tables themselves.

    IMPORTED, never hand-listed. A hand list beside the tables is the drift this repo keeps
    re-learning: the exemption would silently stop matching the moment a kernel is pinned or
    unpinned, and an exemption that over-matches turns this whole check into a pass.
    """
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "_pins_for_guard", pathlib.Path(__file__).with_name("test_build_glm_cds_capacity_kernel.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return set(mod.PUSHED_KERNELS) | set(mod.OPEN_SERIES_KERNELS)


def _staged_kernels():
    """STAGED kernels are NOT records and NOT exempt -- they can still run, so the guard must hold."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "_staged_for_guard", pathlib.Path(__file__).with_name("test_build_glm_cds_capacity_kernel.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return set(mod.STAGED_KERNELS)


def test_every_kernel_carrying_the_parser_also_carries_the_digest_guard():
    """The parser is duplicated across the emitted kernels, so a guard added to one of them is a
    guard eight files can drift away from. This asserts presence in ALL of them and reports the
    count, so a run that examined nothing cannot read as a pass.

    PINNED RECORDS ARE EXEMPT, and that is the point rather than a loophole. A kernel already
    pushed to a burned slug is the committed record of what produced its wiki/ numbers; adding a
    refusal it never ran falsifies that record, and the slug cannot be re-pushed, so the guard
    could never fire there anyway. Measured 2026-12-25: six records carried a guard added ~10h
    AFTER their runs, which is why they were reverted. The exemption is IMPORTED from the pin
    tables and BOTH counts are asserted -- exempt and examined -- so it cannot quietly swallow
    every file and still read green.
    """
    import ast

    records = _pinned_record_kernels()
    checked, exempt = [], []
    for path in sorted((_ROOT / "scripts" / "kaggle").glob("*.py")):
        text = path.read_text(encoding="utf-8")
        if "def parse_score_adapters" not in text:
            continue
        if path.name in records:
            exempt.append(path.name)
            continue
        fn = None
        for node in ast.parse(text).body:
            if isinstance(node, ast.FunctionDef) and node.name == "parse_score_adapters":
                fn = node
        assert fn is not None, path.name
        body = ast.get_source_segment(text, fn) or ""
        assert 'd["digest"] for d in out' in body, (
            "%s carries parse_score_adapters without the duplicate-digest guard" % path.name)
        checked.append(path.name)
    floor = 1 + len(_staged_kernels())
    assert len(checked) >= floor, (
        "expected >=%d NON-RECORD kernels carrying the parser (the TEMPLATE plus every STAGED "
        "kernel), examined %d: %s. The floor is DERIVED, not a literal: a hardcoded 2 would go red "
        "the moment a staged kernel is promoted to PUSHED after its push -- i.e. mid-run, for a "
        "reason that is not a defect. If this fires, the exemption is swallowing a live kernel."
        % (floor, len(checked), checked))
    assert len(exempt) >= 7, (
        "expected >=7 pinned records to be exempt, got %d: %s. If this collapses the exemption "
        "stopped matching the pin tables and the check above is grading the wrong set." % (
            len(exempt), exempt))
    assert not (set(checked) & set(exempt)), sorted(set(checked) & set(exempt))
# ---- the vacuous-reconcile branch, BOTH arms -------------------------------------------------
# WHY BOTH. The gate used to set all_reproduced=None, note reconcile_VACUOUS and `return True` on
# ANY empty-rows case, while its own comment said "anywhere else it is a defect" -- so the one
# shape it named as a defect was the one shape it did not refuse. The note also read the flag as
# `under_stub=bool(STUB_MODEL)`, a read folded into a call argument, which is the third shape
# test_every_read_of_the_stub_flag_is_an_if_test forbids; that test was RED on this template for
# days while its failure was carried forward as a count rather than read as a name.


def test_the_vacuous_reconcile_reports_itself_under_the_stub_and_still_returns_true(tmp_path):
    """The stub arm. Returning True here is correct -- the dry-run must reach the later steps --
    but it must NOT read as a pass: all_reproduced is None, cells is empty, and the note says so."""
    m = _template_with_env(CDS_OUT=str(tmp_path), CDS_STUB_MODEL="1")
    assert m.STUB_MODEL is True, "the skip branch must be live for this to test anything"
    m.RECONCILE = "l1_6792:11:0.98030:0.99770:0.62260"
    assert m._reconcile_gate(None, {"l1_6792": "/merged/l1"}, "cpu") is True
    rec = m.STATE["reconcile"]
    assert rec["cells"] == [], "nothing was compared, so no cell may be recorded"
    assert rec["all_reproduced"] is None, "None, never True -- True is the vacuous-pass costume"
    assert "VACUOUS" in rec and "verified nothing" in rec["VACUOUS"]
    vac = [r for r in m.STATE["steps"] if r["step"] == "reconcile_VACUOUS"]
    assert len(vac) == 1 and vac[0]["declared"] == 1 and vac[0]["compared"] == 0
    assert vac[0]["under_stub"] is True, "the field the committed artifacts quote must survive"


def test_a_cell_dropped_outside_the_stub_REFUSES_instead_of_passing_vacuously(tmp_path):
    """The refusal arm, which is UNREACHABLE off-stub by construction -- the only `continue` that
    leaves a cell out of `rows` is stub-gated, and every other path appends a row or raises. So it
    is reached here by SIMULATING the defect it exists for: a cell skipped while the final check
    sees a real run. A defensive branch nothing can enter is still worth pinning, because what
    makes it unreachable is a property of the loop that a later edit can quietly remove."""
    m = _template_with_env(CDS_OUT=str(tmp_path), CDS_STUB_MODEL="1")
    m.RECONCILE = "l1_6792:11:0.98030:0.99770:0.62260"
    m.run_arm = lambda *a, **k: None          # so only the gate's own reads are counted

    class _TrueThenFalse:
        """True for the per-cell skip, False at the post-loop check."""
        def __init__(self):
            self.reads = 0

        def __bool__(self):
            self.reads += 1
            return self.reads <= 1

    flag = _TrueThenFalse()
    m.STUB_MODEL = flag
    with pytest.raises(SystemExit) as exc:
        m._reconcile_gate(None, {"l1_6792": "/merged/l1"}, "cpu")
    assert "compared NONE outside the" in str(exc.value)
    assert "do not relax this" in str(exc.value)
    # THE REFUSED ARTIFACT MUST NOT WEAR THE PASS COSTUME. STATE["reconcile"] is built with
    # `all_reproduced = not bad`, which is True when no cell FAILED -- and with nothing compared
    # nothing can fail, so an early raise shipped True beside an empty cells list. The committed
    # gate records key off this note's ABSENCE, so the refusal must emit it too.
    rec = m.STATE["reconcile"]
    assert rec["all_reproduced"] is None, "a refusal may not record all_reproduced=True"
    assert rec["cells"] == [] and "VACUOUS" in rec
    vac = [r for r in m.STATE["steps"] if r["step"] == "reconcile_VACUOUS"]
    assert len(vac) == 1 and vac[0]["under_stub"] is False
    # PIN THE SHAPE: exactly two reads of the flag -- the skip and the post-loop check. If an edit
    # adds or removes a read, the simulation stops landing where it is aimed and this fails loudly
    # rather than passing for a different reason.
    assert flag.reads == 2, flag.reads
