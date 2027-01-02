"""The Arm B grader. The self-check is the load-bearing test: it reproduces a contrast already in
the record, which is the only way to know this arithmetic matches the arithmetic the bar was written
around. The rest pin the ladder's PRECEDENCE, which is where a grader silently over-claims."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load():
    spec = importlib.util.spec_from_file_location(
        "grade_arm_b", ROOT / "scripts" / "grade_cds_cond_arm_b.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _grid(arms_vals):
    """arms_vals: {arm: {seed: model}}. null/ceiling fixed so percent-closed is a clean function."""
    g = {}
    for arm, per_seed in arms_vals.items():
        for s, model in per_seed.items():
            g["%s|cds|%d" % (arm, s)] = {"codon": {"null": 1.0, "ceiling": 0.5, "model": model}}
    return g


def test_the_self_check_reproduces_the_committed_attribution_contrast():
    """4.28 points at p=0.0098 over 5/5 seeds, straight out of the committed Arm A grid."""
    mod = _load()
    grid = json.loads(mod.ARM_A_GRID.read_text(encoding="utf-8"))["grid"]
    c = mod.contrast(grid, "finetuned", grid, "finetuned_bare_padmasked")
    assert c["points"]["all_same_sign"] is True
    assert abs(c["points"]["mean"] - 4.28) < 0.01
    assert abs(c["points"]["p_two_sided"] - 0.0098) < 0.0005
    assert c["CLEARS_THE_STANDARD"] is True


def test_percent_closed_is_the_bar_s_formula_not_a_re_derivation():
    mod = _load()
    # null 1.0, ceiling 0.5, model 0.75 -> half the headroom closed
    assert mod.percent_closed({"null": 1.0, "ceiling": 0.5, "model": 0.75}) == pytest.approx(50.0)
    # LOWER auroc is better, so a model AT the null closed nothing
    assert mod.percent_closed({"null": 1.0, "ceiling": 0.5, "model": 1.0}) == pytest.approx(0.0)


def test_spread_is_sd_over_root_n_and_never_max_minus_min():
    """max-minus-min is anti-monotone in n, so adding seeds would PUNISH a run. The bar says so."""
    mod = _load()
    p = mod.paired([1.0, 1.0, 1.0, 1.0, 5.0])
    assert p["se"] == pytest.approx(p["sd"] / 5 ** 0.5)
    assert "max-minus-min" in p["spread_definition"]


def test_INDETERMINATE_takes_precedence_over_buys_nothing():
    """The whole point of AMENDMENT_1. A wide CI spanning zero is NOT evidence of smallness."""
    mod = _load()
    # differences are large and inconsistent: fails the t-test AND is far outside the bound
    g1 = _grid({"finetuned": {7: .9, 11: .9, 13: .9, 17: .9, 19: .9}, "base": {7: .9, 11: .9, 13: .9, 17: .9, 19: .9}})
    g3 = _grid({"finetuned": {7: .5, 11: .9, 13: .6, 17: .95, 19: .55}})
    out = mod.grade(g1, g3)
    assert out["OUTCOME"] == "INDETERMINATE_UNDERPOWERED"
    assert "kills NOTHING" in out["reading"]


def test_buys_nothing_requires_POSITIVE_evidence_of_smallness():
    """All five differences ~0 -> the CI sits inside the bound -> the kill is earned."""
    mod = _load()
    g1 = _grid({"finetuned": {7: .9, 11: .9, 13: .9, 17: .9, 19: .9}, "base": {7: .9, 11: .9, 13: .9, 17: .9, 19: .9}})
    g3 = _grid({"finetuned": {7: .9, 11: .9, 13: .9, 17: .9, 19: .9}})
    out = mod.grade(g1, g3)
    assert out["OUTCOME"] == "DURATION_BUYS_NOTHING"
    assert "REVIVAL CONDITION" in out["reading"]


def test_the_coverage_control_can_only_UPGRADE_the_label():
    """Absent control -> DURATION_PLUS_COVERAGE. Its absence never earns the clean label."""
    mod = _load()
    g1 = _grid({"finetuned": {7: .9, 11: .9, 13: .9, 17: .9, 19: .9}, "base": {7: .9, 11: .9, 13: .9, 17: .9, 19: .9}})
    g3 = _grid({"finetuned": {7: .9, 11: .9, 13: .9, 17: .9, 19: .9}})
    out = mod.grade(g1, g3)                       # no finetuned_shuffled_slice in g1
    assert out["duration_label"] == "DURATION_PLUS_COVERAGE"
    assert "never by its absence" in out["why_that_label"]


def test_a_partial_grid_is_REFUSED_not_scored_on_whichever_seeds_landed():
    mod = _load()
    g = _grid({"finetuned": {7: .9, 11: .9}})     # 2 of 5 seeds
    with pytest.raises(SystemExit) as e:
        mod.contrast(g, "finetuned", g, "finetuned")
    assert "no cell" in str(e.value)


def _load_reconciler():
    spec = importlib.util.spec_from_file_location(
        "recon_chain", ROOT / "scripts" / "kaggle" / "reconcile_cds_chain.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_base_values_are_keyed_so_a_missing_base_arm_is_visible_not_silent():
    """AMENDMENT_9A's gate lives in the RECONCILER (it runs between links), not in the grader."""
    mod = _load_reconciler()
    assert mod.base_values({"arms": []}) == {}
    got = mod.base_values({"arms": [{"arm": "base", "natural_set": "cds", "seed": 7,
                                     "result": {"model": {"codon": 0.5}}}]})
    assert got == {"cds|7": {"codon": 0.5}}


def test_the_base_gate_reproduces_arm_A_and_a_single_perturbed_digit_breaks_it():
    """A link that scored no base is REPORTED as unchecked, never as clean."""
    mod = _load_reconciler()
    arm_a = json.loads((ROOT / "wiki" / "glm_cds_cond_kernel_results_2026-12-13.json")
                       .read_text(encoding="utf-8"))
    fails = []
    rep = mod.check_base_reproduction(arm_a, None, fails)
    assert rep["cells_compared"] == 30 and rep["cells_differing"] == [] and fails == []

    bad = json.loads(json.dumps(arm_a))
    for a in bad["arms"]:
        if a["arm"] == "base" and a["seed"] == 13 and a["natural_set"] == "cds":
            a["result"]["model"]["codon"] = 0.9626          # last digit only
    fails2 = []
    rep2 = mod.check_base_reproduction(bad, None, fails2)
    assert len(rep2["cells_differing"]) == 1 and fails2
    assert "GPU sampling path" in fails2[0]

    # a link with no base arm is UNCHECKED, and says so rather than passing
    fails3 = []
    rep3 = mod.check_base_reproduction({"arms": []}, None, fails3)
    assert rep3["checked"] is False and fails3 == [] and "not checkable" in rep3["note"]
