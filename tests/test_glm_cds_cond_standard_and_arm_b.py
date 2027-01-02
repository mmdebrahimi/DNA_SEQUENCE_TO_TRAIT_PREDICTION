"""The delegated sign-vs-spread decision, and Arm B's bar frozen before its run.

Every number here is recomputed from the committed grid. Nothing is trusted from prose.
"""
import json, math, statistics as st
from pathlib import Path
import pytest

WIKI = Path(__file__).resolve().parents[1] / "wiki"
DECISION = WIKI / "glm_cds_cond_standard_decision_2026-12-13.json"
ARM_B_BAR = WIKI / "glm_cds_cond_arm_b_bar_2026-12-13.json"
RESULT = WIKI / "glm_cds_cond_matched_result_2026-12-13.json"
GRID = WIKI / "glm_cds_cond_matched_raw_grid_2026-12-13.json"
SEEDS = [7, 11, 13, 17, 19]
T_CRIT_DF4 = 2.7764  # two-sided 0.05; verified against scipy.stats.t.ppf(0.975, 4)


@pytest.fixture(scope="module")
def grid():
    return json.loads(GRID.read_text())["grid"]


@pytest.fixture(scope="module")
def decision():
    return json.loads(DECISION.read_text())


@pytest.fixture(scope="module")
def bar_b():
    return json.loads(ARM_B_BAR.read_text())


@pytest.fixture(scope="module")
def result():
    return json.loads(RESULT.read_text())


def _pct(grid, arm, nset, seed, mode="codon"):
    c = grid[f"{arm}|{nset}|{seed}"][mode]
    return (c["null"] - c["model"]) / (c["null"] - c["ceiling"]) * 100.0


def _gap(grid, arm, nset, seed, mode="codon"):
    c = grid[f"{arm}|{nset}|{seed}"][mode]
    return c["model"] - c["null"]


def _paired(d):
    mu = sum(d) / len(d)
    se = st.stdev(d) / math.sqrt(len(d))
    return mu, se, mu / se


# ---------------------------------------------------------------- the decision

def test_the_decision_keeps_the_frozen_spread_rule_and_does_not_swap_it(decision):
    assert "KEEP THE FROZEN SPREAD RULE" in decision["THE_DECISION"]["chosen"]
    assert decision["THE_DECISION"]["verdict_unchanged"] == "INDETERMINATE_UNDERPOWERED"
    assert decision["THE_DECISION"]["both_bar_files_remain"] == "byte-unchanged"


def test_the_decision_records_the_users_words_verbatim_and_is_not_a_ratification(decision):
    h = decision["HOW_THIS_DECISION_WAS_DELEGATED"]
    assert "you pick sign vs spread standard" in h["user_words_verbatim"]
    assert h["status"] == "AGENT_DECIDED_UNDER_EXPLICIT_DELEGATION"
    # the delegation must NOT be laundered into ratification of the bar itself
    assert "AGENT_DRAFTED_AWAITING_USER_RATIFICATION" in h["what_this_is_NOT"]


def test_the_decision_discloses_it_was_made_after_the_numbers(decision):
    assert "AFTER the numbers" in decision["HOW_THIS_DECISION_WAS_DELEGATED"]["disclosure"]


def test_the_paired_t_is_labelled_descriptive_and_never_the_grade(decision):
    blk = decision["THE_PAIRED_T_IS_A_POST_HOC_DESCRIPTIVE_AND_NEVER_THE_GRADE"]
    assert blk["status"].startswith("DESCRIPTIVE ONLY")
    assert "does NOT grade Arm A" in blk["status"]


def test_the_decision_quotes_the_bars_literal_no_gate_decision(decision):
    q = decision["WHAT_THE_FROZEN_BAR_LITERALLY_SAYS_ABOUT_ARM_B"]["quoted_verbatim"]
    bar = json.loads((WIKI / "glm_cds_cond_matched_bar_2026-12-13.json").read_text())
    assert q == bar["outcomes"]["INDETERMINATE_UNDERPOWERED"]["arm_B_consequence"]


def test_arm_b_runs_and_the_pin_lift_is_stated_not_inferred(decision):
    blk = decision["ARM_B_THEREFORE_RUNS"]
    assert blk["decision"] == "RUN ARM B"
    assert "lifting the pin" in blk["the_pin_is_lifted_by_todays_message"]


# ------------------------------------------------- the recomputed statistics

def test_paired_t_reproduces_for_the_attribution_contrast(grid):
    d = [_pct(grid, "finetuned", "cds", s) - _pct(grid, "finetuned_bare_padmasked", "cds", s) for s in SEEDS]
    mu, _, t = _paired(d)
    assert round(mu, 4) == 4.2789
    assert round(t, 2) == 4.63  # scipy.stats.ttest_rel -> t=4.6256, p=0.0098
    assert abs(t) > T_CRIT_DF4


def test_the_spread_rule_fails_where_the_paired_t_clears(grid):
    """The two standards genuinely disagree -- this is the whole decision."""
    d = [_pct(grid, "finetuned", "cds", s) - _pct(grid, "finetuned_bare_padmasked", "cds", s) for s in SEEDS]
    mu, _, t = _paired(d)
    assert abs(t) > T_CRIT_DF4, "paired t clears"
    assert mu < (max(d) - min(d)), "max-minus-min fails"


def test_base_frame_band_clears_in_points_and_fails_in_gaps(grid):
    """The fourth-decimal near-tie, and why Amendment 3's conjunctivity is load-bearing."""
    pts = [_pct(grid, "base", "cds", s) - _pct(grid, "base", "cds_frameshift1", s) for s in SEEDS]
    gaps = [-(_gap(grid, "base", "cds", s) - _gap(grid, "base", "cds_frameshift1", s)) for s in SEEDS]
    mu_p, rng_p = sum(pts) / 5, max(pts) - min(pts)
    mu_g, rng_g = sum(gaps) / 5, max(gaps) - min(gaps)
    assert mu_p > rng_p, "clears in points"
    assert (mu_p - rng_p) < 0.01, "and only by a fourth-decimal margin"
    assert mu_g < rng_g, "fails in gaps -- conjunctivity is what stops the claim"


def test_the_corrected_bare_frame_band_figures_reproduce(grid, result):
    row = result["WHY_NO_CLAIM_SURVIVES"]["contrasts"]["frame_control_band_bare_padmasked"]
    gaps = [-(_gap(grid, "finetuned_bare_padmasked", "cds", s)
              - _gap(grid, "finetuned_bare_padmasked", "cds_frameshift1", s)) for s in SEEDS]
    assert round(sum(gaps) / 5, 4) == row["mean"] == 0.0047
    assert round(max(gaps) - min(gaps), 4) == row["spread"] == 0.0066
    assert row["separates_paired"] is False
    assert "0.0040" in row["CORRECTS"], "the superseded figure must stay on the record"


def test_the_committed_convention_reproduces_the_other_two_frame_rows(grid, result):
    """Confirms the bare row was wrong rather than the convention."""
    cx = result["WHY_NO_CLAIM_SURVIVES"]["contrasts"]
    for arm, key in (("finetuned", "frame_control_band_finetuned"), ("base", "frame_control_band_base")):
        gaps = [-(_gap(grid, arm, "cds", s) - _gap(grid, arm, "cds_frameshift1", s)) for s in SEEDS]
        assert round(sum(gaps) / 5, 4) == cx[key]["mean"]
        assert round(max(gaps) - min(gaps), 4) == cx[key]["spread"]


# ------------------------------------------------------------- Arm B's bar

def test_arm_b_bar_is_frozen_before_any_arm_b_number_exists(bar_b):
    assert bar_b["ratification_status"] == "AGENT_DRAFTED_AWAITING_USER_RATIFICATION"
    fb = bar_b["frozen_before"]
    assert "kernel is pushed" in fb and "number exists" in fb
    assert "already in flight; this one is not" in fb, "it must name the ordering Arm A got wrong"
    # it must name no Arm B output file
    blob = json.dumps(bar_b)
    assert "arm_b_results" not in blob and "glm_cds_cond_arm_b_results" not in blob


def test_arm_b_defines_spread_as_standard_error_not_max_minus_min(bar_b):
    s = bar_b["ONE_STANDARD_NUMERICALLY_DEFINED"]
    assert "sd/sqrt(5)" in s["spread_is_defined_as"]
    assert "NOT max-minus-min" in s["spread_is_defined_as"]
    assert "anti-monotone in n" in s["why_not_max_minus_min"]


def test_arm_b_keeps_both_units_conjunctively_and_the_sign_floor(bar_b):
    s = bar_b["ONE_STANDARD_NUMERICALLY_DEFINED"]["the_standard"]
    assert "all 5 seeds agree in sign" in s
    assert "BOTH units" in s and "percent-closed AND raw gap" in s


def test_arm_b_does_not_retro_apply_its_standard_to_arm_a(bar_b):
    assert "NOT retro-applied to Arm A" in bar_b["ONE_STANDARD_NUMERICALLY_DEFINED"]["disclosure"]


def test_every_arm_b_outcome_has_a_consequence(bar_b):
    for name, o in bar_b["OUTCOMES_EACH_WITH_ITS_CONSEQUENCE"].items():
        assert o["criterion"].strip(), name
        assert o["consequence"].strip(), name


def test_arm_b_names_no_base_relative_range_test(bar_b):
    """The unreachable-by-construction shape that Arm A's Amendment 2 shipped."""
    blob = json.dumps(bar_b["OUTCOMES_EACH_WITH_ITS_CONSEQUENCE"])
    assert "max-minus-min" not in blob


def test_arm_b_reachability_is_checked_against_pilot_data(grid, bar_b):
    """The reachability figures must be the ones the committed grid actually yields."""
    reach = bar_b["REACHABILITY_CHECKED_AGAINST_ARM_A_AS_PILOT_DATA"]
    d = [_pct(grid, "finetuned", "cds", s) - _pct(grid, "finetuned_bare_padmasked", "cds", s) for s in SEEDS]
    _, se, _ = _paired(d)
    assert round(T_CRIT_DF4 * se, 3) == 2.568
    assert "2.568 points under paired-t" in reach["minimum_detectable_mean_effect"][
        "using_Arm_A_attribution_dispersion_sd_2.0685"]


def test_the_base_range_test_really_is_unreachable(grid, bar_b):
    """Arm A's Amendment 2 control could only pass if the model closed nothing."""
    base = [_pct(grid, "base", "cds", s) for s in SEEDS]
    assert round(max(base) - min(base), 3) == 11.195
    assert round(sum(base) / 5, 2) == 11.32
    # a base-minus-model contrast can exceed base's own range only if model ~ 0
    assert (max(base) - min(base)) > (sum(base) / 5) - 1.0


def test_arm_b_makes_its_defining_contrast_in_run(bar_b):
    blk = bar_b["THE_DEFINING_CONTRAST_IS_MADE_IN_RUN_NOT_CROSS_RUN"]
    assert "6792-STEP CHECKPOINT" in blk["the_fix"]
    assert "replication gate" in blk["it_doubles_as_a_replication_gate"].lower() or \
           "reproduce Arm A's 4.44" in blk["it_doubles_as_a_replication_gate"]


def test_arm_b_has_a_pre_committed_stall_rule(bar_b):
    blk = bar_b["THE_STALL_RULE_PRE_COMMITTED"]
    assert "44143" in blk["rule"], "the half-schedule floor must be numeric"
    assert "Open Question 4" in blk["answers"]
    assert "subsampl" in blk["what_this_rule_refuses"].lower()


def test_arm_b_sizing_uses_the_measured_rate_not_the_plans(bar_b):
    s = bar_b["SIZING_RE_MEASURED_FROM_ARM_A_NOT_FROM_THE_PLAN"]
    assert s["measured"]["wall_clock_rate_sec_per_step"] == 0.424
    assert "1.709" in s["the_plans_figure_was_wrong_for_this_arm"]
    assert s["projection"]["total_h"] == 12.6
    assert s["projection"]["share_of_30h_weekly_quota_pct"] == 42


def test_arm_b_sizing_arithmetic_is_internally_consistent(bar_b):
    p = bar_b["SIZING_RE_MEASURED_FROM_ARM_A_NOT_FROM_THE_PLAN"]["projection"]
    rate = bar_b["SIZING_RE_MEASURED_FROM_ARM_A_NOT_FROM_THE_PLAN"]["measured"]["wall_clock_rate_sec_per_step"]
    assert round(88287 * rate / 60) == p["train_conditioned_to_88287_steps_min"]
    assert round(3 * 10 * 4.33) == p["score_3_arms_x_10_cells_at_4.33_min"]
    assert (p["train_conditioned_to_88287_steps_min"]
            + p["score_3_arms_x_10_cells_at_4.33_min"]) == p["total_min"]
    assert round(p["total_min"] / 60, 1) == p["total_h"]


def test_arm_b_bar_carries_the_pre_push_rules_that_were_earned(bar_b):
    reqs = " ".join(bar_b["PRE_PUSH_REQUIREMENTS_NON_NEGOTIABLE"]).lower()
    assert "dryrun_kernel.py" in reqs
    assert "fresh slug" in reqs
    assert "nvidiateslat4" in reqs


# --------------------------------------------- the corrections on the result

def test_the_result_no_longer_says_arm_b_is_not_warranted(result):
    ab = result["ARM_B_CONSEQUENCE"]
    assert "NO GATE DECISION IS MADE" in ab["under_the_range_standard"]
    assert not ab["under_the_range_standard"].startswith("NOT warranted")
    assert "DECLINES TO DECIDE" in ab["warranted"]


def test_the_result_records_that_arm_b_now_runs(result):
    assert "Arm B RUNS" in result["ARM_B_CONSEQUENCE"]["authorization_RESOLVED_2026-12-13"]


def test_the_superseded_correction_block_is_retained_not_deleted(result):
    blk = result["CORRECTION_2026-12-13_THE_BAR_SAYS_NO_GATE_DECISION_NOT_NOT_WARRANTED"]
    assert "superseded_block_retained_for_the_record" in blk
    assert "R6 forbids" in blk["the_severity"]


def test_arm_a_claim_is_scoped_by_its_duration_denominator(result):
    s = result["ARM_A_CLAIM_SCOPE"]
    assert "6792 of 88287" in s["correct_phrasing"]
    assert "7.7 percent" in s["so_arm_A_trained"]
    assert "exposure bias" in s["what_must_not_be_cited"]


def test_the_mechanical_verdict_was_not_edited_around(result):
    assert result["MECHANICAL_VERDICT"] == "INDETERMINATE_UNDERPOWERED"


# ------------------------------------------------- Arm B bar amendment (5 clauses)

ARM_B_AMEND = WIKI / "glm_cds_cond_arm_b_bar_amendment_2026-12-13.json"


@pytest.fixture(scope="module")
def amend_b():
    return json.loads(ARM_B_AMEND.read_text())


def test_arm_b_amendment_is_legitimate_because_no_arm_b_number_exists(amend_b):
    assert "NO Arm B number exists" in amend_b["legitimacy"]
    assert amend_b["ratification_status"] == "AGENT_DRAFTED_AWAITING_USER_RATIFICATION"


def test_duration_buys_nothing_now_needs_positive_evidence_of_smallness(amend_b):
    a = amend_b["AMENDMENT_1_DURATION_BUYS_NOTHING_REBUILT_AMENDMENT_2S_DEFECT"]
    assert "ENTIRELY WITHIN the equivalence bound" in a["now"]
    assert "BOTH units" in a["now"]


def test_the_equivalence_bound_is_reachable_at_arm_a_dispersion(grid, amend_b):
    """The exact failure Amendment 2 shipped: a bound below the CI half-width can never be met."""
    b = amend_b["AMENDMENT_1_DURATION_BUYS_NOTHING_REBUILT_AMENDMENT_2S_DEFECT"][
        "equivalence_bound_derived_not_asserted"]
    for unit, fn, sgn in (("points", _pct, 1), ("gap", _gap, -1)):
        d = [(fn(grid, "finetuned", "cds", s) - fn(grid, "finetuned_bare_padmasked", "cds", s)) * sgn
             for s in SEEDS]
        _, se, _ = _paired(d)
        half = T_CRIT_DF4 * se
        assert half < b[unit], f"{unit}: bound {b[unit]} is UNREACHABLE against half-width {half:.4f}"


def test_the_gap_bound_uses_the_measured_conversion_not_a_remembered_one(grid, amend_b):
    b = amend_b["AMENDMENT_1_DURATION_BUYS_NOTHING_REBUILT_AMENDMENT_2S_DEFECT"][
        "equivalence_bound_derived_not_asserted"]
    dp = [_pct(grid, "finetuned", "cds", s) - _pct(grid, "finetuned_bare_padmasked", "cds", s) for s in SEEDS]
    dg = [-(_gap(grid, "finetuned", "cds", s) - _gap(grid, "finetuned_bare_padmasked", "cds", s)) for s in SEEDS]
    ratio = (sum(dg) / 5) / (sum(dp) / 5)
    assert f"{ratio:.6f}" in b["how_the_gap_bound_was_obtained"]
    assert round(b["points"] * ratio, 4) == b["gap"]


def test_an_underpowered_outcome_exists_and_kills_nothing(amend_b):
    o = amend_b["AMENDMENT_1_DURATION_BUYS_NOTHING_REBUILT_AMENDMENT_2S_DEFECT"][
        "NEW_OUTCOME_INDETERMINATE_UNDERPOWERED_KILLS_NOTHING"]
    assert "NO kill" in o["consequence"]
    assert "PRECEDENCE" in o["consequence"]


def test_the_replication_gate_now_carries_numbers(grid, amend_b):
    a = amend_b["AMENDMENT_2_THE_REPLICATION_GATE_NEEDED_A_NUMBER"]
    assert "1.00 point" in a["now"] and "2.00 points" in a["now"]
    committed = a["arm_A_committed_per_seed_for_this_gate"]
    recomputed = [round(_pct(grid, "finetuned", "cds", s), 2) for s in SEEDS]
    assert committed == recomputed, "the gate's reference values must be the committed ones"


def test_the_replication_gate_catches_the_nearest_wrong_recipe(grid, amend_b):
    """A 2.00-point per-seed gate must reject the bare arm, which is the recipe next door."""
    bare = [_pct(grid, "finetuned_bare_padmasked", "cds", s) for s in SEEDS]
    cond = [_pct(grid, "finetuned", "cds", s) for s in SEEDS]
    worst = max(abs(c - b) for c, b in zip(cond, bare))
    assert worst > 2.00, "the bare arm must fall outside the gate"


def test_the_frame_band_decomposition_reproduces_and_bare_model_term_is_negative(grid, amend_b):
    dec = amend_b["AMENDMENT_3_THE_FRAME_BAND_CARRIES_A_CONSTANT_NULL_OFFSET_AND_IS_NOT_GRADED"][
        "the_decomposition"]
    offsets = []
    for arm, vals in dec.items():
        band = [-(_gap(grid, arm, "cds", s) - _gap(grid, arm, "cds_frameshift1", s)) for s in SEEDS]
        mterm = [grid[f"{arm}|cds_frameshift1|{s}"]["codon"]["model"]
                 - grid[f"{arm}|cds|{s}"]["codon"]["model"] for s in SEEDS]
        nterm = [grid[f"{arm}|cds|{s}"]["codon"]["null"] - grid[f"{arm}|cds_frameshift1|{s}"]["codon"]["null"]
                 for s in SEEDS]
        assert round(sum(band) / 5, 4) == vals["band"]
        assert round(sum(mterm) / 5, 4) == vals["model_term"]
        assert round(sum(nterm) / 5, 4) == vals["null_offset"]
        offsets.append(round(sum(nterm) / 5, 4))
    # the offset is a property of the natural sets, so it is IDENTICAL across arms
    assert len(set(offsets)) == 1, f"null offset should not vary by arm: {offsets}"
    assert dec["finetuned_bare_padmasked"]["model_term"] < 0, "the whole point of the correction"


def test_the_frameshift_cells_are_scored_but_not_graded(amend_b):
    a = amend_b["AMENDMENT_3_THE_FRAME_BAND_CARRIES_A_CONSTANT_NULL_OFFSET_AND_IS_NOT_GRADED"]
    assert "does NOT grade them" in a["now"]
    assert "never as a gate" in a["now"]


def test_the_predecessor_full_duration_claim_is_struck(amend_b, bar_b):
    a = amend_b["AMENDMENT_4_THE_PREDECESSOR_WAS_NEVER_RUN_AT_FULL_DURATION"]
    assert "6,792 of 88,317" in a["measured"]
    assert "ZERO duration evidence" in a["the_consequence_and_it_strengthens_arm_B"]
    # the frozen bar still carries the false clause; the amendment is what corrects it
    assert "weakly hints at" in bar_b["OUTCOMES_EACH_WITH_ITS_CONSEQUENCE"][
        "DURATION_ACTIVELY_HURTS"]["reading"]
    assert "struck entirely" in a["the_consequence_and_it_strengthens_arm_B"]


def test_the_no_scheduler_finding_is_recorded_as_checked(amend_b):
    s = amend_b["AMENDMENT_5_THE_LINK_STRUCTURE_IS_PINNED_AND_THE_RATE_GATE_IS_OVERRIDDEN"][
        "NO_LR_SCHEDULE_CHECKED_NOT_ASSUMED"]
    assert "LR = 1e-4 constant" in s and "no scheduler" in s
    assert "blocking question" in s


def test_the_no_scheduler_finding_is_TRUE_of_the_live_template():
    """Re-derive it from the kernel rather than trusting the amendment's prose."""
    tpl = (Path(__file__).resolve().parents[1] / "scripts" / "kaggle"
           / "cds_cond_kernel_template.py").read_text(encoding="utf-8")
    for forbidden in ("lr_scheduler", "get_linear_schedule", "get_cosine_schedule",
                      "LambdaLR", "OneCycleLR", "warmup"):
        assert forbidden not in tpl, f"a {forbidden} appeared -- the Arm B design assumes none exists"
    assert "LR = 1e-4" in tpl


def test_the_link_plan_puts_the_replication_gate_before_the_expensive_links(amend_b):
    lp = amend_b["AMENDMENT_5_THE_LINK_STRUCTURE_IS_PINNED_AND_THE_RATE_GATE_IS_OVERRIDDEN"]["link_plan"]
    assert "REPLICATION GATE" in lp["link_1"]
    assert "BEFORE link 2 is pushed" in lp["link_1"]
    assert "AHEAD of about ten hours" in lp["why_the_gate_sits_at_link_1"]
    bare = lp["the_bare_arm_is_REMOVED_from_the_chain"]
    assert "is not retrained" in bare and "second variable" in bare


def test_resume_correctness_is_checked_in_the_dry_run_not_by_the_reconcile(amend_b):
    r = amend_b["AMENDMENT_5_THE_LINK_STRUCTURE_IS_PINNED_AND_THE_RATE_GATE_IS_OVERRIDDEN"][
        "resume_correctness_is_checked_in_the_DRY_RUN_not_assumed"]
    assert "still adds steps and still passes" in r["why"]
    assert len(r["what_the_stub_dry_run_must_confirm"]) >= 4


# ------------------------------------ the training-slice finding (AMENDMENT_6)

SLICE = WIKI / "glm_cds_cond_arm_a_training_slice_2026-12-13.json"
_TPL = Path(__file__).resolve().parents[1] / "scripts" / "kaggle" / "cds_cond_kernel_template.py"



def _import_template():
    """Import the kernel template as a module so tests can EXECUTE its pure functions.

    The template has no top-level side effects beyond constants (main() is __main__-guarded), and
    executing a claim beats string-matching one: a text assertion passes on prose and fails on a
    rename, while this fails on a behaviour change -- which is what these tests are about.
    """
    import importlib.util
    spec = importlib.util.spec_from_file_location("cds_tpl_under_test", _TPL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

@pytest.fixture(scope="module")
def sl():
    return json.loads(SLICE.read_text())


def test_the_corpus_really_is_sorted_and_the_loop_really_has_no_shuffle():
    """The structural claim, enforced against the live template rather than its prose."""
    tpl = _TPL.read_text(encoding="utf-8")
    assert "seqs = sorted(set(seqs))" in tpl, "the sort is what makes a step cap a truncation"
    # the training loop must not sample
    i = tpl.index("def step5_train")
    body = tpl[i:tpl.index("def _stub_arm_result")]
    # THESE STAY ABSOLUTELY BANNED. Any of them would reorder the corpus for EVERY arm.
    for sampler in ("randperm", "RandomSampler", "random.sample", "permutation"):
        assert sampler not in body, f"{sampler} appeared -- the slice finding assumes none exists"
    # `shuffle` IS now present, and the claim is narrowed rather than dropped: the coverage control
    # (bar AMENDMENT_6) exists precisely BECAUSE the cap truncates a sorted list, so the one arm
    # that permutes is the control for that finding. What must still hold is that the permutation
    # is GATED on an arm's own shuffle_seed and that the conditioned arm's is None -- otherwise the
    # slice finding would describe no arm that actually ran.
    shuffles = [ln.strip() for ln in body.splitlines()
                if "shuffle(" in ln.split("#", 1)[0]]
    assert shuffles == ["random.Random(_shuffle_seed).shuffle(seqs)"], shuffles
    assert "if _shuffle_seed is not None:" in body, "the permutation must be arm-gated"
    i2 = tpl.index("ARM_CATALOGUE = {")
    cat = tpl[i2:tpl.index("TRAIN_ARMS = [")]
    assert '"cond": {"name": "cond", "context_bp": None, "score_label": "finetuned",\n' \
           '             "shuffle_seed": None}' in cat, (
        "the conditioned arm must carry shuffle_seed None, or Arm A's slice was never sorted")
    # The nested epoch/batch pair became ONE flat loop over main-loop visit index (the chain
    # kernel, 2026-12-13). The claim is unchanged and so is the behaviour: `divmod` maps visit k to
    # (epoch, batch) monotonically, so the corpus is still walked in order and never sampled.
    assert "ep, i = divmod(k, n_batches)" in body, "the visit->batch mapping must be deterministic"
    assert 'for k in range(plan["first_visit"], plan["last_visit_exclusive"])' in body


def test_the_truncation_arithmetic(sl):
    m = sl["THE_MEASUREMENT"]
    # 6792 optimizer steps, but the 6-step probe retrains batches 0-5, so 6786 DISTINCT batches
    assert m["arm_A_trained_on"] == (6792 - 6) * 2 == 13572
    assert m["n_sequences"] == 58858
    assert round(13572 / 58858 * 100, 2) == m["fraction_of_corpus_pct"] == 23.06
    assert "trained twice" in m["arm_A_trained_on_CORRECTION"]
    # a full epoch is 29429 batches, so the cap never left epoch 0
    assert 6792 < 58858 // 2


def test_the_slice_is_entirely_A_initial(sl):
    m = sl["THE_MEASUREMENT"]
    assert m["first_base_arm_A_slice_pct"] == {"A": 100.0}
    assert m["arm_A_slice_is_A_initial_pct"] == 100.0
    assert m["share_of_all_A_initial_sequences_covered_pct"] == 98.7
    # and the whole corpus is NOT, which is what makes it a selection
    assert set(m["first_base_whole_corpus_pct"]) == {"A", "C", "G", "T"}


def test_the_gc_shift_is_recorded_with_its_sign(sl):
    m = sl["THE_MEASUREMENT"]
    assert m["gc_mean_shift_points"] == round(
        m["gc_mean_arm_A_slice_pct"] - m["gc_mean_whole_pct"], 2)
    assert m["gc_mean_shift_points"] < 0, "the slice must be AT-richer than the corpus"


def test_the_finding_does_not_overclaim_against_the_attribution_result(sl):
    w = sl["WHAT_THIS_MEANS"]
    assert "does NOT invalidate" in w["what_it_does_NOT_invalidate"] or \
           "the conditioning contrast" in w["what_it_does_NOT_invalidate"]
    assert "4.28" in w["what_it_does_NOT_invalidate"]
    assert "AT-rich 23 percent" in w["what_it_DOES_scope"]


def test_the_false_integrity_alarm_is_recorded_not_hidden(sl):
    c = sl["corpus_integrity"]
    assert c["matches_arm_A_run_manifest"] is True
    assert "PREDECESSOR" in c["my_own_false_alarm_recorded"]
    assert "58879" in c["my_own_false_alarm_recorded"]


def test_gc_as_a_proxy_is_declared_a_limit(sl):
    assert any("PROXY" in L for L in sl["honest_limits"])
    assert any("has not been run" in L for L in sl["honest_limits"])


def test_amendment_6_adds_a_control_that_can_invalidate_arm_b(amend_b):
    a = amend_b["AMENDMENT_6_DURATION_IS_CONFOUNDED_WITH_CORPUS_COVERAGE_AND_NEEDS_ITS_OWN_CONTROL"]
    assert "SHUFFLED-SLICE CONTROL" in a["now"]["new_control_arm"]
    assert "link 1" in a["now"]["where_it_runs"]
    assert "duration-plus-coverage" in a["now"]["how_it_is_read"]
    assert "unreportable" in a["now"]["this_control_can_make_arm_B_unreportable_as_specified"] or \
           "unreportable" in list(a["now"])[-1]


def test_amendment_6_explains_why_arm_b_is_not_simply_shuffled(amend_b):
    a = amend_b["AMENDMENT_6_DURATION_IS_CONFOUNDED_WITH_CORPUS_COVERAGE_AND_NEEDS_ITS_OWN_CONTROL"]
    assert "break the replication gate" in a["why_NOT_just_shuffle_arm_B"]


def test_the_shuffled_slice_control_is_declared_in_the_arms_ledger():
    """R6: declared at declaration time so a passing gate cannot retire it."""
    led = json.loads((Path(__file__).resolve().parents[1] / "soraya_runs"
                      / "arms-ledger.json").read_text(encoding="utf-8"))
    found = []

    def walk(o):
        if isinstance(o, dict):
            for k, v in o.items():
                if k == "cds-shuffled-slice-control-matched-duration":
                    found.append(v)
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)

    walk(led)
    assert len(found) == 1, "the control arm must be declared exactly once"
    arm = found[0]

    # STATE-AWARE 2026-12-25, and STRICTER than the version it replaces. This used to assert
    # status == "planned" with the message "it has produced no number". That was right until the
    # arm RAN: it executed in link 1 on 2026-12-14 (slug glm-cds-chain-l1, 6792/6792 steps) and
    # resolved to a number, so the old assertion had been demanding a FALSE state for ten days --
    # a permanently-red check, which is the condition that trains readers to discount red.
    #
    # What R6 actually protects is that a declared arm cannot EVAPORATE, and that it dies only by
    # its OWN executed evidence. Both are still enforced: exactly-once above, and below a
    # "measured" is required to carry the evidence that word claims. Flipping the literal to
    # "measured" would have satisfied the test while checking nothing -- the failure mode here is
    # an arm reading measured with no number, because that silently stops blocking its ceiling.
    assert arm["status"] in ("planned", "measured"), (
        "unknown arm status %r -- 'planned' blocks the ceiling criterion and 'measured' releases "
        "it, so a third value has no defined effect on R5." % arm["status"])

    if arm["status"] == "planned":
        assert "NOT YET RUN" in arm["evidence"]
        assert "100.0 pct A-initial" in arm["evidence"], "its reason must travel with it"
        assert arm.get("metric") is None, (
            "a 'planned' arm carries a metric %r, so one of the two is wrong" % arm.get("metric"))
    else:
        # MEASURED MUST MEAN A NUMBER EXISTS. Nothing else in the repo checked this.
        assert isinstance(arm.get("metric"), (int, float)), (
            "arm is 'measured' but its metric is %r. 'measured' releases the ceiling criterion, so "
            "a non-numeric metric means R5 was satisfied by a word rather than by a result."
            % arm.get("metric"))
        assert arm.get("resolved_at"), "a measured arm must record WHEN it resolved"
        # The bar field is "<path> <CLAUSE>", not a bare path -- caught by this assertion's first
        # draft, which treated the whole string as a filename. Verify BOTH halves: a measurement
        # cites a specific clause of a specific bar, and a clause name that appears in no bar is
        # as unre-checkable as a missing file.
        bar_path, _, clause = arm["bar"].partition(" ")
        bar = Path(__file__).resolve().parents[1] / bar_path
        assert bar.is_file(), (
            "the measured arm cites bar %r, which is absent -- a measurement graded against a bar "
            "that does not exist on disk cannot be re-checked" % bar_path)
        assert clause.strip(), (
            "the measured arm cites a bar FILE with no clause, so which rule graded it is unstated")
        assert clause.strip() in bar.read_text(encoding="utf-8"), (
            "the measured arm is graded by clause %r, which does not appear in %s -- so the bar it "
            "names cannot be the bar it was graded against" % (clause.strip(), bar_path))
        ev = arm["evidence"]
        # NOT a blanket ban on the string. This arm's evidence QUOTES its own prior state --
        # "The prior evidence string ended 'NOT YET RUN' ... correcting it here rather than
        # leaving a measured arm reading as unrun" -- which is exactly the provenance a ledger
        # should keep, and a `not in` check forbids it. What must not happen is the evidence
        # still READING as unrun, so the check is on how it ENDS.
        assert not ev.rstrip().rstrip(".").endswith("NOT YET RUN"), (
            "a measured arm's evidence still ENDS 'NOT YET RUN', so it reads as unrun whatever the "
            "status field says")
        assert "glm-cds-chain-l1" in ev, (
            "a measured arm's evidence must name the slug that produced it, so the number can be "
            "traced to a run rather than asserted")


@pytest.mark.skipif(not SLICE.exists(), reason="artifact absent")
def test_the_measurement_is_recheckable_when_the_corpus_is_present(sl):
    """The corpus is a 35 MB Kaggle output, not committed. Re-verify when it is on disk."""
    import hashlib, collections, statistics as st
    cand = list((Path(__file__).resolve().parents[1]).glob("**/glm_cds_cond_corpus.txt"))
    if not cand:
        pytest.skip("corpus not on disk; the structural claims above are what is enforced")
    raw = cand[0].read_bytes()
    assert hashlib.sha256(raw).hexdigest() == sl["corpus_integrity"]["pulled_sha256"]
    seqs = [s for s in raw.decode("ascii").split("\n") if s]
    slice_ = seqs[:13572]
    assert len(seqs) == sl["THE_MEASUREMENT"]["n_sequences"]
    assert all(s[0] == "A" for s in slice_)
    gc = lambda s: (s.count("G") + s.count("C")) / len(s)  # noqa: E731
    assert round(st.mean([gc(s) for s in slice_]) * 100, 2) == \
        sl["THE_MEASUREMENT"]["gc_mean_arm_A_slice_pct"]


# ------------------------------------------------------------ AMENDMENT_7

def test_training_is_unseeded_so_the_numeric_gate_was_unsafe():
    """The premise behind AMENDMENT_7: re-derived from the live template."""
    tpl = _TPL.read_text(encoding="utf-8")
    i = tpl.index("def step5_train")
    body = tpl[i:tpl.index("def _stub_arm_result")]
    # COMMENTS STRIPPED. step5_train now EXPLAINS why torch.manual_seed must not be used here (the
    # coverage control permutes with a private random.Random for exactly that reason), so a raw
    # substring search matches the prose about the rule and fails on the rule being documented.
    code = "\n".join(ln.split("#", 1)[0] for ln in body.splitlines())
    for seeder in ("manual_seed", "set_seed", "cuda.manual_seed", "use_deterministic"):
        assert seeder not in code, f"{seeder} appeared -- AMENDMENT_7's premise would be void"
    # and the permutation that DOES exist must use a private generator, never a global one
    assert "random.Random(" in code, "the control must permute from its own Mersenne state"


def test_the_replication_gate_is_now_code_identity_not_numeric(amend_b):
    a = amend_b["AMENDMENT_7_THE_REPLICATION_GATE_AS_WRITTEN_COULD_FAIL_A_CORRECT_RECIPE"]
    g = a["now"]["the_gate_becomes_CODE_IDENTITY"]
    assert "by CONSTRUCTION, not by numeric agreement" in g
    assert "ADDITIVE and DEFAULT to Arm A" in g
    assert "no longer a gate" in a["now"]["the_numeric_comparison_is_RETAINED_but_REPURPOSED"]
    assert "RETRAIN VARIANCE" in a["now"]["the_numeric_comparison_is_RETAINED_but_REPURPOSED"]


def test_arm_a_rests_on_one_trained_model_per_arm_and_says_so(amend_b):
    a = amend_b["AMENDMENT_7_THE_REPLICATION_GATE_AS_WRITTEN_COULD_FAIL_A_CORRECT_RECIPE"]
    w = a["now"]["why_that_matters_beyond_this_gate"]
    assert "ONE trained model per arm" in w
    assert "SAMPLING" in w and "NOT the training" in w


def test_the_wall_clock_cut_defect_is_recorded_with_its_number(amend_b):
    a = amend_b["AMENDMENT_7_THE_REPLICATION_GATE_AS_WRITTEN_COULD_FAIL_A_CORRECT_RECIPE"][
        "second_defect_the_wall_clock_cut_would_truncate_links_2_and_3"]
    assert "193.5" in a["measured"]
    assert a["re_derived_link_plan"]["total_h"] == 14.1
    assert a["re_derived_link_plan"]["share_of_30h_weekly_quota_pct"] == 47
    assert "12.6 h / 42 pct" in a["this_supersedes_the_12.6_h_figure"]


def test_the_wall_clock_cut_really_fires_at_193_5_in_the_template():
    tpl = _TPL.read_text(encoding="utf-8")
    assert "TIME_BUDGET_MIN = 430.0" in tpl
    assert round(430.0 * 0.45, 1) == 193.5
    # The cut is now PARAMETRISED (`train_cut_min`) because the hard-coded 0.45 fired at 193.5
    # regardless of the step cap and would have truncated chain links 2 and 3. The claim this test
    # exists to make -- that the DEFAULT is still exactly Arm A's 193.5 -- is asserted against the
    # live module rather than against a string literal that has moved.
    mod = _import_template()
    assert mod.TRAIN_BUDGET_MIN is None, "unset by default, so the default branch is taken"
    assert round(mod.TIME_BUDGET_MIN * 0.45, 1) == 193.5
    assert "if mins() > train_cut_min" in tpl
    assert "train_cut_min = TRAIN_BUDGET_MIN if TRAIN_BUDGET_MIN else TIME_BUDGET_MIN * 0.45" in tpl


def test_link_plan_arithmetic_is_consistent(amend_b):
    lp = amend_b["AMENDMENT_7_THE_REPLICATION_GATE_AS_WRITTEN_COULD_FAIL_A_CORRECT_RECIPE"][
        "second_defect_the_wall_clock_cut_would_truncate_links_2_and_3"]["re_derived_link_plan"]
    assert round(lp["total_min"] / 60, 1) == lp["total_h"]
    assert round(lp["total_h"] / 30.0 * 100) == lp["share_of_30h_weekly_quota_pct"]


def test_duration_plus_coverage_is_the_DEFAULT_label(amend_b):
    """The absence-of-evidence shape, caught a third time."""
    a = amend_b["AMENDMENT_7_THE_REPLICATION_GATE_AS_WRITTEN_COULD_FAIL_A_CORRECT_RECIPE"][
        "third_defect_amendment_6_had_the_absence_of_evidence_shape_too"]
    assert "DEFAULT label" in a["now"]
    assert "only UPGRADE" in a["now"]
    assert "3.00 points" in a["now"], "the upgrade must cite the equivalence bound"


def test_the_resume_must_not_re_probe(amend_b):
    a = amend_b["AMENDMENT_7_THE_REPLICATION_GATE_AS_WRITTEN_COULD_FAIL_A_CORRECT_RECIPE"][
        "fourth_defect_the_slice_count_was_off_by_12"]
    assert "cumulative_step - 6" in a["consequence_for_the_chain"]
    assert "13,572" in a["measured"]


def test_the_probe_loop_interaction_is_real_in_the_template():
    """Re-derive the off-by-12: the probe trains 0-5 and the main loop restarts at 0."""
    tpl = _TPL.read_text(encoding="utf-8")
    i = tpl.index("def step5_train")
    body = tpl[i:tpl.index("def _stub_arm_result")]
    # The counter still starts AFTER the probe; it is now written as a resume-aware default.
    assert "resume_step = int(_resume[\"step\"]) if _resume is not None else probe_steps" in body
    # And the off-by-six is now EXECUTED rather than inferred from loop text: the live schedule
    # function is asked directly, so this test fails if the mapping regresses.
    mod = _import_template()
    fresh = mod.link_visit_plan(6, 6792, 29429, 3, 6)
    assert (fresh["first_ep"], fresh["first_i"]) == (0, 0)
    assert (fresh["last_ep"], fresh["last_i"]) == (0, 6785)
    resumed = mod.link_visit_plan(6792, 47539, 29429, 3, 6)
    assert resumed["first_i"] == 6792 - 6 == 6786, "resume is at step - probe_steps, not at step"
    # so distinct batches = cap - probe_steps
    assert (6792 - 6) * 2 == 13572
