"""The chain kernel's resume contract.

Arm B is 88,287 optimizer steps and no single Kaggle session holds them, so it runs as a CHAIN.
A chain is only worth running if it is equivalent to one uninterrupted run, and "it added steps" is
NOT that check -- a link that silently skipped six batches, reset AdamW's moments, or reseeded
dropout would all add steps and all be wrong.

These tests pin the arithmetic half. The weight half is `scripts/kaggle/verify_resume_equivalence.py`.
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_TPL = _ROOT / "scripts" / "kaggle" / "cds_cond_kernel_template.py"


def _template():
    spec = importlib.util.spec_from_file_location("cds_tpl", _TPL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def tpl():
    return _template()


# Arm A's real geometry, from the committed run.
N_BATCHES = 29429          # 58,858 sequences // batch size 2
EPOCHS = 3
FULL = 88287               # n_batches * epochs
ARM_A_CAP = 6792
PROBE = 6


def test_the_schedule_geometry_matches_the_real_corpus(tpl):
    assert N_BATCHES * EPOCHS == FULL
    assert tpl.EPOCHS == EPOCHS
    assert tpl.STEP_CAP == ARM_A_CAP


def test_link_one_reproduces_arm_A_exactly(tpl):
    """Link 1 must BE Arm A -- same probe, same first visit, same last batch, same step count."""
    p = tpl.link_visit_plan(PROBE, ARM_A_CAP, N_BATCHES, EPOCHS, PROBE)
    assert p["runs_probe"] is True
    assert p["first_visit"] == 0
    assert (p["first_ep"], p["first_i"]) == (0, 0)
    # Arm A's main loop reached batch 6785, giving 6786 DISTINCT batches = 13,572 sequences.
    assert (p["last_ep"], p["last_i"]) == (0, 6785)
    assert p["last_visit_exclusive"] == ARM_A_CAP - PROBE == 6786
    assert p["n_steps_this_link"] == ARM_A_CAP - PROBE
    assert p["last_visit_exclusive"] * 2 == 13572


def test_a_resumed_link_does_NOT_run_the_probe(tpl):
    """Re-probing at every link would retrain batches 0-5 each time and inflate the step count."""
    p = tpl.link_visit_plan(ARM_A_CAP, 47539, N_BATCHES, EPOCHS, PROBE)
    assert p["runs_probe"] is False
    # It resumes at visit 6786, i.e. batch (cumulative_step - probe_steps), NOT batch 6792.
    assert p["first_visit"] == ARM_A_CAP - PROBE == 6786
    assert (p["first_ep"], p["first_i"]) == (0, 6786)


def test_resuming_at_the_raw_step_instead_of_the_visit_index_is_SIX_batches_wrong(tpl):
    """The off-by-six, pinned as a number so the fix cannot silently regress."""
    p = tpl.link_visit_plan(ARM_A_CAP, 47539, N_BATCHES, EPOCHS, PROBE)
    naive_batch = ARM_A_CAP            # what "resume at the step count" would pick
    assert naive_batch - p["first_i"] == PROBE
    assert p["first_i"] == 6786, "resume must be at step - probe_steps"


def test_the_links_CONCATENATE_to_the_uninterrupted_run(tpl):
    """The property that actually defines equivalence: no gap, no overlap, same total."""
    boundaries = [PROBE, ARM_A_CAP, 47539, FULL]
    plans = [tpl.link_visit_plan(a, b, N_BATCHES, EPOCHS, PROBE)
             for a, b in zip(boundaries, boundaries[1:])]
    # contiguous: each link starts exactly where the last ended
    for earlier, later in zip(plans, plans[1:]):
        assert later["first_visit"] == earlier["last_visit_exclusive"], "gap or overlap between links"
    # complete: the chain covers the uninterrupted window exactly
    assert plans[0]["first_visit"] == 0
    assert plans[-1]["last_visit_exclusive"] == FULL - PROBE
    # and the step counts sum to the whole run
    assert sum(p["n_steps_this_link"] for p in plans) == FULL - PROBE
    assert PROBE + sum(p["n_steps_this_link"] for p in plans) == FULL


def test_the_final_link_lands_on_the_last_batch_of_the_last_epoch(tpl):
    p = tpl.link_visit_plan(47539, FULL, N_BATCHES, EPOCHS, PROBE)
    assert p["last_ep"] == EPOCHS - 1 == 2
    assert p["last_visit_exclusive"] == FULL - PROBE == 88281
    # 88,281 visits + 6 probe steps = the full schedule
    assert p["last_visit_exclusive"] + PROBE == FULL


def test_a_link_spans_an_epoch_boundary_without_restarting_the_batch_index(tpl):
    """Epoch 1 begins at visit 29429; the plan must express that as (ep=1, i=0), not (0, 29429)."""
    p = tpl.link_visit_plan(PROBE + N_BATCHES, PROBE + N_BATCHES + 10, N_BATCHES, EPOCHS, PROBE)
    assert (p["first_ep"], p["first_i"]) == (1, 0)


# ---------------------------------------------------------------- refusals

def test_it_refuses_a_link_that_does_no_work(tpl):
    with pytest.raises(ValueError, match="does not advance"):
        tpl.link_visit_plan(ARM_A_CAP, ARM_A_CAP, N_BATCHES, EPOCHS, PROBE)


def test_it_refuses_a_link_starting_before_the_probe(tpl):
    with pytest.raises(ValueError, match="below probe_steps"):
        tpl.link_visit_plan(0, 100, N_BATCHES, EPOCHS, PROBE)


def test_it_refuses_a_target_past_the_end_of_the_schedule(tpl):
    with pytest.raises(ValueError, match="exceeds the schedule"):
        tpl.link_visit_plan(PROBE, FULL + 1, N_BATCHES, EPOCHS, PROBE)


def test_a_target_of_exactly_the_full_schedule_is_ALLOWED(tpl):
    """The boundary the refusal above must not over-reach -- FULL itself is reachable."""
    p = tpl.link_visit_plan(PROBE, FULL, N_BATCHES, EPOCHS, PROBE)
    assert p["n_steps_this_link"] == FULL - PROBE


# ================================================================= THE CODE-IDENTITY GATE
# Amendment 7 replaced the NUMERIC replication gate with a code-identity one, because training here
# is unseeded: a retrain is a fresh draw, so a correct recipe could miss a numeric bar. Code
# identity is only a real guarantee if the defaults genuinely take no new branch. These assert that.

def test_every_chain_parameter_defaults_to_arm_A(tpl):
    assert tpl.RESUME_FROM == "", "default must be a fresh start"
    assert tpl.LINK_TARGET_STEPS is None, "default must fall through to STEP_CAP"
    assert tpl.CHECKPOINT_OUT == "", "default must write no checkpoint"
    assert tpl.TRAIN_BUDGET_MIN is None, "default must fall through to TIME_BUDGET_MIN * 0.45"


def test_the_default_training_cut_is_still_exactly_arm_As_193_5(tpl):
    """The hard-coded cut fired at 193.5 regardless of the step cap; the default must still be it."""
    cut = tpl.TRAIN_BUDGET_MIN if tpl.TRAIN_BUDGET_MIN else tpl.TIME_BUDGET_MIN * 0.45
    assert round(cut, 1) == 193.5


def test_at_defaults_the_schedule_is_arm_As_schedule(tpl):
    """The whole code-identity claim, reduced to the one thing that decides what gets trained."""
    plan = tpl.link_visit_plan(6, tpl.STEP_CAP, N_BATCHES, tpl.EPOCHS, 6)
    assert plan["runs_probe"] is True
    assert (plan["first_ep"], plan["first_i"]) == (0, 0)
    assert (plan["last_ep"], plan["last_i"]) == (0, 6785)
    assert plan["n_steps_this_link"] == tpl.STEP_CAP - 6


def test_the_resume_branch_is_guarded_and_the_fresh_draw_is_the_default_side():
    body = _step5_body()
    assert "if _resume is None:" in body
    assert "peft_model = get_peft_model(model, LoraConfig(task_type=\"CAUSAL_LM\", **LORA))" in body
    assert "PeftModel.from_pretrained(model, ck_in" in body
    # is_trainable is load-bearing: the default loads for inference with requires_grad False.
    assert "is_trainable=True" in body


def test_a_resumed_link_does_not_re_measure_the_rate_gate():
    body = _step5_body()
    assert "per_step = None" in body, "a resumed link has no fresh rate measurement to project from"
    assert "elif per_step is not None and projected > train_cut_min:" in body


def test_the_checkpoint_is_written_only_when_asked_and_BEFORE_the_merge():
    """Order is correctness: merge_and_unload folds the adapter into the base and returns it, so
    after the merge there is no separable adapter left to checkpoint."""
    body = _step5_body()
    i_ck = body.index("if ck_out:")
    i_merge = body.index("merged = peft_model.merge_and_unload()")
    assert i_ck < i_merge, "checkpointing after the merge would save nothing resumable"


def test_a_short_link_is_recorded_as_a_shortfall_not_as_a_finished_link():
    body = _step5_body()
    assert 'if step < total_steps:' in body
    assert 'note("link_shortfall"' in body
    assert "do NOT read this link as complete" in body


def _step5_body():
    tpl_text = _TPL.read_text(encoding="utf-8")
    i = tpl_text.index("def step5_train")
    return tpl_text[i:tpl_text.index("def _stub_arm_result")]


def test_the_chain_params_are_inert_on_kaggle_by_construction():
    """Kaggle's push API carries no env field, so remotely each read can only return its default."""
    tpl_text = _TPL.read_text(encoding="utf-8")
    for var, default in (("CDS_RESUME_FROM", '""'), ("CDS_LINK_TARGET_STEPS", '"0"'),
                         ("CDS_CHECKPOINT_OUT", '""'), ("CDS_TRAIN_BUDGET_MIN", '"0"')):
        assert 'os.environ.get("%s", %s)' % (var, default) in tpl_text, var


# ========================================================== THE EQUIVALENCE HARNESS (subprocess)
# Driven as a CHILD PROCESS on purpose. On this host `tempfile.mkdtemp()` segfaults once **peft** is
# imported (measured per-import: torch exit 0, transformers exit 0, accelerate exit 0, peft exit
# 139), so heavy-library work is kept out of the pytest process entirely. An earlier version of this
# comment blamed torch; that was wrong, and the suite's ~172 torch tests living happily beside
# `tmp_path` was the evidence against it.

import subprocess  # noqa: E402

_HARNESS = _ROOT / "scripts" / "kaggle" / "verify_resume_equivalence.py"


def _peft_available():
    """Locate peft WITHOUT importing it.

    `import peft` at COLLECTION time is itself the hazard: once peft is imported, pytest's own
    `tmp_path` fixture access-violates inside `pathlib.mkdir`, so an unrelated LATER test file dies
    with exit 139. Measured here: this file plus tests/test_glm_cds_cond_corpus.py crashed in either
    order while each passed alone, and the native traceback pointed at `_pytest/tmpdir.py
    getbasetemp` -- the same mkdir-under-temp locus as the `tempfile.mkdtemp` segfault recorded in
    verify_resume_equivalence.py. peft is the trigger, NOT torch (per-import: torch exit 0, peft
    exit 139), so the fix is not "keep torch out" but "do not import peft".
    `find_spec` resolves the module without executing it, so peft never runs in this process.
    """
    return importlib.util.find_spec("peft") is not None


needs_peft = pytest.mark.skipif(
    not _peft_available(),
    reason="peft absent; it is a [dev] extra -- `uv sync --extra dev`. Its ABSENCE is why this "
           "gate exists: without it the dry-run silently degenerates to the stub's identity "
           "wrapper and the adapter round-trip never executes.")


def _run_harness(*args, timeout=600):
    return subprocess.run(
        [sys.executable, str(_HARNESS), "--work-dir",
         str(_ROOT / "_eqwork_pytest"), *args],
        capture_output=True, text=True, timeout=timeout, cwd=str(_ROOT))


def test_the_harness_exists_and_documents_what_equivalence_means():
    txt = _HARNESS.read_text(encoding="utf-8")
    assert "equivalent to *an uninterrupted run of itself*" in txt
    assert "SEEDS ITSELF" in txt, "the seed must be declared a property of the test, not the kernel"
    assert "mkdtemp" in txt, "the host fault that bit this harness must stay recorded"


@needs_peft
def test_a_chained_run_is_BIT_IDENTICAL_to_an_uninterrupted_one():
    r = _run_harness()
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    out = r.stdout[r.stdout.index("{"):]
    assert '"EQUIVALENT": true' in out.replace("True", "true"), out
    assert '"first_half_agrees": true' in out.replace("True", "true"), (
        "the halves must agree, or the divergence is upstream of the resume and this run says "
        "nothing about the resume at all")


@needs_peft
def test_every_guarantee_severed_in_turn_BREAKS_equivalence_and_a_step_count_misses_ALL_of_them():
    """Non-vacuity, and the headline finding: all five breakages leave the step count correct."""
    r = _run_harness("--all-breakages", timeout=900)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    assert "EQUIVALENCE_VERIFIED_AND_NON_VACUOUS" in r.stdout
    i = r.stdout.index("[\n")
    rows = json.loads(r.stdout[i:r.stdout.index("\n]", i) + 2])
    clean, broken = rows[0], rows[1:]
    assert clean["break_mode"] is None and clean["EQUIVALENT"] is True
    assert len(broken) == 5, "every declared breakage must be exercised"
    for row in broken:
        assert row["EQUIVALENT"] is False, "%s did not break equivalence" % row["break_mode"]
        # The whole argument for this harness, asserted rather than claimed.
        assert row["step_counts_agree"] is True, (
            "%s changed the step count, so a cheap check would have caught it; the interesting "
            "property is that it does NOT" % row["break_mode"])


@needs_peft
def test_the_checkpoint_refusals_fire_and_the_happy_path_still_loads():
    r = _run_harness("--check-refusals")
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    assert "ALL_REFUSALS_FIRE_AND_THE_HAPPY_PATH_STILL_LOADS" in r.stdout


def test_the_checkpoint_path_is_PER_ARM_so_a_two_arm_chain_is_possible():
    """Both training arms share one step5_train. One checkpoint path for both would make the
    cross-arm refusal fire on every legitimate two-arm resume."""
    body = _step5_body()
    assert 'ck_out = (CHECKPOINT_OUT if arm_name == "cond" else CHECKPOINT_OUT + "_" + arm_name)' in body
    # RE-POINTED 2026-12-13, not weakened. The expression became an if/elif/else when AUTO
    # discovery landed, so the single-line form no longer exists; the PROPERTY it pinned does, and
    # the AUTO branch gets its own assertion below rather than silently widening this one.
    assert 'ck_in = RESUME_FROM if arm_name == "cond" else RESUME_FROM + "_" + arm_name' in body
    assert 'elif RESUME_FROM == "AUTO":' in body
    assert 'ck_in = resolve_resume_root(RESUME_FROM, arm_name)' in body
    # and the convention matches the adapter/merged dirs it sits beside
    assert 'adapter_dir = ADAPTER if arm_name == "cond" else ADAPTER + "_" + arm_name' in body


# ===================================================== THE REAL-PATH RESUME CHECK (2026-12-13)
# The equivalence harness runs its OWN loop over a tiny GPT2 and borrows only the save/load
# functions. That leaves the code that actually SHIPS -- `step5_train` -- checked at "a link added
# steps" strength on optimizer and RNG continuity, which is the exact weakness this whole arm
# exists to refuse. So the emitted kernel was driven twice through `dryrun_kernel.py`, one-shot
# 12->24 against chained 12->18->24, and the resulting adapters compared:
#
#   cond            f89a72bef5d83f7448545fc6f2d443d3...  IDENTICAL on both paths
#   bare_padmasked  9521238d96df8e46cc5c56c615f0dec7...  IDENTICAL on both paths
#
# non-vacuous: severing ONLY the RNG restore (2 lines) made both arms DIFFER while `steps_done`
# stayed 24 on every run -- the project's own thesis, now measured on the real kernel rather than
# on the harness. Non-trivial: steps 12/18/24 are 3 distinct digests, and the two arms differ from
# each other. It needed `CDS_DRYRUN_SEED`, because `_stub_model` draws its base from the unseeded
# global RNG, so each process had a different base and no cross-process comparison was possible.


def test_dryrun_seed_cannot_affect_a_real_run(tpl):
    """The base pin must be unreachable unless STUB_MODEL is set, which a real run never sets."""
    assert tpl.DRYRUN_SEED is None, "with CDS_DRYRUN_SEED unset the pin must be absent entirely"
    body = _TPL.read_text(encoding="utf-8")
    i = body.index("def step4_model")
    j = body.index("def step5_train")
    step4 = body[i:j]
    assert "if STUB_MODEL:" in step4
    seed_at = step4.index("torch.manual_seed(DRYRUN_SEED)")
    stub_at = step4.index("if STUB_MODEL:")
    # the real-model branch begins at the post-stub os.makedirs(HF...)
    real_at = step4.index("os.makedirs(HF")
    assert stub_at < seed_at < real_at, (
        "the seed must sit INSIDE the STUB_MODEL branch; outside it, it would pin a real run's "
        "LoRA draw and silently break the unseeded-training property amendment 7 depends on"
    )


def test_checkpoint_selfverifies_at_save_time_and_raises_on_mismatch():
    """A resume fault must surface at link 1, not at link 2 after ~3 h of a shared weekly quota."""
    body = _TPL.read_text(encoding="utf-8")
    i = body.index("def save_chain_checkpoint")
    save = body[i:body.index("def load_chain_checkpoint")]
    assert "weights_only=False" in save and 'chain_state.pt", map_location' in save, \
        "the checkpoint must be RE-READ from disk, not trusted from the in-memory blob"
    for expected in ("different trainable_digest", "does not round-trip", "raise"):
        assert expected in save, f"save-time self-verification lost its {expected!r} check"


def test_cuda_rng_arm_reports_not_exercised_rather_than_passing():
    """A green CPU run must never read as evidence that the CUDA RNG path works.

    `rng_cuda` is saved and restored only under `torch.cuda.is_available()`, and this host has no
    CUDA at all (measured: available False, device_count 0), so that branch has never executed
    anywhere -- while LoRA dropout on the T4 draws from exactly that generator.
    """
    body = _TPL.read_text(encoding="utf-8")
    assert "NOT_EXERCISED_NO_CUDA_ON_THIS_HOST" in body, (
        "the no-CUDA case must be recorded as NOT RUN; reporting it as a pass would make the one "
        "untested property look verified"
    )
    i = body.index("def save_chain_checkpoint")
    save = body[i:body.index("def load_chain_checkpoint")]
    assert save.index("rng_cuda_roundtrip\"] = True") < save.index("NOT_EXERCISED_NO_CUDA"), \
        "the real round-trip must be the CUDA branch and the marker the else branch"


# ======================================= THE REAL-KERNEL DRIVER'S OWN CONTRACT (2026-12-13)
# `scripts/kaggle/verify_chain_on_real_kernel.py` is the gate between the re-implemented harness
# and the kernel that ships. These tests are static reads of its source -- no torch, no subprocess
# -- and they exist because the driver's FIRST version was itself broken in the exact way this arm
# refuses: it built an env dict and never passed it, so no CDS_* variable reached the kernel, every
# link ran as a plain dry run, and the resulting absent checkpoints were reported as
# PRECONDITION_FAILED_RUNS_NOT_REPRODUCIBLE. A broken harness produced a confident verdict about
# the code under test.

_DRIVER = _ROOT / "scripts" / "kaggle" / "verify_chain_on_real_kernel.py"


def test_the_real_kernel_driver_exists_and_compares_against_an_UNINTERRUPTED_run():
    """The baseline must be a fresh run, not a second resume.

    Resume-vs-resume is strictly weaker and in a way that matters: anything applied identically on
    every resume CANCELS, so a consistent step-to-visit error gives identical digests on both
    paths, and the first boundary -- fresh `get_peft_model` plus the rate probe, against
    `PeftModel.from_pretrained` with the probe skipped -- is never crossed at all.
    """
    src = _DRIVER.read_text(encoding="utf-8")
    assert "_link(kernel, work, f\"{tag}_fresh\", target=TARGET, out=fresh)" in src, \
        "the baseline link must pass NO resume= argument"
    assert "resume=mid" in src, "the chained path must actually resume"


def test_the_real_kernel_driver_passes_its_env_to_the_subprocess():
    """The measured defect: an env dict built and discarded makes every link a plain dry run."""
    src = _DRIVER.read_text(encoding="utf-8")
    i = src.index("subprocess.run([sys.executable, str(DRYRUN)")
    call = src[i:src.index(")", src.index("text=True", i))]
    assert "env=env" in call, (
        "subprocess.run must receive env=env; without it CDS_RESUME_FROM / CDS_LINK_TARGET_STEPS / "
        "CDS_CHECKPOINT_OUT never reach the kernel and the driver silently measures nothing"
    )


def test_the_real_kernel_driver_refuses_a_link_that_wrote_no_checkpoint():
    """Exit code alone would have missed it -- the broken links all exited 0."""
    src = _DRIVER.read_text(encoding="utf-8")
    assert "exited 0 but wrote NO checkpoint" in src, \
        "a link that succeeds without writing its checkpoint must refuse, not return"
    assert "never saw CDS_CHECKPOINT_OUT" in src, \
        "the refusal must name the likely cause so it is not re-diagnosed from scratch"


def test_the_real_kernel_driver_requires_reproducible_fresh_runs_first():
    """Without the precondition, a later difference is not attributable to the resume."""
    src = _DRIVER.read_text(encoding="utf-8")
    assert "PRECONDITION_FAILED_RUNS_NOT_REPRODUCIBLE" in src
    assert src.index("precondition_two_fresh_runs_agree") < src.index("_run_pair(kernel, work"), \
        "the precondition must be checked BEFORE the comparison it licenses"


def test_the_real_kernel_driver_severs_both_restored_properties():
    """One sever is not a sensitivity check: RNG and optimizer are separate guarantees."""
    src = _DRIVER.read_text(encoding="utf-8")
    assert '"no-rng-state"' in src and '"no-optimizer-state"' in src
    assert "step_count_still_correct" in src, (
        "each breakage must record that the STEP COUNT stayed right -- that is the whole claim: "
        "every way a link can be wrong still produces the right number of steps"
    )


def test_the_chain_preflight_runs_before_training_and_only_in_chain_mode():
    """A CUDA fault must cost seconds at kernel start, not an arm's training plus a burned slug."""
    body = _TPL.read_text(encoding="utf-8")
    i = body.index("def step1_imports")
    step1 = body[i:body.index("def step2_eval_reference")]
    assert "chain_preflight_ok" in step1, "the preflight must live in step1, before step4/step5"
    assert "if RESUME_FROM or CHECKPOINT_OUT or LINK_TARGET_STEPS:" in step1, \
        "a plain Arm A run must not pay for it"
    assert "optimizer restored with EMPTY state" in step1, \
        "an empty-moment restore is the silent failure the preflight exists to catch"


# ===================================================== THE SHIPPABLE LINK (2026-12-13, bar A8)
# Everything above verifies an ENV-DRIVEN chain. Kaggle's push API has no env field, so the artifact
# that ships is a BAKED kernel and these pin the two things that makes possible: the arm catalogue
# (so a link can select its arms) and AUTO checkpoint discovery (so a link can find the previous
# link's output under an unpredictable mount).


def test_the_default_arm_selection_is_still_exactly_arm_A(tpl):
    """The code-identity gate is about the DEFAULT path. A catalogue entry nothing selects is not
    on it -- but that is only true while TRAIN_ARMS still resolves to Arm A's own two arms."""
    assert [a["name"] for a in tpl.TRAIN_ARMS] == ["cond", "bare_padmasked"]
    assert tpl.LINK_ARMS == ""
    assert tpl.LINK_SCORE == ""
    assert tpl.TRAIN_ARMS[0] is tpl.ARM_CATALOGUE["cond"]
    assert tpl.TRAIN_ARMS[1] is tpl.ARM_CATALOGUE["bare_padmasked"]


def test_the_coverage_control_is_conditioned_exactly_like_arm_A(tpl):
    """It must differ from `cond` in ORDER ALONE. A different context_bp would make it a second
    variable and it would stop being a control for coverage."""
    cond, shuf = tpl.ARM_CATALOGUE["cond"], tpl.ARM_CATALOGUE["cond_shuffled"]
    assert shuf["context_bp"] == cond["context_bp"] is None
    assert shuf["shuffle_seed"] == tpl.SHUFFLE_SEED == 4242
    assert cond["shuffle_seed"] is None
    assert shuf["score_label"] == "finetuned_shuffled_slice" != cond["score_label"]


def test_the_permutation_never_touches_torchs_global_rng(tpl):
    """THE AMENDMENT_7 RAIL. Training is unseeded by design -- that is why the replication gate
    became code identity. `torch.manual_seed` here would seed the LoRA init as a side effect and
    silently convert this arm into a seeded one, with every log line still reading correctly."""
    body = _step5_body()
    assert "random.Random(_shuffle_seed).shuffle(seqs)" in body
    # COMMENTS STRIPPED FIRST. The first version of this assertion failed on its own explanatory
    # comment, which names `torch.manual_seed` as the thing not to do -- a predicate that matches
    # the prose about it rather than the code is the self-referential trap in reverse. The claim is
    # about executable lines, so only those are searched.
    code = "\n".join(ln.split("#", 1)[0] for ln in body.splitlines())
    assert "manual_seed" not in code
    # and the copy, so the permutation cannot leak into a later arm
    assert "seqs = list(seqs)" in body


def test_an_unknown_link_arm_is_refused_rather_than_dropped():
    """A silently dropped arm name trains fewer arms than the link plan says and reports it
    nowhere -- the exact shape of the smoke runner's swallowed-variant defect."""
    import os as _os
    import importlib.util as _ilu
    env_before = _os.environ.get("CDS_LINK_ARMS")
    _os.environ["CDS_LINK_ARMS"] = "cond,not_an_arm"
    try:
        spec = _ilu.spec_from_file_location("cds_tpl_bad", _TPL)
        mod = _ilu.module_from_spec(spec)
        with pytest.raises(SystemExit) as e:
            spec.loader.exec_module(mod)
        assert "not_an_arm" in str(e.value)
    finally:
        if env_before is None:
            _os.environ.pop("CDS_LINK_ARMS", None)
        else:
            _os.environ["CDS_LINK_ARMS"] = env_before


def test_resolve_resume_root_passes_a_real_path_through_untouched(tpl):
    assert tpl.resolve_resume_root("/some/explicit/dir") == "/some/explicit/dir"
    assert tpl.resolve_resume_root("") == ""


def test_resolve_resume_root_refuses_zero_and_many_and_a_flattened_adapter(tpl, tmp_path):
    # zero
    (tmp_path / "empty").mkdir()
    with pytest.raises(SystemExit) as e:
        tpl.resolve_resume_root("AUTO", input_root=str(tmp_path / "empty"))
    assert "no chain_state.pt" in str(e.value)

    # exactly one, but the adapter directory did not survive the transport
    flat = tmp_path / "flat" / "ck"
    flat.mkdir(parents=True)
    (flat / "chain_state.pt").write_bytes(b"x")
    with pytest.raises(SystemExit) as e:
        tpl.resolve_resume_root("AUTO", input_root=str(tmp_path / "flat"))
    assert "FLATTENING" in str(e.value), "a dropped adapter/ must be reported as TRANSPORT, not " \
                                         "as a missing checkpoint"

    # exactly one, complete -> returns it
    (flat / "adapter").mkdir()
    got = tpl.resolve_resume_root("AUTO", input_root=str(tmp_path / "flat"))
    assert got.endswith("/ck") and Path(got).is_dir()

    # many, with no arm to disambiguate by
    second = tmp_path / "flat" / "ck2"
    (second / "adapter").mkdir(parents=True)
    (second / "chain_state.pt").write_bytes(b"x")
    with pytest.raises(SystemExit) as e:
        tpl.resolve_resume_root("AUTO", input_root=str(tmp_path / "flat"))
    assert "2 checkpoints" in str(e.value)


def test_two_checkpoints_are_the_NORMAL_case_and_the_recorded_arm_picks_one(tpl, tmp_path):
    """Link 1 trains the conditioned arm BESIDE the coverage control and writes a checkpoint for
    EACH, so its output carries two. Without arm-aware discovery every later link would refuse its
    own predecessor -- a defect that would only have surfaced on Kaggle, at link 2, after link 1's
    quota was already spent."""
    torch = pytest.importorskip("torch")
    root = tmp_path / "mount"
    for name, arm in (("chain_ck", "cond"), ("chain_ck_cond_shuffled", "cond_shuffled")):
        d = root / "prev-link" / name
        (d / "adapter").mkdir(parents=True)
        torch.save({"contract": tpl.CHAIN_CONTRACT, "arm": arm, "step": 6792},
                   str(d / "chain_state.pt"))
    got = tpl.resolve_resume_root("AUTO", "cond", input_root=str(root))
    assert got.endswith("/chain_ck"), got
    other = tpl.resolve_resume_root("AUTO", "cond_shuffled", input_root=str(root))
    assert other.endswith("/chain_ck_cond_shuffled"), other
    # and an arm present in NEITHER checkpoint still refuses rather than picking the first
    with pytest.raises(SystemExit) as e:
        tpl.resolve_resume_root("AUTO", "bare_padmasked", input_root=str(root))
    assert "2 checkpoints" in str(e.value)


def test_a_training_only_link_says_so_instead_of_looking_like_a_scoring_failure():
    body = _TPL.read_text(encoding="utf-8")
    assert 'if LINK_SCORE == "none":' in body
    assert '"scoring_skipped_by_design"' in body
    # and it must sit BEFORE the scoring call, or it skips nothing
    assert body.index('if LINK_SCORE == "none":') < body.index("step6_score(cli, merged_paths, dev)")


# ===================================================== THE BAKE (2026-12-13, bar AMENDMENT_8B)
# Kaggle's push API has no env field, so the artifact that ships is a BAKED kernel. A bake that
# matched nothing would emit a kernel that LOOKS baked and runs as Arm A remotely -- which is what
# the unbaked kernel does, so no downstream signal could tell the two apart. These pin the refusals.

def _builder():
    spec = importlib.util.spec_from_file_location(
        "cds_builder", _ROOT / "scripts" / "kaggle" / "build_glm_cds_capacity_kernel.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_bake_rewrites_exactly_one_default_per_knob():
    b = _builder()
    body = 'A = os.environ.get("CDS_RESUME_FROM", "")\nB = os.environ.get("CDS_LINK_ARMS", "")\n'
    out, changed = b.bake_link(body, {"CDS_RESUME_FROM": "AUTO", "CDS_LINK_ARMS": "cond"})
    assert 'os.environ.get("CDS_RESUME_FROM", "AUTO")' in out
    assert 'os.environ.get("CDS_LINK_ARMS", "cond")' in out
    assert len(changed) == 2
    assert len(out.splitlines()) == len(body.splitlines())


def test_bake_refuses_a_knob_that_is_not_a_cds_env_default():
    b = _builder()
    with pytest.raises(SystemExit) as e:
        b.bake_link('x = 1\n', {"STEP_CAP": "99"})
    assert "not bakeable" in str(e.value)


def test_bake_refuses_a_value_that_would_break_the_string_literal():
    b = _builder()
    body = 'A = os.environ.get("CDS_RESUME_FROM", "")\n'
    with pytest.raises(SystemExit) as e:
        b.bake_link(body, {"CDS_RESUME_FROM": 'a"b'})
    assert "quote" in str(e.value)


def test_bake_refuses_zero_matches_rather_than_emitting_an_unbaked_kernel():
    """THE FAILURE THAT MATTERS. A zero-match bake is indistinguishable downstream from no bake at
    all: the kernel runs Arm A on Kaggle and burns a slug."""
    b = _builder()
    with pytest.raises(SystemExit) as e:
        b.bake_link('nothing here\n', {"CDS_RESUME_FROM": "AUTO"})
    assert "expected exactly 1" in str(e.value)


def test_the_link_1_recipe_is_the_bars_link_1():
    """The recipe is the single source for link 1's numbers, so it must match the bar it implements:
    6792 cumulative steps, the conditioned arm beside the coverage control, and a checkpoint out."""
    r = _builder().LINK_RECIPES["1"]
    assert r["CDS_LINK_TARGET_STEPS"] == "6792"
    assert r["CDS_LINK_ARMS"] == "cond,cond_shuffled"
    assert r["CDS_CHECKPOINT_OUT"].startswith("/kaggle/working/")
    assert "CDS_RESUME_FROM" not in r, "link 1 starts fresh; a resume here would be Arm A's own run"
    assert "CDS_LINK_SCORE" not in r, "link 1 is the scored gate link"
    # THIS PIN WENT STALE ON 2026-12-14 AND WAS RED FOR A DAY, which is worth recording rather than
    # quietly correcting. It asserted {smoke1, smoke2, 1} on the premise that "links 2 and 3 are
    # deliberately absent: the per-step rate past 6792 has never been measured". That premise was
    # overtaken the moment link 1 FINISHED and size_cds_chain_links.py derived the split from its own
    # wall-clock rate -- recipes 2 and 3 were then added, with their derivation recorded in the
    # builder, and nobody updated the pin. A widened scope falsifies the limit that bounded the old
    # scope, and the drift under-claims, so nothing else caught it.
    #
    # The pin is KEPT because its real job survives: the recipe set is explicit, so a recipe cannot
    # be added silently. What it must no longer assert is the 2026-12-13 membership.
    # SECOND DRIFT, same shape, found 2026-12-24 while running this file after an unrelated edit to
    # size_cds_chain_links.py. Four more recipes landed with their own arms and nobody updated the
    # pin: base-at-blockA-seeds (8fa22840), base-scoreonly-probe (d429db17), base-n45 (2a176f20) and
    # retrain-replicate (d22eaefb). Each is a deliberate, separately-recorded arm, so the additions
    # are legitimate and it is the MEMBERSHIP that was stale -- exactly as the note above predicted
    # would keep happening. Updated rather than left red: a permanently-red suite trains readers to
    # discount red, which is the standing lesson this repo records about its own test surface.
    assert set(_builder().LINK_RECIPES) == {
        "smoke1", "smoke2", "1", "2", "3", "scoreonly-a", "scoreonly-b",
        "base-at-blockA-seeds", "base-scoreonly-probe", "base-n45", "retrain-replicate"}


def test_the_emitted_link_kernel_differs_from_the_default_in_exactly_the_baked_lines():
    """Checked against the real emitted artifacts, not a synthetic body."""
    kd = _ROOT / "scripts" / "kaggle" / "glm_cds_cond_kernel.py"
    kl = _ROOT / "scripts" / "kaggle" / "glm_cds_cond_link1_kernel.py"
    if not (kd.is_file() and kl.is_file()):
        pytest.skip("emit both kernels first")
    a = kd.read_text(encoding="utf-8").splitlines()
    c = kl.read_text(encoding="utf-8").splitlines()
    assert len(a) == len(c)
    diff = [i for i, (x, y) in enumerate(zip(a, c)) if x != y]
    assert len(diff) == 4, "expected 4 baked lines, got %d: %s" % (len(diff), diff)
    for i in diff:
        assert "os.environ.get(\"CDS_" in c[i], "line %d is not a CDS_ env default: %r" % (i, c[i])


# ===================================================== SIZING THE REMAINING LINKS (2026-12-13)
# The bar freezes link 1 at 6792 and the endpoint at 88287 and deliberately does NOT freeze the
# middle split, because the per-step rate past 6792 has never been measured. These pin the two
# properties that make measuring it safe: the stub cannot size a GPU chain, and the SCORING link
# gets the headroom.

def _sizer():
    spec = importlib.util.spec_from_file_location(
        "cds_sizer", _ROOT / "scripts" / "kaggle" / "size_cds_chain_links.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_the_sizer_refuses_to_size_a_gpu_chain_from_a_stub_run():
    m = _sizer()
    with pytest.raises(SystemExit) as e:
        m.measured_rate({"dryrun_scope": {"covered_steps": "0-7"}, "steps": []})
    assert "STUB" in str(e.value)


def test_the_sizer_reproduces_the_bars_own_split_at_arm_As_measured_rate():
    """An independent check on the arithmetic: at 0.424 s/step the bar projected link 2 at 'about
    47600' cumulative. The sizer loads link 2 further than that on purpose (see the next test), so
    what is checked here is that both links together reach the frozen endpoint and no further."""
    p = _sizer().plan(6792, 0.424)
    assert p["three_links_suffice"] is True
    assert [L["link"] for L in p["links"]] == [2, 3]
    assert p["links"][-1]["target"] == 88287, "the chain must end at the schedule's own ceiling"
    assert p["links"][0]["target"] < 88287
    assert sum(L["train_steps"] for L in p["links"]) == 88287 - 6792


def test_the_scoring_link_gets_the_headroom_not_an_even_split():
    """A shortfall on the FINAL link costs the 20-cell grid, which is what makes the duration
    contrast readable at all -- so link 2, which scores nothing and therefore has the larger
    capacity, carries the larger share."""
    m = _sizer()
    p = m.plan(6792, 0.424)
    l2, l3 = p["links"]
    assert l2["train_steps"] > l3["train_steps"], "the training-only link must carry more"
    total = l3["train_min"] + 20 * m.CELL_MIN + m.STARTUP_MIN
    assert total < m.TIME_BUDGET_MIN, "link 3 does not fit its own budget: %.1f" % total
    assert m.TIME_BUDGET_MIN - total > 60, "less than an hour of slack on the scoring link"


def test_the_sizer_says_so_when_three_links_cannot_reach_the_end():
    """A slower-than-projected rate must surface as 'more links needed', never as a quietly lower
    endpoint -- the endpoint is frozen and only the number of links may move."""
    p = _sizer().plan(6792, 2.0)      # ~5x slower than Arm A measured
    assert p["three_links_suffice"] is False
    assert "DO NOT REACH 88287" in p["note"]
    assert [L["link"] for L in p["links"]] == [2]
