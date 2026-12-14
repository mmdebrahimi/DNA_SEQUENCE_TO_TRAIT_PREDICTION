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
    assert 'ck_in = (RESUME_FROM if arm_name == "cond" else RESUME_FROM + "_" + arm_name)' in body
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
