"""Prove a CHAINED run is equivalent to an UNINTERRUPTED one -- not merely that it added steps.

WHY THIS EXISTS. Arm B is 88,287 optimizer steps and no single Kaggle session holds them, so it
runs as a chain of links. Every way a link can be wrong still produces more steps than it started
with: a link that re-draws its LoRA adapter, or restarts AdamW with zero moments, or reseeds
dropout, or skips six batches, all "work". So the acceptance check cannot be a step count.

WHAT EQUIVALENCE MEANS HERE, stated precisely because the obvious reading is unachievable. Training
in this kernel is UNSEEDED -- there is no manual_seed anywhere in it -- so two runs of Arm A do not
agree either, and "bit-identical to Arm A" is impossible by construction. What the chain must be is
equivalent to *an uninterrupted run of itself*. This harness therefore SEEDS ITSELF (the seed is a
property of the test, never of the kernel) so that the comparison is possible at all, then runs the
same work two ways and demands the final trainable weights agree BIT FOR BIT:

    A: train N steps straight through.
    B: train N/2, checkpoint, tear the model down, rebuild, resume, train N/2 more.

The base model is rebuilt from a FIXED state_dict on disk, which is the faithful analogue of Kaggle
re-loading the same pretrained checkpoint on the next session.

NON-VACUITY IS PART OF THE DELIVERABLE. A test that cannot fail proves nothing, so `--break <mode>`
deliberately severs each guarantee in turn and the harness asserts the comparison then FAILS. All
four breakages are replayed by `tests/test_cds_chain_resume.py`.

A HOST FACT THIS HARNESS HAD TO WORK AROUND, measured here 2026-12-13 and reusable: on this
machine `tempfile.mkdtemp()` raises a Windows ACCESS VIOLATION (hard segfault, exit 139) once
**peft** is imported -- even when given an explicit `dir=` -- while `os.makedirs` on the same path
is fine, and `safetensors.save_file` on its own is fine.

ATTRIBUTED BY MEASUREMENT, AND MY FIRST ATTRIBUTION WAS WRONG. This docstring said "once torch is
imported" for a day. Per-import, `import X` then `mkdtemp`: torch **exit 0**, transformers
**exit 0**, accelerate **exit 0**, peft **exit 139**. So torch is harmless and peft alone is the
trigger -- which is also why the suite's ~172 torch tests have always coexisted with `tmp_path`
fixtures, a fact the torch wording could not explain and should have been checked against. The
locus is `mkdtemp` specifically, not temp-dir creation: `os.makedirs` under the same peft import
returns exit 0. It is adjacent to, but NOT the same as, the access-violation family CLAUDE.md warns
about for "the full suite while a torch job holds a model" -- that one is about a model being held.

The REMEDY is unchanged by the correction, because it never depended on which library it was: no
tempfile anywhere below -- deterministic work directory, created and removed explicitly. The first
version of this harness died there with NO output at all, which reads exactly like a failure of the
thing under test rather than of the scaffolding around it.

Run:  uv run python scripts/kaggle/verify_resume_equivalence.py
      uv run python scripts/kaggle/verify_resume_equivalence.py --all-breakages
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TPL = ROOT / "scripts" / "kaggle" / "cds_cond_kernel_template.py"

BREAKAGES = (
    "no-optimizer-state",   # AdamW restarts with zero moments
    "no-rng-state",         # dropout masks re-drawn from a fresh stream
    "reprobe-on-resume",    # the 6-step rate probe runs again, retraining batches 0-5
    "off-by-probe",         # resume at the raw step count instead of step - probe_steps
    "fresh-adapter",        # the adapter is re-drawn instead of loaded
)

# Deliberately tiny: this harness tests the RESUME MECHANICS, which are independent of model size.
V, D, SEQ, N_SEQ, BS, EPOCHS, PROBE = 64, 32, 16, 40, 2, 3, 6
#: GPT-2 names its fused attention projection `c_attn`; the real kernel's LORA dict targets
#: q/k/v/o_proj on GENERator. The NAME differs because the architectures differ -- what must match,
#: and does, is that LoRA attaches to a real attention projection with the kernel's own r,
#: lora_alpha and lora_dropout, so a dropout mask is drawn every step exactly as it is remotely.
TARGET_MODULES = ["c_attn"]


def _template():
    spec = importlib.util.spec_from_file_location("cds_tpl_eq", TPL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _build_base(torch):
    """A tiny but REAL HF causal LM.

    Faithful on purpose: the kernel wraps `GENERator-v2-prokaryote-1.2b-base` and calls it as
    `model(input_ids=, attention_mask=, labels=).loss`. A toy nn.Module would have the same resume
    mechanics but a different save/load surface, and the save/load surface is half of what is being
    tested. Two layers and a 64-token vocabulary keep it CPU-instant.
    """
    from transformers import GPT2Config, GPT2LMHeadModel
    cfg = GPT2Config(vocab_size=V, n_positions=SEQ * 2, n_embd=D, n_layer=2, n_head=2,
                     bos_token_id=0, eos_token_id=1)
    return GPT2LMHeadModel(cfg)


def _fixed_base(torch, work, ):
    """The base model, byte-identical every time -- the analogue of re-loading a pretrained
    checkpoint on the next Kaggle session, which is exactly what a resumed link does."""
    base_path = os.path.join(work, "base.pt")
    if not os.path.exists(base_path):
        torch.manual_seed(1234)
        torch.save(_build_base(torch).state_dict(), base_path)
    m = _build_base(torch)
    m.load_state_dict(torch.load(base_path, weights_only=True))
    return m


def _data(torch):
    g = torch.Generator().manual_seed(99)
    ids = torch.randint(0, V, (N_SEQ, SEQ), generator=g)
    return ids, ids.clone()


def _attach_fresh(tpl, model):
    from peft import LoraConfig, get_peft_model
    cfg = LoraConfig(task_type="CAUSAL_LM", target_modules=TARGET_MODULES, r=tpl.LORA["r"],
                     lora_alpha=tpl.LORA["lora_alpha"], lora_dropout=tpl.LORA["lora_dropout"])
    return get_peft_model(model, cfg)


def _train(tpl, torch, peft_model, opt, ids, labels, resume_step, target_step, n_batches,
           run_probe):
    """One link, driven by the template's REAL link_visit_plan."""
    if run_probe:
        for i in range(PROBE):
            sl = slice(i * BS, (i + 1) * BS)
            peft_model(input_ids=ids[sl], labels=labels[sl]).loss.backward()
            opt.step()
            opt.zero_grad()
    plan = tpl.link_visit_plan(resume_step, target_step, n_batches, EPOCHS, PROBE)
    step = resume_step
    for k in range(plan["first_visit"], plan["last_visit_exclusive"]):
        _ep, i = divmod(k, n_batches)
        sl = slice(i * BS, (i + 1) * BS)
        peft_model(input_ids=ids[sl], labels=labels[sl]).loss.backward()
        opt.step()
        opt.zero_grad()
        step += 1
    return step


def run(break_mode=None, seed=4242, work_dir="_eqwork"):
    import torch
    from peft import PeftModel

    tpl = _template()
    tmp = os.path.abspath(work_dir)
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp, exist_ok=True)
    try:
        ids, labels = _data(torch)
        n_batches = N_SEQ // BS
        total = n_batches * EPOCHS            # 60 steps
        split = PROBE + (total - PROBE) // 2  # checkpoint mid-run

        # MATERIALIZE THE BASE CHECKPOINT FIRST, before any seeding. This is not tidiness: on its
        # first call _fixed_base seeds to 1234 and builds the model, which ADVANCES the global RNG,
        # while every later call only loads from disk and advances nothing. Leaving that inside the
        # seeded region made run A's LoRA draw start from a different RNG state than run B's, so the
        # two diverged from step one and the harness reported a resume defect that did not exist --
        # a scaffolding fault wearing the costume of a finding. Hoisted so both runs are symmetric.
        _fixed_base(torch, tmp)

        # ---------- A: uninterrupted, with a snapshot at the split ----------
        torch.manual_seed(seed)
        pm = _attach_fresh(tpl, _fixed_base(torch, tmp))
        opt = torch.optim.AdamW([p for p in pm.parameters() if p.requires_grad], lr=tpl.LR)
        pm.train()
        # Run A is trained in two SEGMENTS with no teardown between them, purely so the weights at
        # the split can be recorded. Two segments of one uninterrupted loop are the same loop: the
        # schedule is contiguous and nothing is reloaded, which the step assertions below pin.
        mid_a = _train(tpl, torch, pm, opt, ids, labels, PROBE, split, n_batches, run_probe=True)
        digest_a_at_split = tpl._trainable_digest(pm)
        end_a = _train(tpl, torch, pm, opt, ids, labels, mid_a, total, n_batches, run_probe=False)
        digest_a = tpl._trainable_digest(pm)

        # ---------- B: link 1, checkpoint ----------
        torch.manual_seed(seed)
        pm1 = _attach_fresh(tpl, _fixed_base(torch, tmp))
        opt1 = torch.optim.AdamW([p for p in pm1.parameters() if p.requires_grad], lr=tpl.LR)
        pm1.train()
        mid = _train(tpl, torch, pm1, opt1, ids, labels, PROBE, split, n_batches, run_probe=True)
        assert mid == mid_a == split, "both runs must reach the split at the same step"
        digest_b_link1 = tpl._trainable_digest(pm1)
        ck = os.path.join(tmp, "ck")
        tpl.save_chain_checkpoint(ck, pm1, opt1, mid, "cond", 300, "digest-fixed", N_SEQ)
        del pm1, opt1

        # ---------- B: link 2, resume ----------
        blob = tpl.load_chain_checkpoint(ck, "digest-fixed", "cond", 300)
        torch.manual_seed(seed + 777)   # a DIFFERENT session: nothing may depend on the old stream
        if break_mode == "fresh-adapter":
            pm2 = _attach_fresh(tpl, _fixed_base(torch, tmp))
        else:
            pm2 = PeftModel.from_pretrained(
                _fixed_base(torch, tmp), ck + "/adapter", is_trainable=True)
        opt2 = torch.optim.AdamW([p for p in pm2.parameters() if p.requires_grad], lr=tpl.LR)
        if break_mode != "no-optimizer-state":
            opt2.load_state_dict(blob["optimizer"])
        if break_mode != "no-rng-state":
            torch.set_rng_state(blob["rng_cpu"])
        pm2.train()
        resume_at = blob["step"] + (PROBE if break_mode == "off-by-probe" else 0)
        end_b = _train(tpl, torch, pm2, opt2, ids, labels, resume_at, total, n_batches,
                       run_probe=(break_mode == "reprobe-on-resume"))
        digest_b = tpl._trainable_digest(pm2)

        return {
            "break_mode": break_mode,
            "steps_uninterrupted": end_a,
            "steps_chained": end_b,
            "checkpoint_at": mid,
            # LOCALIZATION: if the halves agree the divergence is at or after the boundary; if they
            # do not, the fault is upstream of the resume entirely and the harness says so instead
            # of blaming the thing under test.
            "first_half_agrees": digest_a_at_split == digest_b_link1,
            "digest_A_at_split": digest_a_at_split[:16],
            "digest_B_link1_end": digest_b_link1[:16],
            "digest_uninterrupted": digest_a[:16],
            "digest_chained": digest_b[:16],
            "step_counts_agree": end_a == end_b,
            "EQUIVALENT": digest_a == digest_b,
        }
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def check_refusals(work_dir="_eqwork_ref"):
    """Exercise load_chain_checkpoint's three REFUSALS on the real surface.

    These need a real torch-saved blob, so they live here rather than in pytest: importing torch
    into the pytest process is the shape this host's access-violation warning is about.
    """
    import torch
    tpl = _template()
    tmp = os.path.abspath(work_dir)
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp, exist_ok=True)
    out = {}
    try:
        # (a) missing chain_state.pt -- must NOT fall back to a fresh optimizer
        try:
            tpl.load_chain_checkpoint(tmp, "d", "cond", 300)
            out["missing_state"] = "NOT_REFUSED"
        except SystemExit as e:
            out["missing_state"] = "refused" if "no chain_state.pt" in str(e) else "WRONG:%s" % e

        def _write(**over):
            blob = {"contract": tpl.CHAIN_CONTRACT, "step": 10, "arm": "cond", "context_bp": 300,
                    "corpus_digest": "d", "n_seqs": 40, "trainable_digest": "x",
                    "optimizer": {}, "rng_cpu": torch.get_rng_state(), "rng_cuda": None}
            blob.update(over)
            torch.save(blob, os.path.join(tmp, "chain_state.pt"))

        # (b) a checkpoint written under a different contract
        _write(contract="cds-chain-resume-v0")
        try:
            tpl.load_chain_checkpoint(tmp, "d", "cond", 300)
            out["stale_contract"] = "NOT_REFUSED"
        except SystemExit as e:
            out["stale_contract"] = "refused" if "contract" in str(e) else "WRONG:%s" % e

        # (c) resumed against a DIFFERENT corpus -- one chain across two datasets
        _write()
        try:
            tpl.load_chain_checkpoint(tmp, "a-different-corpus", "cond", 300)
            out["corpus_mismatch"] = "NOT_REFUSED"
        except SystemExit as e:
            out["corpus_mismatch"] = "refused" if "corpus digest" in str(e) else "WRONG:%s" % e

        # (d) arms crossed mid-chain
        try:
            tpl.load_chain_checkpoint(tmp, "d", "bare", 0)
            out["arm_crossed"] = "NOT_REFUSED"
        except SystemExit as e:
            out["arm_crossed"] = "refused" if "arms must not be crossed" in str(e).lower() \
                else ("refused" if "Arms must not be crossed" in str(e) else "WRONG:%s" % e)

        # (e) the HAPPY path still loads, so the refusals above are not refusing everything
        _write()
        blob = tpl.load_chain_checkpoint(tmp, "d", "cond", 300)
        out["happy_path"] = "loaded" if int(blob["step"]) == 10 else "WRONG"
        return out
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--break", dest="break_mode", choices=BREAKAGES, default=None)
    ap.add_argument("--work-dir", default="_eqwork",
                    help="deliberately NOT tempfile -- mkdtemp access-violates on this host once "
                         "torch is loaded; see the module docstring")
    ap.add_argument("--check-refusals", action="store_true",
                    help="exercise load_chain_checkpoint's refusals on the real surface")
    ap.add_argument("--all-breakages", action="store_true",
                    help="run the clean case plus every breakage and assert each one fails")
    a = ap.parse_args()

    if a.check_refusals:
        res = check_refusals()
        print(json.dumps(res, indent=2))
        want = {"missing_state": "refused", "stale_contract": "refused",
                "corpus_mismatch": "refused", "arm_crossed": "refused", "happy_path": "loaded"}
        ok = res == want
        print("VERDICT: %s" % ("ALL_REFUSALS_FIRE_AND_THE_HAPPY_PATH_STILL_LOADS" if ok
                               else "FAILED: %r" % res))
        return 0 if ok else 3

    if a.all_breakages:
        rows = [run(None, work_dir=a.work_dir)] + [run(b, work_dir=a.work_dir) for b in BREAKAGES]
        print(json.dumps(rows, indent=2))
        clean, broken = rows[0], rows[1:]
        ok = clean["EQUIVALENT"] and all(not r["EQUIVALENT"] for r in broken)
        # The point of the table: several breakages leave the STEP COUNT correct.
        masked = [r["break_mode"] for r in broken if r["step_counts_agree"]]
        print("\nbreakages that a step-count check would MISS: %s" % (masked or "none"))
        print("VERDICT: %s" % ("EQUIVALENCE_VERIFIED_AND_NON_VACUOUS" if ok else "FAILED"))
        return 0 if ok else 3

    r = run(a.break_mode, work_dir=a.work_dir)
    print(json.dumps(r, indent=2))
    if a.break_mode is None:
        return 0 if r["EQUIVALENT"] else 3
    return 0 if not r["EQUIVALENT"] else 3


if __name__ == "__main__":
    sys.exit(main())
