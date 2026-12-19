"""Verify the chain on the kernel that ACTUALLY SHIPS, not on a re-implementation of it.

WHY THIS EXISTS BESIDE `verify_resume_equivalence.py`. That harness runs its OWN two-segment loop
over a tiny GPT2 and borrows only `save_chain_checkpoint` / `load_chain_checkpoint` /
`link_visit_plan` from the template. That makes it a real check of the CHECKPOINT SURFACE and no
check at all of `step5_train`, which is the code a Kaggle link runs. On the real kernel the only
evidence for optimizer and RNG continuity was a log line reporting an optimizer-state ENTRY COUNT.
A re-implemented harness must be gated against its runner; this is that gate.

THE COMPARISON, AND WHY IT IS FRESH-VS-CHAINED RATHER THAN RESUME-VS-RESUME.
An earlier version of this check started BOTH paths from the same step-12 checkpoint. That is
strictly weaker and in a way that matters: anything applied identically on every resume CANCELS.
A consistent step-to-visit error -- resuming at visit 12 where it should resume at visit 6 -- gives
IDENTICAL digests on both paths, and the first real boundary (a fresh `get_peft_model` plus the rate
probe, versus `PeftModel.from_pretrained` with the probe skipped) is never crossed at all. So the
baseline here is an UNINTERRUPTED run:

    fresh    0 -> TARGET          (no resume; runs the probe; one process)
    chained  0 -> SPLIT -> TARGET (link 1 runs the probe, link 2 resumes and skips it)

and the two must produce byte-identical adapters, per arm.

THE PRECONDITION IS LOAD-BEARING. Training here is UNSEEDED by design (amendment 7: Arm B's LoRA
draw must keep Arm A's starting distribution), and `_stub_model` draws its base from the unseeded
global RNG too, so two runs normally share nothing. `CDS_DRYRUN_SEED` pins BOTH, but only inside the
`STUB_MODEL` branch a real run never enters. Before comparing anything this driver runs TWO fresh
0 -> SPLIT links and requires the same digest; if that fails, no later difference is attributable
and it refuses rather than reporting a verdict.

WHAT MAKES A PASS NON-VACUOUS. `--all-breakages` severs ONE property at a time in a scratch copy of
the template -- the RNG restore, then the optimizer restore -- and requires each to BREAK the
comparison. Every breakage leaves the step count exactly correct, which is the whole reason this
arm does not accept a step count as evidence.

SCOPE, stated because it is narrow: this runs the dry-run stub model on CPU. It proves the
chain's CONTROL FLOW and state handling in `step5_train`; it does NOT exercise CUDA, so `rng_cuda`
remains unverified here (the kernel's own chain preflight covers that on the real device).

Run:  uv run python scripts/kaggle/verify_chain_on_real_kernel.py
      uv run python scripts/kaggle/verify_chain_on_real_kernel.py --all-breakages
Exit: 0 verified · 1 NOT equivalent · 3 a breakage failed to break it · 4 precondition failed
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TEMPLATE = ROOT / "scripts" / "kaggle" / "cds_cond_kernel_template.py"
BUILDER = ROOT / "scripts" / "kaggle" / "build_glm_cds_capacity_kernel.py"
DRYRUN = ROOT / "scripts" / "kaggle" / "dryrun_kernel.py"

SEED = "4242"
SPLIT = 12
TARGET = 24
ARMS = (("cond", ""), ("bare_padmasked", "_bare_padmasked"))

# Each severs exactly ONE guarantee. The text must match the template verbatim, so a refactor that
# moves these lines fails loudly here rather than silently disarming the sensitivity check.
BREAKAGES = {
    "no-rng-state": (
        '        torch.set_rng_state(_resume["rng_cpu"])',
        '        pass  # SEVERED: rng restore',
    ),
    "no-optimizer-state": (
        '        opt.load_state_dict(_resume["optimizer"])',
        '        pass  # SEVERED: optimizer restore',
    ),
}


def _emit(template: Path, out: Path) -> None:
    subprocess.run([sys.executable, str(BUILDER), "--template", str(template), "--out", str(out)],
                   check=True, capture_output=True, text=True)


def _link(kernel: Path, work: Path, label: str, *, resume=None, target=None, out=None) -> int:
    env = dict(os.environ, CDS_DRYRUN_SEED=SEED)
    if resume:
        env["CDS_RESUME_FROM"] = str(resume)
    if target:
        env["CDS_LINK_TARGET_STEPS"] = str(target)
    if out:
        env["CDS_CHECKPOINT_OUT"] = str(out)
    log = work / f"{label}.log"
    with log.open("w", encoding="utf-8") as fh:
        r = subprocess.run([sys.executable, str(DRYRUN), str(kernel)], env=env,
                           stdout=fh, stderr=subprocess.STDOUT, text=True, cwd=str(ROOT))
    # REFUSE rather than return. The first version of this driver omitted `env=env` above, so NO
    # CDS_* variable reached the kernel: every link ran as a plain dry run (target_step 24, no
    # preflight, no checkpoint) and the absent checkpoints were reported as
    # PRECONDITION_FAILED_RUNS_NOT_REPRODUCIBLE -- a broken harness wearing the costume of a
    # finding. Two guards, because either alone would have missed it: a non-zero exit, AND a
    # successful link that did not write the checkpoint it was told to write.
    if r.returncode != 0:
        raise SystemExit(f"LINK {label} FAILED (exit {r.returncode}); see {log}")
    if out is not None and not (Path(str(out) + ARMS[0][1]) / "chain_state.pt").exists():
        raise SystemExit(
            f"LINK {label} exited 0 but wrote NO checkpoint at {out}. The kernel almost certainly "
            f"never saw CDS_CHECKPOINT_OUT, so nothing downstream is attributable; see {log}")
    return r.returncode


def _digests(ckpt_base: Path) -> dict:
    """Read each arm's trainable_digest. Absent is reported, never defaulted."""
    import torch
    got = {}
    for arm, suf in ARMS:
        f = Path(str(ckpt_base) + suf) / "chain_state.pt"
        if not f.exists():
            got[arm] = None
            continue
        blob = torch.load(f, map_location="cpu", weights_only=False)
        got[arm] = {"digest": blob["trainable_digest"], "step": int(blob["step"]),
                    "arm": blob["arm"]}
    return got


def _run_pair(kernel: Path, work: Path, tag: str) -> tuple[dict, dict]:
    """One uninterrupted run and one chained run, both to TARGET."""
    fresh = work / f"{tag}_fresh"
    _link(kernel, work, f"{tag}_fresh", target=TARGET, out=fresh)
    mid = work / f"{tag}_mid"
    _link(kernel, work, f"{tag}_l1", target=SPLIT, out=mid)
    chained = work / f"{tag}_chained"
    _link(kernel, work, f"{tag}_l2", resume=mid, target=TARGET, out=chained)
    return _digests(fresh), _digests(chained)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--all-breakages", action="store_true")
    ap.add_argument("--work-dir", default=str(ROOT / "_chainverify"))
    a = ap.parse_args()

    work = Path(a.work_dir)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)
    kernel = work / "kernel.py"
    _emit(TEMPLATE, kernel)

    report: dict = {"split": SPLIT, "target": TARGET, "seed": SEED, "device": "cpu (dry-run stub)"}

    # ---- PRECONDITION: the pin actually makes two fresh runs agree ----
    p1, p2 = work / "pre1", work / "pre2"
    _link(kernel, work, "pre1", target=SPLIT, out=p1)
    _link(kernel, work, "pre2", target=SPLIT, out=p2)
    d1, d2 = _digests(p1), _digests(p2)
    pre_ok = all(d1[arm] and d2[arm] and d1[arm]["digest"] == d2[arm]["digest"]
                 for arm, _ in ARMS)
    report["precondition_two_fresh_runs_agree"] = pre_ok
    report["precondition_digests"] = {k: (v or {}).get("digest") for k, v in d1.items()}
    if not pre_ok:
        report["verdict"] = "PRECONDITION_FAILED_RUNS_NOT_REPRODUCIBLE"
        print(json.dumps(report, indent=2))
        print("\nREFUSING a verdict: without reproducible fresh runs no later difference is "
              "attributable to the resume.")
        return 4

    # ---- the real comparison ----
    fresh, chained = _run_pair(kernel, work, "main")
    per_arm = {}
    equivalent = True
    for arm, _ in ARMS:
        f, c = fresh[arm], chained[arm]
        ok = bool(f and c and f["digest"] == c["digest"]
                  and f["step"] == c["step"] == TARGET)
        equivalent &= ok
        per_arm[arm] = {"fresh": (f or {}).get("digest"), "chained": (c or {}).get("digest"),
                        "identical": ok}
    report["per_arm"] = per_arm
    # non-triviality: the mid state must differ from the end state, else "identical" means "frozen"
    mid = _digests(work / "main_mid")
    report["weights_move"] = {
        arm: bool(mid[arm] and fresh[arm] and mid[arm]["digest"] != fresh[arm]["digest"])
        for arm, _ in ARMS}
    report["arms_are_independent"] = (
        fresh["cond"] and fresh["bare_padmasked"]
        and fresh["cond"]["digest"] != fresh["bare_padmasked"]["digest"])
    report["EQUIVALENT"] = bool(equivalent and all(report["weights_move"].values())
                                and report["arms_are_independent"])

    # ---- sensitivity ----
    if a.all_breakages:
        tpl_text = TEMPLATE.read_text(encoding="utf-8")
        sens = {}
        for name, (old, new) in BREAKAGES.items():
            if tpl_text.count(old) != 1:
                sens[name] = {"error": "anchor not found exactly once; template moved"}
                continue
            sv = work / f"tpl_{name}.py"
            sv.write_text(tpl_text.replace(old, new, 1), encoding="utf-8", newline="")
            sk = work / f"kernel_{name}.py"
            _emit(sv, sk)
            f2, c2 = _run_pair(sk, work, name)
            broke = {}
            for arm, _ in ARMS:
                broke[arm] = bool(f2[arm] and c2[arm] and f2[arm]["digest"] != c2[arm]["digest"])
            # the point of the whole arm: severing a guarantee must NOT change the step count
            steps_still_right = all(c2[arm] and c2[arm]["step"] == TARGET for arm, _ in ARMS)
            sens[name] = {"broke_equivalence": broke,
                          "step_count_still_correct": steps_still_right}
        report["sensitivity"] = sens
        all_broke = all(all(v.get("broke_equivalence", {}).values()) for v in sens.values())
        report["SENSITIVITY_FIRED"] = all_broke

    print(json.dumps(report, indent=2))
    if not report["EQUIVALENT"]:
        print("\nNOT EQUIVALENT -- a chained run differs from an uninterrupted one.")
        return 1
    if a.all_breakages and not report.get("SENSITIVITY_FIRED"):
        print("\nVERDICT: VACUOUS -- a severed guarantee did NOT break the comparison, so the "
              "pass above is not evidence of anything.")
        return 3
    print("\nVERDICT: CHAINED_RUN_MATCHES_AN_UNINTERRUPTED_RUN_ON_THE_REAL_KERNEL"
          + (" (and every severed guarantee broke it)" if a.all_breakages else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
