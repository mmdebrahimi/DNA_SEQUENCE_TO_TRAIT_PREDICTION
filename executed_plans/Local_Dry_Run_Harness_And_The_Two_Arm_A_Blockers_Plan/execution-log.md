# Execution Log — Local_Dry_Run_Harness_And_The_Two_Arm_A_Blockers_Plan

Date: 2026-12-12
Waves: sequential (parallel-worktree was eligible and deliberately overridden — the orchestrator
carried full plan context, the plan folder and all three target templates were untracked, a ~4 GB
gitignored `data/` tree and a host-global `D:/hf_cache` are not per-worktree, and concurrent agents
running pytest crash this host)
Files changed: dna_decode/glm/corpus.py, scripts/kaggle/dryrun_kernel.py,
scripts/kaggle/cds_capacity_kernel_template.py, scripts/kaggle/cds_cond_kernel_template.py,
scripts/kaggle/cds_sizing_probe_template.py, scripts/kaggle/glm_cds_capacity_kernel.py,
scripts/kaggle/glm_cds_cond_kernel.py (new), scripts/kaggle/glm_cds_sizing_probe_kernel.py,
tests/conftest.py, tests/support/tokenizer_probe.py (new), tests/test_dryrun_kernel.py (new),
tests/test_glm_cds_cond_corpus.py, tests/test_glm_cds_cond_masking.py,
tests/test_glm_cds_capacity_verdict.py, tests/test_build_glm_cds_capacity_kernel.py,
wiki/glm_cds_sizing_probe_2026-12-10.json, wiki/glm_cds_dryrun_2026-12-12.json (new),
wiki/plans-index.md
Sentrux verdict: n/a — gate not run
Commit: 63268a27 (branch promoteratlas-exposure-2026-11-01; not pushed)

## Result

The four historical Kaggle defects now replay as CAUGHT, both ways — corrected baseline passes
before, restored template passes after:

  dropped unpack()              exit 4  KERNEL_ERROR
  frame check at index 0        exit 3  REFUSED  (the rail fired, exactly as on Kaggle)
  corpus_bp from bare formula   exit 4  KERNEL_ERROR
  BOS dropped on context half   exit 3  REFUSED  (11,884 of 11,884 rows named)

Dry-run wall times: sizing probe 22.6 s, capacity 30.7 s, cond 37.9 s with both arms and the full
30-cell scoring grid. Against 30–70 min per remote cycle.

NO KAGGLE SUBMISSION WAS MADE. That is the point of the plan: the next push is the first one it
makes.

## Divergence from the plan (why Status is `as-built`)

1. Step 6's premise was FALSE. The plan and its /save-plan amendment both specified correcting the
   session cap "to the documented 12.0 h". `wiki/kaggle_session_limits_2026-11-15.json` records
   `gpu_session_cap.status == UNRESOLVED` and lists that 12.0 h figure under
   `unverified_claims_in_this_repo`. The honest correction was written instead: a verified 30.0 h
   weekly quota and a longest-completed session of 8.57 h that self-terminated at its own 8.0 h
   design ceiling, hence a LOWER bound, not a cap.
2. The plan's Pre-Change Baseline was stale (14 failed / 6759 passed, against a recorded 43 failed /
   10,010 passed / 148 skipped).
3. Step 5 named `scripts/kaggle/glm_cds_cond_kernel.py` as though it existed. The cond template had
   never been emitted; that kernel was created here.
4. `MAX_SEQ` and `STEP_CAP` were left unset by the plan and are now armed from the measurement
   (101 / 6792), which required retargeting the guard that required them to be None.

Scope also grew past the plan, in each case because using the harness exposed something: a fourth
defect replay (the BOS rail itself, which had only ever been seen green), the scoring plumbing
exercised under a canned result, a seed-major scoring grid, and seven guards added after an
adversarial read of the committed work.

## Verification

Full suite NOT run — 35 min, and the standing compute-placement rule sends work of that weight off
this laptop. Instead: 10,688 tests collected with no collection errors (`conftest.py` is global, so
the new session fixture had to be proven harmless tree-wide); `scripts/check_rules.py` tier 0 clean
(5/5, 18 rules / 13 enforced); 243 passed + 1 skipped across a 15-file grep-derived affected set.

## Honest limits

The real falsifier invocation inside `run_arm` is still replaced by a canned result, and the remote
step-count branch has been read and its arithmetic checked but never executed under remote
conditions. Arm A is de-risked through training and through the scoring PLUMBING — not end to end.
