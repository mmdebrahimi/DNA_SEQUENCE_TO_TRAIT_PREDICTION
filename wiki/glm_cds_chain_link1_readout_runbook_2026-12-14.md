# Link 1 readout + link 2 go/no-go — an executable runbook

Written 2026-12-14 while `glm-cds-chain-l1` was RUNNING, deliberately BEFORE its outcome was
visible, so the branch rules are not fitted to the result. A session already died once tonight; this
file exists so a bare "continue" can finish the job without re-deriving anything.

**Slug:** `glm-cds-chain-l1` · pushed 2026-12-14, RUNNING as of 00:58 · recipe `1` ·
6792 cumulative steps · arms `cond,cond_shuffled` · 30-cell grid · projected about 226 min.

## 0. The one thing to know before reading anything

**Link 1 CANNOT be graded on its own.** `grade_cds_cond_arm_b.py` takes BOTH `--link1-grid` and
`--link3-grid`: the Arm B verdict is a PAIRED contrast between the short-duration point and the
long-duration point. So the deliverables available after link 1 are its RECONCILIATION, its
BASE-REPRODUCTION check, and its GRID — not a verdict. Do not report an Arm B outcome from link 1.

## 1. Read the status

```
cd "C:/Users/Laptop Portable/pythonprojects/dna_decode"
uv run python scripts/kaggle_push_poll.py status glm-cds-chain-l1
```

`RUNNING` -> leave it; re-arm a waiter rather than polling in the foreground.

## 2. On COMPLETE — reconcile FIRST, before looking at any number

```
D=<scratch dir>
uv run python scripts/kaggle_push_poll.py pull glm-cds-chain-l1 "$D/l1" --pattern 'cds_cond_results\.json'
uv run python scripts/kaggle/reconcile_cds_chain.py --link "$D/l1/cds_cond_results.json" \
    --expect-target 6792 --out wiki/glm_cds_chain_link1_reconcile_2026-12-14.json
```

No `--against`: link 1 is the FIRST link and should report `link_position: first`. Exit 0
reconciled / 1 a property failed / 2 inputs unreadable.

This single call also fires the **base-reproduction gate** (bar amendment 9A), because link 1 scores
the `base` arm: it compares all 30 of Arm A's committed per-seed base MODEL triples for exact
equality. A link that scored no base reports `checked: false`, never a clean pass.

## 3. Branch on what the reconciler says

| Outcome | What it means | Action |
|---|---|---|
| `RECONCILED true`, base 30/30 equal | transport, step accounting and the SAMPLING PATH all hold | go to step 4 |
| `RECONCILED true`, base DIFFERS | sampling is not reproducible across sessions | 9A's consequence is **direction-only**: the paired cross-link contrast loses its numeric standing, the sign may still be read. **The chain may still continue** — the defect is in cross-session COMPARABILITY, not in resume. Record the differing cells verbatim and say so. |
| `cuda_rng_restore_failed true` | LoRA dropout masks diverged from an uninterrupted run | a hard failure of this link's premise. Do NOT push link 2 on top of it. Surface it. |
| shortfall below 6792 | the link ran out of budget mid-training | link 1's own duration point is NOT at 6792 and is unreadable as the bar's short point. **Link 2 may still resume from the checkpoint** — resume keys on the checkpoint's recorded step, not on the target — but the chain's endpoints move and `size_cds_chain_links.py` must be re-run from the real step count. Surface before pushing. |
| grid cut short (fewer than 30 cells) | `INCOMPLETE_SCORING` | the grid is **seed-major by design**, so a cut costs SEEDS (power) and never an ARM (design). Report cells present; do not report a short grid as measured without saying so. |
| `ERROR` | kernel failed | read `logs` first. **NEVER re-push the slug.** At most ONE fresh-slug retry without asking, and only if the logs name a cause that is already fixed. |

## 4. Build link 1's grid and bank it

```
uv run python scripts/kaggle_push_poll.py pull glm-cds-chain-l1 "$D/l1raw" --pattern 'arm_.*\.json'
uv run python scripts/build_cds_grid_from_arms.py --dir "$D/l1raw" \
    --out wiki/glm_cds_chain_link1_grid_2026-12-14.json
```

The extractor identifies the model candidate BY EXCLUSION and refuses anything but exactly one; it
refuses a `ceiling` that is not the max of its own `control_self_values`; it refuses a filename that
does not reconstruct from the file's own contents. Let it refuse — do not work around it.

Sanity check it against the path already validated: `--validate --arm-a-dir <Arm A raw dir>` rebuilds
Arm A's committed grid and demands exact equality.

## 5. Size links 2 and 3 from link 1's OWN measured rate

```
uv run python scripts/kaggle/size_cds_chain_links.py --link "$D/l1/cds_cond_results.json"
```

It prints the `--link-param` lines to bake and REFUSES to size from a stub run. It uses the
**WALL-CLOCK** rate, not the kernel's 2-point probe: on Arm A the probe said 0.665 s/step against
0.424 s/step measured, a 57 pct overstatement that would cut the chain into six links instead of
three. Do not substitute the probe's number.

## 6. Bake, DRIVE LOCALLY, then push link 2

```
uv run python scripts/kaggle/build_glm_cds_capacity_kernel.py \
    --template scripts/kaggle/cds_cond_kernel_template.py \
    --link-param CDS_RESUME_FROM=AUTO --link-param CDS_LINK_TARGET_STEPS=<from step 5> \
    --link-param CDS_CHECKPOINT_OUT=/kaggle/working/chain_ck \
    --link-param CDS_LINK_ARMS=cond,cond_shuffled \
    --link-param CDS_TRAIN_BUDGET_MIN=<from step 5> \
    --out glm_cds_cond_link2_kernel.py
```

Confirm the builder printed EXACTLY ONE baked line per knob — that one-line-per-knob diff is what
verifies the target, and it is checked by the builder, not by the drive.

**NEVER PUSH A CDS KERNEL WITHOUT DRIVING IT LOCALLY FIRST.** Link 2 bakes `CDS_RESUME_FROM=AUTO`, so
the plain `dryrun_kernel.py` cannot drive it — it has no predecessor tree to resume from. Use
`scripts/kaggle/verify_auto_resume_mount.py`, whose FULL TREE phase stages a real predecessor
tree with BOTH arms' checkpoints. Override the step target down via the environment for the drive;
the shipped file keeps the baked value.

Then:

```
uv run python scripts/kaggle_push_poll.py push scripts/kaggle/glm_cds_cond_link2_kernel.py \
    glm-cds-chain-l2 --gpu --dataset glm-cds-corpus-genomes --kernel-source glm-cds-chain-l1
```

Link 2 needs BOTH sources — the genome dataset AND link 1's output. That combination is already
verified: smoke B carried both and resolved its checkpoint by filename search.

## 7. The quota fact that bounds a retry

Bar amendment 11A: in-window GPU spend is a RANGE, 3.5 h at the floor and about 8.4 h at the
ceiling, and the ceiling is the better-supported reading. Adding link 1 and links 2-3 projects to
19.2-24.1 h of 30.0 h. **At the ceiling the headroom is about 5.9 h, which is less than one link-2
retry at 6.6 h.** So if link 2 fails, do not assume it can simply be re-run inside this window —
the operator UI read becomes load-bearing at that point.

## 8. Do not start anything long near link 1's landing

The turnaround between link 1 landing and link 2 starting is the only latency under local control.
Hold the local machine free around then. Do not run a test selection while a drive holds torch.

## 9. THE ONE UNREHEARSED THING — do this before pushing link 2

`verify_auto_resume_mount.py`'s FULL TREE phase drives `real1` as the link-1 kernel (BOTH arms, so
it genuinely writes two checkpoints) but drives `real2` as the baked **smoke2** kernel, which is
`CDS_LINK_ARMS=cond` -- a SINGLE arm. So what is verified is ONE arm correctly picking its own
checkpoint out of a two-checkpoint tree. What is NOT verified, anywhere, is link 2's actual shape:
**TWO arms resuming, each having to find its OWN checkpoint** -- `cond` from `chain_ck` and
`cond_shuffled` from `chain_ck_cond_shuffled`.

This is the same class as the row-39 defect (invisible locally because every driver trained one arm),
and the bad outcome is worse than a refusal: if the arm filter returned the conditioned arm's
checkpoint for BOTH arms, the coverage control would silently resume from the conditioned arm's
weights and STOP BEING A CONTROL, while every step count and digest still looked healthy.

**By inspection the code is correct** and this is a REHEARSAL gap, not a known defect: discovery
filters candidates on `blob["arm"]`, the checkpoint's own recorded identity, rather than on a path
convention, and `load_chain_checkpoint` carries an independent cross-arm refusal. Two mechanisms
would both have to fail. It is recorded here rather than acted on because it was found with link 1
already running and nothing can be concluded from reading alone.

**The cheap fix:** extend the FULL TREE phase so `real2` drives a kernel baked with
`CDS_LINK_ARMS=cond,cond_shuffled`, and assert that the two arms resolve to DIFFERENT checkpoint
directories and that each `adapter_roundtrip_verified.digest` equals the digest link 1 saved FOR
THAT SAME ARM. Asserting only that both resumed would pass under the exact failure this is aimed at.

## 10. RESOLVED — section 9 was MIS-SCOPED, and the real check has now been driven

Section 9 above is kept verbatim because the general observation stands, but **its scope was wrong
and it would have misdirected a reader.** `size_cds_chain_links.py`, run against link 1's real
results, sizes links 2 and 3 as **`CDS_LINK_ARMS=cond` — the conditioned arm ONLY.** The coverage
control is a SHORT-duration control: it is trained to 6792 at link 1, scored there, and NOT
continued. That is also why link 3 scores 20 cells (base + finetuned) and not 30, exactly as bar
amendment 9B says.

So link 2's real shape is ONE arm resuming from a TWO-checkpoint tree, which is precisely what the
full-tree phase already covered. **The two-arm resume that section 9 worried about is not on the
chain's path at all.** Had I acted on section 9 as written I would have built a guard for a
configuration this chain never runs.

**The right check was run instead, against the SHIPPED link-2 artifact rather than a structurally
similar smoke:** phase 1 drove the real link-1 kernel at a tiny target so it genuinely wrote two
checkpoints (`cond` e284eb979bee2dea, `cond_shuffled` ad57f38efb947745, distinct), phase 2 copied
link 1's WHOLE working tree under a nested mount and drove the real link-2 kernel over it.

```
filter: found=2 matching=1 arm=cond
adapter digest matches link 1's COND checkpoint: e284eb979bee2dea
chain_resumed from_step=10 probe_skipped=True opt_entries=4
=== LINK2_DRIVE: VERIFIED ===
```

The load-bearing assertion is the DIGEST one, not the resume one: asserting merely that link 2
resumed would pass even if it had loaded the coverage control's weights. It matched the `cond`
checkpoint specifically.

**Link 2 was pushed after that drive, as `glm-cds-chain-l2`**, with both sources attached (the genome
dataset and link 1's output). The file pushed is byte-identical to the one the recipe now
reproduces.

## 11. TWO CORRECTIONS TO MY OWN COMMITTED REASONING — fold into the next ledger row

**(a) "The ceiling is better supported" assumed a rolling window, and that assumption is not safe.**
Amendment 11A argues the ~8.4 h ceiling is the better-supported reading because "the floor requires a
reset boundary falling between capacity-v1 and Arm A, which nothing supports." That holds only if the
quota window is a 7-day ROLLING one. Kaggle's quota is widely described as resetting WEEKLY on a
fixed boundary, and under a fixed reset a boundary falling between `glm-cds-capacity-v1` and Arm A is
entirely ordinary -- those two are days apart in run order. So the honest form is: **state the range
3.5-8.4 h, PLAN on the ceiling because planning on the floor is the unsafe direction, and do not
claim the ceiling is better supported.** The operational consequence is unchanged; the justification
was overstated.

**(b) Do NOT record CLAUDE.md's "30-70 min each" sizing-probe figure as an error.** Ledger row 41
contrasts the measured probe runtimes (41-124 s each, 4.5 min for all four) against CLAUDE.md's "FOUR
Kaggle submissions at 30-70 min each" and implies CLAUDE.md is wrong. That contrast is not sound:
the measured figure is KERNEL time from each log's own timestamps, while 30-70 min is most plausibly
TURNAROUND -- queue plus run plus the wait to read a result -- which is the cost a human actually
paid and exactly what that passage is about. **Two different quantities, not a contradiction.** The
measured runtimes stand; the claim that CLAUDE.md asserts something false does not, and should be
withdrawn rather than repeated.

## 12. THE WHOLE CHAIN NOW DRIVES LOCALLY, AND TWO OPEN QUESTIONS ARE ANSWERED

`scripts/kaggle/drive_cds_chain_local.py` (committed, takes `--link KERNEL.py:TARGET` repeatably)
drove all three SHIPPED link kernels in sequence, each over its predecessor's whole output tree
nested the way Kaggle nests a mount:

```
link1  glm_cds_cond_link1_kernel.py  COMPLETE  cond dc304b26772f2988 / cond_shuffled e5ba17fb7b9d12bd
                                               scored base, finetuned, finetuned_shuffled_slice (30 cells)
link2  glm_cds_cond_link2_kernel.py  COMPLETE  filter found=2 matching=1 arm=cond
                                               adapter digest == link 1's cond; from_step 10, probe skipped
link3  glm_cds_cond_link3_kernel.py  COMPLETE  adapter digest == link 2's cond; from_step 16, probe skipped
                                               scored base, finetuned (20 cells)
=== CDS_CHAIN_LOCAL_DRIVE: VERIFIED ===
```

**(1) The base gate DOES work on link 3 even though its `--against` is link 2, which scored no base.**
Bar amendment 9A says link 3 is compared against link 1, and the reconciler is handed link 2 — so the
worry was that it would report `checked: false` and pass vacuously. It does not. It falls back to
`"source": "Arm A's committed base values"` and compares 30 triples (10 cells x 3 modes). That is the
right anchor transitively: link 1 already matched Arm A on all 30. **The gate also demonstrated
NON-VACUITY by failing** — on the stub run it reported differing cells, because stub values are
meaningless. A gate that can fail is a gate.

**(2) A 20-cell link-3 grid with no control arm is ACCEPTED, by design, and cannot weaken the
verdict.** The grader refuses a partial grid at the CELL level, so every cell it looks up must be
present — but the coverage control is deliberately optional: when it is absent the grader records
`"the coverage control is absent, so the default label stands; it can only ever be UPGRADED by the
control, never by its absence"`, and the default label is `DURATION_PLUS_COVERAGE`. The control is
measured ONCE, at link 1, where it has its own 10 cells. So link1-grid carries three arms and
link3-grid carries two, and that asymmetry is the intended shape rather than a shortfall.

**Structural limit found while testing this, and it is not a defect.** The extractor and grader
CANNOT be rehearsed end-to-end from a local drive: under `STUB_MODEL` the scoring path returns
`_stub_arm_result(...)` and never writes an `arm_*.json` at all, so a stub run produces zero raw
per-arm files — link 1 on Kaggle wrote 30, a local drive writes none. The extractor and grader were
therefore validated the other available way, against Arm A's real committed record, where the
extractor rebuilds the committed grid exactly and the grader reproduces the published 4.2789 / p
0.009840. No synthetic grid was fabricated to paper over this.
