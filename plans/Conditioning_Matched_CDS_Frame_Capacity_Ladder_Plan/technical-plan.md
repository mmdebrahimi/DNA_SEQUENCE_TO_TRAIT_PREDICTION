# Conditioning-Matched CDS Frame-Capacity Ladder — Technical Plan

> Kill the unconditional re-score (the knob contract refuses it, and is right), replace it with a cheap duration-matched conditioning arm, then a full-duration chained arm — all GPU work on Kaggle.

## Lens status
Inputs: conversation (the `glm-cds-capacity-v1` result + the two arms declared in `soraya_runs/arms-ledger.json`), plus the user directive "run both, cheap first, expensive after, everything on server1 or kaggle"
Degradations: repo-index absent (`repo-index-status.sh` returned empty — direct file reading only); `graphify-out/` absent; `project-rules.md` absent (Project Rules Check omitted); `DESIGN.md` absent (no UI surface in this plan); advisor tool unavailable this session

## Problem Statement

The `glm-cds-capacity-v1` run returned **NO_FRAME_CAPACITY** — unanimous across three feature modes, both band rules, 5/5 seeds. That verdict is **confounded two ways** and therefore says nothing about the model: the adapter was trained *unconditionally* on bare 300 bp CDS and scored *conditionally* against a 300 bp upstream non-coding prompt, and training was capped at 6,792 of 88,317 planned optimizer steps.

The arm declared to resolve this — `cds-adapter-unconditional-rescore` — **cannot work, and this plan's first job is to kill it.** `dna_decode/glm/knob_contract.py::validate_comparison_mode` raises `ComparisonModeError` for `natural_set='cds'` without `--conditional`, and its stated reason is exactly the failure the arm was meant to diagnose:

> "An UNCONDITIONAL sample carries no frame anchor, so its codon phase is arbitrary and any frame-periodic structure the model did learn would be smeared across all three phases and become invisible to the discriminator — reading as 'no frame capacity' when the real cause is a missing anchor."

So the mismatch can only be closed from the **training** side, not the scoring side. That makes the ladder:

- **Arm A (cheap)** — conditioning-matched training at *matched duration* (same 6,792 optimizer steps), scored conditionally exactly as before. Isolates **conditioning** with duration held.
- **Arm B (expensive)** — conditioning-matched training at *full duration*, via the repo's proven bounded session chain. Isolates **duration** given conditioning.

Arm B has a sizing constraint measured in the completed run: `sec_per_step 1.709` × `total_steps 88317` = **2,515.9 min = 41.9 h**. This paragraph's own next sentence promised to measure the levers before committing, and it did.

> **AMENDED 2026-12-12 — the conclusion STANDS; the premise it rested on is replaced.** The original clause *"against Kaggle's ~9 h GPU cap"* is **withdrawn**: that cap was never measured (`wiki/kaggle_session_limits_2026-11-15.json` — six probe routes failed, community figures disagree at 9 h / 12 h / 24 h). The sizing probe then answered both lever questions and **changed the arithmetic without changing the verdict.**
>
> **The levers** (`wiki/glm_cds_sizing_probe_2026-12-10.json`): padding was the whole of it — the fastest cell is bs=2 + `padding="longest"` at **0.3618 s/step vs 1.6834 at max_length-512, a 4.65× speedup** — because every conditioned pair tokenizes to exactly 101 tokens, so longest-padding emits no padding at all. Batch size is **not** a lever: bs=4 and bs=8 are *"BOTH OOM on the T4 (14.56 GiB, 14.54 GiB already in use)"*. Three epochs over the probe's own corpus is **88,287 steps = 532.4 min = 8.87 h**, not 41.9 h.
>
> **But 8.87 h is TRAINING ALONE, and that is what carries the verdict.** `sec_per_step` is measured inside `time_cell`, so it excludes corpus build, model load and the **scoring grid** — the larger half. From `glm-cds-capacity-v1`'s own log: its rate gate capped training at 6,792 × 1.709 s = 193.5 min, leaving 236.5 min of its 430 min budget, in which it COMPLETED a 20-cell grid — so a cell costs **at most 11.8 min** and a 30-cell grid is **≤355 min**. Arm B is therefore **532.4 + ≤355 = ≤887 min ≈ 14.8 h**, and its training alone already exceeds this kernel's own `TIME_BUDGET_MIN = 430.0` before one scoring cell runs.
>
> **So the conclusion needs no cap at all, which is exactly why it survives the retraction.** Against this project's own record — a longest-COMPLETED session of **8.57 h**, itself a LOWER bound (it self-terminated at its own 8.0 h design ceiling rather than being cut off) — 14.8 h is not marginal. The sizing artifact says so in its own honest limits: *"Do NOT plan Arm B as one unattended 3-epoch session on this projection."* The verified **30.0 h WEEKLY quota** bounds the week, not the session. **The chained-session design is REQUIRED, not merely prudent.**
>
> **Hold 8.87 h loosely regardless.** It extrapolates **8 timed steps to 88,287 — roughly 11,000×** (`PROBE_STEPS = 8` in `cds_sizing_probe_template.py`): a projection from a measured rate, not a measured duration. Only running it settles the number — though not the verdict, which the scoring half already decides. (The `41.9 h` above is the COMPARATOR's anchor, 1.709 s/step × 88,317 steps; the probe's own max_length cell reads 41.3 h over its 88,287 — near-identical figures, different corpora.)

## Codebase Context

**The gate that reframed the plan.** `dna_decode/glm/knob_contract.py::validate_comparison_mode(natural_set, conditional, *, context)` is called at `scripts/glm_generator_falsifier.py:158` and again at `cds_capacity_kernel_template.py:202-203`. For `cds` / `cds_frameshift1` it requires `conditional=True`, requires an explicit `context`, and requires `context % 3 == 0` (a prompt of length 3k+1 or 3k+2 silently measures frame *offset* rather than frame *capacity*). All three refusals are reasoned, not stylistic.

**The conditioning seam already exists.** `dna_decode/glm/corpus.py::window_context(genome, w, ctx)` returns the `ctx` bases immediately preceding a window *in the window's own orientation* — strand-aware, reverse-complementing for minus-strand windows — and returns `None` rather than truncating when the context runs off the contig. The kernel's corpus build (`cds_capacity_kernel_template.py:235-258`) already holds both `genome` and `wins` at the point where it currently does `kept = [w.seq[:LENGTH] for w in wins ...]`, so conditioned pairs are a local change at a site where the inputs are already in scope.

**The truncation was a deliberate self-cap, not a crash.** `step5_train` runs a 6-step probe, measures `sec_per_step`, projects, and caps `total_steps` when the projection exceeds `TIME_BUDGET_MIN * 0.45` (430 × 0.45 = 193.5 min). The run artifact records `rate_gate_capping from_steps=88317 to_steps=6792`. Any retrain must respect the same arithmetic.

**Two un-measured speed levers.** `MAX_SEQ = 512` with `padding="max_length"` while the training strings are 300 bp (600 bp once conditioned), and `bs = 2` on a 16 GB T4. Both are plausibly large wins and **neither is verified** — the GENERator tokenizer's bases-per-token ratio is unknown to this plan, so Step 4 measures rather than assumes.

**Frozen-surface position.** None of the five sha256-pinned files (`dna_decode/eval/amr_rules.py`, `dna_decode/data/calibrated_amr_rules.json`, `dna_decode/data/mic_tiers.py`, `dna_decode/data/shipped_decoder_surface.py`, `dna_decode/eval/cohort_manifest.py`) is touched; the active prospective lock `wiki/prospective_lock_manifest_2026-08-31.json` stays valid.

**Test infrastructure.** `tests/test_glm_cds_capacity_regrade.py` (18 tests) covers `paired_control_band` and `base_anchor`, including a non-vacuity test that perturbs one seed's null and asserts the null-identity flag flips. Kernel templates are guarded by an `ast.parse` check on the **emitted** artifact in `scripts/kaggle/build_glm_cds_capacity_kernel.py`.

### Reusable-Code Survey
- `dna_decode/glm/corpus.py::window_context` — strand-aware upstream context, already the scoring-side prompt source; reuse verbatim for the training side so both ends share one definition
- `scripts/glm_cds_capacity_regrade.py::{paired_control_band, base_anchor, regrade}` — the grading math including the base-arm anchor and its null-identity verification; Arm A reuses it unchanged
- `scripts/finetune_arm_run.py::{_ckpt_path, _curve_path, CKPT_NAME_RE}` (lines 260/264/282) — checkpoint naming, single-sourced so uploader and kernel cannot disagree; Arm B's chain reuses it rather than renaming
- `scripts/kaggle/{upload_finetune_checkpoints,reconcile_finetune_session}.py` — proven cross-session resume: stage a pulled checkpoint as a dataset, then independently recompute epoch totals from the curve files and refuse on disagreement
- `scripts/kaggle/build_glm_cds_capacity_kernel.py::build_body` — tar+base64 payload assembly with an `ast.parse` gate on the emitted kernel; parameterize rather than fork

## Pre-Change Baseline

Captured from the committed artifacts before any change; every Arm A number is read against these.

- **Codon headroom closed** — base (zero-shot) **+11.32%**, fine-tuned **−0.28%**, 5/5 seeds. Arms-ledger metric for `frame-aligned-cds-corpus-pretrain-then-finetune` is **−0.4139**; `promoter-lora-150bp-finetune` is **−0.11855**.
- **Base-arm frame control (codon)** — mean **+0.0454**, spread **0.0475**, `separates_paired = False`, per-seed `[0.0735, 0.026, 0.032, 0.0612, 0.0345]`. Fine-tuned arm: mean **+0.0046**, spread **0.0088**, `separates_paired = False`.
- **Headroom by mode** — kmer **−0.0060** (structurally unwinnable), both **+0.0340**, codon **+0.4565** (93.1% of positive headroom).
- **Training rate** — `sec_per_step 1.709`, `total_steps 88317`, `projected_min 2515.9`, capped to **6,792**; `probe_losses [24.9532, 24.4611, 24.0334, 23.7110, 23.4634, 22.9283]`.
- **Corpus** — 18 genomes, **58,879** sequences, 17.66 MB, `sha256` prefix `1df2825ed694`, ATG-initiated fraction **0.8073**, eval reference `GCF_000005845.2` (strain-level holdout only).
- **Repo gates** — `uv run python scripts/check_rules.py` tier 0 **5/5 clean**; **1031** wiki JSON artifacts parse; active prospective lock verifies at `2026-08-31` with 5 files pinned.

## Verification Signal

- **Arm A succeeds as a measurement** (not as a result) when: the conditioned corpus builds with a counted, non-zero contig-edge skip; `validate_comparison_mode` passes for both `cds` and `cds_frameshift1` at `context=300`; 20 falsifier invocations complete (2 model arms × 2 natural sets × 5 seeds); and `base_anchor` reports `null_identical_across_arms = true`, proving the comparison is paired.
- **The conditioning question is answered** when Arm A's codon headroom-closed figure is read against the frozen Step 5 bar — in either direction. A negative that clears the bar's own powering floor is a result, not a failure.
- **Arm B succeeds as a measurement** when `reconcile_finetune_session.py` confirms each chain link **added** optimizer steps (a link that seeds correctly and adds nothing is a stall and must stop the chain), and the independently recomputed totals agree with the run record.
- **No regression**: the five frozen files stay byte-identical, `verify_lock` returns `ok=True`, `check_rules.py` tier 0 stays 5/5, and `wiki/glm_cds_capacity_result_2026-12-08.json` plus the committed `glm-cds-capacity-v1` arm files stay byte-unchanged (the confounded run is the comparator and must not move).

## Implementation Steps

### Step 1: Kill the unconditional re-score arm and record why
Files: soraya_runs/arms-ledger.json, wiki/glm_cds_unconditional_arm_killed_2026-12-09.json
Depends on: none

**What changes:**
- Move `cds-adapter-unconditional-rescore` from `planned` to `killed` with `resolved_at` set, and an evidence string naming `knob_contract.validate_comparison_mode` as the refusing authority and quoting its missing-frame-anchor reason verbatim.
- Write the kill record: the arm was declared on the premise that scoring could be moved to match training; the contract establishes that direction is uninterpretable, so only the training side can move. Record that this **retracts a recommendation made in conversation on 2026-12-09**, so the ledger does not read as if the arm merely went unrun.
- Record the one thing the kill does **not** say: the adapter at `data/glm_cds_adapter/` (`adapter_model.safetensors`, 21,326,968 bytes) is not shown to be bad. It is shown to have been measured as well as a conditionally-scored run can measure it.
- Leave `cds-conditioning-matched-retrain` `planned`; Step 9 splits it into the A/B pair.

**Test strategy:**
- Assert the ledger still parses and that `ArmsLedger.blocking()` does not return `optimized:plateau` as a side effect of the kill (a killed arm must not be mistaken for an exhausted search).
- Assert the kill record names a refusing authority that exists, and that its quoted reason matches that authority's own text verbatim (checked in Verification, which reads the contract module without this step declaring a write to it).

### Step 2: Parameterize the capacity-kernel builder
Files: scripts/kaggle/build_glm_cds_capacity_kernel.py, tests/test_build_glm_cds_capacity_kernel.py
Depends on: none

**What changes:**
- Add optional `--template` and `--out` arguments defaulting to the current `cds_capacity_kernel_template.py` / `glm_cds_capacity_kernel.py`, so the existing no-argument invocation emits a **byte-identical** kernel and the frozen comparator cannot move.
- Allow `FILES` to be extended per-template (the conditioned template needs no new modules, but the chain template in Step 8 will need `scripts/finetune_arm_run.py` for `CKPT_NAME_RE`).
- Keep the `ast.parse` gate on the emitted artifact and the `__PAYLOAD__` survival check unchanged — both guard the failure class this builder exists to remove.

**Test strategy:**
- Golden test: building with no arguments produces a kernel whose sha256 matches the committed `glm_cds_capacity_kernel.py`, proving backward compatibility by construction rather than by inspection.
- Negative test: a template missing `__PAYLOAD__` raises `SystemExit`; an emitted body with a syntax error raises before any file is written.

### Step 3: Build the conditioning-matched corpus path
Files: dna_decode/glm/corpus.py, scripts/kaggle/cds_cond_kernel_template.py, tests/test_glm_cds_cond_corpus.py
Depends on: Step 2

**What changes:**
- Add a pure `build_conditioned_cds_pairs(genome, wins, *, context, length)` to `corpus.py` returning `(pairs, stats)`, where each pair is `window_context(...) + w.seq[:length]` and windows whose context runs off the contig are **skipped and counted**, never truncated. Pure and offline-testable — the repo's pattern of keeping logic in the package and orchestration in the kernel.
- Refuse at the function boundary when `context % 3 != 0`, mirroring the knob contract so the training side cannot drift into a different reading frame from the scoring side.
- Create `cds_cond_kernel_template.py` from the existing template with exactly two substantive differences: the corpus build calls the new helper, and `MAX_SEQ` is raised to cover 600 bp pairs (the value itself is set by Step 4's measurement, not guessed here).
- Keep every other knob frozen and identical: `LENGTH 300`, `CONTEXT 300`, `N_GEN 120`, `LIMIT_NATURAL 1200`, `BINS 6`, `SEEDS [7,11,13,17,19]`, `MODES kmer,both,codon`, LoRA `r16/alpha32/dropout0.05` on `q,k,v,o`, `LR 1e-4`.

**Test strategy:**
- Offline unit tests on a synthetic contig: a plus-strand window takes the bases immediately 5-prime of it; a minus-strand window takes the reverse-complement of the bases 3-prime of it; a window within `context` of a contig edge is skipped and appears in the skip count.
- Assert the pair length is exactly `context + length` for every surviving pair, and that `context % 3 != 0` raises.
- Assert the emitted conditioned kernel passes `ast.parse` and that its frozen knobs equal the committed kernel's, field by field — a drift test, since the arm's whole claim is that only conditioning moved.

### Step 4: Sizing probe — measure token geometry and step rate on Kaggle
Files: scripts/kaggle/cds_sizing_probe_template.py, wiki/glm_cds_sizing_probe_2026-12-09.json
Depends on: Step 3

**What changes:**
- A short GPU kernel (target under 30 min) that loads the real tokenizer and model and measures, rather than assumes, the two unverified levers: the **token-length distribution** of conditioned 600 bp pairs (median, p95, max) against `MAX_SEQ`, and **`sec_per_step` at a small grid** of `(batch_size, padding)` settings — at minimum `bs ∈ {2, 4, 8}` × `padding ∈ {max_length, longest}`.
- Emit, for each grid point, the projected wall-clock for one full epoch (29,439 batches at `bs=2`, scaled) and for 6,792 steps, so Steps 5 and 8 size from measurement.
- Refuse to report a grid point that OOMs, rather than silently falling back — an OOM at `bs=8` is a finding about the T4, and a quiet fallback to `bs=2` would make the sizing table a fiction.
- Push with `uv run python scripts/kaggle_push_poll.py push <emitted.py> glm-cds-sizing-probe-v1 --gpu --dataset glm-cds-corpus-genomes`.

**Test strategy:**
- Offline: the projection arithmetic is a pure function — assert that at `bs=2, padding=max_length` it reproduces the committed `projected_min 2515.9` from `sec_per_step 1.709` and `total_steps 88317`, so the probe is calibrated against a known point before it is trusted on unknown ones.
- Gate the Kaggle dataset on `uv run kaggle datasets status glm-cds-corpus-genomes` returning `ready` before pushing — a not-yet-ready dataset mounts as nothing, silently.

### Step 5: Freeze the Arm A acceptance bar
Files: wiki/glm_cds_cond_matched_bar_2026-12-09.json, tests/test_glm_cds_cond_bar.py
Depends on: Step 4

**What changes:**
- Freeze, **before any Arm A number exists**, what each outcome means. Primary readout: codon headroom closed, as a magnitude against the seed-matched chain, gated by codon's own frame control under the paired band rule, anchored by the base-vs-finetuned delta with `null_identical_across_arms` asserted.
- Name all four outcomes explicitly: conditioning helps and clears the control; helps but fails the control; no movement; worse than the confounded run. Each gets its consequence for whether Arm B runs.
- Set the powering floor from Step 4's measurement, not from habit — and record that this bar is frozen **after** the mechanism analysis and **before** the result, which is the ordering two bars in this family got wrong by freezing before knowing what a correct fix could achieve.
- Pre-commit the comparator: Arm A's finetuned arm is read against **both** the committed `−0.28%` (same scoring, different training) and its own in-run base arm (same run, same nulls).

**Test strategy:**
- Assert the bar JSON parses, names all four outcomes, and that its floor is a number traceable to the Step 4 artifact rather than a literal.
- Assert the bar does not reference any Arm A output file — a bar that can read the result it grades is not frozen.

### Step 6: Run Arm A — conditioning-matched at matched duration
Files: scripts/kaggle/glm_cds_cond_kernel.py, wiki/glm_cds_cond_matched_raw_2026-12-09.json
Depends on: Step 5

**What changes:**
- Emit the conditioned kernel via the Step 2 builder and push to a **new** slug `glm-cds-cond-matched-a` (existing slugs are never re-pushed), `--gpu --dataset glm-cds-corpus-genomes`.
- Hard-cap training at **6,792 optimizer steps** — matched to the confounded run so duration is held and conditioning is the only variable. Apply the cap directly rather than via the wall-clock rate gate, since Step 4's settings may make 6,792 steps far cheaper and the rate gate would then allow more.
- Score with `--conditional --context 300`, both model arms (`base`, `finetuned`), both natural sets (`cds`, `cds_frameshift1`), all 5 seeds — 20 falsifier invocations, the same grid as the comparator.
- Pull to the session scratchpad; copy the adapter to `data/glm_cds_cond_adapter/` (gitignored) so a future arm can reuse it without a retrain.

**Test strategy:**
- Pre-push: assert the emitted kernel's frozen knobs are field-identical to the committed comparator except `MAX_SEQ`, the corpus-build call, and the step cap.
- In-kernel: the existing `validate_comparison_mode` calls must pass for both natural sets at `context=300`; the LoRA dispatch guard must still fire if nothing is trainable.
- Post-pull: assert 20 arm files landed and that the corpus manifest records a non-zero contig-edge skip count — a zero skip would mean the conditioned path silently fell back to bare CDS.

### Step 7: Regrade Arm A against the frozen bar
Files: scripts/glm_cds_capacity_regrade.py, wiki/glm_cds_cond_matched_result_2026-12-09.json, tests/test_glm_cds_capacity_regrade.py
Depends on: Step 6

**What changes:**
- Run the existing regrade over Arm A's 20 files, reusing `paired_control_band` and `base_anchor` unchanged; extend only where the comparator is now two-sided (Arm A vs the committed confounded run, and Arm A finetuned vs Arm A base).
- Write the result against the Step 5 bar, leading with the bar's mechanical verdict and recording any reading that diverges from it in a namespace-separate field rather than editing the bar.
- Report the frame control for **both** arms. The base arm's control is positive on 5/5 seeds but fails the paired separation rule, so any Arm A claim about frame must be stated at the same standard: suggestive is not established.

**Test strategy:**
- Extend `tests/test_glm_cds_capacity_regrade.py` with a two-sided-comparator case; keep the existing non-vacuity test that perturbs one seed's null and asserts `null_identical_across_arms` flips.
- Assert the regrade refuses when the two runs' nulls differ, since an unpaired comparison would read as a result.

### Step 8: Size and run Arm B — full duration as a bounded chain
Files: scripts/kaggle/cds_cond_chain_template.py, wiki/glm_cds_cond_full_result.json
Depends on: Step 7

**What changes:**
- Gate on Step 7: run Arm B only if the Step 5 bar's pre-committed consequence for Arm A's actual outcome says to. Record the gate decision either way — an arm not run for a pre-registered reason is a result, not an omission.
- Size the chain from Step 4's grid: number of links = `ceil(full_steps × measured_sec_per_step / usable_session_seconds)`, with the session budget kept at the existing `TIME_BUDGET_MIN × 0.45` discipline so scoring always has room.
- Reuse the proven resume path rather than rebuilding it: `_ckpt_path` / `_curve_path` / `CKPT_NAME_RE` from `scripts/finetune_arm_run.py`, staged by `upload_finetune_checkpoints.py`, with `reconcile_finetune_session.py` run **between every link**.
- Stop the chain on a stall: a link that seeds correctly and adds no optimizer steps ends the chain rather than costing another GPU session. Push each link to its own new slug `glm-cds-cond-full-l<N>`.

**Test strategy:**
- Offline: the link-count arithmetic is pure — assert it against the measured 41.9 h figure and a 9 h cap, and assert it refuses a zero or negative link count.
- Between links: `reconcile_finetune_session.py --against <prior>` must confirm added epochs and that curve-recomputed totals match the run record; a disagreement stops the chain.
- Assert checkpoint filenames match `CKPT_NAME_RE` before upload — a staged file the kernel ignores makes the kernel seed zero and blame the mount.

### Step 9: Close the ladder in the ledger and the project state
Files: soraya_runs/arms-ledger.json, project_state/glm-generator-finetune-2026-10-07.md, wiki/glm_cds_cond_ladder_2026-12-09.json
Depends on: Step 8

**What changes:**
- Replace `cds-conditioning-matched-retrain` with the measured A/B pair, each carrying its own metric, evidence and `resolved_at`; metrics stay signed higher-is-better as the ledger's convention requires.
- Append Action Log rows for the kill, the sizing probe, Arm A and Arm B, each naming its Kaggle slug so a number's host is part of its provenance.
- Write the ladder synthesis: what conditioning bought (Arm A), what duration bought given conditioning (Arm B), and which of the two confounds in the original run is now discharged. Record explicitly if the answer is that neither helps — that closes the fine-tune direction on evidence rather than leaving it open.
- Re-verify the frozen five and the prospective lock, and confirm `wiki/glm_cds_capacity_result_2026-12-08.json` is byte-unchanged.

**Test strategy:**
- Assert the ledger parses, every arm carries a metric or an explicit kill reason, and `ArmsLedger.blocking()` returns a verdict consistent with the ladder's outcome.
- Assert the frozen five are byte-identical and `verify_lock` returns `ok=True`; run the repo's tier-0 rule gate (command in Verification) and require 5/5.

## Execution Preview

Wave 0 (2 parallel):  Step 1 — Kill the unconditional re-score arm, Step 2 — Parameterize the builder
Wave 1 (1):           Step 3 — Conditioning-matched corpus path
Wave 2 (1):           Step 4 — Sizing probe on Kaggle
Wave 3 (1):           Step 5 — Freeze the Arm A bar
Wave 4 (1):           Step 6 — Run Arm A
Wave 5 (1):           Step 7 — Regrade Arm A
Wave 6 (1):           Step 8 — Size and run Arm B
Wave 7 (1):           Step 9 — Close the ladder

Critical path: Step 2 → Step 3 → Step 4 → Step 5 → Step 6 → Step 7 → Step 8 → Step 9 (8 waves)
Max parallelism: 2 agents

The ladder is deliberately serial: each step measures the thing the next step needs to size or grade. Only the ledger kill (Step 1) is independent.

## Risk Flags

- **Severity: high — the tokenizer ratio is [unverified] and Arm B's feasibility rests on it.** If conditioned 600 bp pairs already consume most of `MAX_SEQ`, dynamic padding buys little and the 41.9 h figure barely moves, which would make Arm B a long chain or infeasible as specified. Step 4 measures it before anything is sized; if both levers come back thin, Step 8's gate should prefer corpus subsampling over a many-link chain and say so.
- **Severity: high — the matched-duration claim is only as good as the step cap.** If Step 6 lets the wall-clock rate gate set the cap instead of applying 6,792 directly, Arm A would change conditioning *and* duration at once and answer neither question. Pinned in Step 6's pre-push test.
- **Severity: medium — conditioned training may need loss masking on the context.** Training on `context + CDS` with the loss over the whole string also teaches the model to generate upstream non-coding sequence, which is not the target task. This plan trains on the full string for parity with the comparator's method; whether to mask the context is a real design question that could confound Arm B. Flagged, not silently decided — see Open Questions.
- **Severity: medium — a Kaggle dataset that is not `ready` mounts as nothing, silently.** Every push in Steps 4, 6 and 8 gates on `kaggle datasets status` returning `ready`; existence plus a file listing is not sufficient.
- **Severity: low — the comparator must not move.** The confounded run is the baseline for Arm A. Step 2's golden sha256 test and Step 9's byte-check both exist to keep `glm_cds_capacity_kernel.py` and `wiki/glm_cds_capacity_result_2026-12-08.json` fixed.
- **Severity: low — server1 is not used, and that is a decision, not an oversight.** Recorded in Open Questions with its reasons so it can be overridden.

## Open Questions

1. **Loss masking on the conditioning context.** Should Arm A/B compute loss over `context + CDS`, or mask the context so only the CDS continuation is trained? Masking matches the scoring task more exactly; not masking matches the comparator's method. This changes what Arm B measures and is a design call I would rather have ratified than make silently. **Default if unanswered: no masking**, for parity with the comparator, recorded as a limit on the result.
2. **Compute placement — Kaggle for all GPU work, and why not server1.** The user said "server1 or kaggle". I am proposing **Kaggle for every GPU step**, because server1 is a GTX 1070 (Pascal, CC 6.1, 8 GB) whose measured VRAM budget already carries roughly 6.9 GB (SigLIP 2 ~2.0 GB plus a dna_decode fp32 1.2B ~4.9 GB), has no OS-level shell from this laptop (dispatch is only by `SendMessage` to a Claude session on the box), and cannot run bitsandbytes (CC ≥ 7.0 required) — while the T4 (Turing, 16 GB) has already run this exact kernel to completion. **Open:** whether server1 should nonetheless take a named role. If yes, the natural one is Arm B's between-link reconciliation.
3. **Where the seconds-range non-GPU work runs.** The regrade (Step 7) and the offline unit tests are pure Python in the seconds range, below the weight threshold the standing compute rule sets. Taken literally, "run everything on server1 or kaggle" would move them too. **Default if unanswered: run those locally** and keep every heavy and GPU job remote. Say the word and they move.
4. **Arm B's stopping rule if the chain stalls early.** If link 2 adds no steps, the chain stops — but does that close the duration question as "unanswerable at this geometry", or trigger the corpus-subsampling fallback? Pre-committing this in Step 5 would be better than deciding it mid-chain.

## Verification

- `uv run python scripts/check_rules.py` — tier 0 must stay **5/5 clean**; wiki JSON artifact count must not fall below **1031**.
- Frozen five byte-identical via `git diff --stat` on the named paths, and `verify_lock` returning `ok=True` against `wiki/prospective_lock_manifest_2026-08-31.json`.
- `uv run pytest tests/test_glm_cds_capacity_regrade.py tests/test_glm_cds_cond_corpus.py tests/test_build_glm_cds_capacity_kernel.py tests/test_glm_cds_cond_bar.py -q` — narrow explicit selection, seconds range.
- Builder golden test: no-argument emission sha256-matches the committed `scripts/kaggle/glm_cds_capacity_kernel.py`.
- Arm A: 20 arm files present; `base_anchor` reports `null_identical_across_arms = true`; corpus manifest records a non-zero contig-edge skip count.
- Arm B: `reconcile_finetune_session.py` confirms added steps at every link, with curve-recomputed totals matching the run record.
- Kill-record provenance: the reason quoted in `wiki/glm_cds_unconditional_arm_killed_2026-12-09.json` must appear verbatim in `dna_decode/glm/knob_contract.py` — a read-only cross-check, so the file is deliberately absent from any step's `Files:` list.
- Every reported number names its host (Kaggle slug) in the artifact that carries it.

## Save-time amendments

Captured at: 2026-12-09
Source: `/save-plan` arguments

**Audit notes only.** `/execute-plan` reads ONLY `## Implementation Steps` for executable work;
nothing in this section is an instruction. If an amendment changes a Step contract (file lists,
dependencies, structure), re-validation fires and the plan must go back through `/technical-plan`
before execution.

- kill the unconditional re-score arm (knob contract refuses it)
- ladder is conditioning-matched at matched duration, then full duration
- all GPU work on Kaggle

<!-- toolkit: check=clean waves=clean gate=fired:open-questions,unverified -->
