## Lens status
Repo-index: absent (`$HOME/.claude/scripts/repo-index-status.sh` not installed) — source-only reading, no degradation claimed.
sentrux: present — Architecture Gate applies if the plan is judged structural; Step 5 is the only step touching a shipped library module.
codex: absent — review input for this plan was Claude-only and said so.
gh: present (unused by this plan).
project-rules.md: absent — `## Project Rules Check` omitted per the skill's conditional rule.
DESIGN.md: absent; plan touches no UI.

## Problem Statement

The masked-diffusion generator arm has two density measurements of the SAME checkpoint that disagree
in sign, and the disagreement was discovered only because today's work duplicated an instrument that
already existed. Resolving which number means what is the gate on every other question in the arm.

- **In-distribution** (`wiki/glm_diffusion_learned_anything_2026-12-02.json`, 2026-12-02, 1,278
  held-out windows from the training corpus): per-token NLL bound **1.3134** against the best Markov
  order (7) at **1.3367** and uniform **1.3863** — model ahead by 0.0233 nats, everything beating
  uniform.
- **Out-of-distribution** (`wiki/glm_beyond_kmer_two_sets_2026-11-23.json`, 2026-11-23, 120 windows ×
  30 positions = 3,600 predictions, orthology-free MG1655 windows, `left_only` arm with the
  information budget matched): paired delta **−0.0191** — model **BEHIND** the order-3 chain. At the
  earlier n=48 geometry the same cell read **+0.0192 ahead**, and that artifact's own text records
  that the sign flipped on sample size.

These are not rival estimates of one quantity; they differ in eval set, in arm, and in whether the
null sees matched information. The arm cannot be graded, and no acceptance bar can be written, until
the eval-set axis is measured rather than inferred.

Success criteria: (1) one scorer produces both numbers with eval set as the only free variable;
(2) the committed record carries the scoped claim instead of an unqualified one; (3) the sample-
fidelity axis gets a pre-registered reading rule before it is used to grade anything; (4) the
sampler-versus-weights question gets an experiment that can actually separate them.

Non-goals: retraining anything; changing any frozen acceptance bar; retiring the distinguishability
axis; touching the frozen five or the active prospective lock.

## Codebase Context

- `scripts/glm_beyond_kmer.py` — the PRIMARY density instrument, shipped 2026-11-22. Two arms:
  `left_only` (primary; masks position i and everything right of it so model and chain predict from
  the same unmasked left prefix) and `bidirectional` (secondary, information-asymmetric in the
  model's favour). Paired per window. Its docstring already records the k=4-saturation insight and
  already states that infilling skill is not generation quality.
- `scripts/glm_baseline_panel_ce.py` — zero-torch panel scorer over PERSISTED per-window CE in
  `wiki/glm_repretrain_scored_2026-11-25/`, adding site-independent and shuffled-null columns with a
  6-decimal reconcile gate that REFUSES (exit 2) on mismatch. Deliberately does not write the
  mission-gap panel artifact, because that path is also a constraint-expiry argument and a test
  fixture — three authority calls it declines to make.
- `scripts/glm_diffusion_learned_anything.py` — written 2026-12-02 (this session). Measures the
  t-averaged per-token NLL bound on the in-distribution split, replicates the trainer's estimator
  across seeds (mean 2.6138, sd 0.1068), and sweeps Markov orders 1–8. It is a partial DUPLICATE of
  the above and uses the framing `glm_beyond_kmer` explicitly ranks second.
- `scripts/glm_kmer_divergence_probe.py` — written 2026-12-02. Sample-side 4-mer L1 against a
  natural-vs-natural noise floor with a uniform-random upper anchor. No prior equivalent found.
- `dna_decode/glm/diffusion.py` — `sample()` starts from an all-`MASK_ID` tensor with
  `ts = linspace(1.0, 0.0, steps+1)`; `temperature` is ALREADY a parameter. The reveal loop writes
  with `torch.where(reveal, draw, x)` over `masked = x == MASK_ID`, so real positions are preserved
  automatically — infill needs a different starting state and start-`t`, not new reveal logic.
- `dna_decode/glm/falsifier.py` — `kmer_features(k=4)`, `positional_features`, `heldout_auroc`,
  `self_control_ceiling`. Its `positional_features` docstring records that a trivial null nearly
  saturates a k-mer discriminator.
- `scripts/regulatory_arm_score.py` — `--result` and `--panel` required, `--bar`, `--n-cell-types`,
  `--out`. Verified guarded: `tests/test_regulatory_arm_score.py:63` names the ninth-outcome problem
  and lines 234–235 pin the bar's declared outcome set against what the scorer can emit.
- Tests: `tests/test_diffusion_sampler_device.py` asserts CPU sampler output is bit-identical, which
  is the pin Step 5's refactor must not break. `tests/test_glm_beyond_kmer_eval_sets.py` names
  `test_the_default_path_still_reproduces_the_committed_numbers` as its load-bearing test.

### Reusable-Code Survey

- `scripts/glm_beyond_kmer.py` — REUSE its eval-set construction and `left_only` arm in Step 1 rather
  than re-deriving either. This is the single most important reuse in the plan.
- `dna_decode/glm/falsifier.py::kmer_features` — REUSE for the k-sweep in Step 4 instead of the local
  counter in `glm_kmer_divergence_probe.py`.
- `dna_decode/glm/baselines.py::MarkovGenerator` — REUSE as the null everywhere; already used by both
  existing scorers and by today's probes.
- `dna_decode/glm/diffusion.py::corrupt` — REUSE to build the infill starting state in Step 5.
- `dna_decode/eval/clonality.py` and `dna_decode/glm/frame_verdict.py` — searched, NOT applicable.
- Searched: `graphify-out/GRAPH_REPORT.md` (absent), `dna_decode/*` package roots, `scripts/glm_*.py`,
  `tests/test_glm_*.py`, `tests/test_diffusion_*.py`.

## Pre-Change Baseline

Preserve every one of these; any step that moves one without saying so is a regression.

- In-distribution NLL bound 1.3134 nats; best Markov order 7 at 1.3367; uniform 1.3863; margin 0.0233.
- Out-of-distribution `left_only|markov_ecoli` paired delta −0.0191 at n=3,600 (and +0.0192 at n=48).
- Trainer eval-loss estimator: mean 2.6138, sd 0.1068 over 40 seeds; committed value 2.7754 sits
  1.51 sd out; self-consistency 2×bound 2.6269 vs 2.6138.
- Sample fidelity: 4-mer L1 multiples of the noise floor — chain 1.00×, diffusion 1.96× (256 steps) /
  1.98× (1024) / 2.35× (64), uniform 2.96×; floor median L1 0.1008, max 0.1322.
- Distinguishability (mode `both`): 0.9574 / 0.9050 / 0.9378 / 0.9246 at 64 / 256 / 512 / 1024 steps;
  chain 0.6679; natural-vs-natural ceiling 0.5864.
- Leakage on the in-distribution split: 0 identical, 12 of 1,278 sharing an aligned 50 bp block.
- Frozen five byte-unchanged and the active prospective lock verifying.
- Test suite: **unknown this session** — the run was stopped having written 0 bytes. Step 0 re-measures
  it before anything else is believed.

## Verification Signal

- Step 1 emits BOTH density numbers from one scorer with eval set the only free variable, and refuses
  to print a single headline figure.
- `glm_beyond_kmer`'s committed numbers still reproduce after Step 1 (its own load-bearing test).
- Step 5's refactor leaves `sample()` bit-identical on CPU (existing device test still green).
- Step 6's ladder statistic is computed over generated positions only, and reports the
  boundary-inclusive variant separately.
- Step 4's pre-registration file exists and is committed BEFORE any number from Step 6/7/8 is read.
- Frozen five byte-unchanged; `verify_lock` still `ok=True`; AMR report card byte-identical.
- Suite count at the end is no worse than Step 0's measurement.

## Implementation Steps

### Step 0: Re-measure the test suite to a known number
Files: wiki/suite_baseline_2026-12-02.txt
Depends on: none

**What changes:**
- Run `uv run pytest tests/ -q` to completion with output written to a file, with no torch job holding
  a model concurrently (the standing rule), and record pass/fail counts.
- No code changes. This exists because the baseline above currently says "unknown".

**Test strategy:**
- The run IS the test. Record the exact command and counts; compare against the 14-failed / 6,759-passed
  figure recorded in CLAUDE.md for 2026-10-21 and note drift without "fixing" anything here.

### Step 1: Reconcile the two density verdicts with eval set as the only variable
Files: scripts/glm_density_eval_set_reconcile.py, wiki/glm_density_eval_set_reconcile_2026-12-02.json
Depends on: none

**What changes:**
- New script importing `glm_beyond_kmer`'s eval-set construction and arm logic rather than
  re-deriving it, and scoring the one checkpoint on a 2×2: {in-distribution split, orthology-free} ×
  {left_only, bidirectional}, each against `markov_ecoli`, `markov_pooled` and uniform.
- A reconcile gate reproduces `glm_beyond_kmer`'s committed `left_only|markov_ecoli` cell before any
  new cell is reported, and REFUSES (exit 2) on mismatch.
- The artifact emits no single headline; `verdict` names the eval-set dependence explicitly and
  records that a positive in-distribution and a negative out-of-distribution is the expected shape of
  a model that fit its corpus and does not generalise off it.

**Test strategy:**
- Unit: the 2×2 keys are all present and the refusal fires on a deliberately perturbed committed cell.
- Integration: the committed cell reproduces to the artifact's stored precision.
- Non-vacuity: assert the two eval sets yield DIFFERENT deltas, so a silently-identical eval-set
  construction cannot pass.

### Step 2: Scope the committed record to in-distribution and cite the out-of-distribution result
Files: wiki/glm_diffusion_criterion_instrument_mismatch_2026-12-02.md
Depends on: Step 1

**What changes:**
- Retract the unqualified "the checkpoint is the better density model" claim; restate it as
  in-distribution-only, with the n=3,600 out-of-distribution delta of −0.0191 beside it.
- Record that today's instrument used the framing `glm_beyond_kmer` ranks second, and that the
  existing primary instrument predates it by ten days.

**Test strategy:**
- Manual read-back of the retraction against Step 1's artifact.
- The standing read-only contract-number audit is run once at the end of the plan, not per step; it
  is listed under `## Verification` so it is not duplicated here.

### Step 3: Subordinate the duplicate instrument so the two cannot drift
Files: scripts/glm_diffusion_learned_anything.py, wiki/glm_diffusion_learned_anything_2026-12-02.json
Depends on: Step 1

**What changes:**
- Header states it measures the IN-DISTRIBUTION split only, names `scripts/glm_beyond_kmer.py` as the
  primary out-of-distribution instrument, and points at Step 1's reconcile artifact.
- Its `verdict` string gains the eval-set qualifier so the JSON cannot be quoted unscoped.

**Test strategy:**
- Unit: the artifact's verdict string contains the eval-set qualifier (guards against re-publishing
  an unscoped headline).

### Step 4: Pre-register the sample-fidelity axis before it grades anything
Files: wiki/glm_eval_axis_preregistration_2026-12-02.json, scripts/glm_kmer_divergence_probe.py
Depends on: none

**What changes:**
- Write a pre-registration recording, for each axis, the expected direction BEFORE measurement —
  explicitly including the expectation that the model also LOSES at k=5, so adopting k=5 cannot be
  metric-shopping; and the commitment that the distinguishability axis is never retired.
- Parameterise the probe's `K` and route k-mer counting through
  `dna_decode.glm.falsifier.kmer_features` instead of the local counter.

**Test strategy:**
- Unit: k=4 reproduces today's committed multiples exactly (1.00× / 1.96× / 2.96×) — the reconcile
  gate for the parameterisation.
- Unit: the pre-registration parses and names every axis the later scripts emit.

### Step 5: Extract the reveal loop so generation can start from real sequence
Files: dna_decode/glm/diffusion.py, tests/test_diffusion_infill.py
Depends on: none

**What changes:**
- Extract `sample()`'s reveal loop into a helper taking a starting tensor and a starting `t`;
  `sample()` calls it with the all-mask state and `t=1.0`, unchanged in behaviour.
- Add `infill(model, x0, t0, ...)` which builds the starting state via `corrupt(x0, t0)`, schedules
  `linspace(t0, 0.0, steps+1)` rather than from 1.0, and returns decoded sequences AND the
  generated-position mask so downstream statistics can exclude real positions.

**Test strategy:**
- Regression: the existing sampler device-parity test must stay green — `sample()` output
  bit-identical on CPU. That test is not modified by this step, so it is not listed under `Files:`;
  its path is named once under `## Verification`.
- Unit: `infill` at `t0` near 0 returns the real sequence almost unchanged; at `t0=1.0` it equals
  `sample()` for the same seed; the returned mask has the expected count; no `MASK_ID` survives.
- Unit: the schedule starts at `t0` (a start of 1.0 would mis-set the reveal probability).

### Step 6: Run the infill ladder and read its shape
Files: scripts/glm_infill_ladder.py, wiki/glm_infill_ladder_2026-12-02.json
Depends on: Step 4, Step 5

**What changes:**
- Sweep `t0` across a fixed grid, generating from real context and measuring k-mer L1 against the
  natural-vs-natural floor over GENERATED POSITIONS ONLY, with the boundary-inclusive variant
  reported separately.
- Reading rule fixed in the file before any number: a statistic that degrades monotonically with `t0`
  supports compounding self-conditioning error; a flat one refutes it and points at the marginals.

**Test strategy:**
- Unit on synthetic sequence: restricting to generated positions changes the statistic versus the
  whole-sequence version (the confound this step exists to avoid).
- Unit: at the smallest `t0` the whole-sequence variant is near the floor while the
  generated-only variant is not — the specific false-clean result C3 warned about.

### Step 7: Sweep sampling temperature
Files: scripts/glm_temperature_sweep.py, wiki/glm_temperature_sweep_2026-12-02.json
Depends on: Step 4

**What changes:**
- Sweep `temperature` (already a `sample()` parameter, so no library change) and report k-mer L1
  multiples plus GC, at the step count the sweep already identified as best.

**Test strategy:**
- Unit: the swept variable demonstrably moves the output before any conclusion is drawn.

### Step 8: Measure each axis's resolution by seed replication
Files: scripts/glm_axis_resolution.py, wiki/glm_axis_resolution_2026-12-02.json
Depends on: Step 4

**What changes:**
- Time ONE seed first and print the projected total, replacing the withdrawn "~20 minutes" estimate
  with a measured one before committing to K seeds.
- Replicate across generation seeds at one declared step count, emitting distinguishability AND k-mer
  L1 AND the density bound from the same run, with a standard deviation for each.

**Test strategy:**
- Unit: refuses to report a resolution from fewer than the declared seed count.
- Unit: the per-axis standard deviations are reported separately and never pooled.

### Step 9: Re-grade the regulatory arm against the amended bar
Files: wiki/regulatory_arm_regrade_2026-12-02.json
Depends on: Step 0

**What changes:**
- Run `scripts/regulatory_arm_score.py` against the committed 30 November result and its panel cache
  under the amended bar, producing the arm's first graded verdict since the amendment.
- Record the bar's sha256 and that the verdict-set completeness test was verified present beforehand.

**Test strategy:**
- Pre-flight: confirm the regulatory scorer's own test module is green — in particular its
  verdict-set completeness assertion — before trusting the verdict. Path named under `## Verification`.
- Manual: if the verdict is `REGULATORY_SIGNAL`, treat it as a headline claim requiring its own
  falsification pass, NOT as a result to publish from this plan.

### Step 10: Fill the never-measured progress proxy that blocks two families
Files: project_state/glm-generator-finetune-2026-10-07.md
Depends on: Step 1

**What changes:**
- Route a `/project-state` mutation (AC9: ledger writes go through the skill, never a hand edit) to
  record the proxy from the measurements Steps 1 and 4 produce.

**Test strategy:**
- Re-run the eligibility ranker and confirm `glm-distribution-alignment-2026-10-07` moves off
  `blocked:predecessor`.

## Execution Preview

- **Wave 0** (no dependencies, max parallelism 4): Step 0, Step 1, Step 4, Step 5
- **Wave 1**: Step 2, Step 3, Step 6, Step 7, Step 8, Step 9, Step 10
- Total waves: 2. Critical path: Step 5 → Step 6 (the infill ladder is the deepest chain and the only
  step touching a shipped library module).
- Intra-wave file overlap: none. Step 1 writes a NEW script rather than editing
  `glm_diffusion_learned_anything.py`, specifically so it does not collide with Step 3 in a later wave.

## Risk Flags

- **Metric-shopping remains the central risk.** Step 4's pre-registration is the only thing standing
  between this plan and an unfalsifiable one. If Step 4 slips to after Step 6, the plan loses its
  epistemic basis even if every number is correct.
- **Step 5 edits a shipped library module** (`dna_decode/glm/diffusion.py`). The refactor must be
  behaviour-preserving; `tests/test_diffusion_sampler_device.py` is the pin, and it only covers CPU.
  CUDA bit-identity is NOT asserted anywhere, so a CUDA user could see a change this plan cannot
  detect. [grounded]
- **Cross-architecture density comparison is invalid** and this plan does not attempt it: the
  diffusion number is an ELBO upper bound while an autoregressive model's is exact, and tokenizer
  scale differs. Any future autoregressive arm must report bits/base and must not be ranked against
  the diffusion bound. [grounded]
- **Step 9 could return a headline.** A `REGULATORY_SIGNAL` verdict would be the arm's first positive
  and must not be published out of this plan without its own falsification pass.
- **`wiki/data_inventory.{json,md}` are modified in the working tree** and `NEXT.md` marks them a
  degraded census that must not be committed. No step here stages them; restoring them is a separate
  user decision because it discards working-tree content.
- **Suite baseline unknown** until Step 0, so "no new failures" is unverifiable before it runs. This is
  why Step 0 exists and why Step 9 depends on it.
- **`D:` resolves this session but is NOT the data drive** — `D:/dna_decode_cache` exists while
  `refseq`, `embeddings`, `proteingym`, `sra` and `tb_indep` are all absent. Nothing in this plan may
  treat the external cache as available. [grounded]
- Architecture Gate: sentrux is present and Step 5 touches a library module, so a structural compare
  is advisory-available; it never substitutes for the tests above.

## Open Questions

- **Should k=5 be adopted into the arm's grading at all?** The principled case is that an order-3
  chain is optimal-by-construction at k≤4 and not at k≥5; the cost is that it edits a criterion and we
  pre-register that we lose there too. Decision is the user's (acceptance bar).
- **Which eval set should the arm be GRADED on** once Step 1 has measured both? In-distribution
  flatters the model; orthology-free is accessory-gene biased, so a negative there is confounded with
  out-of-distribution failure — the existing artifact says so itself. This is an acceptance-bar call,
  not a technical one.
- **Does `glm_diffusion_learned_anything.py` deserve to exist** after Step 1, or should Step 3 be a
  deletion rather than a subordination? Keeping two instruments invites drift; deleting loses the
  trainer-estimator replication, which nothing else does.
- Whether the regulatory arm's new ledger should be seeded now or after Step 9's verdict is known.

## Verification

1. Run Step 0's suite command and record counts; at the end of the plan, re-run and compare.
2. `uv run python scripts/glm_density_eval_set_reconcile.py` exits 0 and its artifact carries all four
   2×2 cells plus the reproduced committed cell.
3. `uv run pytest tests/test_diffusion_sampler_device.py tests/test_diffusion_infill.py tests/test_glm_beyond_kmer_eval_sets.py tests/test_regulatory_arm_score.py -q` green. The first is the
   bit-identity pin for Step 5; the last carries the verdict-set completeness assertion Step 9 relies on.
4. `git diff --stat` shows the frozen five untouched: `dna_decode/eval/amr_rules.py`,
   `dna_decode/data/calibrated_amr_rules.json`, `dna_decode/data/mic_tiers.py`,
   `dna_decode/data/shipped_decoder_surface.py`, `dna_decode/eval/cohort_manifest.py`.
5. Re-verify the active prospective lock reports `ok=True`.
6. Rebuild the AMR report card and confirm it is byte-identical.
7. Confirm `wiki/data_inventory.json` and `wiki/data_inventory.md` are not staged.
8. Run the standing contract-number audit read-only and confirm `NOTHING_TO_ADJUDICATE` still holds —
   no cell contract should cite a number Step 2 or Step 3 moved.

## Save-time amendments

Captured at: 2026-12-03
Source: `/save-plan` arguments

These are AUDIT NOTES, not executable instructions. `/execute-plan` reads only
`## Implementation Steps` for work to perform. If an amendment changes a Step's contract (its
file list, its dependencies, or its structure), re-run `/technical-plan` before `/execute-plan`:
the toolkit footer below would have fired, and the executable body would otherwise be out of
sync with the amendment's intent.

- scoped to in-distribution after finding glm_beyond_kmer already answers the density question out-of-distribution
- 11 steps, 2 waves

<!-- toolkit: check=clean waves=clean gate=fired:open-questions -->
