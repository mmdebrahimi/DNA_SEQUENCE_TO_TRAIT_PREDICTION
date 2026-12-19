# Settle Whether Score-Only Base Is A Stable Instrument Before Buying The Base Arm

## Lens status
Repo-index: absent (`repo-index-status.sh` unavailable) — source-only reading.
Tooling: `sentrux` present, `gh` present, `codex` ABSENT.
`project-rules.md`: absent — Project Rules Check omitted.
`DESIGN.md`: absent — no UI surface in this plan.
Wiki replay: 85 HIGH-salience entries; the four most recent (all 2026-12-15) touch these exact files.
GPU quota re-read at plan time, not reconstructed: 4.13 h remaining of 30.00 h, refresh 2026-12-19T00:00:00+00:00.

## Problem Statement

The CDS duration contrast now CLEARS the standard at n=45, but Arm B's OUTCOME is still
unassigned, and the arm that would assign it refused.

Of the bar's four named outcomes, `DURATION_CLOSES_THE_GAP_TO_BASE` is the one whose criteria
both read true — but its second condition ("cond-at-full is no longer below base by a contrast
that clears") is satisfied by an UNDERPOWERED NULL rather than by evidence: base minus
cond-at-full is -1.2695 at p 0.697 on n=5. The base arm that would power it was pushed as
`glm-cds-base-at-blocka-seeds` and REFUSED at its own reconcile gate after 33.2 min, before
spending a single fresh seed.

The refusal is not a plumbing fault to route around. It measured something: base's
percent-closed is KERNEL-SHAPE DEPENDENT by 4.77 points (10.8238 chain-shaped against 6.0517
score-only at the one cell scored), which is the size of the entire duration-plus-coverage
effect. Until it is known whether score-only base is a STABLE instrument in its own shape,
scoring 45 base cells would average an instrument of unknown reproducibility and compare it
against adapters that reconciled exactly.

So the goal is to buy the cheap decisive measurement first — does score-only base reproduce
its own value? — and only then buy the arm. Re-pushing the arm as specified would refuse
again, because its pin is the chain-shaped value.

Non-goals: changing any frozen clause; re-running l1 or l3; extending the grader; resolving
WHY base is shape-dependent (recorded as an unfalsified hypothesis, not in scope here).

## Codebase Context


See: ./codebase-context.md

## Pre-Change Baseline

- Arm B OUTCOME: `INDETERMINATE_UNDERPOWERED` as recorded at n=5; after the n=45 grade it is
  criteria-met-second-condition-unearned, with no outcome assigned.
- base minus cond-at-full: mean -1.2695, t -0.418, p 0.697, n=5, does NOT clear; per-seed
  [9.205, -8.824, -1.177, -0.215, -5.336], sd 6.7905.
- base percent-closed at seed 11: 10.8238 chain-shaped vs 6.0517 score-only — a 4.77-point
  shape dependence, un-reproduced.
- Score-only base measurements in existence: ONE (seed 11).
- `uv run pytest tests/test_cds_score_only.py -q` -> 31 passed in 7.74 s.
- `uv run python scripts/check_rules.py` -> RULES CLEAN (18 rules, 13 enforced).
- Frozen five: unchanged; prospective lock verifies 5/5, lock_date 2026-08-31.
- GPU quota: 4.13 h remaining, refresh 2026-12-19.

## Verification Signal

- `file-exists wiki/glm_cds_base_scoreonly_reference_2026-12-16.json` — the one score-only base
  cell is committed with provenance.
- `file-exists wiki/glm_cds_base_probe_bar_2026-12-16.json` — probe outcomes frozen BEFORE the
  probe runs, both branches named with consequences.
- `test-exit-0 uv run python scripts/kaggle/dryrun_kernel.py scripts/kaggle/glm_cds_base_probe_kernel.py`
  — exit 0.
- `test-exit-0 uv run pytest tests/test_cds_score_only.py -q` — still green, count strictly above 31.
- `test-exit-0 uv run python scripts/check_rules.py` — RULES CLEAN.
- `test-exit-0 git diff --quiet HEAD -- dna_decode/eval/amr_rules.py dna_decode/data/calibrated_amr_rules.json dna_decode/data/mic_tiers.py dna_decode/data/shipped_decoder_surface.py dna_decode/eval/cohort_manifest.py`
  — frozen five byte-unchanged.
- `file-exists wiki/glm_cds_base_probe_result_2026-12-16.json` — the probe's verdict recorded,
  whichever way it lands.

## Implementation Steps

### Step 1: Commit the one score-only base cell as a citable reference
Files: wiki/glm_cds_base_scoreonly_reference_2026-12-16.json
Depends on: none

**What changes:**
- Commit the verified cell: `base|cds|11` model 0.97500 / null 0.99770 / ceiling 0.62260 ->
  6.0517 percent-closed, sourced from `arm_base_cds_s11.json` returned by
  `glm-cds-base-at-blocka-seeds`, re-derived through `build_cds_grid_from_arms.py` (exit 0).
- Record beside it the chain-shaped value it disagrees with (0.95710 -> 10.8238) and that the
  chain value is byte-identical across three committed grids, all chain-shaped.
- State that this file is the PIN SOURCE for Step 4 and that pinning a run against this value
  tests reproducibility of the score-only shape, which is the measurement — not a tautology.

**Test strategy:**
- `file-exists` on the artifact; `json.loads` round-trip.
- Assert the stored model value equals the arm file's value to 1e-09 (no hand-typed numbers).

### Step 2: Freeze the probe bar before the probe exists
Files: wiki/glm_cds_base_probe_bar_2026-12-16.json
Depends on: Step 1

**What changes:**
- Pre-register the binary outcome. REPRODUCES: the reconcile cell matches 0.97500 within 1e-06
  -> score-only base is deterministic in its own shape, the 4.77-point shape dependence is a
  stable property, and the full arm becomes purchasable pinned against this reference.
  DOES_NOT_REPRODUCE: a third value -> neural generation is not run-to-run reproducible for this
  arm, the reconcile approach for base is void, and the 45-cell buy is CANCELLED rather than
  re-pinned, because averaging a non-reproducible instrument answers nothing.
- Record the sizing that makes the probe-before-buy ordering mandatory, with the cushion as a
  RATIO per the 2026-12-15 lesson: on the pilot sd 6.7905, half-width against the 3.00
  equivalence bound is 2.94 at n=23 (cushion 1.02x), 2.04 at n=45 (1.47x), 1.64 at n=68 (1.83x);
  under a 1.5x pilot error n=23 and n=45 both FAIL and only n=68 survives; under 2.0x all three
  fail. So n=23 is not a defensible buy and n=45 is the floor.
- Name the known blindness explicitly: the dry-run CANNOT exercise this gate, because under the
  stub the reconcile branch reports `reconcile_VACUOUS`. Green means the plumbing ran.

**Test strategy:**
- `file-exists` + JSON parse.
- Assert both branch keys are present and that each carries a consequence string.

### Step 3: Add the probe recipe to the kernel builder
Files: scripts/kaggle/build_glm_cds_capacity_kernel.py
Depends on: none

**What changes:**
- Add recipe `base-scoreonly-probe`: `CDS_SCORE_ONLY=1`, `CDS_SCORE_BASE=1`,
  `CDS_SCORE_SETS=cds`, `CDS_SEEDS=23,29,31`, and
  `CDS_RECONCILE=base:11:0.97500:0.99770:0.62260` — the score-only pin from Step 1, NOT the
  chain pin that caused the refusal.
- Do NOT bake `CDS_SCORE_ADAPTERS`: its template default is already empty and the builder refuses
  a knob whose bake changes no line.
- Comment why the three seeds are 23/29/31: they are the first three of block A's list, so l3
  cells already exist at each, which is what lets Step 7 assemble a seed-matched grid with no
  further GPU spend.

**Test strategy:**
- Emit and assert the builder reports exactly one changed line per baked knob.
- Assert the emitted kernel's baked `CDS_RECONCILE` is the score-only value, not 0.95710.

### Step 4: Emit the probe kernel and drive it locally
Files: scripts/kaggle/glm_cds_base_probe_kernel.py
Depends on: Step 3

**What changes:**
- Emit via `build_glm_cds_capacity_kernel.py --link base-scoreonly-probe`.
- Run `scripts/kaggle/dryrun_kernel.py` on the EMITTED kernel per the standing rule that no CDS
  kernel is pushed without being driven locally first.
- Record the dry-run's notes: expect `score_base: true`, `n_arms: 1`, `expected_cells: 3`,
  `base_arm_KEPT_by_request`, and `reconcile_VACUOUS` — the last one confirming the gate was
  reached but examined nothing under the stub.

**Test strategy:**
- Dry-run exit 0 is the gate.
- Assert the emitted file differs from `glm_cds_base_probe_kernel.py`'s template only in baked
  knob lines plus the payload line.

### Step 5: Pin the base-pin semantics by test
Files: tests/test_cds_score_only.py
Depends on: Step 3

**What changes:**
- Add a test that `parse_reconcile` accepts a `base`-labelled entry and returns the five fields
  typed correctly — the behaviour Step 3's recipe depends on.
- Add a test reading the recipe from the builder and asserting its reconcile pin's model value
  equals the committed reference artifact's value, so the pin cannot silently drift back to the
  chain value.
- Add a test asserting `parse_score_adapters("", allow_empty=True)` returns `[]` while the
  default still refuses, pinning the base-only shape.

**Test strategy:**
- `uv run pytest tests/test_cds_score_only.py -q`; count must exceed 31 and stay green.
- Prove non-vacuity by flipping the pin to 0.95710 in a temporary copy and asserting the test fails.

### Step 6: Push the probe and record its verdict
Files: wiki/glm_cds_base_probe_result_2026-12-16.json
Depends on: Step 2, Step 4, Step 5

**What changes:**
- Re-read `kaggle quota` immediately before pushing; do not reconstruct it by subtraction.
- Push `glm_cds_base_probe_kernel.py` on a NEW unburned slug. Expected cost: startup ~28.7 min
  (derived from the refused run's 33.2 min to reach its reconcile verdict, minus one 4.54-min
  cell) plus 4 cells at 4.54 min = ~47 min, about 0.78 h.
- Record the verdict against the Step 2 bar verbatim, including the observed reconcile value to
  five decimals, whichever branch fires.

**Test strategy:**
- `file-exists` on the result artifact.
- Read the kernel log and assert `reconcile_passed` carries `n_cells >= 1` and no
  `reconcile_VACUOUS` — a pass that examined nothing is not a pass.

### Step 7: Assemble a seed-matched grid and take the underpowered base-vs-l3 look
Files: wiki/glm_cds_base_vs_l3_underpowered_2026-12-16.json
Depends on: Step 6

**What changes:**
- Assemble a grid from base arm files at seeds 11/23/29/31 plus l3 arm files at the SAME four
  seeds, so `seeds_in` returns identical sets and the grader does not refuse.
- Grade `--minuend base --subtrahend l3_88287`; seed 11 lands in `reconcile_seeds_present_in_this_grid`
  and 23/29/31 form the primary.
- Label the output UNDERPOWERED_LOOK_NOT_A_VERDICT: n=3 against a design sized at 45. Its value
  is the SIGN and rough magnitude, which de-risks the full buy.
- If the scratchpad has been cleared, re-pull the l3 arm files from `glm-cds-scoreonly-a2` and
  `glm-cds-scoreonly-b` first.

**Test strategy:**
- Grader exit 0 and a non-empty primary.
- Assert the artifact carries the not-a-verdict label and an explicit n.

### Step 8: Buy the full base arm at n=45, refresh-gated
Files: wiki/glm_cds_base_n45_grid_2026-12-19.json
Depends on: Step 6

**What changes:**
- Gate on Step 6 returning REPRODUCES. On DOES_NOT_REPRODUCE this step is CANCELLED, not re-pinned.
- Gate on the 2026-12-19 quota refresh. The job is ~3.88 h (28.7 min startup plus 45 cells at
  4.54 min) against 4.13 h remaining today, a 6 percent margin — too thin to start, and the
  probe must be paid for out of the same balance.
- Add recipe `base-at-all-45-seeds` with both blocks' seed lists and the same score-only pin.
- Dry-run before pushing, as in Step 4.

**Test strategy:**
- Dry-run exit 0; `expected_cells: 45`.
- After the run, assert 45 fresh base cells plus the reconcile cell are present.

### Step 9: Grade base minus cond-at-full and assign Arm B's outcome
Files: wiki/glm_cds_arm_b_outcome_2026-12-19.json
Depends on: Step 8

**What changes:**
- Grade `--minuend base --subtrahend l3_88287` on the n=45 seed-matched grid under the same
  amended rule, reporting both verdicts as the grader does.
- Assign the outcome from the bar's four, using the measured base comparison instead of the
  underpowered null: `DURATION_CLOSES_THE_GAP_TO_BASE` if base-minus-cond does not clear,
  `DURATION_HELPS_BUT_NOT_ENOUGH` if it clears positive.
- Carry the `DURATION_PLUS_COVERAGE` label forward: whatever the outcome, the contrast moves
  gradient steps AND corpus coverage, and the coverage control cleared at -5.5160 points.
- State the measured sd of this contrast beside the result, since every figure in the Step 2
  sizing rests on a 5-point pilot estimate.

**Test strategy:**
- Grader exit 0; artifact carries n, both verdicts, the measured sd and the coverage label.
- Assert the assigned outcome's criteria are quoted verbatim from the frozen bar.

## Execution Preview

- Wave 0: Step 1, Step 3
- Wave 1: Step 2, Step 4, Step 5
- Wave 2: Step 6
- Wave 3: Step 7, Step 8
- Wave 4: Step 9

Total waves 5; max parallelism 3; critical path Step 1 -> Step 2 -> Step 6 -> Step 8 -> Step 9.
Wave 3's two steps are file-disjoint but NOT wall-clock parallel: Step 8 is refresh-gated to
2026-12-19 while Step 7 can run as soon as the probe lands.

## Risk Flags

- **The dry-run cannot reach the thing being tested.** Under the stub the reconcile branch
  reports `reconcile_VACUOUS`, so a green Step 4 says the plumbing ran and nothing about whether
  the pin is right. This is the same blindness recorded on 2026-12-15 ("a green dry-run that
  could not reach the broken line"), which cost a Kaggle session. Mitigation is Step 6's log
  assertion that `n_cells >= 1`, not a stronger dry-run.
- **The pin is self-referential by design and must not be described otherwise.** Pinning the
  probe against the refused run's own value tests reproducibility, which is the measurement; it
  would be circular only if it were then reported as agreement with the published record.
- **Every sizing figure rests on a 5-point pilot sd (6.7905).** This project set an equivalence
  bound on a 1.17x cushion against a pilot that erred 3.27x, one day ago. The cushion is stated
  as a ratio and n=23 is rejected on that basis, but n=45's 1.47x would also fail a 1.5x error.
  Step 9 must publish the measured sd so the next design is not sized from this one either.
- **Quota is the binding constraint and it is shared.** 4.13 h remains against ~0.78 h for the
  probe and ~3.88 h for the full arm; both cannot be bought this week, which is why Step 8 is
  refresh-gated. A peer session shares the account's GPU slots.
- **The l3 arm files live in a non-durable scratchpad.** Step 7 depends on them; re-pull from the
  two completed slugs if cleared.
- **`[unverified]` — the per-cell cost for a base-only run.** 4.54 min is the median measured on
  adapter cells in the l3 run; base needs no merge, so the true figure may be lower. The startup
  estimate of 28.7 min is derived by subtraction from a single observation and is an upper bound
  on neither. Step 6 measures both for the first time.
- **No new Kaggle slug may reuse a burned name.** `glm-cds-scoreonly-a` is burned;
  `glm-cds-scoreonly-a2`, `-b` and `glm-cds-base-at-blocka-seeds` are used.

## Open Questions

- If the probe REPRODUCES, is the shape dependence worth diagnosing on its own, or is pinning
  against the score-only reference sufficient for every future base comparison? The plan assumes
  the latter and treats the mechanism as out of scope.
- Does the chain-shaped base value retain any standing once a score-only reference exists? Three
  committed grids carry it and the published 11.3226 derives from it, so retiring it would touch
  prior artifacts; the plan leaves it in place and comparisons scoped by shape.

## Verification

1. `uv run python scripts/check_rules.py` -> RULES CLEAN.
2. `uv run pytest tests/test_cds_score_only.py -q` -> green, count above 31.
3. `uv run python scripts/kaggle/dryrun_kernel.py scripts/kaggle/glm_cds_base_probe_kernel.py` -> exit 0.
4. `git diff --quiet HEAD -- <the frozen five>` -> clean, and `resolve_active_lock` verifies 5/5.
5. Probe log shows `reconcile_passed` with `n_cells >= 1` and no `reconcile_VACUOUS`.
6. Step 6's result artifact names the branch that fired and quotes the observed value.

## Save-time amendments

Captured at: 2026-12-19
Source: `/save-plan` arguments

**Audit-notes-only contract.** This section is provenance for human readers. `/execute-plan`
reads ONLY `## Implementation Steps` for executable work, so nothing here is an instruction. If
an amendment changes a step's file list, dependencies or structure, the toolkit fires on
re-validation and the plan must go back through `/technical-plan` before execution.

- n=23 rejected on a 1.02x cushion; probe-before-buy ordering and the score-only pin adopted after the refused run returned its seed-11 cell as a real artifact

<!-- toolkit: check=clean waves=clean gate=fired:open-questions,unverified,reuse-missing -->
