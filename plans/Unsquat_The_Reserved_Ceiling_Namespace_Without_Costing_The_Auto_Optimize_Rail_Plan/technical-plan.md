# Technical Plan — Unsquat the reserved `ceiling:` namespace without costing the auto-optimize rail

## Lens status
Codex: unavailable (not installed on this host) — review was Claude-only.
sentrux: present — plan is structural (touches a shared contract + a ledger schema key), so the architecture gate applies.
gh: present. Repo-index: absent — source-only reading.
Baseline tests: 88 failed / 372 passed / 4 skipped across the 19 arms-ledger-reading test files (measured 2026-12-14, exit 1).

## Problem Statement

`scripts/declare_successor_arms.py:115` defines `ceiling_criterion(data)`, which raises `DeclareError` unless **exactly one** criterion key in `soraya_runs/arms-ledger.json` starts with `ceiling:`. The ledger holds two. Seven call sites across two scripts route through that helper, so one key cascades into **88 test failures**. The surface has been red since commit `2ffab24d` (2026-12-07) — **7 days** — and the regression guard that names the cause, `tests/test_glm_beyond_kmer_eval_sets.py::test_the_generator_criterion_does_NOT_squat_the_reserved_ceiling_prefix`, is itself among the failures.

Two parts of the system hold contradictory assumptions about that namespace:

- `declare_successor_arms.ceiling_criterion()` assumes the `ceiling:` namespace is **single-tenant**.
- `optimize_driver.py:226` builds `ceilings = [v for v in led.all_ceiling_verdicts() if _is_ceiling_name(v.criterion)]` — a **plural** set — and its own comment states the rule: *"Tagging a criterion `ceiling:` IS the opt-in"* for auto-optimize (rail R12).

The naive fix — rename the offending criterion off `ceiling:`, as the regression guard instructs — resolves the conflict in favour of the narrower assumption and **silently drops the GENERator capacity question out of auto-optimize's trigger set**. That is the precise rail that exists to stop an expensive arm being cancelled by a cheap one (the measured 2026-07-09 defect). Measured distinction: `ArmsLedger.all_ceiling_verdicts()` iterates **all** criteria without filtering, so `blocking()` — and therefore R5/R6 protection — survives a rename; only the R12 trigger is lost.

Success criteria: the 88 failures collapse; no criterion loses its `ceiling:` tag; the human-substrate criterion reverted on 2026-12-14 can be re-applied; the frozen five stay byte-unchanged.

Non-goals: changing `ArmsLedger` or `optimize_driver` (they live in the Soraya skill directory, not this repo); renaming the `-UNRUN` arm key; greening unrelated failures outside the 19 ledger files.

## Codebase Context

- `scripts/declare_successor_arms.py` — owns `CRITERION_PREFIX = "ceiling:"` (line 39), the `ARMS` dict (line 47) holding exactly three **promoter-activity** arms (`asgiven-position-resolved-promoteratlas-150bp`, `shipped-expression-heads-zeroshot-150bp`, `finetuned-promoteratlas-encoder-150bp`), `DeclareError`, `ceiling_criterion` (115), `verdict_now` (132), `declare` (137), and a `__main__` path (171). The helper's real job is *"find the promoter-activity criterion"*; namespace-uniqueness was only ever a proxy for that.
- `scripts/record_successor_arm_results.py` — imports `ceiling_criterion` by name (line 44) and calls it at 112, 160, 189.
- `soraya_runs/arms-ledger.json` — three criteria. Two squat `ceiling:` (bacterial promoter activity; GENERator-v2 capacity). The third, `generator-ceiling:`, demonstrates a non-reserved prefix. **Nothing outside this file references the GENERator criterion key as a string** (verified by repo-wide grep), so its blast radius is one file.
- Six test files reference `ceiling_criterion` / `declare_successor_arms`: `test_freeze_positional_arm_bar.py` (pins the refusal at line 350), `test_glm_beyond_kmer_eval_sets.py` (the regression guard at 352), `test_positional_arm_record.py`, `test_record_successor_arm_results.py`, `test_scoring_frame_artifact.py`, `test_successor_arms_declared.py`.
- `verdict_now` inserts `C:/my_skills/skills/soraya/scripts` on `sys.path` — verified present, with `arms_ledger.py` in it.

### Reusable-Code Survey

- **`arms_ledger.ArmsLedger` + `is_ceiling`** (Soraya skill dir) — reuse as-is. Ceiling semantics are already code-owned there; this plan must not reimplement or fork them, and must not edit them (not this repo's to change).
- **`ce_ledger.append_action(ledger_path, class, description, outcome, date)`** — the sanctioned AC9 cheap-path row writer, used for the ledger breadcrumb in Step 5. `resolve_cwd_ledger` returns `None` here (multiple ledgers), so the path is passed explicitly.
- None — searched: `src/utils`, `src/lib`, `src/common`, `graphify-out/GRAPH_REPORT.md` (all absent on this repo).

## Pre-Change Baseline

Measured 2026-12-14 on the 19 arms-ledger-reading test files: **88 failed / 372 passed / 4 skipped**, exit 1, 237.85s. Dominant assertion, 34 occurrences in the two largest files: `DeclareError: expected exactly one 'ceiling:' criterion, found 2`. A control run with a third `ceiling:` criterion added took it to **102 failed / 358 passed**, confirming the count scales with squatters rather than being incidental.

Mission-definition pins, measured the same day: `tests/test_mission_prose_claims.py` + `tests/test_mission_gap_predicates.py` = **41 passed**.

## Verification Signal

- `DeclareError: expected exactly one` no longer appears in any failure.
- The 19-file run improves materially against **88 failed / 372 passed**; any residual failure is named and attributed, not absorbed.
- `tests/test_glm_beyond_kmer_eval_sets.py::test_the_generator_criterion_does_NOT_squat_the_reserved_ceiling_prefix` passes under its re-pointed invariant, and is shown non-vacuous.
- `ArmsLedger('.').blocking()` surfaces the human-substrate criterion as `blocked:single-arm` and still surfaces the GENERator criterion as `blocked:untried-arm`.
- `tests/test_mission_prose_claims.py` + `test_mission_gap_predicates.py` stay at 41 passed.
- The frozen five report `git diff --quiet HEAD` clean; `scripts/check_rules.py` tier 0 stays 5/5.

## Implementation Steps

### Step 1: Resolve the promoter criterion by an explicit anchor instead of namespace uniqueness
Files: scripts/declare_successor_arms.py
Depends on: none

**What changes:**
- Add a module constant naming what the three `ARMS` actually belong to, e.g. `CRITERION_ANCHOR = "bacterial promoter activity"`.
- Rewrite `ceiling_criterion(data)` to select criteria that start with `CRITERION_PREFIX` **and** contain `CRITERION_ANCHOR`. Keep the function name — six test files import it, and renaming widens blast radius for no gain.
- Keep it fail-closed: raise `DeclareError` on zero matches and on more than one, with a message naming the anchor and the candidates. A module that owns three specific arms must still refuse an ambiguous target rather than guess.
- Record in a comment why uniqueness-in-namespace was the wrong proxy, and that `optimize_driver` treats `ceiling:` as multi-tenant by design.

**Test strategy:**
- Unit: resolves correctly with two `ceiling:` criteria present; raises when the anchor matches none; raises when it matches two.
- Non-vacuity: a ledger with only the GENERator criterion must still raise, proving the anchor binds rather than defaulting to the first key.

### Step 2: Re-point the two tests that pin the superseded invariant
Files: tests/test_glm_beyond_kmer_eval_sets.py, tests/test_freeze_positional_arm_bar.py
Depends on: Step 1

**What changes:**
- `test_the_generator_criterion_does_NOT_squat_the_reserved_ceiling_prefix` currently asserts `len(reserved) == 1`. Re-point it to the stronger invariant the fix establishes: the resolver returns the promoter criterion, and it refuses an ambiguous ledger. Preserve its non-vacuity clause.
- Rewrite its docstring to record that the single-tenant rule conflicted with R12's multi-tenant design, and which side won.
- `test_verify_refuses_a_ledger_without_exactly_one_ceiling_criterion` (line 350) injects a second `ceiling:` key and expects `BarRefused`. Re-point to inject a second criterion **matching the anchor**, which is the condition that is genuinely ambiguous.

**Test strategy:**
- Both re-pointed tests pass; each is shown non-vacuous by reverting the Step-1 edit and confirming it fails.

### Step 3: Re-apply the human-substrate ceiling criterion and move the eukaryotic arm onto it
Files: soraya_runs/arms-ledger.json
Depends on: Step 1

**What changes:**
- Add a criterion `ceiling: best achievable prediction of HUMAN lentiMPRA element activity from sequence, on the authors' published 10 folds (Agarwal 2025, Zenodo 10558183)`, keeping the `ceiling:` tag so R12 still sees it.
- Move `substrate-change-constructed-eukaryotic-or-human-panel-UNRUN` onto it from the bacterial criterion, preserving every existing field verbatim and adding the move note, the superseded-rationale note, and the K562 sibling result.
- Write with the file's own formatting (`indent=2`, `sort_keys=True`, LF) so the diff shows the move rather than a reformat.

**Test strategy:**
- `blocking()` before/after: bacterial stays `met`; the new criterion reports `blocked:single-arm`; GENERator unchanged.
- The three promoter arms still resolve through `ceiling_criterion` after the move.

### Step 4: Correct the big-idea's now-superseded rationale
Files: project_state/trait-to-edit/big-idea.md
Depends on: Step 3

**What changes:**
- The Honest-limits entry records that the move was reverted because the surface was red and a regression could not be told from noise. That reason is discharged by Steps 1-3. Replace it with what the move actually cost and what it now is, including the measured R12 distinction (blocking does not filter on the tag; auto-optimize does).
- Keep the entry rather than delete it: the commensurability hazard is still real on the fragment-rung arm, whose `0.185` is a fraction and not a Spearman.

**Test strategy:**
- The two mission-definition pin files stay at 41 passed, and the number-provenance guard still covers every figure in the edited paragraph. Those files are READ by this step's verification, not modified by it, so they are deliberately absent from `Files:`; Step 5 owns the explicit run.

### Step 5: Verify against the measured baseline and record the result
Files: wiki/arms_ledger_namespace_fix_2026-12-14.json
Depends on: Step 2, Step 3, Step 4

**What changes:**
- Re-run the same 19 test files used for the baseline, capture the exit code without piping it through `tail` (the first run reported exit 0 for a 102-failure run because the pipeline swallowed pytest's status).
- Write an artifact recording: before/after counts, the residual failure list with attribution, the `blocking()` output before and after, and the frozen-five check.
- Append an AC9 row to `project_state/glm-umbrella-2026-10-07.md` via `ce_ledger.append_action`.

**Test strategy:**
- The artifact is the verification. A residual failure that is not attributed is a blocker, not a footnote.

## Execution Preview

- Wave 0: Step 1
- Wave 1: Step 2, Step 3 (disjoint files; both depend only on Step 1)
- Wave 2: Step 4
- Wave 3: Step 5
- Total waves 4; max parallelism 2; critical path Step 1 -> Step 3 -> Step 4 -> Step 5.

## Risk Flags

- **The plan overrides a written regression guard.** That guard was earned — the same squat previously took down 125 tests. The override is defensible only because `optimize_driver`'s multi-tenant design post-dates it and the guard's remedy has a measured cost. If that reading is rejected, Step 1 becomes the rename instead and Steps 2-3 change shape.
- **Soraya skill scripts are out of scope and must not be edited.** `arms_ledger.py` and `optimize_driver.py` live outside this repo; a fix that required changing them would be a different plan with a different owner.
- **The 88 failures are assumed to share one root cause.** 34 sampled assertions in the two largest files are all `expected exactly one`. The remainder are inferred, not measured — Step 5 must attribute any residual rather than assume it vanished.
- **`verdict_now` depends on a hardcoded `C:/my_skills/...` path.** Verified present today; it is a host assumption, not a repo invariant, and it would break a fresh clone.
- **Writing the arms ledger by hand risks reformat churn.** A prior attempt produced a 593-line diff for a small move by writing `indent=1` against a file stored at `indent=2`.

## Open Questions

- **Anchor by substring or by explicit key?** The plan anchors on `"bacterial promoter activity"`. An explicit full-key constant is stricter but breaks if the criterion text is ever reworded; the substring survives rewording but could match a future sibling. Neither is obviously right.
- **Should the GENERator criterion *also* be renamed anyway?** Step 1 makes it harmless, but the regression guard's rationale — that `ceiling:` belongs to the promoter portfolio — may still be the intended architecture. Leaving it is reversible; renaming it is the one-file change and costs the R12 trigger.
- **Does the human criterion need its own `ARMS`-style producer?** It is declared with one arm and will sit at `blocked:single-arm` indefinitely until a second human arm exists. That is honest, but it permanently adds one entry to `blocking()`.

## Verification

Run after Wave 3, in order: the 19-file pytest run compared against 88/372/4 with the exit code read directly; `test_mission_prose_claims.py` + `test_mission_gap_predicates.py` at 41 passed; `ArmsLedger('.').blocking()` diffed before and after; `git diff --quiet HEAD` on each of the frozen five; `uv run python scripts/check_rules.py` tier 0 at 5/5; `sentrux` architecture compare, advisory only.

## Save-time amendments

Captured at: 2026-12-14
Source: `/save-plan` arguments

**Audit-notes-only contract.** This block is provenance for human readers. `/execute-plan` reads ONLY
`## Implementation Steps` for executable work; amendments are NOT executable instructions. If an
amendment changes step contracts (file lists, dependencies, structure), re-run `/technical-plan`
before `/execute-plan`.

- diverged from the brainstorm's rename recommendation after measuring that optimize_driver gates auto-optimize on the ceiling: tag; Step 1 is now an explicit anchor rather than a rename

<!-- toolkit: check=clean waves=clean gate=fired:open-questions -->
