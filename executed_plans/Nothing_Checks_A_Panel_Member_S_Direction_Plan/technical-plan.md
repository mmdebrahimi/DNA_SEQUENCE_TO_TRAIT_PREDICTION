# Nothing Checks A Panel Member's Direction — Technical Plan

> Give every acceptance-bar panel member a declared expected direction, and measure whether its value actually points that way — as a disclosure that never alters a verdict.

## Lens status
Inputs: conversation (the 2026-12-05 control-direction finding, `wiki/regulatory_control_direction_2026-12-05.{md,json}`, commit `ba66d20b`)
Degradations: repo-index absent (`.repo-index/` not present — Step 1 used direct file reading, no Layer 2 claims); codex unavailable (plan not adversarially reviewed by a second model); graphify-out absent (reuse survey used filesystem + grep signals only)

## Problem Statement

A panel member is supposed to be a number the primary must beat. On the regulatory-activity arm one member is instead a proxy for the quantity the primary is structurally *below*, so requiring the primary to exceed it inverts the purpose of the measurement. This was measured on 2026-12-05: `locus_label_shuffled` shuffles the grouping vector and leaves the predictor alone, while the primary residualizes both variables by locus mean — so under a random grouping the residualization approaches the identity and the member's conditioned statistic converges on the primary's **pooled** statistic (it concentrates 0.001027 above pooled with sd 0.000786 over 200 seeds, against a conditioning cost of 0.007376). All 200 seeds exceed the observed statistic, so for the k-mer ridge the check cannot be passed at any seed.

Three guards already exist for neighbouring failures and none of them can see this one. `panel_is_complete` checks that every declared member is **present**. `panel_reachability` separates absent from present-but-inert. The scorer refuses when the primary is **a member of its own panel**. Completeness, membership and reachability are all orthogonal to **direction**: a member can be present, reachable, distinct from the primary, and still point the wrong way.

Scope decision, taken on measurement rather than assumption. Of 24 `wiki/*acceptance_bar*.json` files only **one** declares a baseline panel (`regulatory_activity_acceptance_bar.json`, keys `panel_order` + `retired_panel_members`); the other matches on the string "panel" are a 1000 Genomes genotype cohort size (`truth/overlap_with_1000g_30x_panel`) or the word in prose. A second real panel exists outside the acceptance bars — `MANDATED_PANEL` in `scripts/glm_baseline_panel_ce.py`, which implements CLAUDE.md's mandatory baseline panel for any GLM number. So the generic surface is **n = 2, with opposite conventions**: regulatory treats a higher association as better, while the GLM panel's `paired()` defines a positive delta as the **lower** cross-entropy. That is what makes an orientation parameter load-bearing rather than ceremony, and it is why this is built panel-neutral instead of as a third regulatory-only helper.

What this plan does **not** do: it does not add a gate. The bar's `check_order` is `['panel_complete', 'group_floor', 'permutation_null', 'primary_decision']` and its `frozen_before` is "any human regulatory-activity model score", so inserting a fifth check would amend a frozen pre-registration — a user authority call. Every output here is namespace-separate disclosure, following the doubt-layer and lineage-disclosure precedent in this repo: it qualifies a verdict and never changes one.

## Codebase Context

The eval layer already owns this family of checks. `dna_decode/eval/regulatory_baselines.py` (219 lines) declares `PANEL_MEMBERS = ("gc_content", "kmer_ridge", "locus_label_shuffled")`, a `RETIRED_MEMBERS` mapping whose entries survive their members, and an `UNREACHABLE_MEMBERS` mapping whose entries already carry a `kind` taxonomy (`"metric-refuses-predictor"` for `mean_profile`) plus a `reason`. A direction defect is a new `kind` in exactly that shape, so the taxonomy extends rather than being invented.

`panel_is_complete`'s docstring records a lesson this plan must respect verbatim: folding reachability into a function named `..._is_complete` "made a function named `..._is_complete` answer a different question" and silently voided a drift guard, and accommodating that change by rewriting the guard "is the failure this arm exists to prevent". So the direction check is its **own** function and its own declaration table — never folded into completeness or reachability.

Only **two** of the six members across both panels are randomized, which splits the check into a measured half and a declared half. `locus_label_shuffled` (regulatory) and `shuffled_null` (GLM) are re-drawable from a seed, so their direction can be *measured* by redrawing and testing what the distribution concentrates on. `gc_content`, `kmer_ridge`, `site_independent` and `markov_ecoli` are deterministic fits with no seed, so their direction is a *declaration* about the member's definition, checkable only for internal consistency. The plan keeps those two halves distinct and labels them distinctly, because reporting a declaration as a measurement is the over-claim this repo tracks.

The producers are already separated from the math. `scripts/regulatory_control_direction_probe.py` (committed `ba66d20b`) already produces the 200-seed draws and a hand-rolled summary; `scripts/regulatory_bar_satisfiability_probe.py` (221 lines) and `scripts/regulatory_scorer_airtightness_probe.py` (255 lines) are the two runnable probes, both of which write a JSON report via `Path(args.out).write_text(...)` and are kept runnable after their findings are fixed. `scripts/regulatory_arm_score.py` holds the `_check_*` gate functions and raises `ScoreRefused` — the plan deliberately adds nothing there.

Test infrastructure is pytest with offline synthetic substrates. `tests/test_regulatory_control_direction.py` (5 tests, added `ba66d20b`) already builds a substrate with both a real regional confound and real within-locus signal and asserts the direction claims; `tests/test_regulatory_bar_contract.py` is the existing bar-to-code drift guard; `tests/test_glm_baseline_panel_ce.py` covers the GLM panel.

### Reusable-Code Survey
- `dna_decode/eval/regulatory_baselines.py` — `panel_reachability` / `panel_is_complete` are the sibling guards the new check sits beside; its `UNREACHABLE_MEMBERS` `kind`/`reason` shape is reused verbatim for the new direction kind.
- `dna_decode/eval/regulatory_metric.py` — `permutation_null` at line 94 is the correctly-shaped null (predictor permuted within true loci) that the new module's "expected reference" is defined against; no second implementation is written.
- `dna_decode/fba/nulls.py` — existing both-margins-preserved curveball shuffle; reviewed as a possible home for the redraw helper and rejected (it is FBA-truth-matrix shaped, not panel-member shaped).
- `dna_decode/eval/preregistration.py` — existing frozen-bar helpers; reviewed for a direction field and it has none, which is why the declaration lands beside each panel rather than in the bar.
- `scripts/regulatory_control_direction_probe.py` — already produces the seed draws; Step 4 replaces its hand-rolled summary with the shared classifier instead of duplicating the statistics.

## Pre-Change Baseline

Captured before any edit, all cheap and already on disk:

- **The measured defect, as the regression target.** `wiki/regulatory_control_direction_2026-12-05.json`: member mean 0.296786, sd 0.000786, mean distance from pooled +0.001027, max absolute distance 0.003309, 200 of 200 seeds exceeding the observed 0.288383, conditioning cost −0.007376. The new classifier must return `INVERTED` on exactly these draws.
- **The correctly-shaped null, as the negative control.** Same artifact: predictor-permuted-within-true-loci lands at mean +0.001970, sd 0.004792. The classifier must return `ORIENTED` on these, or it is not discriminating.
- **Panel sizes, so "panel-wide" stays honest.** 24 acceptance bars, 1 with a real panel, plus 1 non-bar panel; 6 members total, 2 of them randomized.
- **Current verdicts, to prove the disclosure is augment-only.** `uv run python scripts/regulatory_bar_satisfiability_probe.py --out <tmp>` and `scripts/regulatory_scorer_airtightness_probe.py --out <tmp>` captured to scratch before Wave 0, for a field-level diff afterwards.
- **Suite state.** `uv run pytest tests/ -q -k "regulatory or panel or glm_baseline"` pass/fail counts, and the frozen-five sha256 set from `wiki/prospective_lock_manifest_2026-08-31.json`.

## Verification Signal

- `classify_member_direction` returns `INVERTED_CONCENTRATES_ON_FORBIDDEN` for the committed `locus_label_shuffled` draws and `ORIENTED` for the committed permutation-null draws — the same function, opposite answers, from committed numbers.
- The guard is shown to **fire**: a test that declares `locus_label_shuffled` oriented fails, and reverting the declaration passes. A declaration table that drifts from `PANEL_MEMBERS` or from `MANDATED_PANEL`'s measured members fails a set-equality test.
- Both orientations are exercised: the identical classifier returns `ORIENTED` for a GLM-shaped lower-is-better member and for a regulatory-shaped higher-is-better member, with a test that swapping the orientation argument flips the verdict.
- **Augment-only, proved by diff not asserted:** the two probe reports before and after differ only in the new `panel_direction` key, with every other field byte-identical, and `scripts/regulatory_arm_score.py` is untouched in `git diff --stat`.
- Refusals hold: fewer than the minimum draws returns `INDETERMINATE_TOO_FEW_DRAWS` rather than a verdict, and a deterministic member asked for a measured verdict returns `NOT_RANDOMIZED_DECLARATION_ONLY`.
- `wiki/regulatory_activity_acceptance_bar.json` and the frozen five are byte-unchanged, and the 2026-08-31 prospective lock still verifies.

## Implementation Steps

### Step 1: Add the panel-neutral direction contract and classifier
Files: dna_decode/eval/panel_direction.py
Depends on: none

**What changes:**
- New module, pure and I/O-free, deliberately **not** named for either panel so neither becomes the owner of a shared contract.
- Orientation constants `BETTER_IS_HIGHER` and `BETTER_IS_LOWER`, with a module docstring recording that both exist because the two live panels disagree (regulatory association higher-is-better; GLM cross-entropy lower-is-better via `paired()`), so the parameter is measured-necessary rather than speculative.
- A `MemberDirection` declaration carrying `role` (`"null"` or `"baseline"`), `randomized` (bool), `expected_reference` (the quantity a correct member concentrates on), `forbidden_reference` (the quantity that makes it inverted), and `why` (prose, required).
- `classify_member_direction(draws, *, expected, forbidden, orientation, min_draws=30, tol_sd=...)` returning one of `ORIENTED` / `INVERTED_CONCENTRATES_ON_FORBIDDEN` / `AMBIGUOUS_BETWEEN_REFERENCES` / `INDETERMINATE_TOO_FEW_DRAWS`. The verdict is decided by which reference the draw distribution sits closer to, scaled by its own spread — not by whether the member exceeds the primary, because a member legitimately above the primary only means the primary failed.
- `NOT_RANDOMIZED_DECLARATION_ONLY` returned when asked to measure a member whose declaration says `randomized=False`, so a declaration can never be reported as a measurement.
- `assert_declarations_cover(members, declarations)` raising on any member without a declaration, so a new panel member cannot ship undeclared.

**Test strategy:**
- Covered by Step 6; this step adds no test file of its own so the two do not collide on one path.

### Step 2: Declare the regulatory panel's member directions
Files: dna_decode/eval/regulatory_baselines.py
Depends on: Step 1

**What changes:**
- Add `MEMBER_DIRECTIONS`, one `MemberDirection` per name in `PANEL_MEMBERS`, placed beside `UNREACHABLE_MEMBERS` and following its `kind`/`reason` precedent.
- `locus_label_shuffled` declared `role="null"`, `randomized=True`, `expected_reference="signal_destroyed_zero"`, `forbidden_reference="primary_pooled_statistic"`, with `why` citing `wiki/regulatory_control_direction_2026-12-05.md` and the mechanism (the primary residualizes both variables by locus mean, so a random grouping makes residualization near-identity).
- `gc_content` and `kmer_ridge` declared `role="baseline"`, `randomized=False` — a real predictor, not a null, so it has no reference to concentrate on and is declaration-only.
- A new `UNREACHABLE_MEMBERS`-style `kind` value `"member-anti-correlated-with-primary"` defined for use by the disclosure. It is **not** added to `UNREACHABLE_MEMBERS` itself, because that mapping drives `panel_reachability` and a reachability answer is not a direction answer — the lesson `panel_is_complete`'s docstring already records.
- No change to `PANEL_MEMBERS`, `panel_is_complete`, `panel_reachability`, or `RETIRED_MEMBERS`.

**Test strategy:**
- Set-equality against `PANEL_MEMBERS` in Step 7; behaviour on the committed draws in Step 8.

### Step 3: Declare the GLM panel's member directions
Files: scripts/glm_baseline_panel_ce.py
Depends on: Step 1

**What changes:**
- Annotate each `MANDATED_PANEL` entry with a `direction` key built from `MemberDirection`, importing from `dna_decode.eval.panel_direction` so there is one contract and not two.
- Only the two `status: "MEASURED_HERE"` members (`site_independent`, `shuffled_null`) plus the `markov_ecoli` comparator get a direction with a reference; `one_hot_ridge` (`DEFINED_ON_A_DIFFERENT_CRITERION`), `mutation_count` and `blosum62` (`UNDEFINED_ON_THIS_READOUT`) get `randomized=False` and an explicit note that a member undefined on this readout has no direction to check — recorded rather than silently skipped.
- `orientation=BETTER_IS_LOWER` for this panel, matching `paired()`'s existing contract that a positive delta means the left side has the lower cross-entropy.
- `shuffled_null` declared `randomized=True` with `forbidden_reference="model_own_cross_entropy"`, the GLM analogue of the regulatory defect.
- No change to `compute_verdict`, `paired`, the fitting functions, or the emitted record's existing keys.

**Test strategy:**
- Coverage and orientation pinned in Step 7.

### Step 4: Route the measured regulatory draws through the shared classifier
Files: scripts/regulatory_control_direction_probe.py
Depends on: Step 1, Step 2

**What changes:**
- Replace the hand-rolled `finding` statistics with a call to `classify_member_direction` on the already-produced draws, so the verdict comes from the shared contract rather than from this script's private arithmetic.
- Keep every existing measured field in the artifact — the retained raw values are what make the before/after comparable, and the committed figures must re-derive bit-identically because the seeds are deterministic.
- Add `direction_verdict` carrying the classifier's answer for `locus_label_shuffled` and, as the paired negative control, its answer for the predictor-permuted draws the script already collects.
- Bump the artifact `schema` string, since a consumer written against the previous shape would otherwise silently read a changed record.

**Test strategy:**
- Re-run and assert the 13 committed figures are unchanged; assert `direction_verdict` is `INVERTED_CONCENTRATES_ON_FORBIDDEN` for the member and `ORIENTED` for the control.

### Step 5: Surface the direction disclosure in the airtightness probe
Files: scripts/regulatory_scorer_airtightness_probe.py
Depends on: Step 2

**What changes:**
- Add a `panel_direction` family of cases to `run(bar)`, reporting each declared member's direction and, where a committed measurement exists, its verdict — under its own top-level key, never folded into an existing case family.
- Assert inside the probe that the scorer's outcome for each case is **identical** with and without the disclosure attached, so the probe itself proves the augment-only property rather than leaving it to a reviewer.
- Leave the existing case families, their labels, and the report's other keys untouched.

**Test strategy:**
- Field-level diff of the report before and after in Step 8.

### Step 6: Unit-test the classifier, both orientations and every refusal
Files: tests/test_panel_direction.py
Depends on: Step 1

**What changes:**
- New test file. Synthetic draw distributions placed near the expected reference, near the forbidden reference, and midway, asserting `ORIENTED` / `INVERTED_CONCENTRATES_ON_FORBIDDEN` / `AMBIGUOUS_BETWEEN_REFERENCES`.
- Orientation symmetry: the same draws under `BETTER_IS_HIGHER` and `BETTER_IS_LOWER` must give the answers that each convention implies, with an explicit test that swapping the argument flips the verdict — the check that makes the parameter real.
- Refusals: fewer than `min_draws` returns `INDETERMINATE_TOO_FEW_DRAWS`; a `randomized=False` declaration asked for a measured verdict returns `NOT_RANDOMIZED_DECLARATION_ONLY`; `assert_declarations_cover` raises on a missing declaration.
- A test that the module imports nothing from either panel, so the shared contract cannot acquire a dependency on one of its consumers.

**Test strategy:**
- Offline, synthetic, no substrate and no network; the file is the test strategy for Step 1.

### Step 7: Tie both panels' declarations to their members with drift guards
Files: tests/test_regulatory_bar_contract.py, tests/test_glm_baseline_panel_ce.py
Depends on: Step 2, Step 3

**What changes:**
- In the regulatory contract test, assert `set(MEMBER_DIRECTIONS) == set(PANEL_MEMBERS)` so adding a member without a direction fails, and assert the retired and unreachable mappings are unchanged by this work.
- In the GLM panel test, assert every `MANDATED_PANEL` entry has a `direction`, that its orientation is `BETTER_IS_LOWER`, and that the three non-`MEASURED_HERE` members are declared `randomized=False` with a stated reason.
- Extend the existing bar-to-code drift guard rather than replacing it — the existing assertions stay exactly as they are, per the lesson recorded in `panel_is_complete`.

**Test strategy:**
- Add a member to a copied declaration table in-test and assert the set-equality test fails, proving the guard is not vacuous.

### Step 8: Prove the guard fires and the disclosure changes no verdict
Files: tests/test_regulatory_control_direction.py, wiki/panel_direction_2026-12-05.md
Depends on: Step 4, Step 5, Step 6, Step 7

**What changes:**
- Extend the existing control-direction test file with an integration test that loads the committed artifact and asserts the classifier's verdict on real numbers, not synthetic ones.
- Non-vacuity, run and recorded: flipping `locus_label_shuffled`'s declaration to oriented must fail the integration test, and restoring it must pass — the same revert-and-confirm discipline used for the three guards shipped earlier today.
- Augment-only, proved by diff: capture both probe reports before and after, assert the only differing key is `panel_direction`, and record the field counts.
- Write the record naming what is measured versus declared (2 randomized members measured, 4 deterministic members declared only), the n=2 panel census that set the scope, and the limit that a declaration is not evidence.

**Test strategy:**
- Full `uv run pytest tests/ -q -k "regulatory or panel or glm_baseline"` against the captured baseline; frozen-five sha256 re-check and `verify_lock` re-run.

## Execution Preview

```
Wave 0 (1 parallel):  Step 1 — Add the panel-neutral direction contract and classifier
Wave 1 (3 parallel):  Step 2 — Declare the regulatory panel's member directions, Step 3 — Declare the GLM panel's member directions, Step 6 — Unit-test the classifier, both orientations and every refusal
Wave 2 (3 parallel):  Step 4 — Route the measured regulatory draws through the shared classifier, Step 5 — Surface the direction disclosure in the airtightness probe, Step 7 — Tie both panels' declarations to their members with drift guards
Wave 3 (1 parallel):  Step 8 — Prove the guard fires and the disclosure changes no verdict
```

Critical path: Step 1 → Step 2 → Step 4 → Step 8 (4 waves)
Max parallelism: 3 agents

Note: Parallel execution requires a git repository with a configured remote. If unavailable, /execute-plan falls back to sequential mode.

## Risk Flags

- Severity: medium — **The classifier's tolerance is a free parameter and could be tuned to produce the verdict I already expect.** The known-bad member sits 0.001027 from its forbidden reference with sd 0.000786, and the control sits 0.001970 from zero with sd 0.004792, so the two cases are separated by spread rather than by distance alone. Mitigation: fix the rule as a function of each draw distribution's own spread before running it on real numbers, and keep both committed cases as a paired regression so a later tolerance change must move both.
- Severity: medium — **A generic abstraction for n=2 can be ceremony.** The census measured exactly two live panels, which is thin. Mitigation: the two disagree on orientation, so the parameter is exercised in both states by Step 6; if a future reader finds only one panel, the module is a deletion candidate and the plan says so rather than presuming permanence. This mirrors `cell_regime.py`, which carries a test that would call it ceremony if its column were constant.
- Severity: medium — **File overlap resolved by dependency, not by luck.** Steps 6 and 8 both touch `tests/test_panel_direction.py` territory and Steps 3 and 7 touch the GLM panel's code and test respectively; Step 8 depends on Steps 4, 5, 6 and 7, and Step 7 on Steps 2 and 3, so no two steps in one wave share a file. Verified against the wave grouping above.
- Severity: low — **Transitive imports not visible in the `Files:` lists.** Step 3 makes `scripts/glm_baseline_panel_ce.py` import from `dna_decode.eval.panel_direction`, a new script-to-package edge; that script asserts a torch-free environment (`assert_torch_free`), so the new module must stay dependency-free beyond the standard library and numpy. Pinned by the Step 6 test that it imports nothing from either panel.
- Severity: low — **External tool integrations.** Only `pytest` and `uv`, both already in use; `sentrux` is installed at `/c/Users/Laptop Portable/.local/bin/sentrux` and is advisory per the project's own note that gate output never replaces tests. Verified surfaces: `uv run pytest tests/ -q -k <expr>` (in daily use in this repo), and `--out <path>` on both probes (read from their `Path(args.out).write_text(...)` call sites). Both surfaces were confirmed against an authoritative source in this repo, so none are left unconfirmed.
- Severity: low — **No restructuring applied.** Step order follows the natural dependency (contract, then declarations, then consumers, then proof); no steps were split, merged, or reordered after the first wave grouping.
- Severity: low — **The frozen bar and the scorer are deliberately untouched**, so a reader may expect a gate and find a disclosure. Mitigation: the Problem Statement and the Step 8 record both state that a fifth check would amend a frozen pre-registration and is a user decision.

## Open Questions

- Should the direction verdict eventually become a **gate** rather than a disclosure? Doing so inserts a fifth check into the frozen bar's `check_order` and amends a pre-registration whose `frozen_before` is "any human regulatory-activity model score" — a user authority call this plan does not take.
- The comment at `scripts/regulatory_arm_first_score.py:313-317` claims the member is "Scored against the best real predictor" for a "like-for-like comparison"; neither clause holds. It states the intent of a frozen bar, so the wording is the user's to settle. This plan leaves the comment alone and does not depend on the answer.

## Architecture Impact

**Expected structural changes:**
- Modules added: `dna_decode/eval/panel_direction.py` (1 new module in an existing package). Modified: `dna_decode/eval/regulatory_baselines.py` (additive — one new mapping and one new `kind` constant). Deleted: none.
- Dependency direction: `dna_decode/eval/regulatory_baselines.py` → `dna_decode/eval/panel_direction.py` (intra-package), and `scripts/glm_baseline_panel_ce.py` → `dna_decode/eval/panel_direction.py` (script → package, the direction this repo already uses everywhere). The new module imports from neither consumer.
- Boundary changes: one new script-to-package edge from the GLM panel script, which previously did not import from `dna_decode.eval`.

**Risk areas:**
- The new module is a shared contract with two consumers in different layers, so it is exactly the kind of file that accretes consumer-specific special cases. The `MemberDirection` fields are deliberately panel-agnostic and the Step 6 test forbids importing either consumer.
- No cross-layer call is widened: nothing in `dna_decode/` gains an import from `scripts/`.
- Potential cycle `regulatory_baselines → panel_direction → regulatory_baselines` is the one real cycle risk, since the natural temptation is to have the contract know the regulatory member names. Prevented by keeping the declarations in each panel and passing them in.

**Sentrux gates:**
- Baseline before Wave 0: yes — `/architecture-gate baseline` on the pre-change tree.
- Compare after each merged wave: yes.
- Acceptable delta: a small score movement reflecting one added module is fine; a **cycle addition** between `panel_direction` and either consumer, or a new `scripts/` → `dna_decode/` → `scripts/` path, is not.
- Regression-response stance: investigate every cycle addition and revert the import that caused it, since the contract-must-not-know-its-consumers rule is the whole point of the module's placement. A bare score drop with no cycle and no boundary violation is accepted and documented.

**Anti-drift checks:**
- `dna_decode/eval/panel_direction.py` has zero imports from `regulatory_baselines`, `regulatory_metric`, `glm_baseline_panel_ce`, or anything under `scripts/` — asserted by test in Step 6, not by review.
- `scripts/regulatory_arm_score.py` appears in no step's `Files:` list and is byte-unchanged in `git diff --stat` after Wave 3.
- `wiki/regulatory_activity_acceptance_bar.json` sha256 is unchanged, and the frozen five from `wiki/prospective_lock_manifest_2026-08-31.json` still verify.
- `set(MEMBER_DIRECTIONS) == set(PANEL_MEMBERS)` and every `MANDATED_PANEL` entry carries a `direction` — both asserted in Step 7, so a later panel member cannot ship undeclared.
- The new module stays free of any dependency beyond the standard library and numpy, so `assert_torch_free` in the GLM script keeps holding.

## Verification

1. Capture the Pre-Change Baseline: both probe reports to scratch, the `pytest -k "regulatory or panel or glm_baseline"` counts, and the frozen-five sha256 set.
2. `uv run pytest tests/test_panel_direction.py -q` — classifier, both orientations, all refusals green.
3. `uv run pytest tests/test_regulatory_bar_contract.py tests/test_glm_baseline_panel_ce.py -q` — declaration coverage and drift guards green.
4. `uv run python scripts/regulatory_control_direction_probe.py --cache <scratch pickle>` — the 13 committed figures re-derive bit-identically and `direction_verdict` is `INVERTED_CONCENTRATES_ON_FORBIDDEN` for the member, `ORIENTED` for the control.
5. Non-vacuity, each shown to fire: flip the `locus_label_shuffled` declaration to oriented and confirm Step 8's integration test fails; add an undeclared member to a copied table and confirm Step 7's set-equality fails; drop a draw below `min_draws` and confirm the refusal. Restore and confirm green after each.
6. Augment-only by diff: re-run both probes and assert the only new key is `panel_direction`, every other field byte-identical, and `scripts/regulatory_arm_score.py` absent from `git diff --stat`.
7. `uv run pytest tests/ -q -k "regulatory or panel or glm_baseline"` against the captured baseline — no regressions.
8. Frozen-five sha256 re-check and `verify_lock` — the 2026-08-31 prospective lock still verifies.
9. `/architecture-gate compare` — advisory; investigate any cycle addition per the stance above.

<!-- toolkit: check=clean waves=clean gate=fired:open-questions -->
