# MVP Bar Predicate Evaluability — Technical Plan

> Nine acceptance criteria now parse but cannot be evaluated; make the eight that are derivable evaluable, refuse the one that is not, and add a check so a prose predicate cannot ship silently again.

## Lens status
Inputs: conversation
Degradations: repo-index absent (no `.repo-index/`, `repo-index-status.sh` not installed — source-only reading); `codex` not installed, so no cross-engine review of this plan; graphify absent; `project-rules.md` absent so `## Project Rules Check` is omitted; sentrux present but the change is non-structural, so no Architecture Impact section

## Problem Statement
`mvp_criteria.parse_mvp_criteria` was fixed on 2026-12-07 (my_skills `2c35c7b` + `fa18254`) to read criteria written as markdown tables, which took the dna_decode portfolio from 0 of 11 ledgers parsing their bar to 5 ledgers parsing 24 criteria. Parsing is not evaluating, and 9 of those 24 cannot be evaluated.

The cause is exact. `mvp_criteria.evaluate` handles `project-state-row` by `criterion.arg.partition(":")` and returning `False` when the pattern half is empty. All 9 of these predicates are prose — `Action Log row whose outcome names the verdict` — with no colon, so they return `False` permanently. Every one of the 5 parsing ledgers carries at least one, so no family can ever reach `mvp-reached`.

That fails closed, which is the safe direction and is why this is not urgent. But a bar that can never be satisfied is not an acceptance bar; it is a bar that has been quietly replaced by "never". The repair is to make each predicate name a literal the ledger can be searched for, without changing what any bar MEANS — changing the meaning is the exact harm the parser fix exists to prevent.

The 9 predicates reduce to 3 distinct shapes, which is what makes this tractable:

- `Action Log row whose outcome names the verdict` — 5 of them, one per ledger. Needs a per-ledger needle derived from that family's verdict artifact.
- `Action Log row recording \`null_clean=true\` from the gate artifact` — 2 of them. The needle is already written in the prose.
- `Action Log row recording \`registered_protocol_used=true\` from the gate artifact` — 2 of them. Same.

## Codebase Context
`dna_decode/rules/checks.py` is the tier-0 rule-check module: pure Python, no pytest, seconds, run at pre-push via `.githooks/pre-push`. Each check returns `CheckResult(name, ok, n_examined, detail, violations)`, and `n_examined` is load-bearing — `CheckResult.vacuous` is `ok and n_examined == 0`, and the gate reports a vacuous check as a FAILURE. Checks are bound by name in the `TIER0_CHECKS` dict at the bottom of that file and executed by `run_tier0`.

`dna_decode/rules/rules.json` is the 18-row registry. Each row carries `id`, `statement`, `source`, `tier`, and either `enforcement: "check:<name>"`, `enforcement: "test:<pytest node id>"`, or `enforcement: "none"` with a `reason`. `check_registry_consistency` asserts that every `check:` name resolves to a real callable in `TIER0_CHECKS` and every `test:` path exists, so a rule row and its check function must land together or the gate fails.

`soraya_runs/constraint-expiry.json` is tracked (verified with `git ls-files`) and holds 22 constraints after `mvp-bar-parser-blind-to-table-format` was resolved today. `constraint_expiry.ConstraintRegister.register(cid, blocked=, rationale=, expiry_kind=, expiry_arg=)` is the write path; `expiry_kind` of `test-exit-0` returns `needs-runner` from `check`, because that module never shells out.

`tests/` holds 738 Python test files; `tests/test_rules_gate.py` is the existing guard on the rule gate itself.

### Reusable-Code Survey
- `C:/my_skills/skills/soraya/scripts/mvp_criteria.py` — owns `classify_criterion`, `parse_mvp_criteria`, `parse_diagnosis` and `evaluate`; the predicate contract this plan writes against, and the surface this plan deliberately does NOT modify
- `C:/my_skills/skills/soraya/scripts/candidate_replay.py` — `done_marker(text)` already establishes the pattern of a stable, greppable token placed in an Action-Log outcome; precedent for naming a literal rather than describing one
- `dna_decode/rules/checks.py` — `CheckResult` + `TIER0_CHECKS` + `run_tier0`; the new check is an entry here, not a new harness
- `soraya_runs/constraint-expiry.json` + `constraint_expiry.ConstraintRegister` — the registry for a scope cut that must not outlive its constraint; where the residual fidelity gap is recorded
- `dna_decode/rules/registry.py` — `load_registry` and the `check_name` / `node_id` fields that `check_registry_consistency` reads

## Pre-Change Baseline
Measured 2026-12-07, all read-only and offline:

- 11 ledgers carry a `## MVP Criteria` section. 5 parse (24 criteria); 6 report `unparseable-items:N` and correctly refuse. 0 report `empty-section`.
- Of the 24 parsed criteria, **15 are evaluable and 9 are not** — per ledger: condition-conditioning 6 criteria / 3 un-evaluable, learned-representation 6 / 3, distribution-alignment 4 / 1, generator-finetune 4 / 1, self-distillation 4 / 1.
- `until_mvp_driver.compute_verdict` returns **`continue`** for `glm-generator-finetune` (criteria: file-exists True, test-exit-0 parked, file-exists True, project-state-row False) and **`continue`** for `glm-distribution-alignment` (True, False, False, False).
- `ArmsLedger('.').blocking()` returns one `CeilingVerdict`, `blocked:untried-arm` on `frame-aligned-cds-corpus-pretrain-then-finetune`.
- `advance_ranker.rank` partition: eligible `[glm-condition-conditioning, glm-generator-finetune, glm-learned-representation]`, blocked `[glm-distribution-alignment, glm-self-distillation]`. `cost_quota` verdict `ok`.
- `check_rules.py` tier 0: 5/5 clean, 18 rules / 13 enforced.
- Needle presence, which decides whether a rewritten predicate reads met: `null_clean=true` occurs 5x in condition-conditioning and 2x in learned-representation; `registered_protocol_used=true` 4x and 2x. Verdict tokens: `NO_GAIN` 7x, `SATURATED` 4x, `C_NO_IMPROVEMENT` 3x, `WEAK` 8x — but `WEAK` also matches `WEAKEST` twice, so a bare `WEAK` needle is ambiguous while the other three are clean.
- `wiki/glm_self_distillation_verdict.json` **does not exist**, so that family has no verdict token to name.

## Verification Signal
- Evaluable criteria rise from 15 of 24 to **23 of 24**. The remaining one is self-distillation's, left un-evaluable deliberately because its verdict artifact is absent.
- `uv run python scripts/mvp_predicate_needles.py --verify` exits 0 and reports, per ledger, the derived needle and its occurrence count, and refuses rather than inventing a needle where the verdict artifact is absent.
- `uv run python scripts/check_rules.py` reports 19 rules / 14 enforced, tier 0 6/6 clean, with the new check reporting a non-zero `n_examined` (a zero would be VACUOUS and therefore a failure).
- `uv run pytest tests/test_mvp_predicate_evaluability.py tests/test_glm_pin_survives_bar_changes.py -q` passes, and the evaluability test is shown to FAIL against the pre-change ledgers.
- `compute_verdict` for `glm-generator-finetune` still returns `continue`, and `ArmsLedger('.').blocking()` still names the untried arm. The `advance_ranker` partition is byte-identical to the baseline above.
- The five sha256-pinned frozen files are unchanged and `verify_lock` still reports `ok=True`.

## Implementation Steps

### Step 1: Derive each needle from the verdict artifact, and refuse where none exists
Files: scripts/mvp_predicate_needles.py, tests/test_mvp_predicate_needles.py
Depends on: none

**What changes:**
- New read-only, offline script. For every `project_state/*.md` carrying an MVP Criteria table, it finds each `project-state-row` criterion whose `arg.partition(":")` pattern is empty, and proposes a needle.
- The derivation rule is stated in the module and is the whole point of this step being separate: locate the ledger's own verdict artifact from its `file-exists wiki/*.json` criterion, read the verdict value from the first present key among `verdict` / `headline_verdict` / `reading`, and take that token as the candidate needle.
- Ambiguity is checked, not assumed: if `<token>` also occurs inside a longer run of `[A-Za-z0-9_]`, the bare token is REJECTED and the script extends to the shortest surrounding literal that occurs at least once and is unambiguous. For `glm-learned-representation` this is why a bare `WEAK` is refused — it matches `WEAKEST` — and the backticked form, which occurs exactly once at the frozen-verdict declaration, is proposed instead.
- Where the prose already names a literal (`null_clean=true`, `registered_protocol_used=true`), the needle is that literal and no derivation is performed.
- Where the verdict artifact is ABSENT, the script emits `REFUSED: no verdict artifact, no needle derivable` for that predicate and exits non-zero under `--verify` only if a needle was expected. It must never fall back to a guess; inventing a token would redefine the bar, which is the harm this whole line of work exists to prevent.
- Output is a JSON report plus a human table. Nothing is written to any ledger by this step.

**Test strategy:**
- Unit tests on synthetic ledger text for: a clean token, an ambiguous token that must be extended, an already-literal prose needle, and an absent verdict artifact that must REFUSE.
- A non-vacuity test: the ambiguity branch is shown to reject a needle that a naive substring check would accept.
- One test runs the real derivation over the five committed ledgers and asserts 8 needles derived and exactly 1 refusal.

### Step 2: Rewrite the three predicates in each gate-bearing ledger
Files: project_state/glm-condition-conditioning-2026-10-07.md, project_state/glm-learned-representation-2026-10-07.md
Depends on: Step 1

**What changes:**
- Six predicates total, three per ledger: the verdict one plus `null_clean=true` plus `registered_protocol_used=true`.
- Each becomes `project_state/<this-ledger>.md:<needle>` using Step 1's derived needle verbatim. The ledger path is the file's own, because `evaluate` reads whatever path the predicate names.
- The `Criterion` text column is left untouched. Only the `Predicate` cell changes, so what the bar ASKS is unchanged and only how it is CHECKED becomes machine-readable.
- An Action-Log row per ledger records the before and after predicate, the needle's occurrence count, and that these criteria read MET after the rewrite — stated up front rather than discovered downstream.

**Test strategy:**
- Covered by Step 5's evaluability check and Step 7's verdict measurement; no ledger-specific test, since asserting a specific needle string in a test would duplicate Step 1's derivation and pin prose that may legitimately be reworded.

### Step 3: Rewrite the single verdict predicate in each of the other two parsing ledgers
Files: project_state/glm-distribution-alignment-2026-10-07.md, project_state/glm-generator-finetune-2026-10-07.md
Depends on: Step 1

**What changes:**
- One predicate each, becoming `project_state/<this-ledger>.md:SATURATED` and `project_state/<this-ledger>.md:C_NO_IMPROVEMENT` respectively, subject to Step 1 confirming both tokens are unambiguous (measured clean at baseline: 4 and 3 occurrences, no longer variants).
- `glm-generator-finetune` is the PINNED family. This step must not change that, and Step 7 is what proves it rather than this step asserting it.
- An Action-Log row per ledger, same content as Step 2.

**Test strategy:**
- Covered by Step 5 and Step 7, for the same reason as Step 2.

### Step 4: Refuse the self-distillation predicate, and record why
Files: project_state/glm-self-distillation-2026-10-07.md
Depends on: Step 1

**What changes:**
- Its predicate is left as prose and therefore stays permanently unmet. `wiki/glm_self_distillation_verdict.json` does not exist, so there is no verdict to name and any needle would be invented.
- An Action-Log row records the refusal, names the absent artifact as the blocker, and states the consequence plainly: this family's bar cannot be satisfied until that artifact exists, which is correct, because its criterion 3 is a `file-exists` on that same artifact and is also unmet.
- No new constraint is registered for this: the blocker is already expressed as criterion 3 of the family's own bar, and registering a second mechanism for the same fact would be the duplicate-owner hazard.

**Test strategy:**
- Step 5's check must NOT flag this ledger, and a test asserts that — the check's scope is derived from whether a needle is derivable, not from a hand-written exemption.

### Step 5: Add the evaluability check and its registry row
Files: dna_decode/rules/checks.py, dna_decode/rules/rules.json, tests/test_mvp_predicate_evaluability.py
Depends on: Step 2, Step 3, Step 4

**What changes:**
- New `check_mvp_predicates_evaluable(root) -> CheckResult`, registered in `TIER0_CHECKS` as `mvp_predicates_evaluable`.
- It examines every `project-state-row` criterion in every `project_state/*.md` that parses, counts them into `n_examined` so a zero reports VACUOUS rather than passing, and reports a violation for any whose pattern half is empty.
- Scope is DERIVED, not allowlisted: a predicate is only in violation when a needle is derivable for it, which means the ledger's verdict artifact exists. That is what keeps self-distillation out of the violation set today and makes the check fire automatically the moment that artifact lands. A hand-written exemption list would under-cover by construction.
- New `rules.json` row with `tier: "0"` and `enforcement: "check:mvp_predicates_evaluable"`, a statement naming the failure (a prose predicate is permanently unmet, so the bar has been silently replaced by "never"), and a `source` citing the 2026-10-29 diagnosis and today's measurement.

**Test strategy:**
- The check returns a violation on synthetic ledger text carrying a prose predicate with a present verdict artifact; returns clean when the predicate carries a needle; returns VACUOUS on a tree with no ledgers, and the test asserts the gate treats that as failure.
- Non-vacuity on real data: the test runs the check against the pre-change ledger text recovered with `git show HEAD:<path>` and asserts it reports 9 violations, then against the working tree and asserts 0.
- `check_registry_consistency` must stay clean, which is why the row and the callable land in the same step.

### Step 6: Register the whole-file-match fidelity gap as a constraint
Files: soraya_runs/constraint-expiry.json
Depends on: Step 2, Step 3

**What changes:**
- Register `mvp-predicate-matches-whole-ledger-not-the-action-log`. `evaluate`'s `project-state-row` branch does `pattern in text` over the ENTIRE ledger, while every one of these predicates says "Action Log row". So a needle appearing in Decisions Made, in a Candidate row, or in an Evidence row satisfies a criterion that asks about the Action Log. After this plan the needles are verdict tokens, which appear in several sections, so the gap is live rather than theoretical.
- `blocked` names what is given up: a predicate that is section-scoped. `rationale` records that narrowing it means changing `evaluate`, which is the acceptance-bar surface the R20 ladder puts above a local reversible edit, and that a prior session declined exactly that class of change.
- `expiry_kind: test-exit-0` with an expiry test that passes only once `evaluate` admits a section-scoped form.

**Test strategy:**
- No new test. `constraint_expiry` is already tested in its own repo, and the registry file is data. Step 5's `check_rules` run covers the registry's own consistency.

### Step 7: Measure what the rewrite did to every family's verdict
Files: tests/test_glm_pin_survives_bar_changes.py
Depends on: Step 2, Step 3, Step 4, Step 5

**What changes:**
- New test that, for each of the five parsing ledgers, builds `live_eval` from `mvp_criteria.evaluate` with a gated runner that REFUSES to shell out, calls `until_mvp_driver.compute_verdict`, and records the verdict.
- Two assertions are hard: `glm-generator-finetune` must not return `mvp-reached`, and `ArmsLedger('.').blocking()` must still name the untried arm. Those two together are the pin, and the test exists because making criteria readable is exactly the kind of change that could move it.
- The other families' verdicts are RECORDED rather than asserted to a specific value. Two of them, condition-conditioning and learned-representation, carry recorded terminal verdicts (`NO_GAIN`, `WEAK`) and may legitimately now read `mvp-reached`; pinning an expected value before measuring would be asserting the outcome this step exists to find out.
- The test also asserts the `advance_ranker` eligible/blocked partition matches the baseline, since a changed partition would mean the bar edit moved the gate.

**Test strategy:**
- The test IS the measurement. It must pass with a gated runner that raises on any attempt to execute a command, so a `test-exit-0` criterion parks and no test run shells out to pytest recursively.

## Execution Preview

Wave 0 (1 parallel):  Step 1 - Derive each needle from the verdict artifact, and refuse where none exists
Wave 1 (3 parallel):  Step 2 - Rewrite the three predicates in each gate-bearing ledger, Step 3 - Rewrite the single verdict predicate in each of the other two parsing ledgers, Step 4 - Refuse the self-distillation predicate, and record why
Wave 2 (2 parallel):  Step 5 - Add the evaluability check and its registry row, Step 6 - Register the whole-file-match fidelity gap as a constraint
Wave 3 (1 parallel):  Step 7 - Measure what the rewrite did to every family's verdict

Critical path: Step 1 -> Step 2 -> Step 5 -> Step 7 (4 waves)
Max parallelism: 3 agents

Note: Parallel execution requires a git repository with a configured remote. If unavailable, /execute-plan falls back to sequential mode.

## Risk Flags
- Severity: high — Making criteria evaluable can make them read MET, and a fully-met bar fires `mvp-reached`. For the PINNED `glm-generator-finetune` this must not happen. It is blocked three independent ways at baseline (the `test-exit-0` criterion parks under the gated runner, the prose predicate is unmet, and the arms ledger reports `blocked:untried-arm`), and Step 3 removes the second of those three. Step 7 is the guard and it is mandatory, not optional.
- Severity: medium — `glm-condition-conditioning` and `glm-learned-representation` are in the ELIGIBLE set and will likely newly read `mvp-reached`. That is probably correct (both carry recorded terminal verdicts), but it changes what a future `--advance` sees. No `ceiling:`-tagged MVP criterion exists in any of these tables — measured, 0 occurrences in all three — so R12 auto-optimize resolves to `skip:no-ceiling-criterion` and will not newly fire. Step 7 records the actual verdicts rather than predicting them.
- Severity: medium — The needle is a substring match over the WHOLE ledger, so a verdict token appearing outside the Action Log satisfies a predicate that asks about the Action Log. This is a real fidelity loss versus the prose. Step 6 registers it rather than papering over it, because closing it means editing `evaluate`.
- Severity: medium — A verdict token is only stable while the verdict is. If a family is re-run and its verdict changes, its predicate goes stale and reads unmet — which is arguably correct behaviour, but it will look like a regression. Step 1's report records the occurrence count so a future reader can tell a stale needle from an absent row.
- Severity: low — File overlaps between steps: none within a wave. Steps 2, 3 and 4 touch five disjoint ledger files; Steps 5, 6 and 7 touch disjoint files (`checks.py`+`rules.json`+one test / the constraint JSON / a second test). Steps 2 and 3 were grouped BY LEDGER rather than by predicate shape precisely to avoid two steps editing one ledger.
- Severity: low — Transitive imports not in `Files:`: Steps 5 and 7 import `mvp_criteria`, `until_mvp_driver` and `arms_ledger` from `C:/my_skills/skills/soraya/scripts`, which is a DIFFERENT REPO reached by `sys.path` insertion. A change there can break these tests without any dna_decode file changing. This is pre-existing in the project's own tooling and is not widened here.
- Severity: low — **External tool integrations.** `mvp_criteria.evaluate` verified by reading its source: signature `(criterion, *, gated_run, exists, read_ledger)`, `project-state-row` implemented as `arg.partition(":")` then `pattern in text`, empty pattern returns `False`. `until_mvp_driver.compute_verdict` verified by reading its source and docstring: signature `(criteria, round_history, live_eval, *, budget=3)` where `criteria` are `Criterion.raw` STRINGS, not objects — passing objects raises `TypeError` on `sorted()`. `dna_decode/rules/checks.py` contract verified by reading the module: `CheckResult(name, ok, n_examined, detail, violations)`, `vacuous` property, `TIER0_CHECKS` dict, `run_tier0`. `constraint_expiry.ConstraintRegister.register` signature verified by `inspect.signature`. Every surface above was confirmed against its own source in this session; none was left unconfirmed.
- Severity: low — `python3` on this host is a non-functional Microsoft Store stub. Every toolkit and script invocation in this plan must use `python` or `uv run python`. This plan's own validation was run with `python`.
- Severity: low — Restructuring applied: Steps 2 and 3 were originally designed by predicate SHAPE (one step for the four already-literal needles, one for the five derived ones), which put two steps on the same two ledger files. Regrouped by ledger to eliminate the overlap.
- Severity: low — The change is non-structural (one function added to an existing module, one data row, five data files, two new test files), so the sentrux architecture gate is not triggered and no Architecture Impact section is included.

## Open Questions
- Should `glm-self-distillation`'s bar stay unsatisfiable, or should the family be reframed? Its criterion 1 is a `file-exists` on `dna_decode/glm/encoder.py` (which exists) and its criterion 3 names a verdict artifact that does not, so the bar encodes a family whose terminal was never written down. Step 4 records this rather than resolving it, because resolving it means deciding what that family's terminal IS — a scope call, not a predicate repair.

## Verification
1. `uv run python scripts/mvp_predicate_needles.py --verify` — exits 0; 8 needles derived with occurrence counts, 1 refusal naming `wiki/glm_self_distillation_verdict.json`.
2. `uv run pytest tests/test_mvp_predicate_needles.py tests/test_mvp_predicate_evaluability.py tests/test_glm_pin_survives_bar_changes.py -q` — all pass.
3. Re-measure evaluability with the same one-liner used for the baseline: 24 parsed, **23 evaluable**, 1 not.
4. `uv run python scripts/check_rules.py` — tier 0 6/6 clean, 19 rules / 14 enforced, `mvp_predicates_evaluable` reporting a non-zero `n_examined`.
5. `compute_verdict` for `glm-generator-finetune` is not `mvp-reached`; `ArmsLedger('.').blocking()` still names `frame-aligned-cds-corpus-pretrain-then-finetune`; the `**PINNED, NOT CLOSED` row is present.
6. `advance_ranker.rank` partition identical to the baseline: 3 eligible, 2 blocked, same slugs. `cost_quota` verdict still `ok`.
7. `git diff --stat` touches only the files named in the steps; the five frozen files are byte-unchanged and `verify_lock` reports `ok=True`.
8. `git status --short` still shows the six excluded artifacts (`.sentrux/baseline.json`, `wiki/data_inventory.{json,md}`, `wiki/.encode_tiled_checkpoint.jsonl`, `wiki/.step_sweep_work/`, `wiki/encode_regulatory_cohort_probe_2026-11-27.json`, `wiki/suite_baseline_2026-12-02.txt`) as uncommitted.

<!-- toolkit: check=clean waves=clean gate=fired:open-questions,severity-high -->
