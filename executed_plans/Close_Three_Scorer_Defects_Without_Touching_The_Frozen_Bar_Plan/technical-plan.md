# Close Three Scorer Defects Without Touching The Frozen Bar — Technical Plan

> Two confirmed false-positive paths and one misattributing refusal in `scripts/regulatory_arm_score.py`, fixed scorer-side so the bar amendment and its outcome-neutrality proof stand unchanged.

## Lens status
Inputs: conversation (the review findings C1, C2, M1, M2 produced against commit `e089465a`)
Degradations: repo-index absent (no `.repo-index/`, `repo-index-status.sh` not installed) — Step 1 research was direct file reading; adversarial second-engine review unavailable (`codex` not installed), so the findings this plan implements were produced single-engine and empirically reproduced instead

## Problem Statement

`scripts/regulatory_arm_score.py` was written on 2026-11-28 to make the regulatory acceptance bar gradable. An adversarial probe of it the same day reproduced three defects:

- **C1 — vacuous universal quantifier.** `_check_primary_decision` does `if value is None: continue`, so a panel whose five declared keys are all present but whose values are all `None` yields an **empty** comparison set, and "exceeds every member" is trivially true over nothing. Reproduced: verdict `REGULATORY_SIGNAL`, detail string `|observed| 0.8000 exceeds every scored member:` with an empty list. This is the exact defect class the arm exists to catch — a check that cannot reject.
- **C2 — anti-predictive results pass as positive.** `observed = abs(float(result["within_locus"]))`, so a conditioned Spearman of −0.80 against a panel of 0.10 returns `REGULATORY_SIGNAL`. Two independent reasons this is wrong: the bar's `primary_measurement` says "Spearman", not "|Spearman|", so the `abs()` is an unpre-registered liberty; and `wiki/decisions-log.md` carries a HIGH-salience lesson that an inverted metric is a *bug signature* (calibration / label-column / row-order / class-mapping), not a result.
- **M1 — a refusal that misattributes its own cause.** `_check_permutation_null` strips NaN *before* comparing `draws.size` to the bar's pre-registered 200, so a null with 7 NaNs refuses with "the null carries 193 draws but the bar pre-registers 200". The count never was 193; 200 were produced and 7 were unusable. A diagnostic that names the wrong cause sends the next reader to the wrong place.
- **M2 — the test gap that let C1 and C2 through.** No existing test feeds a `None`-valued panel, an empty panel, or a negative observed into `primary_decision`.

**One premise correction, which does not change scope.** The request says M1 is "in the same function" as C1 and C2. It is not: C1/C2 live in `_check_primary_decision` and M1 in `_check_permutation_null`. They are in the same **file**, which is what actually drives sequencing here (file overlap forces a dependency either way), so the requested grouping stands on the correct reason.

Scope boundary, carried verbatim from the request: **all three fixes are scorer-side.** `wiki/regulatory_activity_acceptance_bar.json` is not edited, so the amendment's byte-identical decision-key proof and its recorded pre-amendment sha256 remain valid.

## Codebase Context

`scripts/regulatory_arm_score.py` (240 lines, untracked until `e089465a`) implements the bar's `check_order` by reading it from the artifact and dispatching on check name, first match wins, refusing (`ScoreRefused`, exit 3) on an unknown check or an undeclared fail-outcome and (exit 4) on a metric status the bar has no outcome for. Four check helpers return `(bool, detail)`: `_check_panel_complete`, `_check_group_floor`, `_check_permutation_null`, `_check_primary_decision`.

Load-bearing ordering fact: the live bar's `check_order` puts `panel_complete` **first**, and `regulatory_baselines.UNREACHABLE_MEMBERS` currently marks `tissue_label_shuffled` permanently unreachable. Every live run therefore stops at `panel_complete` with `INDETERMINATE_PANEL_INCOMPLETE`, which is why C1 and C2 are not reachable in production today — luck of ordering, not design. Both become live the moment a tissue axis lands or the panel is amended. Any fix must leave that live verdict unchanged.

`dna_decode/eval/regulatory_baselines.py` supplies `PANEL_MEMBERS`, `UNREACHABLE_MEMBERS` and `panel_reachability(record)`; `panel_is_complete` is deliberately presence-only to preserve the pre-existing bar-to-code drift guard in `tests/test_regulatory_bar_contract.py`.

Test infrastructure: `tests/test_regulatory_arm_score.py` (13 tests) builds metric records with a local `_scored(within, draws, n_below)` helper and panels with `_panel(value)`, and clears the reachability gate via `monkeypatch.setattr(RB, "UNREACHABLE_MEMBERS", {})` to reach checks past `panel_complete`. New tests reuse both helpers.

### Reusable-Code Survey
- `dna_decode/eval/preregistration.py` — `assert_non_vacuous(n_before, n_after, what=)` is the repo's existing "a control that removed nothing is not a control" guard. **Pattern precedent, not a drop-in:** it compares before/after filter counts, whereas C1 needs "the comparison set covered every declared member". The refusal *wording* is the part worth mirroring.
- `dna_decode/eval/regulatory_baselines.py` — `PANEL_MEMBERS` and `panel_reachability()` are the existing declared-membership surface; the C1 fix consumes them rather than re-deriving the member list.
- `dna_decode/eval/regulatory_metric.py` — `UNSCORABLE_ZERO_VARIANCE_PREDICTOR` is the established in-repo shape for "refuse and carry no number", which the M1 refusals mirror.
- Searched: `graphify-out/GRAPH_REPORT.md` (absent), `src/utils`, `src/lib`, `src/common`, `src/helpers`, `utils`, `lib`, `common`, `helpers` (none exist), `dna_decode/eval/`, `scripts/`.

## Pre-Change Baseline

Measured 2026-11-28 against commit `e089465a`, all four reproduced by a probe script:

- `uv run pytest tests/test_regulatory_arm_score.py -q` → **13 passed**.
- `uv run pytest` over the regulatory set (`test_regulatory_{arm_score,activity_bar_schema,bar_contract,baselines_contract,metric,ingestion_scope_numerics}.py`) → **30 passed, 1 xfailed**.
- All-`None` panel, `within_locus=0.80` → **`REGULATORY_SIGNAL`**, detail `|observed| 0.8000 exceeds every scored member:` (empty list).
- `within_locus=-0.80` vs panel `0.10` → **`REGULATORY_SIGNAL`**.
- Null with 7 NaN of 200 → refusal text **"the null carries 193 draws but the bar pre-registers 200"**.
- `quantile(|draws|, 0.95) = 0.09379` vs signed `quantile(draws, 0.95) = 0.08691` — the two-sided null ceiling is **stricter**, the safe direction.
- Live CLI on the real bar + a complete numeric panel → **`INDETERMINATE_PANEL_INCOMPLETE`**, decided at `panel_complete`.
- `wiki/regulatory_activity_acceptance_bar.json` sha256 = `5ea5e8edc40edfec492ac156cc85c1c9c183983e895e0d5d36c6fc1a099a58c2`.
- Frozen five sha256 prefixes: `8007129fe9c617ed`, `0435b0e44b4a9918`, `47d6c70103673736`, `9a10b198afdf6b90`, `74a3459402ecdebd`.

## Verification Signal

- All-`None` panel returns **`INDETERMINATE_PANEL_INCOMPLETE`**, never `REGULATORY_SIGNAL`.
- `within_locus=-0.80` vs a positive panel returns **`NO_CONDITIONED_SIGNAL`**, never `REGULATORY_SIGNAL`.
- A null carrying NaN refuses with text naming **NaN / unusable draws**, and a genuinely short null (e.g. 37 draws, no NaN) still refuses with the **count-mismatch** text — two distinct messages, each naming its own cause.
- Live CLI verdict on the real bar is **unchanged** (`INDETERMINATE_PANEL_INCOMPLETE` at `panel_complete`) — the no-collateral-change signal.
- Bar sha256 **identical** to the baseline value above; frozen five prefixes identical.
- `tests/test_regulatory_arm_score.py` count rises from **13 to at least 18**, and the regulatory set stays green at **1 xfailed** (the tissue-axis contract must remain xfailed, not XPASS).
- Every new test is demonstrated to **fail against pre-fix code** (see Step 3) — a test added after the fix that was never seen red is not evidence it would have caught anything.

## Implementation Steps

### Step 1: Close the two false-positive paths
Files: scripts/regulatory_arm_score.py
Depends on: none

**What changes:**
- In `_check_panel_complete`, a declared member whose value is `None` (or a dict whose `within_locus` is `None`) is treated as **unscored** and fails the check alongside absent members, with its own wording distinguishing "absent" from "present but unscored". This kills C1 at the correct check: a member with no figure is a panel that is not complete in substance, and `panel_complete` already runs first.
- In `_check_primary_decision`, drop `abs()` from the observed statistic and compare the **signed** value, matching the bar's `primary_measurement` wording ("Spearman", not "|Spearman|"). Panel members keep magnitude comparison, because a strongly anti-correlated baseline is a real bar to clear. This fixes C2 **without inventing a threshold**: a negative observed simply fails to exceed a positive panel and routes to the pre-registered `NO_CONDITIONED_SIGNAL`.
- Also use the signed observed in `_check_permutation_null`'s comparison while retaining `quantile(|draws|, 0.95)` as the ceiling, so a negative observed fails the null gate too. Add an inline comment recording that the two-sided ceiling is deliberate and measured stricter (0.09379 vs 0.08691), because `preregistration.validate_bar` warns that `abs()` converts a one-sided test into a two-sided one.
- Add a belt-and-braces guard in `_check_primary_decision`: refuse (`ScoreRefused`, exit 4) unless the comparison set covered **every** member in `bar["panel_order"]`, mirroring the refusal wording of `preregistration.assert_non_vacuous`. This is unreachable once the `panel_complete` fix lands and exists so a future caller that bypasses `panel_complete` cannot resurrect C1.
- Add a non-verdict-bearing `diagnostics: list[str]` to the returned dict, carrying a note when the observed statistic is negative: in this repo an inverted metric is a documented bug signature, so the reader is pointed at the pipeline. It must not influence the verdict — recording the signal without letting it redefine the measurement, per the standing result-label-vs-decision-label separation.

**Test strategy:**
- Covered by Step 3; no test edits in this step so the two files never overlap.
- Manual check during the step: re-run the live CLI against the real bar and confirm the verdict is still `INDETERMINATE_PANEL_INCOMPLETE` at `panel_complete`.

### Step 2: Make the permutation-null refusals name their own cause
Files: scripts/regulatory_arm_score.py
Depends on: Step 1

**What changes:**
- Reorder `_check_permutation_null`'s validation so the **raw** draw array is compared to the bar's pre-registered `permutation_null_draws` **before** any NaN filtering. A genuinely short null keeps the existing count-mismatch refusal.
- After the count check passes, filter non-finite draws and refuse with a **distinct** message when any were removed, naming the NaN count and the raw total, so "200 produced, 7 unusable" can never again print as "carries 193 draws".
- Keep the existing empty-after-filter refusal as a third, separately-worded case.
- Use `np.isfinite` rather than `~np.isnan` so `+/-inf` is caught too; an infinite draw is equally unusable and currently slips through.

**Test strategy:**
- Covered by Step 3.
- Assert all three refusal paths carry distinct, non-overlapping text so a future reader can tell them apart from the message alone.

### Step 3: Add the adversarial tests that would have caught all three
Files: tests/test_regulatory_arm_score.py
Depends on: Step 1, Step 2

**What changes:**
- `test_an_ALL_NONE_panel_is_not_a_vacuous_pass` — every declared key present, every value `None`; assert the verdict is `INDETERMINATE_PANEL_INCOMPLETE` and that the detail distinguishes "present but unscored" from "absent".
- `test_an_ANTI_PREDICTIVE_result_is_not_a_positive` — `within_locus=-0.80` against a `0.10` panel; assert `NO_CONDITIONED_SIGNAL`, and assert the `diagnostics` list names the inverted-metric bug signature while the verdict is unaffected by it.
- `test_a_single_unscored_member_is_enough_to_block` — four members scored, one `None`; guards the boundary rather than only the all-`None` extreme.
- `test_the_three_null_refusals_each_name_their_own_cause` — a 37-draw null, a 200-draw null with 7 NaN, and an all-NaN null; assert three distinct refusal texts and that the NaN case does **not** mention a mismatched draw count.
- `test_the_comparison_set_must_cover_every_declared_member` — call `_check_primary_decision` directly with a short panel to prove the belt-and-braces guard fires, since the `panel_complete` fix makes it unreachable through `score()`.
- Extend the existing `test_REGULATORY_SIGNAL_IS_REACHABLE...` to assert the comparison set length equals the declared panel length, so the positive path can never again pass over an empty set.

**Test strategy:**
- Run `uv run pytest tests/test_regulatory_arm_score.py -q`; expect at least 18 passing.
- **Non-vacuity proof, required:** run each new test against pre-fix code once — either `git stash` the source edits, or extract the scorer as it stood at commit `e089465a` into a temporary directory with `git show` and import it from there — and record that each new test FAILS. A test written after the fix and never observed red is not evidence it would have caught the defect.
- Re-run the full regulatory set and confirm 1 xfailed, not XPASS.

## Execution Preview

```
Wave 0 (1 parallel):  Step 1 — Close the two false-positive paths
Wave 1 (1 parallel):  Step 2 — Make the permutation-null refusals name their own cause
Wave 2 (1 parallel):  Step 3 — Add the adversarial tests that would have caught all three
```

Critical path: Step 1 → Step 2 → Step 3 (3 waves)
Max parallelism: 1 agent

This plan is **inherently sequential** and that is reported rather than disguised: Steps 1 and 2 edit the same file, and Step 3 tests both. Splitting Steps 1 and 2 into one wave would create an intra-wave file overlap, which the wave rules forbid. A single merged code step would collapse to 2 waves but mixes two concerns (false-positive paths vs a misleading diagnostic), so the dependency is kept explicit.

Note: Parallel execution requires a git repository with a configured remote. If unavailable, /execute-plan falls back to sequential mode.

## Risk Flags

- Severity: medium — **File overlap, resolved by dependency.** Steps 1 and 2 both edit `scripts/regulatory_arm_score.py`; Step 2 declares `Depends on: Step 1` so they never share a wave. Max parallelism is consequently 1.
- Severity: medium — **Changing the observed statistic from `|Spearman|` to signed alters what inputs can reach a positive verdict**, which is a behaviour change in a grader attached to a pre-registered bar. It is defended as *more* faithful to the artifact (which says "Spearman") and strictly *harder* to pass, so it cannot manufacture a positive that the old code refused. The reverse direction is possible and intended: results the old code passed will now fail. No bar file is edited.
- Severity: low — **The belt-and-braces guard in Step 1 is unreachable through `score()`** once the `panel_complete` fix lands, so it is dead code by construction unless called directly. Step 3 tests it directly to keep it honest rather than decorative.
- Severity: low — **`diagnostics` is a new key in the returned dict.** Any consumer doing exact-dict comparison on the verdict would see a diff. Grep confirms the only consumer is `main()` in the same file plus `tests/test_regulatory_arm_score.py`, so blast radius is two files.
- Severity: low — **External tool surfaces:** none newly integrated. `numpy` (`np.isfinite`, `np.quantile`, `np.asarray`) is already imported in this module and in use; `pytest`'s `monkeypatch` fixture is already used in this test file. Verified by reading the files rather than inherited from a reference. No CLI flags, config keys or exit codes change except the two new refusal messages, which are internal to `ScoreRefused`.
- Severity: low — **Steps depending on external services or env variables:** none. The scorer is offline, reads two JSON files and the bar, and the tests need no network, GPU, Docker or D: drive.
- Severity: low — **No restructuring applied.** Wave grouping is the natural topological order; no step was split, merged or reordered.
- Severity: low — **Files modified by build tools or code generators:** none.

## Open Questions

- Should a strongly negative observed statistic eventually **refuse** rather than route to `NO_CONDITIONED_SIGNAL`? This plan routes it, because refusing needs a "how negative is too negative" threshold and the bar freezes none — inventing one would be the bar-shopping the arm exists to prevent. The `diagnostics` note is the compromise. Revisit if a real run ever produces one.
- `INDETERMINATE_PANEL_INCOMPLETE` now covers three distinct situations (member absent, member present-but-unscored, member present-but-inert). All three are genuinely "the panel is not complete", and the detail string distinguishes them, but a reader who sees only the verdict cannot. Splitting them needs an outcome added to a pre-registered bar, which would not be outcome-neutral, so it is deliberately not done here.

## Verification

1. `uv run pytest tests/test_regulatory_arm_score.py -q` → at least 18 passed, 0 failed.
2. `uv run pytest tests/test_regulatory_{arm_score,activity_bar_schema,bar_contract,baselines_contract,metric,ingestion_scope_numerics}.py -q` → all passed with exactly **1 xfailed** (the tissue-axis contract). An XPASS here is a failure and means the panel semantics moved.
3. Re-run the four baseline probes and confirm each inverted: all-`None` panel → `INDETERMINATE_PANEL_INCOMPLETE`; `-0.80` → `NO_CONDITIONED_SIGNAL`; NaN null refusal names NaN; 37-draw null still refuses on count.
4. Re-run the live CLI against the real bar with a complete numeric panel → still `INDETERMINATE_PANEL_INCOMPLETE` at `panel_complete`. This is the no-collateral-change check.
5. Re-hash `wiki/regulatory_activity_acceptance_bar.json` → `5ea5e8edc40edfec492ac156cc85c1c9c183983e895e0d5d36c6fc1a099a58c2`, and re-hash the frozen five against the five prefixes in Pre-Change Baseline. Any difference means the scope boundary was breached.
6. Confirm the Step 3 non-vacuity proof was actually recorded: each new test observed failing against pre-fix code.

<!-- toolkit: check=clean waves=clean gate=fired:open-questions -->
