# Execution Log — Close_Three_Scorer_Defects_Without_Touching_The_Frozen_Bar_Plan
Date: 2026-11-29
Waves: 3 (max parallelism 1 — Steps 1 and 2 edit the same file, so no wave can hold both)
Files changed: scripts/regulatory_arm_score.py, tests/test_regulatory_arm_score.py, wiki/regulatory_scorer_fix_nonvacuity_2026-11-29.json, .claude/testable-modules.md, LESSONS_LEARNED.md, TODOS.md, wiki/decisions-log.md
Sentrux verdict: n/a — sentrux present but the plan is non-structural (two files, one module), so the Architecture Gate never triggered
Commit: 074fac41 → 2e00a10e → 599926f9 (the three plan steps), then 5c649734 (epilogue stores plus a fix the epilogue found). All on promoteratlas-exposure-2026-11-01. No merge SHA — sequential mode commits directly to the branch, so this field is n/a as a merge.

## Beyond the four required fields

**Tests:** affected 7-file module set 47 passed / 0 failed / 1 xfailed → **66 passed / 0 failed / 1 xfailed**. The scorer file alone went 13 → 32. Zero regressions; the strict xfail stayed xfailed with no XPASS section, which was an explicit verification item because an XPASS there would mean the panel semantics had moved.

**The full suite was NOT run**, and that is a deliberate deviation from the Makefile's `pytest tests/ -q`: this repo's own record documents a single whole-suite run crashing this host at teardown (pluggy `AttributeError` in `pytest_unconfigure`, then `0xc0000374`). Blast radius was established by grep instead — the scorer is imported only by its own test, and the two eval modules only by the seven test files baselined.

**One deviation from the plan's own verification list:** it names six test files and omits `tests/test_regulatory_baselines.py`, which imports the touched modules. It was included in both baseline and final.

**Scope boundary held.** `wiki/regulatory_activity_acceptance_bar.json` sha256 unchanged at `5ea5e8edc40edfec492ac156cc85c1c9c183983e895e0d5d36c6fc1a099a58c2`, and the frozen five are byte-unchanged, so the bar amendment's outcome-neutrality proof and the prospective lock both stand.

**What execution found that the plan did not anticipate:**

1. **The C2 fix was not pinned.** Mutation testing showed a single-site revert of `abs()` at *either* call site left all 21 tests passing. Structural cause: the two-sided ceiling is non-negative, so a negative observed always fails the null gate first and `_check_primary_decision` never sees one through `score()`. Both sites are now pinned by direct helper calls.
2. **A NaN/inf asymmetry introduced by Step 1 itself.** `_member_value`, written to be the single definition of "scored", rejected NaN but admitted ±inf — a contradiction inside the helper meant to end that disagreement. Fixed in `5c649734`; the test was observed red under mutation first.
3. **An overstatement retracted.** `599926f9`'s body called the two paths "live"; they are latent, since `panel_complete` runs first and always fails on the unreachable tissue control. Corrected in `5c649734`'s body rather than amended away.

**Three non-finite paths measured and deliberately left open** (pinning current behaviour would freeze a defect as a contract): an infinite `within_locus` returns `REGULATORY_SIGNAL`; a NaN `within_locus` records `permutation_null` as `passed: True` with a detail string that is a false statement, reaching a safe verdict only by accident; and `mean_profile` is about to become a second standing panel blocker worded "PRESENT BUT UNSCORED", which is true but files a by-construction fact as a fixable data gap. All three are pre-existing in class.

**`CLAUDE.md` got nothing:** 35,454 words against a 35,460 ceiling, six words of headroom, ceiling not raised. Fourth consecutive documentation pass to decline for that reason.

**SUPERSEDED IN PART, 2026-11-29 (pm), by `wiki/regulatory_arm_contract_review_2026-11-29.md`.** Two
corrections to the paragraph above, and the second is the larger one.

1. **"Pinning current behaviour would freeze a defect as a contract" does not justify leaving the
   non-finite paths open, because the available fix is a REFUSAL, not a pin.** Refusing an
   out-of-contract input neither freezes the arithmetic nor asserts an expected value for it. The
   reasoning was sound against writing `assert verdict == REGULATORY_SIGNAL` for an infinite
   observed; it was never an argument against rejecting the input. Measured the same day: `inf`
   returns `REGULATORY_SIGNAL`, JSON `true` coerces to observed 1.0 and returns it, and a panel of
   five JSON `false` values reads as five members "present, scored" at 0.0 — all CLI-reachable,
   because `json.loads` accepts bare `Infinity`/`NaN` and Python `bool` subclasses `int`.
2. **This log named `mean_profile` as "a second standing panel blocker" and the consequence was
   still not drawn.** With `tissue_label_shuffled` already unreachable, a second permanently-unscored
   member means the bar's FIRST check can never pass, so **one of its four declared outcomes is
   reachable** — against a frozen forecast assigning that outcome `0.1`. Both halves of that were on
   paper (here, and in the bar's own `amendment_record`, which wrote *"the bar never receives a NaN
   to grade"*). Neither surface composed them. That is the lesson, and it is not that the fact went
   unnoticed.
