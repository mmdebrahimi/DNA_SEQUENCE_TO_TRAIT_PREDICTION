# The `path:needle` repair is VACUOUS, and the bars have a second defect nobody had measured

**Measured 2026-12-07.** Sidecar: `wiki/mvp_bar_predicate_vacuity_2026-12-07.json`. Re-derive offline
in seconds with `uv run python scripts/mvp_predicate_needles.py` plus the snippets below. This memo
**RETRACTS the central premise of `plans/MVP_Bar_Predicate_Evaluability_Plan/`**, which was written and
saved the same day and then blocked at its own Step 2.

## CORRECTION — the planned repair makes things worse, not better

The plan proposed rewriting nine prose acceptance-bar predicates into the `path:needle` form that
`mvp_criteria.evaluate` requires, and claimed this would take the GLM portfolio from 15 of 24 criteria
evaluable to 23 of 24 "without changing what any bar MEANS".

**It changes what every one of them means, from permanently FALSE to permanently TRUE.**

`evaluate` checks a `project-state-row` criterion by `pattern in read_ledger(ledger)` — a substring test
over the **whole file**. The predicate cell that names the needle lives in that same file. So the needle
always matches itself, and the criterion is **unconditionally true**:

```
# with EVERY Action Log line deleted, all six rewritten predicates still passed
glm-condition-conditioning  c4 NO_GAIN                       -> True
glm-condition-conditioning  c5 null_clean=true               -> True
glm-condition-conditioning  c6 registered_protocol_used=true -> True
glm-learned-representation  c4 VERDICT WEAK                  -> True
glm-learned-representation  c5 null_clean=true               -> True
glm-learned-representation  c6 registered_protocol_used=true -> True
```

A fail-CLOSED bar became a fail-OPEN one. That is strictly worse than the prose it replaced, and it is
the defect class this repo already names in its own rule gate: *"a check that PASSED while examining
NOTHING reports VACUOUS and fails the gate"*. The plan's own Step 5 was to add a check keyed on
`n_examined` for exactly this reason, while Steps 2 and 3 introduced it.

**The edits were applied, measured, and reverted unpushed.** Nothing vacuous reached `main`.

**No choice of needle fixes this.** There are only three criterion kinds (`file-exists`,
`project-state-row`, `test-exit-0`) and `project-state-row` is a whole-file substring test by
construction, so any needle written into the cell is self-matching. Two escapes were checked and both
fail: a backtick-delimited needle is mangled by the parser's `.strip("`")` (the cell
would not say what the predicate tests), and pointing the predicate at the gate artifact instead of the
ledger does not work because the only code-defined resolver, `deferred_killtests._default_read_ledger`,
takes a **slug** and appends `.md`, so a `wiki/*.json` target reads as empty string and the criterion is
permanently False again.

## SECOND DEFECT — every `test-exit-0` criterion is parked, and this was never measured

Independent of the above, and not in the plan at all:

```
classify_predicate_command("uv run pytest tests/X.py -q")  -> uncertain
classify_predicate_command("pytest tests/X.py -q")         -> safe
make_gated_runner(raw_run)("uv run pytest tests/X.py -q")   -> None   # raw_run NEVER invoked
make_gated_runner(raw_run)("pytest tests/X.py -q")          -> 0      # raw_run invoked
```

`make_gated_runner` returns `None` for any command whose shape is not `SAFE`, and `None` means the
predicate is treated as unmet. `_SAFE_PREFIXES` lists `pytest`, `python -m pytest`, `make test` and
others — **not `uv run`**. All five of these bars prefix their test command with `uv run`, so all five
test criteria **never run and can never be satisfied**. Verified with the real `make_gated_runner`, not
a stub; an earlier reading of mine rested on a `lambda cmd: None` stub and was not evidence.

This one IS repairable without vacuity — dropping the two-token prefix yields a command the runner
executes, and bare `pytest tests/ -q` is already this repo's own convention in its `Makefile`. It is
**deliberately not applied here**: it edits frozen acceptance criteria, it was discovered mid-execution,
and the plan did not authorize it.

## The real state of all five bars

| | count |
|---|---|
| criteria | 24 |
| **can never be true** | **14** |
| — malformed prose (empty pattern) | 9 |
| — parked command (`uv run` → uncertain) | 5 |
| met | 8 |
| legitimately unmet | 2 |

Kinds: 10 `file-exists`, 5 `test-exit-0`, 9 `project-state-row`. Every one of the 8 met criteria is a
`file-exists`. **So each of these five bars currently reduces entirely to "do these files exist" — no
verdict, no validity control and no passing test can ever register in any of them.** The two legitimate
unmets are `glm-distribution-alignment` c2 and `glm-self-distillation` c3 (the absent
`wiki/glm_self_distillation_verdict.json`).

## What this says about the pin, and it is reassuring

`glm-generator-finetune` is PINNED. The plan flagged as high-severity that making its criterion 4
evaluable might let it reach `mvp-reached`. That risk never existed: its criterion 2 is parked, so the
family cannot reach `mvp-reached` on any path through `compute_verdict`, independent of criterion 4 and
independent of `ArmsLedger`. The pin was safer than the plan believed, for a reason the plan did not
know.

## Recommendation, not a question

Criterion 4's prose — *"the verdict is recorded here"* — can only be made non-vacuous by **scoping the
match to a section** inside `evaluate`, e.g. accepting `ledger:section:pattern` and searching only the
named section. That is a change to the acceptance-bar surface itself, in a separate repository
(`C:\my_skills\skills\soraya\scripts\mvp_criteria.py`) which is not pushed from here, and a prior
session declined exactly that class of change. It is therefore a user authority call and is left open.

Until it is made, the nine prose predicates should **stay prose**. Permanently false is the safe
direction, and it is honest: these bars genuinely do not check what they say they check.

## What was kept

`scripts/mvp_predicate_needles.py` (+ 23 tests) stays as a **read-only diagnostic**. Its derivation and
refusal logic are sound and independently useful — it reports what each prose predicate would have to
name, derives it from the family's own verdict artifact rather than by hand, refuses where no verdict
artifact exists, and rejects a needle that is a fragment of a longer word (`WEAK` would be satisfied by
`WEAKEST`). What the measurement above establishes is that a derived needle **cannot be used in a
`project-state-row` predicate against its own ledger**, not that the derivation was wrong.
