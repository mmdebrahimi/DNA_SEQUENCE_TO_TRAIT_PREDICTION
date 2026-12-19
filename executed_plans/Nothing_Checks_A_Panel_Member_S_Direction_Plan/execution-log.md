# Execution Log — Nothing_Checks_A_Panel_Member_S_Direction_Plan

Date: 2026-12-06
Waves: 4 planned (max parallelism 3) — **executed SEQUENTIALLY**, see below
Files changed: dna_decode/eval/panel_direction.py, dna_decode/eval/regulatory_baselines.py,
scripts/glm_baseline_panel_ce.py, scripts/regulatory_control_direction_probe.py,
scripts/regulatory_scorer_airtightness_probe.py, tests/test_panel_direction.py,
tests/test_regulatory_bar_contract.py, tests/test_glm_baseline_panel_ce.py,
tests/test_regulatory_control_direction.py, wiki/panel_direction_2026-12-05.md,
wiki/regulatory_control_direction_2026-12-05.json
Sentrux verdict: clean (quality 4647→4647, coupling 0.46→0.46, cycles 3→3, god files 0→0, exit 0)
Commit: 07635660 (branch `promoteratlas-exposure-2026-11-01`; no merge to base branch, no PR)

## Why sequential, not parallel-worktree

The toolkit found the plan eligible for parallel execution. It was overridden with evidence. The
baseline test selection contains a **data-dependent** failure —
`tests/test_cyp4f2_getrm_concordance.py::test_af_audit_now_covers_every_claim_with_a_local_panel`,
absent GeT-RM data, matched only because `-k panel` catches its name. A worktree checkout holds
tracked content only, so each worktree's failure set would have diverged from the parent checkout's
and per-step reconciliation against the baseline would have measured a different tree.

## Deviations from the plan as written — three

**1. Orientation is declared once per PANEL, not per member.** The plan said Step 3 would set
`orientation=BETTER_IS_LOWER` on each GLM entry. It is instead a module-level `PANEL_ORIENTATION`
passed to the classifier. Orientation is a property of the panel; carrying it on every member would
create as many sources of truth as there are members, and a drifted member would read as a
convention change rather than as the inconsistency it is.

**2. The plan was WRONG about which members are randomized, and this is the deviation that matters.**
It declared the GLM `shuffled_null` randomized, inferred from the name. `fit_composition` counts
bases and normalizes, and the script's own header already called it *"the FIT-SIDE reading"* of a
shuffled model — the definition sat a few lines from the name the plan read. **No member of the GLM
panel is seeded**, so the concentration half of the check cannot run there at all, and the repo-wide
measurable set is **one member** (`locus_label_shuffled` on the regulatory arm), **not two**. The
declarations say so explicitly rather than claiming a measurement they have no draws for.

**3. The disclosure landed under its own top-level key, not as a family inside the probe's case list.**
The plan said both. `cases` answers *"which malformed inputs make the scorer return a verdict"*, and a
direction disclosure is not a malformed input; folding it in would have put two questions in one list,
which is the defect class this arm exists to catch.

## Two things found by trying to break the work, not by reading it

**A guard was shipped that could not fail.** The first in-probe augment-only check compared the
scorer's verdicts before and after computing the disclosure. Injecting a mutation of
`baselines.UNREACHABLE_MEMBERS` did not trip it (the case runner re-initialises that per case, masking
it); injecting a truncation of the shared `bar` did not trip it either (the cases carry their own
explicit panels). It was replaced with a direct shared-state comparison, which both injections do
trip and which names the state that moved.

**An inert null got a confident accusation, and review caught it rather than my own checks.** The
zero-spread branch mapped every non-zero distance to infinity, so a member whose draws are all
identical and sit midway between both references produced `inf/inf` = NaN, the separation comparison
was false, execution fell through to `inf < inf` (also false), and the function returned
`INVERTED_CONCENTRATES_ON_FORBIDDEN`. Fixed to decide on raw distance as its own comment always
promised; the midway case is now `AMBIGUOUS`, and a flag marks the unit switch.

## Tests

Baseline 294 passed / 1 failed / 8 skipped / 1 xfailed →
final **330 passed / 1 failed / 8 skipped / 1 xfailed**. 36 new tests, **zero regressions** — the
failure set is identical to baseline. Selector: `uv run pytest tests/ -q -k "regulatory or panel or glm_baseline"`.

## Frozen surface

The five sha256-pinned files are byte-unchanged and the prospective lock re-verifies
(`resolve_active_lock` → 2026-08-31, `ok=True`, no drift, nothing missing).

## Still open — user authority, deliberately not taken

1. Whether the direction verdict becomes a fifth **gating** check. The bar's `check_order` is frozen
   and its `frozen_before` reads *"any human regulatory-activity model score"*, so a fifth gate amends
   a pre-registration.
2. The comment at `scripts/regulatory_arm_first_score.py:313-317`, which asserts two things the
   measurement contradicts — it names "the best real predictor" while hardcoding `kmer_pred`, and
   calls the comparison like-for-like when it puts a conditioned figure against a pooled one. Left
   alone because it states the intent of a frozen surface.

## OPEN CRITICAL FINDINGS in this plan's own deliverable (added 2026-12-06, post-archive review)

**BOTH CLOSED THE SAME DAY — see the RESOLUTION section at the end of this file. The text of
this section is kept exactly as written, including the figure the later sweep supersedes.**

The plan ran to completion and its mechanism works on the case it was built for. A review pass
afterwards found two defects **in the shipped classifier itself**, both measured, neither fixed here.
They are recorded in the archive rather than left in conversation because the archive is what a
future reader finds.

**1. A decisive verdict can be issued about a member that concentrates on NEITHER reference.**
`classify_member_direction`'s final `else` branch merges two different situations -- "both references
are near" and "neither is near" -- and returns a decisive verdict in both whenever the distance ratio
exceeds `MIN_SEPARATION_RATIO`. Measured on the real references (expected 0.0, forbidden 0.2958,
conditioning cost 0.007376): a member centred at **0.3758 is called
`INVERTED_CONCENTRATES_ON_FORBIDDEN` while sitting 0.08 from the forbidden reference, eleven times the
conditioning cost**; a scan found **22 such centres**. The cases that do return `AMBIGUOUS` (centre
0.9 and above) are right by arithmetic accident -- the ratio falls under 2.0 -- not by design. Fix:
split the branch so neither-near is never decisive.

**2. The declaration's named references are decorative at the one point they would matter.**
`MemberDirection` names `expected_reference` / `forbidden_reference` precisely because both are
runtime quantities the consumer resolves -- but `classify_member_direction` reads the declaration
**only** for `.randomized`. Passing the same declaration with the caller's `expected` and `forbidden`
swapped flips the verdict from `INVERTED` to `ORIENTED`, and the declaration cannot catch it. The
session treated "swapping the references flips both verdicts" as proof the integration test is
non-vacuous; it is equally proof that the resolution step is unguarded. Fix: have the caller pass
`{name: value}` and let the classifier look values up by the declaration's own names, so a swap is
impossible by construction rather than by care.

**Root cause shared by both: there is no absolute scale.** The conditioning cost never enters the
module and `classify_member_direction` takes no cost / scale / absolute-tolerance argument.
Own-spread normalization is the right instrument for "is this centre distinguishable from this
reference given the noise", and the wrong -- and currently only -- instrument for "which reference
does this sit on".

**This changes the answer to open question 1 above.** A gate inherits its classifier's false-positive
window, and that window is now measured. The pre-registration argument against a fifth gating check
is real but secondary; the RIPENESS argument is decisive. Close these two findings first, then re-ask.

**A medium finding, same pass:** the artifact filename `regulatory_control_direction_2026-12-05.json`
is hardcoded in both `scripts/regulatory_control_direction_probe.py` and
`scripts/regulatory_scorer_airtightness_probe.py`, and `wiki/` holds 200 dated JSON artifacts, so
re-running a probe under a new date is routine here. After that the disclosure reports
`not_yet_measured` forever -- and now with a correct-sounding reason, which makes it worse.

**One hypothesis tested and REFUTED, recorded so nobody re-chases it:** a predicted discontinuity at
`spread -> 0`, where `1e-12` would take the sd-normalized path to a decisive verdict while exactly
`0.0` took the raw-distance path to `AMBIGUOUS`. There is no such cliff -- every spread from `0.0` to
`1e-3` returns `AMBIGUOUS` at the midway centre. The inert-null fix composes correctly.


## RESOLUTION (2026-12-06, same day) — both findings closed, and my own proposed fix was wrong

Record: `wiki/panel_direction_hardening_2026-12-06.md`. Settling evidence:
`scripts/panel_direction_decisiveness_sweep.py` + `wiki/panel_direction_decisiveness_sweep_2026-12-06.json`.

**Finding 1 is fixed, but NOT the way this file proposed.** The section above says to "split the branch
so neither-near is never decisive". Splitting it ALONE would have broken the finding the guard exists
to report: at `near_sd=1.0` the committed member is 1.31 spreads from the forbidden reference, so under
a split-only rule it is near NEITHER and becomes AMBIGUOUS — **the threshold-invariance claim in the
memo dies**. The absolute scale had to land in the same change.

Nearness is now **two tests, either sufficient** (`OR`, not `AND`): within `near_sd` of the draws' own
spreads, or within a caller-supplied `abs_tol` in the quantity's own units. **AND was my first
proposal and it is wrong** for exactly the reason above. `abs_tol` has no default — the scale at which
a difference matters belongs to the substrate, not to a pure contract.

**Finding 2 is fixed by moving reference resolution into the contract.** When a declaration governs
the call, the two references are resolved BY NAME from a `references` mapping, and passing raw
`expected=`/`forbidden=` alongside is refused outright. Scope stated rather than over-claimed: this
closes a ROLE swap, **not** a mis-valued name — bind `signal_destroyed_zero` to the pooled statistic
and the answer still inverts, which a test pins so the claim cannot quietly widen.

**Measured, same grid, pre-fix rule reimplemented inside the sweep so the comparison is real:**
653 decisive verdicts of which **420 unearned (64%)** before; **233 decisive, 0 unearned** after.
1,446 cells across six spreads. The section above cited "22 such centres", measured on degenerate
draws only — superseded; quote 420/653.

**A false accusation this produced, worth keeping.** The sweep's first run reported 1 unearned cell.
The classifier was right and the guard was wrong: it recomputed nearness from the **requested**
parameters of the synthetic draws while the classifier measured the **draws**, and at the 3.0 cliff
those disagree (2.9850 actual vs just over 3.0 nominal). Recomputing a check from a generator's
requested parameters instead of its output is the trap.

**The medium finding is fixed too:** the consumer globs newest-wins over
`wiki/regulatory_control_direction_*.json` and reports which file it read, with `ROOT` resolved at call
time so the offline tests' monkeypatch is not silently ignored.

**The comment at `scripts/regulatory_arm_first_score.py:313-317` is ANNOTATED, not rewritten** — both
false clauses stay exactly as written because they state the intent of a frozen bar; a pointer was
added so a reader stops inheriting the claim. `ast.dump` byte-identical, zero non-comment lines changed.

**What is still the user's:** whether the direction verdict becomes a fifth GATING check. It is now
RIPE rather than merely frozen — the correctness objection is measured away, but the sweep does not
show the verdict is the right INSTRUMENT, the nearness threshold is a cliff for unexamined members,
and 125 of the 233 decisive cells sit >10x the conditioning cost from their nearer reference.
`check_order` is byte-unchanged.
