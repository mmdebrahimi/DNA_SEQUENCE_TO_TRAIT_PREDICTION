# The direction guard could issue a verdict it had not earned — hardening the day after it shipped

**Date:** 2026-12-06
**Supersedes parts of:** `wiki/panel_direction_2026-12-05.md` (kept as written; its decision 2 is now
resolved and its scan figure is superseded by a proper sweep)
**Code:** `dna_decode/eval/panel_direction.py` · `scripts/panel_direction_decisiveness_sweep.py` (new) ·
`scripts/regulatory_control_direction_probe.py` · `scripts/regulatory_scorer_airtightness_probe.py` ·
`scripts/regulatory_arm_first_score.py` (comment only, AST-proven)
**Artifacts:** `wiki/panel_direction_decisiveness_sweep_2026-12-06.json` ·
`wiki/regulatory_control_direction_2026-12-05.json` (regenerated, schema v2 → v3)

---

## DECISIONS NEEDED — one, and it is now ripe

> **ANSWERED LATER THE SAME DAY — NO. This section is kept as written and is superseded:**
> `wiki/regulatory_panel_threshold_kind_2026-12-06.md`. The user delegated the call; the
> answer is no fifth gating check, `check_order` byte-unchanged, because the panel's only
> randomized member was retired from `panel_order` the same day, leaving a gate that could
> never fire. A TRIPWIRE ships instead, red the moment a randomized member returns. The
> recommendation drafted below — *gate it, but not yet and not on this evidence alone* — is
> what was followed, with the tripwire as the mechanism for re-asking.

**Should the direction verdict become a fifth GATING check in the acceptance bar?**

Yesterday's memo recorded this as open on the grounds that a fifth gate amends a frozen
pre-registration (`check_order` is frozen and its `frozen_before` reads *"any human
regulatory-activity model score"*). That is still true and it is still the user's call. What has
changed is that the objection I raised against my own position has been measured away.

**The objection was:** a gate inherits its classifier's false-positive window, and that window was
unmeasured. It is now measured, and on the pre-fix rule it was large — **420 of 653 decisive verdicts
(64%) on the sweep grid were unearned**. Gating on that would have converted a disclosure defect into
a failed measurement someone had to litigate.

**After the fix: 0 of 233.** Same grid, same inputs, with the pre-fix rule reimplemented inside the
sweep script so the comparison is measured rather than argued.

**My drafted recommendation, for ratification rather than authorship:** make it a gate, but not yet
and not on this evidence alone. The sweep removes the *correctness* objection to gating; it does not
show the verdict is the right *instrument* for one. Two things are worth having first. (a) The
verdict is **knife-edge for some inputs** — the nearness threshold is a cliff, and the sweep counts
cells sitting within 0.05 sd of it; the real member is invariant across a 50× sweep, but a gate
applies to members nobody has looked at yet. (b) **A decisive verdict does not imply a small absolute
gap** — 125 of the 233 decisive cells sit more than 10× the conditioning cost from their nearer
reference, resolving through the sd arm. That is that arm's purpose and not a defect, but a gate
author should know it before writing the rule. The cheap next step is to re-ask once a second
randomized member exists anywhere in the repo; today there is exactly one.

**What I did not do, deliberately:** `check_order` is byte-unchanged. Amending a pre-registration on
an executor's judgement is the bar-shopping shape this arm's own scorer names in its docstring.

---

## CORRECTIONS — four, every one to something I wrote myself

**1. I reported yesterday that the guard works. It could issue a decisive verdict about a member that
concentrates on NEITHER reference.** The separation rule was reached whenever both references were
near *or* neither was, and in the second case it picked a winner from the ratio of two large
distances. "Relatively closer to" is not "concentrates on". Fixed by splitting that branch; a centre
near neither reference is now `AMBIGUOUS` with `concentration: "on_neither"`.

**2. My own proposed fix was wrong, and it would have broken the finding it was protecting.** I wrote
that nearness should require **both** tests (sd **AND** absolute). Measured: under AND, the committed
member at `near_sd=1.0` is 1.31 spreads from the forbidden reference and 0.001 absolute from it, so
AND makes it near *neither* — the verdict becomes AMBIGUOUS and **the threshold-invariance claim in
yesterday's memo dies**. The correct rule is **OR**: each test is sufficient evidence of
concentration, so the absolute arm only ever *adds* nearness and can never remove it. Pinned by a
test that supplies a tolerance far tighter than the gap and asserts the verdict does not move.

**3. The "22 such centres in one scan" figure in yesterday's review is superseded, and it understated
the problem.** That scan used only *degenerate* draws, so it measured one branch. Across six spreads
from 0.0 to 0.2 the pre-fix rule returns **420** unearned decisive verdicts. Quote 420/653, not 22.

**4. My first version of the sweep produced a FALSE accusation against the classifier, and the
mechanism is worth keeping.** It reported 1 unearned cell. The classifier was right and the guard was
wrong: `_ramp(centre, spread)` returns draws whose mean and population sd only *approximate* what was
requested, and the guard recomputed nearness from the **requested parameters** while the classifier
used the **draws**. At the 3.0 cliff those disagree — the cell measured 2.9850 actual spreads from
the reference (earned) and just over 3.0 nominal (not earned). **Recomputing a check from a
generator's requested parameters instead of its output is the trap.** The guard now measures the
draws, with its own arithmetic, and still never consults the classifier.

---

## What changed in the mechanism

**Nearness is two tests and either suffices.** A centre is *on* a reference when it is within
`near_sd` of the draws' own spreads of it (is it statistically distinguishable from being centred
there?) **or** within `abs_tol` of it in the quantity's own units (is the gap one that matters here?).

`abs_tol` has **no default and no module-level value**. The scale at which a difference matters is a
property of the substrate — a regulatory conditioning cost, a cross-entropy nat — and a pure contract
cannot know it, so the caller supplies it. The regulatory probe passes the magnitude of its own
conditioning cost (`|within_locus − pooled|`). Two consequences worth stating rather than leaving to
be discovered: the cost is stored **signed negative** in the artifact and `abs_tol` is a distance, so
a caller passing it through unmodified would get a tolerance that silently never fires; and with
`abs_tol=None` the **degenerate**-spread branch can only resolve a member sitting *exactly* on a
reference, which is a real narrowing of what that branch decides.

**References are resolved BY NAME when a declaration governs the call.** A declaration has always
named its references, because both are runtime quantities of whichever substrate is scored — but the
names were read only for `.randomized`, so a caller could pass `expected=`/`forbidden=` the wrong way
round and the verdict would invert with nothing able to notice. Passing raw references alongside a
declaration is now refused outright, as is a declaration without a `references` mapping, and a
mapping missing a name the declaration uses.

**Scope, because the obvious phrasing would over-claim: this closes a ROLE swap, not a mis-valued
name.** Bind `signal_destroyed_zero` to the pooled statistic and the answer still inverts,
confidently. No pure function can know better, and a test pins that it still inverts so the claim
cannot quietly widen.

**`concentration` is a field, not a fifth verdict.** Four situations collapse into three verdicts, so
one would be lost: `on_neither` and `between` are both `AMBIGUOUS` and are *different findings*. A new
refusal state breaks every consumer written against the old enum, and `verdict_is_a_problem` already
flags `AMBIGUOUS`, so folding them there is the safe direction at no cost to honesty. A test proves
all four values are reachable, so none is dead vocabulary.

**The consumer resolves the artifact instead of pinning a date.** The filename
`regulatory_control_direction_2026-12-05.json` was hardcoded in the producer *and* in the disclosure,
and `wiki/` holds ~200 dated JSON artifacts, so re-running a probe under a new date is routine here —
after which the disclosure would have reported `not_yet_measured` forever, and (after yesterday's
reason-tracking fix) with a confident, correct-sounding explanation, which is worse than a bare
absence. It now globs newest-wins and reports which file it read. `ROOT` is read at call time, because
the offline tests monkeypatch it and a module constant would make them silently measure the real
`wiki/`.

**The misleading comment is annotated, not rewritten.** `scripts/regulatory_arm_first_score.py:313-317`
claims the member is *"scored against the best real predictor"* (it hardcodes `kmer_pred`) for a
*"like-for-like comparison"* (it compares a conditioned figure against a pooled one). Both clauses are
left exactly as written, because they state the intent of a frozen acceptance bar; what is added is a
pointer, so a reader arriving at that line finds the measurement instead of inheriting the claim. The
edit is **provably comment-only**: `ast.dump` is byte-identical before and after, and zero non-comment
lines changed.

---

## Measurements

| | pre-fix rule | shipped rule |
|---|---|---|
| decisive verdicts | 653 | 233 |
| of those, **unearned** | **420 (64%)** | **0** |

1,446 grid cells, six spreads (0.0 → 0.2), 200 draws each, at the committed K562 500 kb substrate's
own references and conditioning cost. *Earned* means at least one reference is near by at least one
test, re-derived from the draws without consulting the classifier.

The committed verdicts are **unchanged**: the member is `INVERTED_CONCENTRATES_ON_FORBIDDEN` /
`on_forbidden` and the control `ORIENTED` / `on_expected`, invariant as `near_sd` sweeps 1.0 → 50.0 —
which is now true *because* of the absolute arm rather than in spite of its absence.

---

## Honest limits

- The sweep bounds **one failure mode of one function on a synthetic grid**. It is not a validation
  of the verdict and says nothing about whether the verdict is the right instrument for a gate.
- **125 of 233** decisive cells sit more than 10× the conditioning cost from their nearer reference.
  That is the sd arm working as intended, not a defect, but *decisive* does not mean *close*.
- The nearness threshold is a **cliff**, and the sweep counts cells within 0.05 sd of it. The real
  member is invariant across a 50× sweep; an unexamined member need not be.
- **Still exactly one randomized member exists repo-wide.** Every measured claim here rests on that
  one member plus synthetic draws; the GLM panel declares five members and seeds none of them.
- `abs_tol` is caller-supplied, which means a caller can supply a *wrong* scale and get a confident
  answer. The contract refuses to invent one, which is the right failure direction, not a guarantee.
- The regulatory acceptance bar and the frozen five are **byte-unchanged**.
