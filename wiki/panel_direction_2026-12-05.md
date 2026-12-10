# Nothing checked a panel member's direction — the fourth member of the vacuous-comparison family

**Date:** 2026-12-05
**UPDATED 2026-12-06 — read `wiki/panel_direction_hardening_2026-12-06.md` first.** Two defects in
the mechanism described below were found the next day and fixed: the classifier could return a
DECISIVE verdict about a member concentrating on NEITHER reference (420 of 653 decisive verdicts
unearned on a proper sweep grid; now 0), and the declaration's named references were read only for
`.randomized`, so a caller could swap them unchecked. **DECISION 2 BELOW IS RESOLVED** (the comment
now carries a pointer to the measurement; the claim itself is untouched). **Everything below is kept
as written**, including the scan figure the sweep supersedes.
**Code:** `dna_decode/eval/panel_direction.py` · `dna_decode/eval/regulatory_baselines.py` (declarations) ·
`scripts/glm_baseline_panel_ce.py` (declarations) · `scripts/regulatory_control_direction_probe.py` (measured verdict) ·
`scripts/regulatory_scorer_airtightness_probe.py` (disclosure)
**Tests:** 36 new — `tests/test_panel_direction.py` (21, new file) ·
`tests/test_regulatory_bar_contract.py` (6 → 15) · `tests/test_glm_baseline_panel_ce.py` (19 → 23) ·
`tests/test_regulatory_control_direction.py` (5 → 7)
**Measured finding this builds on:** `wiki/regulatory_control_direction_2026-12-05.md`

---

## DECISIONS NEEDED — two, both user authority, neither taken here

> **ANSWERED 2026-12-06 — NO, and a TRIPWIRE shipped instead:**
> `wiki/regulatory_panel_threshold_kind_2026-12-06.md`. The panel's only randomized member was
> retired from `panel_order` the same day, so a gate could never fire. Question kept as written.

**1. Should the direction verdict become a fifth GATE, or stay a disclosure?** It ships today as a
**disclosure**: it is attached beside a verdict and changes no verdict anywhere. The reason is not
caution, it is that the regulatory bar's `check_order` is frozen at four checks and its `frozen_before`
field reads *"any human regulatory-activity model score"*, so inserting a fifth gating check amends a
pre-registration. That is a call only you can make. If it becomes a gate, the inverted member's own
cell would fail, which is the point — but it would also change what a frozen bar promises.

**2. The comment at `scripts/regulatory_arm_first_score.py:313-317` says two things that are false, and
I left it alone.** Verbatim:

```python
# The locus-label null destroys the grouping while preserving the value vector. Scored against
# the best real predictor so "beats its own null" is a like-for-like comparison.
y_sh, loci_sh = locus_label_shuffled_null(y, loci, seed=0)
members["locus_label_shuffled"] = regulatory_association(
    y_sh, kmer_pred, loci_sh, min_n=floor, permutation_draws=draws)
```

Neither clause holds. It hardcodes `kmer_pred` rather than "the best real predictor", and the comparison
is not like-for-like — it puts a *conditioned* figure against a *pooled* one. I did not fix it because
it states the **intent of a frozen bar**, and rewriting a frozen surface's stated intent is not a
cleanup. Options: leave it (the measured record now contradicts it in writing), or amend it as part of
whatever decision 1 produces.

---

## CORRECTIONS — two, both to things I wrote myself

**1. The plan that scheduled this work declared the GLM `shuffled_null` member randomized. It is not.**
I inferred it from the name. `fit_composition` counts bases and normalizes, and the script's own header
already called it *"the FIT-SIDE reading"* of a shuffled model — the definition was a few lines from the
name I read. Consequence, and it is not cosmetic: **no member of the GLM panel is randomized**, so the
concentration half of this check cannot run on that panel at all, and the repo-wide measurable set is
**one member** (`locus_label_shuffled` on the regulatory arm), **not the two the plan assumed**.

**2. My first in-probe augment-only guard was vacuous, and I found that by trying to break it rather
than by reading it.** It compared the scorer's verdicts before and after computing the disclosure.
Injecting a mutation of `baselines.UNREACHABLE_MEMBERS` did not trip it, because the case runner
re-initializes that per case and masks it. Injecting a truncation of the shared `bar` did not trip it
either, because the cases carry their own explicit panels and the verdicts are insensitive to it. **A
check that cannot fail is the first member of the exact family this work is about**, so it was
replaced, not documented: the shipped form compares the shared *state* directly, fires on any mutation
whether or not that mutation moves a verdict, and both injections trip it.

---

## The gap

A panel member is a number the primary must beat. Three guards already existed for neighbouring
failures and **none of them could see this one**:

| Guard | Question it answers |
|---|---|
| `panel_is_complete` | is every declared member PRESENT? |
| `panel_reachability` | is a present member INERT? |
| the scorer's `REFUSED_PRIMARY_IS_ITS_OWN_BASELINE` | is the primary A MEMBER of its own panel? |

Completeness, reachability and membership are each orthogonal to **direction**. A member can be present,
reachable, distinct from the primary — and still point the wrong way. That is what
`locus_label_shuffled` does: it shuffles the *grouping* vector while the primary residualizes *both*
variables by locus mean, so under a random grouping every locus mean collapses toward the global mean,
the residualization approaches the identity, and the member's conditioned statistic converges on the
primary's **pooled** figure instead of on zero.

## What was built

`dna_decode/eval/panel_direction.py` — panel-neutral, pure, and named for the question rather than for
either panel so neither becomes the owner of a shared contract. It imports from no panel, and a
source-level AST test asserts that, because the one real cycle risk is the contract learning its
consumers' member names. It reports **two independent questions separately** rather than averaging them
into one number:

1. **Concentration** (orientation-free, a distance question) — which reference do the redraws sit on?
   Distances are in units of the distribution's **own spread**, because "concentrates on" is only
   meaningful in units of its own width. This drives the verdict.
2. **Side** (orientation-dependent) — a null must sit on the worse-than-primary side. Corroborating
   evidence, its own field, never folded into the verdict.

It refuses rather than guesses. Too few redraws, or a declaration saying the member is not
randomized, each return their own verdict, and
**a refusal ships no statistic** — a refusal
carrying numbers reads as a measurement.

An **unknown orientation raises** rather than returning a verdict, and that asymmetry is deliberate: a
thin sample or a deterministic member is a fact about the DATA, which the caller should record and move
past, whereas an unrecognised orientation is a fact about the CALL, which the caller should fix.

**What it deliberately does not ask:** whether the member *exceeds* the primary. A member legitimately
above the primary only means the primary failed. Conflating those two would make every honest failure
look like a broken panel.

### Why the orientation parameter is not ceremony — measured, not argued

Two live panels **disagree**. The regulatory bar treats a higher association as better; the GLM mandated
panel treats a lower cross-entropy as better. A guard written for one convention silently inverts on the
other. The test that pins this feeds **identical draws against an identical primary** through the
classifier twice, changing only the convention, and asserts the side verdict inverts — and making
`worse_side_of` ignore its orientation argument fails it.

## Measurements

The member and its paired control were scored **through the same function with the same references**.
One function, opposite answers, is the whole claim; two code paths would not have tested it.

| | centre | sds from zero | sds from pooled | verdict | on the worse side? |
|---|---|---|---|---|---|
| `locus_label_shuffled` (the bar's member) | 0.296786 | **378.45** | **1.3095** | `INVERTED_CONCENTRATES_ON_FORBIDDEN` | no — sits *above* |
| predictor-permuted-within-true-loci (correct shape) | 0.001970 | **0.4153** | **61.93** | `ORIENTED` | yes |

The sd-distance columns are the classifier's own output, now stamped in the artifact under
`direction_verdict`. **They are not reproducible from the `distribution.sd` the same artifact reports**
(0.000786 and 0.004792): `summarise` computes a *sample* sd and the classifier a *population* sd, so
deriving the columns by hand from the table gives 377.50 and 1.3062 instead. The discrepancy is the ddof
convention and nothing else — the ratio that drives the verdict is 289 either way — but the
verdict-bearing figures are the classifier's, so those are the ones quoted.

Substrate: 51,620 rows / 1,251 loci / 500 kb grouping / floor 30 / K562. Pooled 0.295759, conditioned
on the true grouping 0.288383, so the conditioning cost is 0.007376 — and the member sits **0.001027
above pooled**, about a seventh of that cost away from the figure the bar itself labels inflated.

**The tolerance is not what decides this.** The verdict is unchanged as `near_sd` sweeps 1.0 → 50.0,
because the two references sit **378.45 vs 1.3095** spreads away — a factor of 289. I could not have
tuned the parameter to this answer, and a test pins the sweep.

The side check fires independently and in opposite directions for the two: under higher-is-better a null
must sit *below* the primary, the correct-shape control does, and the bar's member sits *above* it.

**The re-run proves the measured half is deterministic.** Re-running the probe with the classifier wired
in changed exactly one field of the committed artifact — `schema`, v1 → v2 — and added 33, every one of
them under `direction_verdict`. All thirteen previously committed figures re-derived bit-identically, so
the verdict rests on the same numbers that were already in the record.

## The family this completes

Four members, each fix hardening the layer in front of the next:

1. **Vacuous PASS** — an empty comparison set (2026-11-29). Fixed by hardening **completeness**.
2. **Vacuous FAIL** — the primary listed among its own baselines (2026-12-02). A **membership** problem
   completeness could not reach.
3. **Absence reported where a measurement exists** — the regime map's only cross-organism row
   unreachable from its own entry point (2026-12-05). A **reachability** problem.
4. **An inverted control** — a member anti-correlated with the primary. A **direction** problem.

## Honest limits

- **The measured arm is one member.** Only `locus_label_shuffled` is seeded; everything else in both
  panels is a deterministic fit whose direction is a **declaration about its definition**, not a
  measurement. The classifier says so explicitly rather than reporting a concentration verdict it has no
  draws for.
- **One substrate, one cell type, one grouping.** The mechanism argument is general; the numbers are not.
- **It is a disclosure.** It changes no verdict today. What demonstrates that is the report diff below
  plus a guard inside the probe that compares the shared state before and after computing it — **not** a
  test asserting the scorer's verdicts are unchanged. That test was written first and deleted: the
  verdicts are insensitive to every mutation that could matter here, so it could not fail.
- **The GLM panel is annotated but unmeasurable.** Its `shuffled_null` records a variant that was not
  run because it needs torch; *that* variant would be randomized, and the declaration is in place for
  when it runs.
- **Augment-only was proved by diff, not asserted** — 31 fields added to the airtightness report, every
  one under the new key, nothing removed, nothing changed, case verdicts and the wrongly-positive count
  identical. The sibling **satisfiability** probe was diffed too and is **completely untouched** (0 added,
  0 removed, 0 changed), which is the right answer: the disclosure lives only in the airtightness probe.
