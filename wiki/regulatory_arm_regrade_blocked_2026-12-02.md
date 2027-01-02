# The regulatory arm still has no verdict, and the blocker is a producer-schema gap — not a missing measurement

**Date:** 2026-12-02. Read-only investigation; nothing was scored, no artifact was graded, and no
frozen file was touched.

## AMENDED LATER THE SAME DAY — both decisions below are SUPERSEDED, and the real finding is worse

Written after the sections below, which are kept verbatim as the record of how this was reached.

**The measurement was never missing. It was in the file next to the one everybody read.** The panel
cache `wiki/regulatory_arm_first_score_2026-11-30.json.panel-cache.json` persists each member's FULL
`regulatory_association` record, including every field the grader requires — `min_n`,
`n_loci_below_min`, `below_min` and `permutation_null`. The report's own `fig()` helper keeps five
keys and drops the rest. So decision 1 below is moot: `n_loci_below_min` is not mine to define,
because the metric computes it and the cache stored it. No workbook read, no re-run and no compute
was needed; `scripts/regulatory_arm_grade_from_cache.py` grades from the cache.

**Decision 2 below asked whether grading a baseline as the primary is acceptable. It is not, and the
reason is structural rather than a matter of taste.** `_check_primary_decision` requires the observed
statistic to exceed EVERY member of `panel_order`. The producer designates `kmer_ridge` as the primary
(`regulatory_arm_first_score.build_report` sets `primary = members["kmer_ridge"]`) and the bar lists
`kmer_ridge` in `panel_order`. So the comparison set contains the primary against itself —
`0.2884 > 0.2884` — which no dataset can satisfy. **The bar cannot return `REGULATORY_SIGNAL` in this
configuration at all.** Any verdict it returns is a property of the wiring, not of the data.

Run before the guard was added, the bar returned `NO_CONDITIONED_SIGNAL` at `primary_decision`, with
`panel_complete`, `group_floor` and `permutation_null` all genuinely passing. **That verdict is NOT
the arm's verdict** and is not published as one. `regulatory_arm_grade_from_cache.py` now REFUSES
(exit 5, `REFUSED_PRIMARY_IS_ITS_OWN_BASELINE`) rather than emit a number that reads like a result.

This is the MIRROR of the defect the 2026-11-29 fix closed. That one was a vacuous PASS — an empty
comparison set, where "exceeds every member" is trivially true, routing to `REGULATORY_SIGNAL` on a
panel nothing had been scored on. This is a vacuous FAIL. The earlier fix did not reach it because it
hardened the panel's COMPLETENESS, not its MEMBERSHIP.

**One real failure survives the structural one and is worth keeping.** `locus_label_shuffled` at
0.2976 also exceeds the observed 0.2884, so even with the self-comparison removed the check would
still fail — but for a measured reason rather than a forced one. That distinction is the whole point.

**What is now the authority call.** Not the semantics of a count, but what the arm measures. Either
`panel_order` is the mandatory baseline panel and the primary should be a learned predictor that beats
all three, in which case the arm has no primary yet and `primary = members["kmer_ridge"]` is a
stand-in; or the bar should not list its own primary among its baselines, which edits `panel_order`, a
field every other guard pins byte-identical. The first reading looks likelier — all three members are
baselines or controls.

---

## DECISIONS NEEDED (two, and only the first blocks progress)

**1. What does `n_loci_below_min` mean — loci below the floor in the SUBSTRATE, or among the loci
actually SCORED?** This flips a check, so it cannot be settled by inference. The measurement records
`n_rows_dropped_in_thin_loci: 46712` against `n_rows_scored: 51620`, so 47.5% of joined rows were
dropped for sitting in thin loci. Read one way the answer is "many loci were below the floor"; read
the other it is zero, because every locus that survived filtering has at least 30 rows
(`rows_per_locus.min: 30`, which matches the bar's `minimum_rows_per_locus: 30` exactly). The grader
refuses rather than guess, and its own comment says why: *"a missing count is the one value that makes
any substrate look clean."* I have deliberately not supplied the value, because supplying it by
inference is the exact move that guard exists to prevent, and it would be doing so to produce the
arm's first positive verdict.

**2. Is grading a BASELINE as the primary acceptable as a plumbing test?** No model predictor has ever
been scored on this arm — the committed artifact scores the baseline panel only. The grader has
therefore never been run end-to-end by anyone. A labelled dry run over `kmer_ridge` would prove the
wiring works, but it would also produce a file that reads like the arm's first verdict, and this repo
has been bitten before by a shared-key artifact silently standing in for a different quantity. Not
done without a decision.

## CORRECTIONS (one, to a belief recorded in the artifact itself)

**The measurement artifact's own stated expectation is now STALE, and in the arm's favour.** Written
2026-11-30, `bar_verdict_expectation` says the mechanical outcome is `INDETERMINATE_PANEL_INCOMPLETE`
because `panel_complete` runs first and two members carry no figure — `mean_profile` is vacuous by
construction and `tissue_label_shuffled` has no tissue column in a one-cell design. That was true
when written. It is no longer: the amendment of 2026-12-01 and the retirement of 2026-12-02 cut
`panel_order` down to exactly `("gc_content", "kmer_ridge", "locus_label_shuffled")`, and the artifact
scores all three as `SCORED`. **So `panel_complete` now PASSES**, and the first check is no longer the
blocker. Anyone reading that expectation field will conclude the arm is still panel-blocked when it is
not.

## FINDINGS

### Why the re-grade refused (exit 4)

Running the grader against the committed measurement and its panel cache returns
`REFUSED: the metric returned status 'None' and the bar names no outcome for it`. The cause is a
schema mismatch, not a data problem. The grader reads a top-level `status`, `within_locus`,
`permutation_null`, `n_cell_types`, `n_loci_below_min`, `below_min` and `min_n`. The artifact is
schema `regulatory-arm-first-score-v1` and carries none of those names at top level; `within_locus`
and `status` exist only per panel member. Four of the required fields —
**`min_n`, `n_loci_below_min`, `below_min`, `n_cell_types` — are absent anywhere in the file**, not
merely renamed. The information for two of them exists under other names (`substrate.rows_per_locus.min`
is 30; the substrate is one cell type, K562), which is why this is closable in code; the other two are
the subject of decision 1 above.

This is the same gap commit `e2e4bdeb` named ("the amended bar had no producer for its new required
field"). It is **code-closable, not external**: no new data, no compute and no paid resource is
needed — what is missing is a producer that emits the grader's schema, or an adapter, plus the one
semantic decision.

### The shuffled-locus control scores HIGHER than the real-locus predictor

Independent of the schema gap, and measurable right now from committed numbers:

| panel member | within-locus | pooled |
|---|---|---|
| `gc_content` | 0.1771 | 0.2013 |
| `kmer_ridge` | **0.2884** | 0.29576 |
| `locus_label_shuffled` | **0.2976** | 0.29576 |

`locus_label_shuffled_null` shuffles locus labels while preserving the value vector, and its pooled
figure is *identical* to `kmer_ridge`'s to five decimals — which is expected, since permuting group
labels cannot change a pooled correlation, and which confirms both are computed from the same
prediction vector. So the comparison is clean: the same predictions, residualized against the TRUE
locus structure, score **0.2884**, and against a RANDOM grouping score **0.2976**.

Residualizing by real loci therefore yields no more association than residualizing by fake ones. The
association that survives is not locus-conditioned, which is `NO_CONDITIONED_SIGNAL` in the bar's own
vocabulary. **Two nulls in this artifact disagree**: the permutation null reports observed 0.2884
against a null maximum of 0.0156 over 200 draws and flags `exceeds_null_max_abs: true`, while the
locus-label shuffle says the conditioning is doing nothing. They are different nulls answering
different questions, and the bar's `check_order` runs `permutation_null` before `primary_decision`
precisely so the second cannot be read without the first.

**What this does NOT establish.** It is a statement about `kmer_ridge`, a baseline. It says nothing
about a model predictor, because none has been scored. But it does mean a predictor arriving later
could clear the permutation null and still grade `NO_CONDITIONED_SIGNAL` — so the shuffled control is
worth understanding BEFORE a predictor run, not after.

## Honest limits

- Read-only throughout: no scoring, no artifact graded, no frozen file touched, the prospective lock
  untouched.
- The grader's 33 guard tests were run first and all pass, including the verdict-set completeness
  assertion, so the refusal is the guarded path working rather than a broken scorer.
- `str(result.get("status"))` renders an ABSENT field as the string `'None'`, making a missing status
  indistinguishable in the message from a literal `"None"` value. The refusal is correct either way,
  so this is noted rather than filed as a defect.
- I have not verified that `locus_label_shuffled`'s 0.2976 is stable across seeds; it is a single
  draw at `seed=0`. One draw landing above the real-locus figure is suggestive, not settled, and a
  seed sweep is the cheap next measurement.
