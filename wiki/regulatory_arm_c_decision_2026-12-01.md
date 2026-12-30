# The regulatory arm HOLDS at INDETERMINATE_PANEL_INCOMPLETE — option C, with the trigger written down

<!-- doc-status: superseded -->
<!-- recheck-after: 2026-12-15 -->
record: regulatory-arm-c-decision-2026-12-01
superseded-by: `wiki/regulatory_bar_amendment_2026-12-01.md` (same day) — the amendment this
memo deferred was authored and ratified within the hour, so every statement below that nothing
was amended and that the bar is byte-unchanged was TRUE AS WRITTEN and is FALSE NOW. Kept as
the record of the hold and of the reasoning that set its trigger.
decided-by: user, 2026-12-01 (verbatim: "lets go with C")
evidence: `wiki/regulatory_locus_confound_curve_2026-12-01.md` (the fixed-bin curve) ·
`wiki/regulatory_domain_grouping_2026-12-01.json` (contact domains) ·
`wiki/encode_tiled_confound_2026-12-01.json` (the one independent assay) ·
`wiki/regulatory_arm_first_score_2026-11-30.md` (the measured panel) ·
`wiki/regulatory_bar_satisfiability_2026-11-29.json` (reachable outcomes) ·
`wiki/regulatory_activity_acceptance_bar.json` (READ ONLY — byte-unchanged, sha256
`5ea5e8edc40edfec492ac156cc85c1c9c183983e895e0d5d36c6fc1a099a58c2`)

## THE RESIDUAL AUTHORITY CALL — DISCHARGED 2026-12-01, the same day

**AMENDED AND RATIFIED: `wiki/regulatory_bar_amendment_2026-12-01.md`.** The trigger below was an AUTHORISATION event rather than a measurement, and the authorisation arrived within the hour (verbatim: "Author and ratify the three-item amendment. but use your best judgement."). So the hold recorded here lasted one message, and the arm is no longer held: the bar is gradable, with 3 of 3 panel members scorable and 0 unreachable outcomes (`wiki/regulatory_bar_satisfiability_2026-12-01.json`). **Still true, and the thing to carry forward: no model has been scored.** The rest of this memo is kept verbatim as the record of the hold and of the reasoning that set the trigger.

**Author and ratify the three-item amendment, or decline it.** Nothing else in this arm is blocked.
Items (a) and (b) below are already drafted in `NEXT.md`'s DEFERRED SPEC block and are not restated
here; item (c) is named there but **not** drafted.
Under C it is *deferred*, not abandoned, and the trigger below says exactly what must happen first.

## THE DECISION

**Option C.** The arm does NOT terminate. It holds at `INDETERMINATE_PANEL_INCOMPLETE` — the bar's
own first-match outcome under `check_order`, not a new state invented for the hold — and the
three-item amendment is deferred to a separate authorisation.

## THE TRIGGER — and C's literal wording could not be used

C's framing was to amend only once a predictor plausibly clears the threshold (paraphrased from the
option as I put it, not quoted). **That ordering is not available, and the bar's own freeze clause is
the reason.** `frozen_before` is `any human
regulatory-activity model score`, and it is still literally true only because no such score exists
(re-verified 2026-11-30: every caller of `regulatory_association` is a test or a probe). Evaluating
*"a predictor plausibly clears 0.2976"* requires scoring a predictor. An amendment authored after
that score would postdate its own freeze and would be bar-shopping in precisely the shape
`scripts/regulatory_arm_first_score.py` already names in its docstring — choosing the rule after
seeing what the rule would admit. So the trigger is an **authorisation event, not a measurement**:

> **The arm re-opens when, and only when, a three-item amendment is authored and ratified BEFORE any
> candidate model is scored against this bar** — (a) define `locus`, (b) settle `mean_profile` and
> `tissue_label_shuffled`, (c) resolve the `honest_limits[3]` pooling contradiction. **No predictor
> result re-opens it.** Until then the arm's status is `INDETERMINATE_PANEL_INCOMPLETE`.

Two rails on that amendment, both measured rather than argued:

* **`mean_profile` is unscorable BY CONSTRUCTION, on any substrate.** The primary residualizes both
  variables by locus mean, which is exactly the quantity that baseline tests, so its within-locus
  residual variance is identically zero. `panel_complete` is the FIRST check and requires all five
  members to carry a figure. No substrate satisfies it without the amendment — which is why (a) and
  (b) are one decision and not two.
* **If the amendment redefines `locus`, the 0.2976 threshold must be RECOMPUTED under the new
  definition before any predictor is graded.** 0.2976 (`locus_label_shuffled`) is constant across
  *models* at the pre-declared 500 kb grouping; it is not constant across a change to the grouping
  that governs it. The scorer requires the primary to exceed every scored panel member
  (`observed > abs(value)`), so this figure is the binding one.

## HOW THE HOLD ENDS — C is a hold, not an indefinite park

The hold is not self-perpetuating. None of these endings is automatic, and terminating the arm stays
your call:

1. **You decline the amendment.** The arm then terminates at `INDETERMINATE_PANEL_INCOMPLETE` and
   the bar-design finding publishes as it stands.
2. **You ratify the amendment and a predictor is then scored.** The arm leaves the hold either way,
   and the verdict is the bar's OWN graded outcome under `check_order` — `REGULATORY_SIGNAL` or
   `NO_CONDITIONED_SIGNAL` against the recomputed threshold. A predictor that fails is a scored
   negative, **not** a close at `INDETERMINATE_PANEL_INCOMPLETE`.
3. **Review date 2027-03-01.** If no amendment has been authored by then the question returns to
   you rather than resolving itself — a guard against silent dormancy, not a deadline, and yours to
   move.

## CORRECTION — the ~2% headline was over-scoped on two surfaces, and both are now fixed

`wiki/regulatory_grouping_acquisition_2026-12-01.md` and main-ledger Action Log row 692 both read
*"the THIRD independent route to ~2 pct."* They are not three independent routes. Corrected in the
memo in place (plus a new CORRECTIONS item 4) and in the ledger by row 693, which cites 692. The
curve memo never made the claim. No other surface carries it: a repo-wide grep for
`independent route` / `THIRD independent` over `wiki/*.json` and `scripts/` returns only unrelated
finetune/Kaggle per-epoch-rate rows and one meropenem script.

## THE SCOPED RESTATEMENT — what the ~2% figure actually supports

The locus confound **available to cancel** is **1.3%–2.9% of activity variance (η²) across a
500-fold range of locus sizes**, measured on:

* **ONE cohort under TWO groupings** — 98,332 K562 lentiMPRA elements, as fixed-width bins across 8
  rungs (+0.0294 at 10 kb falling to +0.0132 at 5 Mb) and as ENCODE Arrowhead contact domains across
  9 files (+0.0206 to +0.0259, 0 of 9 beating their floor-corrected shifted null);
* **plus ONE independent assay** — ENCODE tiled H3K27ac, region excess **0.021432** against a null
  mean of 6.4e-05, **ratio 1.03** to lentiMPRA at the matched 100 kb scale. It scored **no predictor
  and had no sequence on this host**, so it bounds substrate STRUCTURE only.

Three further scope limits, each load-bearing:

* **Every figure is η²; the bar's statistic is Spearman.** They corroborate, they do not combine. On
  the bar's own scale the single measured de-confounding effect is **−0.0074** (best baseline, pooled
  0.2958 → within-locus 0.2884), with the locus-label-shuffled counterpart moving **+0.0018** — a
  third look at the same lentiMPRA cohort, not independent corroboration.
* **Every figure is an excess over a size-matched null, and the null is the result.** At 10 kb raw η²
  is 0.7033 against a null of 0.6739: **96% of the headline number is design inflation**, because η²
  rises mechanically with group count and reaches exactly 1.0 on pure noise at one element per group.
* **None of it addresses the arm's actual question** — whether any predictor explains *within-locus*
  variation. All three routes measure the confound available to cancel.

## WHAT THE ENCODE TILED SUBSTRATE DOES NOT DO

It does not make the bar satisfiable, for two independent and verified reasons: `mean_profile` is
unscorable on any substrate (above); and its 30 tracks are **30 distinct tissues, each from a
distinct donor** (`scripts/kaggle/encode_h3k27ac_signal_probe.py::TRACK_ROWS`), so grouping by a
100 kb region pools cell types — which `honest_limits_fixed_in_advance[3]` forbids outright ("Cell
types are reported separately and are never pooled") — while tissue is 1:1 confounded with donor.
Do not read its 1.03 ratio as evidence that a predictor would pass.

## WHAT IS DECOUPLED FROM ALL OF THIS

**Publishing the bar-design finding does not depend on A versus C** and is not gated by the
amendment. The finding stands on its own: a pre-registered bar put 0.9 of its forecast mass on
outcomes its own `check_order` cannot reach (`forecast` 0.5 / 0.4 / 0.1 against reachable outcomes
`INDETERMINATE_PANEL_INCOMPLETE` and `INDETERMINATE_GROUP_FLOOR`), because two of five required
panel members were unscorable by construction and nobody checked reachability before freezing. The
bar's own vocabulary carries the second half of it: `CONFOUND_AND_FLOOR_COMPATIBLE` is, in the curve
memo's words, "mechanically correct and substantively misleading — the vocabulary I froze asked
whether the confound is DETECTABLE when the decision turns on whether it is MATERIAL."

## HONEST LIMITS OF THIS RECORD

* **Nothing was scored and nothing was amended today.** The bar is byte-unchanged and was read only.
* **The 2027-03-01 review date is asserted, not derived.** It guards against silent dormancy; it is
  not a measured horizon. It was first written as 2026-03-01, a date already nine months past, which
  by its own clause would have expired the hold on the day it was recorded.
* **The conversion rule's clause 2 is untestable until the trigger's authorisation event occurs**, so
  for now the hold rests on that event alone.
* **One cell type for the two lentiMPRA groupings**, episomal reporter activity rather than
  endogenous function, and no confidence interval on any within-locus Spearman figure.
