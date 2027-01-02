# The regulatory arm's first number says its conditioning is nearly inert

<!-- doc-status: active -->
<!-- recheck-after: 2027-01-13 -->
record: regulatory-arm-first-score-2026-11-30
artifact: `wiki/regulatory_arm_first_score_2026-11-30.json`
rebuild: `uv run python scripts/regulatory_arm_first_score.py --out wiki/regulatory_arm_first_score_2026-11-30.json --reuse-panel-cache` (seconds, from the committed panel cache)

## RECHECK 2026-12-30 -- THE TITLE CLAIM STANDS, THE HEADLINE MECHANISM IS SUPERSEDED

Due 2026-12-14 and run 16 days late, because this document's header was BARE front-matter the
overdue detector could not read (fixed 2026-12-29, commit 556c4389).

**The panel table below lists five members. The LIVE panel has TWO:** `PANEL_MEMBERS =
('gc_content', 'kmer_ridge')`. `locus_label_shuffled`, `mean_profile` and `tissue_label_shuffled`
are all in `RETIRED_PANEL_MEMBERS` as of 2026-12-06 -- six days AFTER this was written -- and **this
document records that retirement zero times.**

**Only ONE of the three retirements is outcome-determinative, and it is the one carrying the
headline.** `mean_profile` was already `UNSCORABLE_ZERO_VARIANCE_PREDICTOR` here and
`tissue_label_shuffled` already `ABSENT_NO_SUBSTRATE`, so removing either changes no number. But
`locus_label_shuffled` was the table's **highest scored member at 0.29757**, and the section below
concludes from exactly that figure that the best baseline "sits below" the null and so routes to
`NO_CONDITIONED_SIGNAL`. **With it retired, the highest scored member of the live panel is
`kmer_ridge` at 0.28838 -- which IS the best baseline -- so that comparison no longer exists.**

**The retirement is corroborated by this document's own artifact.** In
`wiki/regulatory_arm_first_score_2026-11-30.json`, `locus_label_shuffled`'s pooled value is
**bit-identical** to `kmer_ridge`'s (both 0.2957587329344478) -- which is precisely the recorded
reason it was retired: it permutes the GROUPING and leaves the predictor alone, so its conditioned
figure converges on the pooled statistic and `primary_decision` was comparing a CONDITIONED primary
against an effectively POOLED threshold. The evidence that it was the wrong KIND of quantity was
sitting in this file's own sidecar from the day it was written.

**What the arm returns NOW is a different blocker, measured 2026-12-29:**
`scripts/regulatory_arm_grade_from_cache.py` returns `REFUSED_PRIMARY_IS_ITS_OWN_BASELINE` -- the
designated primary `kmer_ridge` is itself a panel member it would have to exceed. That is a PRODUCER
defect (supply a learned primary), not a bar defect, and it needs no threshold edit.

**WHAT STANDS, and it is this document's title.** The substantive result is independent of the
retired member: de-confounding moves `kmer_ridge` from pooled 0.2957587329344478 to within-locus
0.2883829383056572, a change of **-0.0074**, re-derived from the artifact today. The conditioning is
nearly inert at this grouping, and the "do not over-read the ordering" caution below was right --
more right than it knew, since the 0.0092 gap it warned about has since been deleted outright.

Everything below is the 2026-11-30 text, unedited.

## THE DECISION THIS CHANGES — the parked amendment is NECESSARY BUT NOT SUFFICIENT

**SETTLED 2026-12-01 — the parked decision is now HELD under option C: `wiki/regulatory_arm_c_decision_2026-12-01.md`.**

The arm has never scored anything. It now has numbers, and they move the parked decision rather
than discharging it. **Fixing the panel would not produce a signal verdict on this substrate.**

`regulatory_arm_score._check_primary_decision` requires the primary to **exceed every scored panel
member** (`observed > abs(value)`, line 287). The measured panel:

| member | status | within-locus | pooled |
|---|---|---|---|
| `gc_content` | SCORED | 0.1771 | 0.2013 |
| `kmer_ridge` | SCORED | **0.2884** | 0.2958 |
| `mean_profile` | UNSCORABLE_ZERO_VARIANCE_PREDICTOR | — | 0.1969 |
| `locus_label_shuffled` | SCORED | **0.2976** | 0.2958 |
| `tissue_label_shuffled` | ABSENT_NO_SUBSTRATE | — | — |

The best baseline (0.2884) sits **below** the locus-label-shuffled null (0.2976). So a model scoring
like the k-mer baseline routes to `NO_CONDITIONED_SIGNAL`, not to a signal verdict — and that is a
property of the SUBSTRATE AND GROUPING, not of the panel amendment.

**Do not over-read the ordering.** The two numbers differ by 0.0092 and neither carries a confidence
interval, so "below" is a point comparison on a knife edge, not a robust defeat. The finding is not
that the baseline loses; it is that **the two are indistinguishable**, which is the next section.

## WHY: the de-confounding does almost nothing at the grouping the floor forces

This is the substantive result and it is a statement about the bar, not about any model.

The bar's whole purpose is to cancel the locus main effect: residualize both variables by locus mean
and ask what the predictor explains inside a locus. On this substrate, at this grouping, there is
almost nothing to cancel. Two independent views agree:

* **Direct:** de-confounding moves the best baseline from pooled **0.2958** to within-locus
  **0.2884** — a change of **−0.0074**.
* **By destroying the grouping:** the locus-label-shuffled null keeps the value vector and the
  predictions and randomizes only the locus labels. Its within-locus statistic is **0.2976** against
  its own pooled **0.2958**, a change of **+0.0018**. If the grouping carried real structure,
  shuffling it away would have moved the number substantially. It did not.

So `within_locus` here is, to within about one part in thirty, the POOLED statistic — which the bar
itself labels *"reported as inflated"* and forbids as a headline.

**And the floor is what forces it.** The locus size was selected by a rule fixed before any score:
the finest bin in the ladder (50 kb / 100 kb / 500 kb / 1 Mb) at which more than half the substrate
sits in loci clearing the bar's 30-row floor. Measured coverage: 50 kb **0.0000**, 100 kb **0.0018**,
500 kb **0.5250**, 1 Mb **0.8348**. A 100 kb grouping — fine enough for the locus mean to mean
something local — puts **5 loci** and 0.2% of the substrate above the floor. **The bar's 30-row floor
and its de-confounding purpose are in direct tension on this substrate: you can satisfy one or the
other, not both.**

## WHAT IS SOLID, and it is not nothing

* **The association is real.** The 200-draw permutation null, which shuffles WITHIN each locus and
  so tests the association rather than the grouping, gives mean **0.0027** and maximum absolute
  **0.0156**. The observed **0.2884** exceeds the null's maximum over 200 draws by roughly 18×.
* **Composition beats GC content by a clear margin**: `kmer_ridge` 0.2884 against `gc_content`
  0.1771. That gap is an order of magnitude larger than any of the deltas above, so it is the one
  comparison here that is not knife-edge.
* **The substrate is real and heterogeneous:** 51,620 elements with measured K562 activity across
  1,251 loci, rows per locus min 30 / median 39 / max 133, five held-out whole-chromosome folds over
  23 chromosomes (10,364 / 10,144 / 10,521 / 10,304 / 10,287).

## The bar's mechanical verdict, unchanged

`INDETERMINATE_PANEL_INCOMPLETE`. `panel_complete` is the first check and two of five members carry
no figure: `mean_profile` is vacuous by construction and `tissue_label_shuffled` has no tissue
column to permute in a one-cell design. That is reported, not worked around.

## Honest limits

* **No learned model was scored.** These are the bar's own GC and k-mer panel members. The run bounds
  the BASELINE level; it is not a model result and no model primary exists.
* **One cell type, so no tissue dimension.** The arm's tissue-specificity question is untouched by
  this run.
* **No confidence intervals** on any within-locus figure. The permutation null bounds whether the
  association is real; it says nothing about whether one panel member beats another.
* **A 500 kb locus removes a regional baseline**, roughly compartment scale, not an element's own
  local context.
* **lentiMPRA activity is an episomal reporter readout**, not endogenous function.
* Rows in loci below the floor are dropped and counted (51,620 of 98,332 scored). The filter
  semantics is used because the grouping is chosen so loci clear the floor; the deployed metric would
  refuse globally on any thin locus, which is why none is passed to it.

## Provenance

Grouping rule, ladder measurements, fold sizes, per-member records and the full 200-draw null are in
the JSON artifact. The expensive panel is cached beside it with a fingerprint (bin size, row and
locus counts, fold sizes, floor, draw count, cell type); loading REFUSES on mismatch rather than
applying numbers from a different substrate. Frozen five and the acceptance bar byte-unchanged
throughout; bar sha256 `5ea5e8edc40edfec492ac156cc85c1c9c183983e895e0d5d36c6fc1a099a58c2`.
