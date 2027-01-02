# The tissue-label-shuffled control and the pinned locus definition are MUTUALLY EXCLUSIVE — measured

<!-- doc-status: active -->
<!-- recheck-after: 2027-01-13 -->
record: tissue-null-infeasible-2026-12-02
authority: delegated user authority, 2026-12-02 (verbatim: "all technical challenges needs to be
decided based on your best judgmenet")
supersedes: the `conditional_panel_members` judgement in
`wiki/regulatory_bar_amendment_2026-12-01.md` — it was WRONG, and this memo retires the member it
made conditional. The amendment was authored 2026-12-01 and this correction 2026-12-02, within one
working session either side of midnight
reproduce: the synthetic probe is self-contained and reads no real substrate; its four measurements
are quoted in full below

## RECHECK 2026-12-30 -- CLAIMS HOLD; ONE ILLUSTRATIVE CITATION WAS LATER REFINED

Due 2026-12-15, run 15 days late (bare front-matter the detector could not read; fixed 556c4389).

**This memo's own contribution is LIVE.** `tissue_label_shuffled` is in `RETIRED_PANEL_MEMBERS`
together with `mean_profile`, exactly as argued here, and the live `panel_order` is
`['gc_content', 'kmer_ridge']`.

**One citation aged, and the refinement is worth stating because it sharpens this memo's own rule.**
The paragraph below argues that a null "only has to perturb something the metric already consumes,
which is what `locus_label_shuffled_null` does with the locus vector". That member was RETIRED on
2026-12-06 as not a correctly-shaped null -- it permutes the GROUPING and leaves the predictor alone,
so its conditioned figure converges on the pooled statistic. **The statement about it is still
factually true; what changed is that perturbing something the metric consumes turns out to be
NECESSARY BUT NOT SUFFICIENT -- the perturbation has to hit the PREDICTOR, not the grouping.**

**That refinement does not touch this memo's measurement, because its measured example already
satisfies the stricter rule.** The +0.9929 -> -0.0098 collapse quoted below is a null that permutes
the *predictor* within a locus, which is the shape that survived 12-06 -- not the grouping-permuting
one that did not. The argument was built on the right example and the weaker wording around it was
the only thing that needed tightening.

Scope unchanged and restated because it bounds everything here: the mechanism is SYNTHETIC
(6 loci x 50 tissues, reading no real substrate), as this memo already says of itself.

Original text below, unedited.

## WHAT THIS CHANGES

**I made the wrong call on item (b) of the 2026-12-01 amendment, and I am reversing half of it.**
`tissue_label_shuffled` was made *conditional* on a 2+ cell-type substrate rather than retired, on
the reasoning that "deleting it would discard a real control permanently to fix a
substrate-specific blockage." That reasoning assumed the control was *available* in the design the
amendment pinned. **It is not.** The control and the locus definition cannot both hold, so the
member is unsatisfiable by construction — the same category as `mean_profile`, which the same
amendment retired for the same kind of reason.

**It also means the bar recorded the wrong blocker.** The amendment said this member was blocked
because `regulatory_association` "takes no tissue argument". That was a **mis-diagnosis, wrong when
written, not merely stale.** A null does not need a tissue argument to reach the statistic — it only
has to perturb something the metric already consumes, which is what `locus_label_shuffled_null`
does with the locus vector. Measured below: a null that permutes the *predictor* within a locus
drives the conditioned statistic from **+0.9929 to −0.0098**, with no change to the metric at all.
The metric was never the obstacle.

## THE FROZEN CONTRACT THIS IS MEASURED AGAINST

Step 2 of the arm's plan contracts the control's *defining behaviour*, and it is quoted verbatim in
the strict xfail at `tests/test_regulatory_baselines_contract.py`:

> the tissue-label-shuffled null must drive the CONDITIONED statistic to approximately 0 while
> leaving the POOLED figure substantially intact — the control's defining behaviour, and a test
> that fails if the shuffle is applied to the wrong axis

That is not a loose description. It is the thing that makes this control a control: destroy the
within-locus pairing, leave the locus main effect standing.

## THE TWO READINGS, AND WHY THEY CANNOT BOTH HOLD

**Reading A — locus = one element, rows = tissues.** The contract's own fixture is built this way
(6 loci × 50 tissues). Here the control WORKS: permuting within a locus permutes tissues, and the
conditioned statistic collapses, **+0.9929 → −0.0098**.

**But the amendment rejected reading A for a measured reason, and the measurement reproduces:** a
sequence-only predictor is constant within an element, so under reading A it returns
**`UNSCORABLE_ZERO_VARIANCE_PREDICTOR`** — the primary is not merely hard to estimate, it is
undefined. A bar cannot ask "does a sequence-to-activity predictor explain within-locus variation"
in a design where every sequence-only predictor is unscorable.

**Reading B — locus = region, rows = elements, one cell type per group.** This is what the
amendment pinned, and it is what makes the primary estimable. Under it, `honest_limits[3]` ("Cell
types are reported separately and are never pooled") means **every locus group holds rows from
exactly one cell type** — so the number of distinct cell-type labels inside any group is 1, and a
within-group permutation of those labels is the identity. There is nothing to shuffle.

## THE ONE ROUTE THAT LOOKED LIKE A WAY OUT, AND WHAT IT MEASURES

The alternative is to permute cell-type labels *across* separately reported per-cell-type scores:
for cell type *k*, pair cell type *π(k)*'s predictions with *k*'s own activity. This needs no metric
change and does not pool anything, so it looked like the fix. **It fails the contract, for two
independent reasons, and both are measured.**

| substrate | candidate | within-locus before → after | pooled before → after | contract |
|---|---|---|---|---|
| cell types correlated (realistic) | tissue-specific | +0.9820 → **+0.7717** | +0.2554 → +0.2132 | **NOT MET** |
| cell types correlated (realistic) | sequence-only | +0.8620 → **+0.8620** | +0.2329 → +0.2329 | **NOT MET** |
| cell types independent (unrealistic) | tissue-specific | +0.9780 → −0.0633 | +0.1628 → +0.0495 | NOT MET (pooled collapses) |

1. **Real cell types are correlated, so the swap is nearly a no-op.** The two synthetic cell types'
   activities correlate at **+0.9888** pooled — the same shape as K562 and HepG2, which share
   sequences and promoter biology. Swapping predictions moves the conditioned statistic from
   +0.9820 to +0.7717, nowhere near the ~0 the contract requires. The control only reaches 0 when
   the cell types are made *independent*, which is not a property any real pair has.
2. **On a sequence-only candidate the swap is EXACTLY the identity.** Such a predictor emits one
   value per element regardless of cell type, so pairing it with another cell type's activity
   returns a bit-identical statistic: **+0.8620 → +0.8620**. The member then *ties*, and a tie
   **loses** under the scorer's strict `>`. So the verdict would be fixed by predictor class rather
   than by evidence — a confident `NO_CONDITIONED_SIGNAL` where the honest reading is "this
   predictor makes no tissue claim at all". **That is the `mean_profile` pathology exactly**: a
   control that cannot discriminate, deciding the outcome.

## THE DECISION

**`tissue_label_shuffled` is RETIRED, not conditional.** It is unsatisfiable under the locus
definition this bar pins, and the alternative definition that would satisfy it makes the bar's own
question unaskable. Retiring it is not a weakening in the sense that matters:

* **It never carried a number to exceed.** On 2026-11-30 it was `ABSENT_NO_SUBSTRATE` with
  `within_locus: null`, so the set of figures a primary must beat is unchanged — again.
* **The gate it provided could never fire.** Under reading B a multi-cell-type substrate is scored
  as repeated single-cell-type runs, since no group may mix cell types. So `n_cell_types >= 2` was
  a substrate-level property gating a per-cell-type measurement — incoherent, which is further
  evidence the conditional form was the wrong call.

**What is LOST is real and must be stated, not buffered:** this bar now has **no tissue control at
all**, and therefore **no verdict it returns — on one cell type or a hundred — carries any
tissue-specificity claim.** The arm's original question was about *tissue-specific* regulatory
activity. This bar does not answer that question and, under the locus definition that makes its
primary estimable, cannot be made to.

## WHAT I DID NOT DO

**I did not build the cross-cell-type null.** It is ~20 lines and it would have passed its own
tests, which is exactly the trap: a control that is inert on the realistic case and
outcome-determining on the degenerate one is worse than no control, because it looks like one.
**I did not redefine the frozen Step-2 contract** so that an achievable control would satisfy it —
changing what a control *means* until it can be met is the shape of bar-shopping, and this arm
exists to catch that. **I scored no candidate.**

## HONEST LIMITS

* **The mechanism is synthetic; the premise it rests on is MEASURED on the real pair.** The
  constructed +0.9888 is not a measurement of K562/HepG2 — but the real figure was already on disk
  and is close enough to carry the argument: `wiki/human_locus_capability_probe_2026-11-26.json`
  reports **cross-tissue HepG2/K562 Spearman 0.8595** over the 7,321 shared elements. So "real cell
  types are strongly correlated, therefore the swap is nearly a no-op" is grounded, not assumed. The
  identity result for a sequence-only candidate is exact arithmetic either way.
* **The pooled half of the contract is fixture-dependent.** Reading A drove the conditioned
  statistic to ~0 but also collapsed pooled (+0.5044 → +0.0240), so it fails my operationalisation
  of "pooled substantially intact" too. That is a property of a fixture whose predictor is the
  tissue component and is uncorrelated with the locus offset, not of the null. The claim that
  survives is about the CONDITIONED half, which is the half the contract makes load-bearing.
* **One pair of readings.** A third design might satisfy both; none is on this host, and the two
  measured here are the two the bar and its plan actually name.

## A SECOND, INDEPENDENT REASON — the only permissible two-cell-type substrate cannot be GROUPED

Found while pruning `NEXT.md`, in a measurement that predates all of this and was already
committed. Even if the control were definable, the substrate is not there:
`wiki/human_locus_capability_probe_2026-11-26.json` reports **7,321 shared K562/HepG2 elements,
exactly 2 observations per shared element, and `n_loci_meeting_min_n: 0`** — not one locus clears
the bar's frozen 30-row floor. Every element is measured in both cell types and nowhere else, so a
locus holding one element holds two rows.

So the tissue axis fails **twice over and for unrelated reasons**: the control is undefined under
the pinned locus reading, and the only cell-type pair that could host it has zero floor-clearing
loci. Either alone is sufficient. That the two are independent is why the retirement is not a
judgement call that a better substrate would reverse.
