# The locus confound is ~2% of variance at EVERY scale — so last night's "tension" was not the problem

<!-- doc-status: active -->
<!-- recheck-after: 2027-02-10 -->
record: regulatory-locus-confound-curve-2026-12-01
artifact: `wiki/regulatory_locus_confound_curve_2026-12-01.json`
rebuild: `uv run python scripts/regulatory_locus_confound_curve.py --out wiki/regulatory_locus_confound_curve_2026-12-01.json` (about a minute, no network, no GPU)

## RECHECK DISCHARGED 2026-12-30 -- RE-RAN THE PROBE; THE ARTIFACT REPRODUCES EXACTLY

Due 2026-12-15, run 15 days late (bare front-matter the detector could not read; fixed 556c4389).

**This is the strongest kind of discharge available: the claim was re-MEASURED, not merely re-read.**
The rebuild command in this memo's own header ran to completion today (about a minute, no network, no
GPU, written to a scratch path so the committed artifact was never overwritten). Comparing the two:
**16 keys in each, identical key set, and ZERO fields differing once the `date` field is excluded.**

So both the probe and the substrate under it are unchanged, and the scale conclusion it reports still
holds verbatim -- the scales clearing both the confound-above-null-max and the >50%-substrate
conditions are still 500 kb, 1 Mb and 5 Mb.

**Next interval ~6 weeks rather than the fortnight, for a measured reason:** this probe is cheap,
deterministic and reproduced bit-for-bit, so its decay route is a change in the underlying substrate --
and that substrate was just shown stable. A fortnightly re-read of a figure that re-derives in a
minute on demand is theatre; the date is kept at all because a substrate change is the one thing the
reproduction cannot anticipate.

Original text below, unedited.

## CORRECTION TO MY OWN 2026-11-30 FRAMING — read this first

Last night I wrote that **"the bar's 30-row floor and its de-confounding purpose are in direct
tension on this substrate: you can satisfy one or the other, not both."** That framing implied a
fine grouping would buy a real confound to cancel, and that the floor was what denied it.

**Measured, that is wrong in the way that matters.** Going 50× finer buys **1.6× more** genuine
confound and costs **the entire substrate**:

| locus size | loci | median rows | raw η² | size-matched null | **genuine excess** | substrate above the 30-row floor |
|---|---|---|---|---|---|---|
| 10 kb | 66,259 | 1 | 0.7033 | 0.6739 | **+0.0294** | 0.0% |
| 25 kb | 47,507 | 2 | 0.5098 | 0.4832 | **+0.0266** | 0.0% |
| 50 kb | 32,379 | 2 | 0.3512 | 0.3296 | **+0.0216** | 0.0% |
| 100 kb | 19,874 | 4 | 0.2231 | 0.2023 | **+0.0208** | 0.2% |
| 250 kb | 9,422 | 9 | 0.1155 | 0.0962 | **+0.0193** | 10.3% |
| 500 kb | 5,175 | 16 | 0.0712 | 0.0528 | **+0.0184** | 52.5% |
| 1 Mb | 2,800 | 30 | 0.0459 | 0.0286 | **+0.0173** | 83.5% |
| 5 Mb | 607 | 147 | 0.0193 | 0.0061 | **+0.0132** | 99.3% |

**The genuine confound is between 1.3% and 2.9% of activity variance across a 500-fold range of
locus sizes.** It is small everywhere and barely scale-dependent. The real finding is not a tension
to resolve — it is that **this substrate has almost no locus main effect to cancel at any scale the
bar could use, and the 500 kb choice was never the cause.**

## THE CONTROL IS THE WHOLE RESULT, and without it I would have published a spurious claim

The natural statistic — η², the fraction of activity variance explained by locus means — **rises
mechanically with the number of groups.** At one element per group it is exactly 1.0 on pure noise.

So each rung was scored against a **size-matched shuffled null**: the same group count *and* the
same group-size distribution, with membership randomized, 50 draws.

Look at what that absorbs. At 10 kb the raw η² is **0.7033** and the null is **0.6739** — **96% of
the headline number is design inflation.** Reporting the raw curve would have said *"70% of
lentiMPRA activity variance is explained by locus at 10 kb, falling to 2% at 5 Mb"*, which reads as
a strong scale-dependent confound and is almost entirely an artifact of having 66,259 groups for
98,332 points (median rows per locus: **one**).

## A FLAW IN MY OWN FROZEN VERDICT VOCABULARY — named, not buried

The script prints **`CONFOUND_AND_FLOOR_COMPATIBLE`**, and that label is mechanically correct and
substantively misleading. **Do not quote it as the finding.**

Every rung's observed η² exceeds its null's 50-draw maximum, so my classifier recorded "a real
confound exists at scales compatible with the floor." But with n = 98,332 a +0.018 excess is
trivially detectable — **the vocabulary I froze asked whether the confound is DETECTABLE when the
decision turns on whether it is MATERIAL.** At this sample size almost anything is detectable.

I froze that vocabulary before running the curve, which is the right discipline, and I froze the
*wrong question* — the same failure this project keeps recording in the bar itself. The verdict is
left in the artifact unedited, with this caveat beside it, rather than retro-fitted to agree with me.

## What this corroborates, by a different route

The 2026-11-30 score found that de-confounding moved the best baseline's Spearman by **−0.0074** at
500 kb, and that the locus-label-shuffled null landed **above** it. This curve reaches the same place
with a different statistic on the same data: at 500 kb the genuine confound is **+0.0184 of
variance**. Two independent measures agree that there is almost nothing there to remove — and the
curve adds what the score could not say, namely that **this is not a property of 500 kb.**

## What this does NOT establish

* **~2% is not zero.** Every rung does exceed its null, so a real spatial signal exists; it is
  *small*, and "small" is the claim, not "absent".
* **η² and Spearman are different scales.** Variance-explained and rank-correlation move in the same
  direction here but are not interchangeable, so the two numbers corroborate rather than combine.
* **Fixed-width bins are a crude proxy for a regulatory domain.** A real domain definition — TADs,
  insulator boundaries — could carry structure that an arbitrary bin boundary splits. This is the one
  avenue the curve genuinely leaves open, and it is a data-acquisition question, not a regrouping one.
* **One cell type, one assay.** K562 lentiMPRA is an episomal reporter readout, not endogenous
  function. Nothing here transfers to the ENCODE chromatin substrate, where the row geometry differs.
* **It measures the confound available to cancel, not whether any predictor explains within-locus
  variation** — which remains the arm's actual question.

## Consequence for the parked decision

**SETTLED 2026-12-01 — the decision is now HELD under option C with its re-open trigger written
down: `wiki/regulatory_arm_c_decision_2026-12-01.md`. One option named below is also CLOSED: the ENCODE tiling design cannot
carry the panel, because its 30 tracks are 30 distinct tissues each from a distinct donor, so a
region group pools cell types against `honest_limits[3]` and tissue is 1:1 confounded with donor.**

The amendment (define `locus`, settle the two inert panel members) is still necessary and still
yours. What changed is the *reason to expect it to pay off*: a finer grouping will not restore a
meaningful confound, so the conditioned statistic on this substrate will stay close to the pooled one
whatever `locus` is set to. If the arm's value depends on the conditioning doing real work, the
honest options are a substrate with genuine locus-scale structure (a domain-aware grouping, or the
ENCODE tiling design where rows carry both sequence and tissue variation) rather than another
re-binning of lentiMPRA.

Frozen five and the acceptance bar byte-unchanged; the bar was read for its floor and nothing else.
