# Human activity-oracle hybrid arm -- RESULT, both geometries (2026-12-30)

> **CORRECTIONS, same day, read first:** `wiki/human_oracle_hybrid_RETRACTIONS_2026-12-30.json`.
> The registered 200-nt prediction is **FALSIFIED**, not "split" — paired per fold, HepG2 is UNCHANGED
> (CI spans zero) and K562 is WIDER, and the registration's falsification clause is a disjunction over
> exactly those two states. My separate claim that the bar's outcome set had a hole is **withdrawn**: the
> bar was correctly specified and I misread it. A companion claim that the oracle gains 0.07–0.13 "for
> free" from more training data is **retracted** — that training split is the independence contract
> between judge and generator, and the number is the PRICE of that contract, not an available gain.

Frozen bar: `wiki/human_oracle_hybrid_acceptance_bar.json` (written before any number).
Geometry scope correction: `wiki/human_oracle_hybrid_geometry_scope_2026-12-30.json`.
Prediction scoring: `wiki/human_oracle_hybrid_prediction_scored_2026-12-30.json`.

## The verdicts -- the two cells DISAGREE, and they disagree the same way at both geometries

| cell | geometry | gc | kmer6 (deployed) | conv | hybrid | hybrid-minus-kmer6 | CI95 | folds + | verdict |
|---|---|---|---|---|---|---|---|---|---|
| HepG2 | 200 nt (PRIMARY) | 0.2358 | 0.5924 | 0.4827 | 0.5960 | +0.0032 | [-0.0003,+0.0055] | 6/10 | HYBRID_NEUTRAL |
| K562  | 200 nt (PRIMARY) | 0.2182 | 0.5815 | 0.4982 | 0.5939 | +0.0124 | [+0.0091,+0.0144] | 10/10 | HYBRID_ADDS |
| HepG2 | 230 nt (SECONDARY) | 0.2358 | 0.5994 | 0.4847 | 0.5983 | -0.0002 | [-0.0032,+0.0023] | 4/10 | HYBRID_NEUTRAL |
| K562  | 230 nt (SECONDARY) | 0.2182 | 0.5845 | 0.5067 | 0.5957 | +0.0122 | [+0.0099,+0.0145] | 10/10 | HYBRID_ADDS |

Every number carries its geometry. 200 nt is the design bar's PRIMARY; 230 nt its SECONDARY.

**The 6-mer oracle BEATS the learned encoder decisively in both cells at both geometries** -- the
conv-minus-kmer6 gap runs -0.079 to -0.114. So the DEPLOYED judge is the stronger single arm and the
encoder's whole contribution is what a naive rank-average adds on top: at most +0.0124, in one cell.

**K562's gain is small but it is 10 of 10 folds at BOTH geometries** -- that per-fold unanimity, not the
CI alone, is why it reads as real rather than as noise. HepG2 is a genuine null: 4/10 and 6/10 folds,
CI touching or spanning zero.

## READ THIS BEFORE QUOTING +0.0122 -- it collides with a number this repo FORBIDS quoting as a win

K562's 230 nt delta is **+0.0122**. The bacterial G-A encoder gate's figure is also **+0.0122**, and
`CLAUDE.md` says of it, verbatim: *"median +0.0122 but paired CI includes zero (6/10 seeds) ... Do NOT
quote +0.0122 as a win."*

They are DIFFERENT QUANTITIES AT THE SAME VALUE, with OPPOSITE inferential status:

| | bacterial G-A gate | this arm, K562 |
|---|---|---|
| comparison | conv encoder vs one GC number | rank-average hybrid vs the deployed 6-mer oracle |
| substrate | E. coli PromoterAtlas tiles | human lentiMPRA K562 elements |
| unit | per-seed | per published fold |
| CI | INCLUDES zero | EXCLUDES zero |
| consistency | 6 of 10 seeds | 10 of 10 folds |

This is the same trap that bit the essentiality 0.911 case (a within-organism CV number read as a
cross-organism transfer because the two sat at nearly the same value). Flagged here so the collision is
on the record rather than waiting to be discovered.

## Gates

`failed_gates: []` on both runs. RECONCILE against the committed eukaryotic arm, 230 nt only (the 200 nt
geometry has no incumbent, so it reports `applicable: False / no_incumbent_at_this_geometry` rather than
inventing a comparison):

- HepG2 conv 0.4847 here vs 0.4853 committed, delta **-0.0006** -- essentially exact.
- K562 conv 0.5067 here vs 0.5237 committed, delta **-0.0170** against a tolerance of 0.0200.

**K562 PASSES on 85% of its tolerance and that is reported, not smoothed.** The harness reproduces HepG2
to four decimals and K562 only to two, and the cause is not established. Do not read the K562 numbers as
having the same reproduction standing as the HepG2 ones.

## Composition (fold 1 only -- suggestive, not established)

Conv correlation after adjusting for composition up to all 256 tetranucleotides:

- HepG2 raw 0.4763 -> given k=4 0.2978 (**62.5% retained**)
- K562  raw 0.5078 -> given k=4 0.3839 (**75.6% retained**)

So the encoder carries real non-compositional signal in both, and MORE of it in K562 -- which is also the
only cell where the hybrid adds. Coherent, and n=2 cells at one fold each, so it is a lead, not a finding.

## What these two runs CANNOT answer

**Neither run saved its per-element predictions.** The sidecar patch landed AFTER both were pushed, so the
FITTED-combiner follow-up that the frozen bar itself names as the stronger alternative to a naive
rank-average needs a FRESH run. That question is open but not currently answerable from these artifacts --
do not imply otherwise.
