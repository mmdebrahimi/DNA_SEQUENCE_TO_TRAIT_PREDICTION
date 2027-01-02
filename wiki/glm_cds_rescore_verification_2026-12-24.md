# Independent verification: the rescore arm reproduces exactly, and it already instantiates Stage C's third design case

**A verification, not a new analysis.** Recomputed from the committed grid
`wiki/glm_cds_scoreonly_pooled_grid_2026-12-16.json` (92 cells, 2 depths, 46 seeds) through the shipped
grader. No GPU, no training, no quota.

## It reproduces

| quantity | recomputed | recorded in the arms ledger |
|---|---|---|
| paired mean (l3_88287 - l1_6792) | **+4.5072** | +4.5072 |
| sd | **4.4793** | 4.4793 |
| half-width (t.975, df=44 = 2.0154) | **1.3457** | 1.3457 |
| CI95 | **[+3.1615, +5.8530]** | [+3.1615, +5.8530] |

n = **45** fresh seeds (46 minus the pin, seed 11), **37 of 45 positive**. Four of four figures match to
four decimals, so the arm's "re-derived by running the grader rather than copied" claim holds.

## The structural point — this is already Stage C's third case, measured

`glm_cds_retrain_stage_c.py` names three designs and says of the second:

> *one chain resumed to both depths -> the one-sample SHAPE is right, but its component is the
> within-chain CHANGE sd, which Stage B has NOT measured.*

**This arm IS that design, and it HAS measured that component: sd 4.4793 across 45 seeds on one chain.**
Stage C's "not measured" is true of *Stage B*, not of the project. So on the duration contrast:

- **Precision is already adequate** — half-width **1.3457** against the ±3.00 bound with the 1.40
  cushion, i.e. **<= 2.1429. It CLEARS.**
- The interval **excludes zero** and the effect is **positive**: longer training moved the contrast by
  **+4.5 points** on this chain.
- **The sole remaining objection is that it is n=1 at the TRAINING level** — which is exactly why
  `retrain-variance-floor-seeded-replicates` was declared.

## What the replicates now contribute to that objection

The five replicates measured the **adapter (training) variance component at 0.0000** with the seed and
interaction terms removed (two-way split, 5 adapters x 10 seeds). That is the evidence bearing on the
n=1-trajectory objection, and it points toward the objection being small — **but 0.0000 at df=4 is "not
resolvable from zero", NOT proof of zero**, and a component estimated as exactly zero is the signature of
a design that cannot see it rather than of a quantity that is absent.

## Consequence, stated without deciding it

It is possible the duration contrast is **already answerable from committed data** — positive, precise,
sign-consistent on 37 of 45 seeds — with **no new GPU work at all**. Whether that is acceptable turns on
the n=1-trajectory question, which is an **acceptance-bar decision and therefore the user's**. The
literal rule says `INDETERMINATE_UNDERPOWERED`, the amended rule says `CLEARS_THE_STANDARD`, and
**the two still disagree outcome-determinatively** — that disagreement is the decision, and it was
recorded as the arm's result rather than smoothed away.

**Nothing here was launched and no bar was edited.**
