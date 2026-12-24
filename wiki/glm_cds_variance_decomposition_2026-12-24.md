# The noise is SCORING-seed, not retrain: the 3.55 "identical-configuration spread" is a 1.7-sigma scoring event

**Resolved by download and arithmetic. No GPU, no training, no quota.** Settles the contested floor
left open by `glm_cds_retrain_noise_floor_n5_2026-12-24.md` §4, and changes what the right buy is.

## Validity first — the extraction reproduces the published numbers

Before any conclusion, the loader was checked against the committed figures on their own 5-seed set
{7, 11, 13, 17, 19}:

| run | this extraction | published |
|---|---|---|
| arm_A (`glm-cds-cond-v1`) | **4.4421** | 4.44 |
| link1 (`glm-cds-chain-l1`) | **7.9893** | 7.9893 |

link1 matches to four decimals. The gap reproduces as **3.5493**, exactly as recorded.

## The decomposition

`arm_A` and `link1` were scored on **five** seeds {7, 11, 13, 17, 19}. The five replicates are scored
on **ten**, {37, 41, 43, 47, 53, 59, 61, 67, 71, 73}, with 11 held out as a pin. **The sets are
disjoint except seed 11** — which all seven runs scored, giving one common basis.

| quantity | value |
|---|---|
| **within-adapter** per-seed sd (one fixed adapter, 10 seeds) | **3.2975** |
| between-replicate sd of 10-seed means (n=5) | **0.6329** |
| predicted if per-seed noise were INDEPENDENT (3.2975 / sqrt10) | **1.0427** |
| arm_A vs link1 on their 5-seed means | 3.5493 |
| **arm_A vs link1 on the COMMON pin seed 11** | **0.1866** |
| the five replicates on pin seed 11 | spread **10.7705**, sd **4.2885** |

Single-seed values swing from **-0.8393 to +17.3610**. Scoring noise dominates everything.

## Two conclusions the arithmetic supports

**1. The 3.55 is ORDINARY SCORING NOISE, not retrain variance.** With a per-seed sd of 3.2975, a
5-seed mean carries noise ~3.2975/sqrt5 = 1.47, and the difference of two such means has sd
1.47*sqrt2 = **2.09**. A gap of 3.5493 is **1.70 sigma** — unremarkable. And the same two runs differ
by **0.1866** on the one seed they share. So
`glm_cds_arm_b_record_2026-12-15.json::run_to_run_variance_bounds_everything` — *"two runs of an
IDENTICAL configuration differ by 3.55 points ... the most economical explanation of
INDETERMINATE_UNDERPOWERED and it bounds every contrast on this criterion"* — **misattributes the
cause.** Its prescription was right (*"needs more seeds or a seeded trainer, not more steps"*); its
diagnosis named the wrong variance component. **This also withdraws the "different code" account in
the corrections memo §4**: the kernels do differ, but no code difference is needed to explain 1.7 sigma.

**2. Trajectory variance is NOT separately resolvable at n=5 — and it is the SMALLER term.** The
between-replicate sd of 10-seed means (**0.6329**) sits *below* the independent-noise prediction
(**1.0427**). It cannot be below it because training is more reproducible than noise allows; it is
below because **seed effects are partly SHARED across adapters and cancel in a fixed-seed-set mean**
(seed 59 scores 7.52-9.05 for every replicate; seed 37 scores 1.89-6.02). So 0.6329 is the right floor
*for a contrast scored on this same fixed 10-seed set*, and retrain-to-retrain variation is small
relative to scoring noise — **small, not proven zero.**

## What this changes about the buy

The corrected cost (93-126 GPU-h over 3-4 quota weeks) assumed **five** deep chains because the floor
was thought to be trajectory variance. If the dominant term is SCORING noise, the cheap lever is
**more scoring seeds on a saved adapter, which needs no training at all** — and the expensive lever
(more chains) buys down the term that is already the smaller one.

**This does NOT make the duration contrast free.** A deep adapter still has to be trained, so at least
one deep chain is unavoidable (~19-25 GPU-h). What it questions is **five** of them. Sizing the chain
count against a trajectory-variance term that is not separately resolvable is sizing against a
quantity this data cannot see.

**Both readings are a user call and nothing was launched.** Named, not assumed: whether one deep chain
scored on a wider seed set is an acceptable substitute for five chains is an acceptance-bar decision,
because it changes what the contrast's denominator means.

## Honest limits

- **Seed 11 is the ONLY common basis** between the old runs and the replicates — n=1 shared seed. The
  0.1866 agreement is a single comparison, and against a single-seed sd of 4.2885 it is *surprisingly*
  close; that is unexplained and is not load-bearing for either conclusion. The 1.70-sigma arithmetic
  stands without it.
- The shared-seed-effect mechanism is a **named hypothesis** consistent with 0.6329 < 1.0427 and with
  the per-seed table; it is not independently tested here.
- All of this is the `finetuned` arm on the `cds` natural set at the codon feature mode, at 6,792
  steps. Nothing here measures behaviour at 88,287 steps.
