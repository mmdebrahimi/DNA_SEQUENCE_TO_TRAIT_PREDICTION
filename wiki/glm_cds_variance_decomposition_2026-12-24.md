> **STATUS: PARTLY RETRACTED WITHIN THE HOUR. Read `## CORRECTION` at the foot FIRST.** The headline
> "scoring-seed, not retrain" is **WRONG**, the "one seed they share" premise is **FALSE** (arm_A and
> link1 share all five), and the floor is **NOT CONTRADICTED** rather than closed. The download-and-
> arithmetic route and the reproduction check stand; four conclusions drawn from them do not.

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

---

# CORRECTION — four conclusions above do not hold

## 1. "The one seed they share" is FALSE, and it was the one favourable seed

**arm_A and link1 were BOTH scored on all five seeds {7, 11, 13, 17, 19}.** Seed 11 is the seed shared
with the *replicates*, not the only seed shared between those two runs. So **3.5493 was ALREADY a
same-seed paired gap**, and any shared seed effect already cancels inside it. The five paired
differences:

| seed | 7 | 11 | 13 | 17 | 19 |
|---|---|---|---|---|---|
| arm_A | 5.335 | 4.825 | 6.444 | 4.916 | 0.690 |
| link1 | 9.205 | 4.639 | 7.557 | 14.081 | 4.463 |
| **diff** | +3.870 | **-0.187** | +1.113 | **+9.166** | +3.774 |

Mean **+3.5472**, sd **3.5912**, se **1.6061**, **t = 2.21 on df=4 (p ~ 0.09)**. **Seed 11 is the ONE
seed of five where they agree.** Building the argument on it was cherry-picking, accidental but real.

## 2. The 1.70-sigma figure used the wrong numerator

It divided by the raw within-adapter sd (3.2975), which assumes independence that conclusion 2 of the
original memo explicitly denies. On identical seeds the shared seed effect cancels, so the correct
numerator is the **interaction** term. Two-way split of the 5x10 table:

| component | sd |
|---|---|
| **adapter (training)** | **0.0000** |
| shared seed effect | 1.6064 |
| interaction / residual | 3.0075 |

Three routes, none of them "ordinary": **1.86 sigma** (interaction), **t = 2.21, p ~ 0.09** (paired),
**1.67 sigma** against Stage C's own `sd_upper` 1.5014. **None excludes the code difference I withdrew.**
And 1.0427 sits INSIDE `sd_upper` 1.5014, so the "below prediction" deficit is **not distinguishable
from sampling at df=4** — it cannot carry the shared-seed story on its own.

## 3. "Scoring-seed, not retrain" MISLABELS the cause — withdrawn

`arm_base_cds_s11.json` is **md5-identical across all five replicates** (`0efef3991fa8172f`), so a fixed
model at a fixed seed scores **deterministically**. Therefore a gap between two runs **on the same
seeds is ADAPTER-induced, i.e. TRAINING-induced.** The arm-B record's `cause: training is UNSEEDED`
**STANDS**, and my "misattributes the cause" is withdrawn.

**What IS new is the SHAPE, not the cause:** the training difference is a **seed-specific interaction
that averages down** (+9.166 on seed 17, -0.187 on seed 11), not a uniform level shift. That is why a
fixed 10-seed mean is tight (0.6329) while single seeds swing by 10+. Useful, and much narrower than
what the memo claimed.

## 4. "Cheap and unblocked: more seeds on a saved adapter" is an ABSENCE CLAIM — it has been RUN

`scoring-seed-power-repair-rescore-saved-adapters` is **already MEASURED at 4.5072**: it re-scored the
saved l1 (6,792) and l3 (88,287) adapters across **46 seeds** (`glm_cds_scoreonly_blockA_grid` 24 +
block B 22), giving n=45 fresh-seed points mean **+4.5072**, sd 4.4793, CI95 **[+3.1615, +5.8530]**,
half-width **1.3457** — literal rule `INDETERMINATE_UNDERPOWERED`, amended rule `CLEARS_THE_STANDARD`,
**the two still disagree outcome-determinatively.** So:

- "one chain, wider seeds" **has already been run**;
- the saved l3 adapter means that design needs **no new deep chain at all**;
- and **the replicate arm was declared precisely because that design is n=1 at the TRAINING level.**

So proposing it is **reversing a recorded decision, not opening a new option** — and it must be put to
the user that way.

## 5. One cell pair worth noting

`-0.7899` appears **exactly twice** in the 50 replicate cells (a3 and a4, both seed 73) — identical to
4 dp from different adapters. Only 2 of 50 and the global minimum is `-0.8393`, so it is not a
widespread floor, but it is a coincidence a variance estimate should not rest on.

## What actually survives

**The adapter-level variance component is 0.0000 and is not resolvable from zero at n=5.** Stage C's
sizing against `sd_upper` is untouched (3.5472 is ~1.67 sigma under that bound). The floor is
**NOT CONTRADICTED** — not closed, not resolved.
