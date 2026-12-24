# The retrain noise floor is MEASURED: sd 0.6911 over 3 independent trajectories

**Status: a MEASUREMENT of the instrument, not a result about duration.** Nothing here says whether
training longer closes the gap to base. It says how much two identical training runs differ, which is
the floor any depth contrast has to clear.

## DECISION NEEDED (the only thing blocked on the user)

The design is statistically reachable. **The binding constraint has moved from statistics to quota.**

| design | N needed | cost | weeks of the 30.0 h weekly quota |
|---|---|---|---|
| UNPAIRED, independent chains per depth | **19** | 233.2 h | **7.8** |
| PAIRED, resume the 3 existing chains | **unsized** | 28.3 h | **0.9** |

The unpaired route is the one whose variance component was measured here, and at ~7.8 weeks of full
quota it is not affordable. The paired route costs about a week but **cannot be sized**, because its
variance component -- the sd of the within-chain CHANGE -- has never been measured.

**The cheapest informative move does double duty: resume the three existing chains to the deeper
target (28.3 h). That measures the within-chain change sd AND yields the first deep-depth
observations.** It is still a buy: 28.3 h is 94% of one week's quota.

## CORRECTION -- two, both mine, both in the same direction

**1. I predicted UNREACHABLE all night and the answer is REACHABLE.** The prediction came from Stage
C's self-check, which sizes the sole prior sd estimate of **2.5082** and correctly returns
UNREACHABLE. But 2.5082 is the pair-sd of `arm_A 4.4421` and `link1 7.9893` -- **two different ARMS**,
not two replicates of one arm. It therefore conflates between-arm differences with retrain noise and
over-states the floor by **3.63x** (2.5082 / 0.6911). It is the WRONG VARIANCE COMPONENT, which is
exactly the failure the user's own ratified rule names: *"name which variance component the power
estimate uses, and confirm it is the same one the contrast varies."* I carried the figure forward for
hours while knowing its two inputs were arm labels.

**2. "REACHABLE at N = 11" sized ONE ARM'S MEAN, not the contrast.** `half_width()` is
`t(N-1)/sqrt(N) * sd_upper` -- a one-sample shape. An unpaired two-arm contrast carries the floor on
both arms, so its se is `sd*sqrt(2/N)`: half-width x1.4142, and the first clearing rung is **19, not
11**. The script's closing sentence had always said a contrast carries both arms; the headline did
not, and a prose disclaimer under an unqualified verdict did not travel -- it failed on its own author
one tick after he wrote it. Fixed in PRESENTATION only (`render()`); `size()`, `half_width()`,
`sd_upper_multiplier()`, `CUSHION`, `CAP` and `EQUIV_POINTS` are byte-unchanged and the self-check
still reproduces every frozen number. Pinned by
`test_stage_c_headline_NAMES_the_arm_count_and_prints_the_two_arm_contrast`, proven non-vacuous
against the pre-patch body.

## What was measured

Three independent Kaggle training runs, identical configuration, `6792` of `6792` steps each,
reconcile passed, every precondition held, opened ONLY through the value-blind reader
(`scripts/kaggle/retrain_preconditions.py`).

| replicate | status | wall (min) | steps | trainable_digest |
|---|---|---|---|---|
| a1 | COMPLETE | 139.84 | 6792/6792 | `8e5681b83ef2ef52` |
| a2 | COMPLETE | 149.19 | 6792/6792 | `99a41687e2956d55` |
| a3 | COMPLETE | 148.05 | 6792/6792 | `4962f65123647230` |

**All three digests differ**, which is what independent OS-entropy seeding must produce; two identical
adapters would mean the replicates are not independent draws, and Stage B refuses on that
automatically. Wall times span 9.35 min (6.7%).

**sd = 0.6911001075655343**, n = 3, **df = 2 (TRAJECTORIES, not scoring seeds)** -- the 10 scoring
seeds per replicate buy precision on each trajectory's mean, never a degree of freedom on the
between-trajectory spread. Sidecar: `wiki/glm_cds_retrain_sd_2026-12-24.json`, full precision, carrying
the sd / n / df and NOT the per-replicate means, which are the values the blind window protects.

## Honest limits

- **df = 2 is the weakest part.** The sizing therefore runs against the one-sided 95% UPPER bound
  (x4.4154 -> sd_upper 3.0515), not the point estimate, so small-sample uncertainty is already paid
  for. It is still an sd from three numbers.
- **Margin is thin at the first clearing rung.** One-arm N=11 clears by 1.045x beyond the built-in
  1.40x cushion; two-arm N=19 clears by 1.030x and sits one rung under the cap of 20. This session
  rejected an n=23 design on a 1.02x cushion -- consistency says prefer a rung with visible headroom
  over the first that clears.
- **This is the shallow depth only.** All three replicates sit at 6792 steps. Nothing here measures
  how noise behaves at 88287 steps, and a longer chain is not assumed to be equally noisy.
- **Cost inputs are measured, not assumed:** deep rate 0.4171 s/step from l3's own 188.30 min / 27089
  step window; shallow wall 145.69 min mean over the three replicates above.

## Reproduce

```
uv run python scripts/glm_cds_retrain_stage_b.py \
  --replicate data/retrain_replicates/a1 \
  --replicate data/retrain_replicates/a2 \
  --replicate data/retrain_replicates/a3 \
  --emit wiki/glm_cds_retrain_sd_2026-12-24.json
uv run python scripts/glm_cds_retrain_stage_c.py --from-stage-b wiki/glm_cds_retrain_sd_2026-12-24.json
```
