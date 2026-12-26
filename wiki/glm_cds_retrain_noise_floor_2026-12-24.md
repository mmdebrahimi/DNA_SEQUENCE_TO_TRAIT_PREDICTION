# The retrain noise floor at n=3: sd 0.6911 -- and the REACHABLE verdict does NOT survive the earlier n=2 estimate

**Status: a MEASUREMENT of the instrument, not a result about duration.** Nothing here says whether
training longer closes the gap to base.

## DECISION NEEDED

**Do not buy a depth experiment on this sd yet.** The reachability verdict flips between two
statistically COMPATIBLE estimates of the same quantity:

| estimate | n | df | sd | one-sided 95% upper | verdict under the unchanged rule |
|---|---|---|---|---|---|
| earlier pair | 2 | 1 | 2.5082 | 11.0747 | **UNREACHABLE** |
| this arm | 3 | 2 | 0.6911 | 3.0515 | **REACHABLE, one-arm N=11** |

`2.5082 <= 3.0515`, so **the new data do not rule out the old figure.** One more replicate could move
the verdict back. The cheap buy is **more replicates at the shallow depth** (~2.4 h each, already
tooled, no new code) before committing to anything deep.

What a deep experiment would cost, once the sd is trusted:

| contrast | shape | N | cost | weeks of the 30.0 h quota |
|---|---|---|---|---|
| `base_rel` -- trained vs **score-only base** | one-sample (base has NO trajectory variance) | **11** | 131.9 h | 4.4 |
| `duration` -- trained vs trained, independent chains | two-arm, `sd*sqrt(2/N)` | **19** | 233.2 h | 7.8 |
| `duration` -- same chain resumed to both depths | one-sample on the **CHANGE** sd | **unsized** | -- | -- |

## CORRECTIONS -- three, all mine

**1. My first write-up of this run claimed the earlier 2.5082 came from "two different ARMS". THAT IS
FALSE, and I read it off the labels.** `wiki/glm_cds_arm_b_record_2026-12-15.json` carries a key named
`run_to_run_variance_bounds_everything` whose contents say, verbatim, *"two runs of an IDENTICAL
configuration differ by 3.55 points"*, with `both_at_steps: 6792` and `n: 2`. arm_A and link1 are
**replicates at the same depth**, the same quantity this arm re-measured -- not two arms. I asserted a
component mismatch from the names `arm_A` and `link1` **one tick after recording the lesson that a
name is a hypothesis about behaviour, not evidence of it.** Consequences: the claim that 2.5082
"over-states the floor by 3.63x" is **WITHDRAWN** -- the point estimates differ 3.63x, which at df 1
vs df 2 is unremarkable, and the intervals overlap. The claim that it was "the WRONG VARIANCE
COMPONENT" is **WITHDRAWN** -- it is the RIGHT component, measured with one fewer degree of freedom.

What survives, and is worse than what I claimed: **the verdict is not robust.** Two compatible
estimates of one quantity give opposite answers under an unchanged rule.

**The two cannot be pooled into n=5.** The earlier pair was scored on the historical seeds
`[7,11,13,17,19]`; these three on `[37,41,43,47,53,59,61,67,71,73]` with 11 as the reconcile pin.
Stage B deliberately does not import the historical `SEEDS` constant, because *"silently inheriting it
is how the wrong geometry travels"*. Compatible, not combinable.

**2. "REACHABLE at N = 11" sized ONE ARM'S MEAN, not a contrast.** `half_width()` is
`t(N-1)/sqrt(N) * sd_upper`, a one-sample shape. A two-arm contrast carries the floor on both arms, se
`sd*sqrt(2/N)`, half-width x1.4142, first clearing at **N = 19**. The closing sentence always said a
contrast carries both arms; the headline did not, and the disclaimer failed on its own author one tick
after he wrote it. Fixed in **PRESENTATION only** (`render()`): `size()`, `half_width()`,
`sd_upper_multiplier()`, `CUSHION`, `CAP`, `EQUIV_POINTS` are byte-unchanged, the self-check reproduces
4.4154 / 6.2847 / 2.1429 / 0.4680 / 1.0370 and still returns UNREACHABLE on 2.5082. Pinned, proven
non-vacuous against the pre-patch body.

**3. But the one-sample shape is CORRECT for the base contrast, so "N=19" must not be applied blanket.**
Measured, not argued: `arm_base_cds_s11.json` is **byte-identical across a1, a2 and a3** (md5
`0efef3991fa8172f` three times) while all three `arm_finetuned` files differ. The base arm is
score-only -- it carries **zero** training-trajectory variance. So `base_rel = contrast(g1,"base",
g3,"finetuned")` has the floor on **one** arm only, the one-sample shape is right, and **N=11 with the
LEVEL sd is the correct sizing for it**. N=19 applies only where BOTH arms are trained.

## What was measured

Three independent Kaggle runs, identical configuration, `6792` of `6792` steps, reconcile passed,
every precondition held, opened ONLY through the value-blind reader.

| replicate | status | wall (min) | steps | trainable_digest |
|---|---|---|---|---|
| a1 | COMPLETE | 139.84 | 6792/6792 | `8e5681b83ef2ef52` |
| a2 | COMPLETE | 149.19 | 6792/6792 | `99a41687e2956d55` |
| a3 | COMPLETE | 148.05 | 6792/6792 | `4962f65123647230` |

All three digests differ, as unseeded training must produce; two identical adapters would mean the
replicates are not independent draws, and Stage B refuses on that automatically.

**sd = 0.6911001075655343**, n = 3, **df = 2 (TRAJECTORIES)** -- the ten scoring seeds per replicate buy
precision on each trajectory's mean, never a degree of freedom on the between-trajectory spread.
Sidecar `wiki/glm_cds_retrain_sd_2026-12-24.json` carries sd / n / df and NOT the per-replicate means.

## The resume probe is a PROBE, not a route to the answer

Resuming a1/a2/a3 to the deeper target costs 28.3 h (0.9 weeks) and would measure the within-chain
CHANGE sd -- the one component never measured. But it returns that sd at **df = 2 again**, so it takes
the same x4.4154, and the follow-on cost is entirely contingent on what comes back:

| if the change-sd is | N | total cost | weeks | extra chains beyond the 3 |
|---|---|---|---|---|
| 0.35 | 5 | 47.2 h | 1.6 | 2 |
| 0.69 | 11 | 103.9 h | 3.5 | 8 |
| 1.00 | 19 | 179.4 h | 6.0 | 16 |
| >= 1.037 | -- | UNREACHABLE under the cap of 20 | -- | -- |

**Resuming is a valid treatment, and that was already checked, not assumed by me:** the same record's
`schedule_confound_CHECKED_and_absent` field reports constant LR 1e-4, plain `torch.optim.AdamW`, no
scheduler / warmup / LambdaLR, so a resumed chain is not a different treatment from l3.

## Honest limits

- **df = 2 is the weak part, and correction 1 is what that costs.** Sizing already runs against the
  one-sided 95% upper bound, so small-sample uncertainty is priced -- but the VERDICT still flipped.
- **Margins are thin at the first clearing rung.** One-arm N=11 clears by 1.045x beyond the built-in
  1.40x cushion; two-arm N=19 by 1.030x, one rung under the cap. This session rejected an n=23 design
  on a 1.02x cushion; consistency says prefer headroom over the first rung that clears.
- **N=19 uses `t(N-1)`.** A pooled two-sample `t(2N-2)` gives 17. 19 is the conservative choice and the
  qualitative verdict is the same.
- **Shallow depth only.** Nothing here measures noise at 88287 steps.
- **Cost inputs measured:** deep 0.4171 s/step from l3's own 188.30 min / 27089 step window; shallow
  145.69 min mean over the three replicates; one resumed chain 9.44 h, one deep-from-scratch 10.23 h.
- The earlier record's own recommendation, written before any of this: *"Any future attempt needs more
  seeds or a seeded trainer, not more steps."* A **seeded trainer** would collapse this floor at its
  source and is not costed here.

## Reproduce

```
uv run python scripts/glm_cds_retrain_stage_b.py \
  --replicate data/retrain_replicates/a1 \
  --replicate data/retrain_replicates/a2 \
  --replicate data/retrain_replicates/a3 \
  --emit wiki/glm_cds_retrain_sd_2026-12-24.json
uv run python scripts/glm_cds_retrain_stage_c.py --from-stage-b wiki/glm_cds_retrain_sd_2026-12-24.json
```
