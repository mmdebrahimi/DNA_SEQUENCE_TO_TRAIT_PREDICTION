# The retrain noise floor at n=5: sd 0.6329, and the requirement fell from 19 to 5-7

**Status: MEASURED.** Five independent training runs at matched duration (6792 steps each), landed
2026-12-24. This settles the noise-floor question the duration contrast was hostage to. It settles
NO contrast by itself.

## The measurement

| | n=3 (earlier today) | **n=5 (now)** |
|---|---|---|
| between-replicate sd | 0.6911 | **0.6329** |
| df (TRAJECTORIES) | 2 | **4** |
| one-sided 95% multiplier | 4.4154 | **2.3724** |
| sd upper bound | 3.0515 | **1.5014** |
| **one-arm N required** | 11 | **5** |
| **two-arm N required** | 19 | **7** |

**Five genuinely independent draws, verified by fingerprint:** `8e5681b83ef2ef52` / `99a41687e2956d55`
/ `4962f65123647230` / `9e26bf003ed0d86e` / `113e7e73b6ca208a`. All five preconditions HOLD — COMPLETE,
6792/6792 steps, reconcile passed; walls 139.84 / 149.19 / 148.05 / 153.66 / 139.83 min.

**The two extra replicates cost 4.9 GPU-h and cut the requirement by 147 GPU-h.** That was the whole
bet of pushing a4/a5 rather than stopping at three, and it paid: the df multiplier falling 4.4154 →
2.3724 does more work than the point estimate moving 0.6911 → 0.6329.

## What each contrast needs now — they are NOT the same shape

**`base_rel` = `contrast(g1 "base", g3 "finetuned")`.** The base arm is **score-only** — its
`arm_base_cds_s11.json` is md5-identical across a1/a2/a3 (`0efef3991fa8172f`) while every
`arm_finetuned` differs — so it carries **no trajectory variance**. That makes the **one-arm** figure
correct, and its variance component is the **measured** level sd. **Requirement: 5 deep trajectories.**

**`duration` = `contrast(g3 "finetuned", g1 "finetuned")`.** Both arms are trained.
- **Unpaired, two-arm N=7:** 7 deep + 7 shallow (5 in hand) = **76.5 GPU-h**.
- **Paired, resuming the five chains:** 5 paired differences = **47.2 GPU-h**. Its component is the
  within-chain **CHANGE sd**, which **remains UNMEASURED** — pairing is expected to reduce variance
  because the chain main effect cancels, but that is expectation, not measurement.

**ONE purchase serves BOTH, and that is the finding.** Each resumed chain yields a deep finetuned score
(feeding `base_rel` at its now-met N=5) **and** pairs against its own shallow score (feeding the duration
difference). **47.2 GPU-h, not 47.2 plus something.**

## What this does NOT settle

- **No contrast is resolved.** This sizes the design. The deep runs have not been bought or run.
- The **change sd is still unmeasured**, so the paired duration figure rests on an expectation. The
  `base_rel` figure does not — it uses the measured level sd.
- **The route is still 15 submissions and 2+ quota weeks** (3 links per chain at the 240-min training
  cut; 47.2 h exceeds a full 30.0 h week). Unchanged by this measurement.
- Buying it is a **USER DECISION**. Nothing was launched.
