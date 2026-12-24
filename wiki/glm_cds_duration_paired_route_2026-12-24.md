# The five replicates are also the PAIRED design's substrate, and that is ~4x cheaper

**Status: a COSTED OPTION with a measured threshold and one named unknown. Not authorized, not run.**
It reframes what a4/a5 are buying; it settles nothing about duration.

## The finding

Each retrain replicate writes a **resumable** trajectory — verified in the real Kaggle output of
`glm-cds-retrain-a1`: `adapter_model.safetensors` + `chain_state.pt`, checkpointed at step 6792. So the
five shallow replicates are not only degrees of freedom on the noise floor; they are **five chains that
can each be resumed to the deep target**, which is the PAIRED design the estimand actually asks for
(`duration = contrast(g3,"finetuned", g1,"finetuned")`).

| route | N | per-chain | total | weeks of the 30.0 h quota |
|---|---|---|---|---|
| UNPAIRED, independent deep chains | 19 | 10.23 h | 194.3 h | 6.5 |
| **PAIRED, resume the 5 replicates** | **5** | **9.44 h** | **47.2 h** | **1.6** |

**4.1x cheaper** — and the deeper point is structural: **in the paired route the measurement and the
experiment are the SAME runs.** The unpaired route pays for a noise probe and then pays again for the
experiment; resuming five chains yields five paired differences, which both *measure* the within-chain
change sd and *are* the duration contrast.

## Why a4/a5 matter MORE than the previous write-up said

The paired design clears the +/-3.00 bound (after the frozen 1.40x cushion and the one-sided 95%
upper bound) only if the within-chain CHANGE sd is below a threshold that moves sharply with N:

| N resumed | df | t | sd-upper multiplier | change-sd must be <= | cost |
|---|---|---|---|---|---|
| 3 | 2 | 4.3027 | 4.4154 | **0.1954** | 28.3 h |
| 4 | 3 | 3.1824 | 2.9200 | 0.4612 | 37.8 h |
| **5** | **4** | **2.7764** | **2.3724** | **0.7275** | **47.2 h** |
| 6 | 5 | 2.5706 | 2.0893 | 0.9773 | 56.6 h |
| 8 | 7 | 2.3646 | 1.7972 | 1.4262 | 75.5 h |

**At n=3 the threshold is 0.1954 — below any plausible value, so resuming three chains would almost
certainly return UNREACHABLE.** At n=5 it is **0.7275**, which sits ABOVE the measured between-trajectory
LEVEL sd of **0.6911**. So the two extra replicates are not a marginal df purchase; they are what makes
the paired route viable at all.

## The named unknown, stated rather than assumed away

**The within-chain CHANGE sd has never been measured.** The comparison above uses the LEVEL sd only as a
reference point. Pairing removes the chain MAIN EFFECT from the contrast, so the change sd is *expected*
at or below the level sd — **expected, not measured**, and that expectation fails if depth interacts
strongly with trajectory. If the change sd comes back above 0.7275, five resumes do not settle it and the
run has still bought the measurement plus five real deep-depth observations.

## Seeding the trainer is NOT the lever — closed by reading the kernel

The 2026-12-15 record recommends *"more seeds or a seeded trainer, not more steps"*, so a seeded trainer
was costed. It is a **deliberate non-choice**, not an oversight. `glm_cds_retrain_replicate_kernel.py`
line 167 states the reason in its own words: `SHUFFLE_SEED` is *"consumed ONLY by a private
random.Random -- never by torch.manual_seed, which would seed the LoRA init as a side effect and silently
convert this unseeded arm into a seeded one."* And the master seed drives SCORING only — corpus shuffle,
generator RNG, the two null RNGs, the discriminator fit/eval split.

More importantly it would not help: **pairing is what the duration contrast needs, and RESUMING already
delivers pairing without a seed.** A seeded trainer would let two from-scratch runs share a trajectory at
two depths, but that costs the full 10.23 h deep chain where a resume costs 9.44 h and reuses the shallow
half already paid for. Seeding buys reproducibility and debuggability; it buys no statistical power here.

## Operational constraints, read from the code not guessed

`resolve_resume_root("AUTO", ...)` walks the Kaggle input mount for `chain_state.pt` **by name, requires
EXACTLY ONE, and requires the adapter beside it**. Two consequences:

1. **One chain per resume kernel** — five separate kernels, each attached to exactly one replicate.
2. **The transport must be `kernel_sources`, not `dataset_sources`.** The same docstring records the
   measured trap: a dataset attached via `dataset_sources` with status `ready` *"did NOT appear at
   /kaggle/input/<slug> at all"*, and `kaggle datasets create` skips subdirectories while `--dir-mode zip`
   FLATTENS them — and this checkpoint is a directory, so a flattening transport yields a mount that looks
   present and breaks `PeftModel.from_pretrained` only once the model is loaded, deep into a paid session.

## What this does NOT say

- It does not authorize anything. 47.2 h is **1.6 weeks of the weekly quota** and is a user buy decision.
- It does not claim five resumes will settle duration — that depends on an unmeasured quantity.
- It does not retire the unpaired route; it prices it at 4.1x and says why.
- The cost inputs are measured, not assumed: deep rate 0.4171 s/step from l3's own 188.30 min / 27089
  step window; the resumed increment is 88287 - 6792 = 81,495 steps.
