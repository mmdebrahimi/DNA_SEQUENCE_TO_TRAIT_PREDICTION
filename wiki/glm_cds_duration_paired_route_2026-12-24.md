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

---

## CORRECTION (same day, 07:10) — "5 resumes" is wrong on the SUBMISSION count

The table above says **5 resumes x 9.44 h**, which reads as five Kaggle runs. **It is not five runs.**
Found by reading the kernel's budget constant rather than assuming a resume is one session — the same
check that should have been made before writing the table.

**The GPU-hours are unchanged and the 4.1x still holds** (47.2 h vs 194.3 h). What was wrong is the
operational shape:

- `CDS_TRAIN_BUDGET_MIN` defaults to **240 min**, enforced as a training CUT
  (`train_cut_min = TRAIN_BUDGET_MIN ...`, line 1416) — a run stops at the budget and checkpoints.
- At the measured deep rate 0.4171 s/step a 240-min cut covers **34,527 steps**, and the climb from
  6792 to 88287 is **81,495 steps**.
- So a chain needs **3 links at the default budget**, not one.

**The historical chain is the evidence it can be done in fewer, and it disagrees with the arithmetic:**
`l1 6792 -> l2 61198 -> l3 88287` is **two** links (+54,406 then +27,089), and +54,406 exceeds what a
240-min cut allows at 0.4171 s/step. So l2 either ran a faster rate or a raised budget. **Plan on 3;
2 is demonstrated.** Do not quote one without the other.

| | memo said | actual |
|---|---|---|
| GPU-hours (5 chains) | 47.2 h | **47.2 h — unchanged** |
| Kaggle submissions | 5 | **15** (3 links x 5 chains), or 10 if a link can carry l2's span |
| unburned slugs needed | 5 | **15** |
| queue waits + failure surface | 5 | **15** |

**Why this matters beyond bookkeeping:** every submission needs its own never-reused slug, its own
queue wait (measured today at ~26-60 min before a run even starts), and carries its own chance of
failing mid-chain — and a failed middle link strands the two links already paid for on that chain
unless its checkpoint survives. A 5-submission plan and a 15-submission plan are different
undertakings to supervise, and the earlier table would have had a reader prepare for the first.

**What is NOT affected:** the threshold table (0.1954 / 0.4612 / **0.7275** / 0.9773), the finding
that a4/a5 are what make the route viable, the measured 0.6911 level sd, or the seeded-trainer
closure. Those rest on the statistics and the kernel's seeding comment, not on the submission count.

---

## The arms ledger already reasoned this out, three days earlier (read 2026-12-24 08:10)

Checked while a4/a5 ran, to see whether any other arm was cheap enough to advance. Two arms are
`planned` and **both are GPU-gated**, so the plateau is real — but their own records settle three
things this memo had left implicit.

**1. a1-a5 ARE the declared arm's own "cheap partial version", not a new thing.**
`retrain-variance-floor-seeded-replicates` (declared 2026-12-15, `cost_tier large`) describes itself as
*"N independent TRAINING runs at matched duration (not N scoring seeds on one training run)"* and names
the cut we took verbatim: *"The cheap partial version -- re-running only the 6792-step link on fresh
seeds -- is the obvious first cut."* So when the n=5 sd lands, **this arm must be recorded MEASURED with
that sd as its evidence** — R6's whole point is that an arm dies only on its own executed evidence, and
leaving a measured arm `planned` would keep blocking the ceiling criterion for no reason.

**2. The record's "a within-trajectory interval does not generalise" objection is ANSWERED by five
chains, not violated by them.** Its scope correction reads: *"one trajectory is n=1 at the TRAINING
level, so even a tight within-trajectory interval describes THIS run's schedule and cannot support a
claim that duration helps IN GENERAL. That generalisation is what replicates buy. Link 3 resumed link
1's adapter through link 2, so 6792 and 88287 are two checkpoints of ONE trajectory and retrain variance
never entered that CI."* That is a criticism of the **single** l1->l3 chain. The paired route resumes
**five** chains, so it yields five paired differences across five independent trajectories — which is
exactly the thing the record says replicates buy. A reader could otherwise take "within-trajectory
interval" as condemning the paired design; it condemns the n=1 version of it.

**3. The other planned arm is a DIFFERENT QUESTION and this memo does NOT substitute for it.**
`continue-l3-adapter-past-88287-steps` (declared 2026-12-21) asks *"whether the climb ever CROSSES base
rather than landing at parity"* — training DEEPER than 88287, on ONE chain. The paired route trains TO
88287 on FIVE chains. Different questions, and R6 means proposing one never retires the other
(`KILL CONDITION: none. It dies only on its own executed evidence, never because a sibling resolved.`)

**The buy ORDER was already derived, and it agrees with this memo.** That arm's own record says why it is
not bought first: *"it stays inside ONE trajectory, so its answer is uninterpretable at n=1 trajectories
for exactly the reason retrain-variance-floor-seeded-replicates exists -- buying it first would produce
another number that the replicate arm would then have to qualify."* So replicates first, continuation
after — reasoned out on 2026-12-21, independently of today's cost arithmetic, and reaching the same
ordering. That is corroboration, not confirmation by the same route.

---

## Quota arithmetic: the route cannot fit in one quota week (measured 2026-12-24 08:40)

Computed from each landed run's own `wall_minutes`: **a1 139.84 / a2 149.19 / a3 148.05 = 7.28 h**, and
a4+a5 at the landed mean (145.69 min) add **~4.86 h**, so the five replicates cost **~12.14 h of the
30.0 h weekly quota**, leaving **~17.86 h** this week.

**The consequence the memo did not state: 47.2 GPU-h EXCEEDS a full 30.0 h quota week on its own.** So the
paired route spans **at least two quota weeks by arithmetic**, however it is scheduled — and combined with
the 15-submission correction above, it is a multi-week supervised campaign, not a weekend job. "1.6
quota-weeks" was arithmetically right and operationally under-read.

**LIMITS:** Kaggle does not expose the quota balance to the CLI, so this is spend **computed from the runs'
own walls**, not the figure the service holds. a4/a5 are **estimated** at the landed mean, not measured.
Queue time is excluded, correctly — it is not GPU time, but it IS calendar time and today it ran 26-60 min
per submission.

### A vacuous computation this produced first, recorded because it reads like a result

The first version of this calculation walked the JSON guessing key names (`train_wall_min` / `wall_min` /
`elapsed_min`) with a **fallback default of 150 min**. Every guess missed — the real key is top-level
`wall_minutes` — so it summed **0.00 min** across all three runs and then printed a confident
**"~5.0 h spent, ~25.0 h remaining"** built entirely from the default. **Nothing in the output said the
inputs were absent.** The fix is a REFUSAL (`raise SystemExit('REFUSE: no wall_minutes in <path>')`) rather
than a default, because a default converts a missing input into a plausible answer.

**And the near-miss is worse than the miss:** the key scan also matched **`min_cds_len: 300`** on the
substring `min`. Under a different dict ordering that would have been adopted as a duration and reported as
**300 minutes** — the "same name, different quantity" trap already on this project's record (the `0.164`
`frac_gt_1` case, where a corpus-activity FRACTION was quoted as a seconds-per-step RATE).
