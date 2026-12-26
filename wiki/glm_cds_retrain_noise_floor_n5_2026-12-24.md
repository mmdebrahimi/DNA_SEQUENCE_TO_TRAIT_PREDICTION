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

---

# CORRECTIONS, same day — seven claims above are wrong, and the cost is wrong by ~2x

Found by adversarial review of this memo, every one verified against the artifact before being written here.

## 1. THE COST IS 93-126 GPU-H, NOT 47.2 — the single most decision-relevant error

Two independent mistakes compounded, both inflating the attractiveness of the buy:
- **Wrong rate.** 47.2 h used l3's deep rate **0.4171 s/step**. Measured on *this* kernel the five
  replicates ran at **0.520 / 0.602 / 0.856 / 0.836 / 0.542** (mean 0.6712) — the l3 rate is
  **1.25x-2.05x faster than anything measured here**.
- **Omitted overhead.** Each submission carries **~70 min** of non-training wall (model load, scoring,
  setup) — measured as wall minus steps x rate: 81.0 / 81.0 / 51.2 / 59.0 / 78.5 min. A multi-link
  chain pays it per link.

| link budget | rate | links/chain | h/chain | **5 chains** | submissions | quota-weeks |
|---|---|---|---|---|---|---|
| 240 min | mean 0.671 | 4 | 19.9 | **99.3 h** | 20 | 3.3 |
| 240 min | worst 0.856 | 5 | 25.2 | **126.1 h** | 25 | 4.2 |
| 395 min | mean 0.671 | 3 | 18.7 | **93.5 h** | 15 | 3.1 |
| 395 min | worst 0.856 | 3 | 22.9 | **114.4 h** | 15 | 3.1 |

**Quote 93-126 GPU-h over 3-4 quota weeks. Do not quote 47.2.** The unpaired 76.5 h figure above is
wrong for the same two reasons and is likewise withdrawn.

## 2. "The resume path has never been driven locally" is FALSE

An absence claim, and refuted by the repo. `scripts/kaggle/drive_cds_chain_local.py` exists, is
COMMITTED, and its docstring states exactly this purpose; `verify_auto_resume_mount.py` stages a
nested mount; and `glm_cds_cond_link{1,2,3}_kernel.py` + the smoke pair were emitted and ran. I was
about to build dry-run resume support for a path that already has a dedicated local driver.

## 3. "CDS_LINK_TARGET_STEPS is env-settable, so a deeper resume is expressible" is BACKWARDS for Kaggle

`dryrun_kernel.build_env`'s own docstring records that the **kernel-push API has no env field**, so
`os.environ.get(..., default)` can only ever return its default remotely. Resume is expressed by
**BAKING the literal into an emitted kernel** — which is precisely why link1/link2/link3 are separate
files. Env is the LOCAL-override seam only.

Consequence: **the 240-minute cut is the REPLICATE kernel's default, not a fixed constraint.** The real
links bake `210 / 395 / 333`. Links-per-chain is a property of the emitter, bounded by the Kaggle
session cap — which is itself unresolved (verified only: 30.0 h weekly, longest completed 8.57 h).

## 4. THE NOISE FLOOR IS CONTESTED — 0.6329 vs a measured 3.55 pairwise spread

`glm_cds_arm_b_record_2026-12-15.json` reports arm_A **4.44** and link1 **7.9893**, "both_at_steps:
6792", `spread_points: 3.5493`, and calls them *"two runs of an IDENTICAL configuration"*. Under
sd 0.6329 a 3.55 gap is **4.0 sd of a difference, p ~ 7.3e-05**. A spread that size is ordinary only
at **sd ~ 2.51**. The two cannot both describe the same quantity.

**Economical reconciliation, measured not assumed: they are NOT the same code.**
`glm_cds_cond_kernel.py` md5 `01785969eb8a` vs `glm_cds_cond_link1_kernel.py` md5 `a6c3e9c60b0c` —
different files (both 1750 lines, which is why the name passed inspection). So that 3.55 includes
code differences, while the five replicates ran ONE kernel under an enforced code-identity gate. That
makes 0.6329 the narrower and correct quantity for *this* question — **and it bounds the arm-B
record's own "identical configuration" wording, which is a claim about a NAME.**

**SUPERSEDED THE SAME DAY -- see `wiki/glm_cds_variance_decomposition_2026-12-24.md`.** The seed-count
alternative named below was the RIGHT one and the code-difference account above is WITHDRAWN. Measured:
within-adapter per-seed sd is **3.2975**, so a 5-seed mean carries ~1.47 and a difference of two such
means 2.09 -- making 3.5493 a **1.70-sigma scoring event**, which needs no code difference to explain.
The two runs differ by **0.1866** on the one seed they share. The floor is NOT ~2.5 and the requirement does NOT invert, but the question is
**NOT CLOSED** -- see that memo's own `## CORRECTION`: the gap is 1.67-1.86 sigma (t=2.21, p~0.09), which
is marginal rather than ordinary, and the code-difference account is **not excluded** after all. What the decomposition opens instead is whether
FIVE deep chains are the right buy at all, since trajectory variance is the smaller term.

Original text, kept because the alternative it named is the one that won: *The two figures may also
differ by seed count (the chain scored 5 seeds; these replicates average 10).*

## 5. `base_rel` DOES rest on an assumption after all

Section above says it "does not rest on expectation". It does: the sd is measured **at 6792 steps**
while `base_rel` scores the finetuned arm **at 88,287**. The one-arm figure is right about *which*
component applies; it still assumes that component is **depth-invariant**, which nothing has measured.

## 6. a4 and a5 are NOT in git

`/data/*` is gitignored (`.gitignore:4`) and the `git add` ran with stderr suppressed, so the refusal
was invisible. The five replicate JSONs live only at
`C:\Users\Laptop Portable\pythonprojects\dna_decode\data\retrain_replicates\a{1..5}\`. The sd sidecar
and this memo ARE committed. Same class as the cohort labels this project already lost once.

## 7. The requirement drop presupposes an UNANSWERED authority question

Whether the sd upper bound may be **re-estimated as replicates accrue** rather than held at the frozen
n=3 value is an open user decision. Both pairs, so neither reading is hidden:

| | one-arm N | two-arm N |
|---|---|---|
| **frozen n=3 bound** (sd_upper 3.0515) | **11** | **19** |
| **re-estimated at n=5** (sd_upper 1.5014) | **5** | **7** |

"The requirement fell 19 -> 7" is true only under re-estimation.
