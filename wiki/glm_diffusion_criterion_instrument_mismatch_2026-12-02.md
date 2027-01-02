# SUPERSEDED HEADLINE: the density win is SCOPED, not general -- real on the 18-lineage mixture, absent against a lineage-matched null. Samples still fail by a large margin. FIVE of my own claims from this day are retracted, the fifth being an over-claim inside the fourth.

Measured 2026-12-02, corrected the same day after review. Artifacts:
`wiki/glm_diffusion_learned_anything_2026-12-02.json` (schema v2, supersedes the v1 written hours
earlier at the same path) · `wiki/glm_kmer_divergence_2026-12-02.json`.
Scripts: `scripts/glm_diffusion_learned_anything.py` · `scripts/glm_kmer_divergence_probe.py`.

## CORRECTION TO THE CORRECTION BELOW -- read this before the block it corrects

Artifacts: `wiki/glm_density_mixture_claim_reading_rule_2026-12-02.json` (reading rule, frozen before
any value was read) + `wiki/glm_density_mixture_claim_checks_2026-12-02.json` (results).

**5. The word "loses" is RETRACTED for three of the four negative cells. They are statistical TIES.**

The block below leans on the middle row and says the model "loses" on E. coli. An exact two-sided
binomial sign test on the stored per-cell win counts says otherwise:

| cell | delta | windows better | p | verdict |
|---|---|---|---|---|
| `in_distribution` left_only | +0.0467 | 85/120 | <0.0001 | **WINS** |
| `in_distribution` bidirectional | +0.0564 | 87/120 | <0.0001 | **WINS** |
| `ecoli_heldout` left_only | -0.0097 | 22/55 | 0.177 | **TIE** |
| `ecoli_heldout` bidirectional | -0.0019 | 27/55 | 1.000 | **TIE** |
| `orthology_free` left_only | -0.0191 | 48/120 | 0.035 | LOSES (marginal) |
| `orthology_free` bidirectional | -0.0038 | 60/120 | 1.000 | **TIE** |

So the supportable statement is weaker and more precise than the one below: the model **clearly beats
the pooled chain on the mixture** and **does not beat a lineage-matched chain on E. coli**. It does
not lose to one. I applied a weaker standard to my own result than this project applies elsewhere --
it declined to quote a +0.0122 encoder gain whose paired interval included zero, and three of these
four cells are in exactly that position.

**The MECHANISM claim is a LEADING HYPOTHESIS, not a finding -- and the confound was one I wrote down
and then walked past.** Before running the reconcile I recorded that composition and null choice
co-vary by design of the matched-null rule. I then wrote the block below as though the third eval row
had settled it. What that row settled was seen-versus-unseen. Those are different confounds.

What the free check DOES add, on identical windows with composition held exactly constant: the delta
sign flips by **null choice alone in 4 of 4 cells** -- positive against `markov_pooled`, negative
against `markov_ecoli`, in both E. coli sets and both arms. The consistency is the evidence. Each
individual flip is small (+0.0048 to +0.0205) and would itself be a tie, so this is consistent
direction across four cells, not four significant results. One lineage carries the whole
single-lineage side; E. coli is the only lineage with its own fitted chain.

**The discriminating test has not run.** Grading the 120 in-distribution windows against a chain fit
on each window's OWN lineage needs a model rerun. Until it lands: the scoped negative stands, the
mechanism does not.

**What survives from the block below, unchanged:** the headline retraction (the checkpoint is not the
better density model in general -- a win confined to one eval set against one handicapped null is not
a general claim), the scoping of +0.0467, the finding that the sign does not track seen-versus-unseen,
and the sample-side failure.

---

## AMENDED LATER THE SAME DAY — the headline above is withdrawn, and the fourth retraction is the big one

Artifact: `wiki/glm_density_eval_set_reconcile_2026-12-02.json`.
Script: `scripts/glm_density_eval_set_reconcile.py`.

**4. "The checkpoint is the better density model" is withdrawn. The win is a MIXTURE EFFECT.**

One scorer, eval set the only free variable, 120 windows x 30 positions per set, each set graded
against the null that models IT, and both chains fit on the train split only so no null had seen the
windows it grades:

| eval set | composition | seen by the model? | delta vs matched null | windows better |
|---|---|---|---|---|
| `in_distribution` | 18 lineages, GC 0.24-0.72 | held out | **+0.0467** | 85/120 |
| `ecoli_heldout` | E. coli only (draft) | held out of the **SAME corpus** | **-0.0097** | 22/55 |
| `orthology_free` | E. coli only (MG1655) | absent from the corpus | **-0.0191** | 48/120 |

The third row reproduces the committed figure exactly, and the reconcile gate reproduced the
committed grid's model side to four decimals before any new cell was reported.

**The middle row is what settles it, and it is the row nobody had.** `ecoli_heldout` comes out of the
same corpus the model trained on, so on a seen-versus-unseen axis it belongs with the top row. The
model loses on it anyway. [SUPERSEDED: it TIES -- 22/55, p=0.177; see correction 5 above] So the sign does **not** track whether the model saw the data — it tracks
**what the data is**. The model wins on the eighteen-lineage mixture and [SUPERSEDED: does not BEAT, rather than loses to, a lineage-matched null on] E. coli alone,
whether or not that E. coli came from its own corpus.

**Why, and it is in the committed scorer's own notes.** `scripts/glm_beyond_kmer.py` records that the
pooled chain barely beats uniform *"because the corpus spans 18 lineages at GC 0.24-0.72 and pooling
flattens the conditionals."* A model conditioned on local context can infer which lineage it is in
and adapt; one pooled Markov chain cannot. So the positive in-distribution number is substantially
the model beating a null **handicapped by heterogeneity**, not evidence that it learned promoter
grammar. Against a null matched to a single lineage, it loses. [SUPERSEDED: it fails to beat one; three of four negative cells are ties -- see correction 5 above]

**This explains the number at the top of this memo.** The 1.3134 bound against a best Markov order of
1.3367 was measured against chains fit on the whole heterogeneous corpus, so the same mixture effect
inflated it. The margin is real arithmetic about those two models; what it is NOT is evidence of
learned sequence structure. "Do NOT read the in-distribution margin as promoter learning" is the
durable lesson, and it is the third time today a number has turned out to be a property of the
comparison rather than of the model.

**A fifth retraction, smaller.** Earlier today I observed that the bidirectional arm looked worse
than left-only on the committed six-window geometry (+0.0095 against +0.0192) and suggested the
single-position mask sits at a corruption level the model rarely saw in training. At 3,600
predictions that reverses on every eval set -- bidirectional beats left-only throughout (+0.0564,
-0.0019, -0.0038 against +0.0467, -0.0097, -0.0191). The information argument holds and my
explanation was built on a 48-prediction artifact.

**What SURVIVES unchanged.** The sample-side failure. The checkpoint sits at 0.49 of the distance from
natural to uniform-random on 4-mer frequencies while an order-3 chain sits at 0.00. Nothing above
touches that, and it remains the arm's largest measured problem.

---

## CORRECTIONS — three claims I committed in `02dcfe36` and am withdrawing

**1. The density margin was overstated roughly 2.3x, and against the wrong comparator.**
I reported the model's *best single t-rung* CE (1.3002) against an *order-3* chain (1.3545) for a
margin of 0.054 nats and "2.7x the structure". Both halves were wrong. The best rung is not
like-for-like: at a low masking fraction the network sees ~95% of both flanks while the chain sees
three left bases, so that rung flatters the network. The like-for-like quantity is the **per-token NLL
upper bound** `E_t[c(t)]`, which for the absorbing/masked process is what the model's own objective
bounds — and the comparator should be the **best** Markov order, not an arbitrary one.

| quantity | nats per base |
|---|---|
| uniform floor, ln 4 | 1.3863 |
| **diffusion per-token NLL upper bound** `E_t[c(t)]` | **1.3134** |
| best Markov order (**7**; 16,384 contexts) | 1.3367 |
| order 3, the comparator I used | 1.3545 |
| order 8 — worse than 7, the overfitting turn | 1.3402 |

**Corrected margin: 0.0233 nats against the best chain.** Structure captured above the uniform
floor is 0.0729 for the model against 0.0496 for the best chain — **1.47x, not 2.7x.** The win is
real and it is small. The model's figure is an upper *bound*, so the margin is a floor, which is the
one direction that favours the finding.

**2. The "plateau" does not exist as a measurable thing, and I told it to the user as fact.**
I claimed `eval_loss` moving 2.7994 to 2.7754 over the last 4,250 of 6,000 steps was a
capacity/schedule plateau. The trainer's eval (`scripts/glm_train_diffusion.py:205-210`) scores **one
batch of <=256 windows with one random `t` per window**, and the `1/t` weights are heavy-tailed, so
that is a high-variance estimate of a ratio. Replicated across **40 seeds on the identical windows in
eval mode: mean 2.6138, sd 0.1068, range 2.3994-2.8932.** The late movement in the history is
**0.0198 = 0.19 sd of its own estimator**. That history can support **neither "plateaued" nor "still
improving"**. Consequently **"train to a larger budget" is an UNTESTED lever here, not a retired
one** — my earlier "this retires UNDERTRAINED" was wrong twice over, since beating a Markov chain on
density says nothing about whether more training helps.

**3. I called this a user-facing acceptance-bar fork. It is not, and I had already been told so by
the code.** `ask_gate` classified "decide what the ceiling criterion means" as `mine`; I overrode it
toward the user. The override was wrong: the criterion names a **generator**, so the sample reading
is the answer and the density number is a **diagnostic** that localises where the generator is fine.
Nothing here needs the user to adjudicate. Related over-claim, also withdrawn: I wrote that the metric
"cannot say YES". Mode `both` demonstrably retains headroom — natural-vs-natural ceiling 0.5864,
chain 0.6679, samples 0.905+ — and sitting at ~2x the noise floor on a statistic natural sequence
*has* is a genuine generator failure, correctly reported by the instrument.

**What survives unchanged:** the checkpoint is **not a broken run** — it is the better density model
on held-out windows, and the reconcile gap that worried me (recomputed 2.6371 against committed
2.7754) is the estimator's own noise, the committed value sitting **1.51 sd** from its mean.
Self-consistency holds to 0.013: `2 x 1.3134 = 2.6269` against the replicated mean 2.6138, which
independently confirms that the weighted loss is ~2x the unweighted bound.

## Where the gap actually is: samples, not weights

The 4-mer comparison, with **both** anchors — the chain gives the lower one (an order-3 chain's
conditional exactly determines the 4-mer distribution, so it matches natural *by construction*) and
uniform random the upper one:

| generator | 4-mer L1 vs natural | multiple of noise floor | fraction of the way natural -> random |
|---|---|---|---|
| natural vs natural (floor, n=120, 20 subsamples) | 0.1008 median (0.1322 max) | 1.00x | 0% |
| **order-3 Markov** | **0.1007** | **1.00x** | **0%** |
| diffusion, 256 steps (best) | 0.1973 | 1.96x | **49%** |
| diffusion, 1024 steps | 0.1993 | 1.98x | 50% |
| diffusion, 64 steps | 0.2372 | 2.35x | 70% |
| uniform random (ceiling) | 0.2989 | 2.96x | 100% |

So the model knows slightly more than the chain about conditional structure while its **samples' 4-mer
marginals sit about halfway between natural sequence and random noise**, and the chain's sit exactly
on natural. That is the shape of ancestral sampling compounding small conditional errors into biased
marginals: density evaluation conditions on real sequence, the sampler conditions on its own output.

**Falsification attempt, survived:** the 4-mer divergence and the distinguishability rank the four
step counts **identically** (256 < 1024 < 512 < 64; 1 in 24 by chance). **Still short of evidence** —
the distinguishability spread across those rungs is itself inside that metric's unmeasured resolution
(`wiki/glm_diffusion_step_sweep_resolution_2026-12-02.md`). **Step count is not the lever**: 1.96x at
256 against 1.98x at 1024.

**What the step sweep does NOT support.** At 150 positions, any step count at or above 150 already
unmasks at most ~1 position per step, so samples at 256/512/1024 steps come from the model's own
joint and the sweep cannot separate "sampler" from "weights". Two unswept knobs discriminate and
neither has been tried: **`temperature`** in `sample()`, and **infill from real sequence** masked at a
chosen `t` (which localises where samples leave the natural manifold).

## The better optimisation target, derived rather than asserted

**4-mer L1 divergence as a multiple of the natural-vs-natural noise floor.** It has a principled
destination (1.00x), the chain *demonstrates* that destination is reachable, uniform random bounds the
other end so any value reads as a fraction, the model is at a clear 1.96x, it is pure counting with no
discriminator and no GPU, and it is the deployed discriminator's own primary feature. Contrast corpus
GC, where passing is near-uninformative because E. coli sits at ~50% GC and uniform random is
therefore near-optimal by coincidence of the organism.

## Honest limits

- **One checkpoint, one corpus, one architecture.** Nothing here is a claim about masked diffusion as
  a family, and a training failure or success here would not be one either.
- **The density win is 0.0233 nats.** DNA is close to incompressible at this scale; this is a small
  margin above a high floor, and it is a *bound*, not an exact likelihood.
- **Better density model does not mean better generator** — on this checkpoint the two disagree, which
  is the finding rather than a problem to reconcile away.
- **Leakage was checked, not assumed:** of 1,278 held-out windows, **0** are byte-identical to a
  training window and **12 (0.94%)** share an aligned 50 bp block; the corpus manifest had already
  dropped 426 duplicates and withheld 1,389 windows for the falsifier. Too small to move 1.3134.
- **The comparators see different information** — the chain is scored with true left context and
  cannot use right context at all, so the two are not scored on identical evidence at any single rung.
- **The causal step is untested.** Nothing shows that *fixing* the 4-mer drift would lower
  distinguishability; only that the two move together across four rungs.
