# The diffusion arm's criterion is answered YES on density and NO on samples — and the NO comes from an instrument that cannot say YES

Measured 2026-12-02. Two new artifacts:
`wiki/glm_diffusion_learned_anything_2026-12-02.json` · `wiki/glm_kmer_divergence_2026-12-02.json`.
Scripts: `scripts/glm_diffusion_learned_anything.py` · `scripts/glm_kmer_divergence_probe.py`.

## DECISION NEEDED (the only one here, and it is an acceptance-bar call)

The arm's open ceiling criterion reads: **"does the masked-diffusion promoter generator capture
structure an order-3 Markov chain cannot?"** It now has two measured answers that point opposite ways,
and which one the criterion MEANS is an acceptance-bar decision, not a technical one:

- **On held-out conditional likelihood: YES.** The network reaches **1.3002 nats** per base; the
  order-3 chain reaches **1.3545** on the identical held-out sequences (uniform floor
  ln 4 = **1.3863**). The network captures 0.0861 nats of structure against the chain's 0.0318 —
  about **2.7x as much**.
- **On sample distinguishability: NO.** The network sits at **0.905–0.957** (mode `both`) against the
  chain's **0.6679**.

Both were measured against the same corpus and the same split. Nothing here is a tie-break.

## The instrument cannot reward what the criterion asks

`falsifier.kmer_features` keys on **4-mer** frequencies (`KMER_K = 4`). An order-3 chain's conditional
`P(x_i | x_{i-3..i-1})` **exactly determines the 4-mer distribution**, so a chain fitted on real
sequence reproduces natural 4-mer frequencies *by construction*, however little it understands.

Measured, with the control that makes it readable — natural held-out sequence subsampled against
itself 20 times at the same n=120 to derive the noise floor:

| generator | 4-mer L1 vs natural | multiple of the noise floor |
|---|---|---|
| natural vs natural (floor) | 0.1008 median (0.1322 max) | 1.00x by definition |
| **order-3 Markov** | **0.1007** | **1.00x** |
| diffusion, 64 steps | 0.2372 | 2.35x |
| diffusion, 256 steps | 0.1973 | 1.96x |
| diffusion, 512 steps | 0.2010 | 1.99x |
| diffusion, 1024 steps | 0.1993 | 1.98x |

**The chain is statistically indistinguishable from natural on the discriminator's primary feature.**
So on that feature the metric has no headroom in which to reward anything: it rewards matching the one
statistic an order-3 chain matches perfectly, which is by definition *not* structure the chain cannot
capture. This is the same ceiling effect `positional_features` was built for — its own docstring says a
trivial null "very nearly SATURATES a k-mer discriminator … a ceiling effect in the instrument, not a
property of the generator" — and mode `both` only partly relieves it (chain 0.6679 against a
natural-vs-natural ceiling of 0.5864).

## Where the gap actually is: sampling, not weights

The network has the better conditionals **given true context** and drifts to ~2x the noise floor on
4-mer marginals **when sampled** — the signature of ancestral sampling compounding small conditional
errors into biased marginals. Density evaluation conditions on real sequence; the sampler conditions on
its own output, so the former cannot see the latter's error.

**Falsification attempt, survived:** if the 4-mer drift drives distinguishability, the two should rank
the step counts together. They rank all four **identically** (256 < 1024 < 512 < 64; 1 in 24 by
chance). **Caveat that keeps this short of evidence:** the distinguishability spread across those rungs
is itself inside the unmeasured resolution of that metric
(`wiki/glm_diffusion_step_sweep_resolution_2026-12-02.md`), so this is concordance of two rankings one
of which is noisy. Suggestive; not established.

**Step count does not fix it** — 1.96x at 256 steps against 1.98x at 1024. More steps is not the lever.

## What this retires

**"UNDERTRAINED" is contradicted by measurement.** The arm's evidence field reasoned that the model
"misses the GC of its OWN training corpus" and prescribed training to a larger budget. But the
cross-entropy curve rises monotonically with masking fraction (1.3002 at t=0.05 to 1.3728 at t=0.99),
which is exactly the shape of a model *using its context*, and it beats the chain on density. The
plateau in `eval_loss` (2.7994 to 2.7754 over the last 4,250 of 6,000 steps) is a capacity/schedule
plateau, not a broken run.

**The reported `eval_loss` could never have answered this.** `loss_fn` returns a `1/t`-WEIGHTED
cross-entropy, so 2.7754 is not per-token CE and must not be compared to an entropy floor. The
unweighted quantity had to be measured separately; a reconcile gate reproduced the weighted number
first (2.6371 against the committed 2.7754, delta 0.1383 against a 0.15 tolerance — **close to the
limit**, and the committed figure is a single-minibatch estimate while this is the full eval half).

## The better optimisation target, derived rather than asserted

**4-mer L1 divergence as a multiple of the natural-vs-natural noise floor.** It beats the GC target on
every axis that matters: it has a principled destination (1.00x), the chain *demonstrates* that
destination is reachable, the model is at a clear 1.96x, it is pure counting with no discriminator and
no GPU, and it is the deployed discriminator's own primary feature so improving it moves the headline
number directly. Contrast GC, where passing is near-uninformative because E. coli sits at ~50% GC and
uniform random is therefore near-optimal by coincidence of the organism.

## Honest limits

- **One checkpoint, one corpus, one architecture.** Nothing here is a claim about masked diffusion as
  a family.
- **The density advantage is small in absolute terms** — 0.054 nats. DNA is close to incompressible at
  this scale; the 2.7x is a ratio of two small numbers above a high floor.
- **Better density model does not mean better generator.** The two findings are not reconciled into a
  single verdict here precisely because they disagree.
- **The comparators see different information.** The chain is scored with true left context, which
  favours the chain, so it cannot manufacture the network's win.
- **The causal step is untested.** Nothing here shows that *fixing* the 4-mer drift would lower
  distinguishability — only that the two move together across four rungs.
