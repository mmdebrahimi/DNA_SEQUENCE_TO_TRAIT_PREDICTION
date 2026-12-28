# The proposing arc -- 2026-12-28 (extracted VERBATIM from CLAUDE.md)

Seven arms in one day on the pre-computed ProteinGym substrate
(`D:/dna_decode_cache/proteingym/pg_zeroshot` on server2: 95 per-assay CSVs, ~96 pre-computed scorers
per assay alongside per-variant measured DMS). **Zero model runs, zero GPU hours.**

Extracted because the bullet had grown to 565 words in an orientation doc loaded every session, while
every figure in it is stored in the artifacts it cites. The CLAUDE.md entry is now a pointer here.

Artifacts in run order: `wiki/orthogonality_proposing_design_2026-12-28.json` ->
`orthogonality_proposing_result_` + `_k5_` -> `best_proposer_result_` + `_k1_` ->
`portfolio_vs_depth_result_` -> `headroom_blindspot_result_` -> `fitted_combiner_result_`
(+ `_contiguous_`, `_control_`) -> `rescue_selector_result_` -> `inverse_default_contradiction_`.
Runners: `scripts/{ortho_proposing,best_proposer,portfolio_vs_depth,headroom_blindspot,fitted_combiner,
fitted_combiner_control,fitted_combiner_contiguous,rescue_selector}.py`. Ledger rows 704-712.

---

## The bullet as it stood, verbatim

- **ORTHOGONALITY DOES NOT TRANSFER FROM SCORING TO PROPOSING -- three strategies, three negatives (2026-12-28).** The modality-hybrid finding above is about SCORING and must not be assumed for SELECTION. Measured on 94 ProteinGym assays / 322,085 variants, zero model runs (`pg_zeroshot` on server2 carries per-variant measured DMS plus ~96 pre-computed scorers): (1) the shipped ESM2+GEMME+ProSST rank-AVERAGE does not help proposing (k=5 win rate 0.389), (2) the BEST SINGLE of 95 scorers does not either -- ESM3 led the selection half by +0.090 and that collapsed to +0.0096, CI95 [-0.069, +0.085], on a PROTEIN-level holdout, and (3) a DIVERSE PORTFOLIO at equal assay budget does not either (+0.0026 at n=3, CI95 [-0.030, +0.037]). **The portfolio arm also measured the premise: duplicate top-1 picks across modalities are ~3%, so they propose DIFFERENT variants that are EQUALLY GOOD -- substitutable, not complementary.** Two reusable rails: the metric SATURATES above k=1 (random selection reaches percentile 0.9815 at k=50, within 0.005 of the best oracle), so k=5 was a near-saturated instrument pre-registered from a DEPLOYMENT lesson; and a scorer's benchmark RANK is not a proposing advantage (ESM2-650M reproduces at 48/95 and still wins). `wiki/{orthogonality_proposing,best_proposer,portfolio_vs_depth}_result_2026-12-28.json`. Do NOT propose another combination strategy over these modalities. **BUT DO NOT READ THOSE NEGATIVES AS 'RANKING IS SOLVED' -- the headroom is LARGE** (`wiki/headroom_blindspot_result_2026-12-28.json`): the incumbent captures **0.1621** of achievable gain at k=1 against a **label-peeking** ceiling of 0.7313 (0.4915 v 0.8279 at k=5; 0.6026 v 0.8924 at k=20), and **the FBA shortlist lesson REPRODUCES here** -- the median top-1%% measured variant sits at best rank **44.2 across ALL 95 scorers**, with **59.7%% unreachable at k=20 and 31.3%% even at k=100**. So scorer CHOICE is not the lever and shortlist DEPTH is not either; what the FBA case needed was a motivated POOL. **Correction: the best-proposer memo's 'every one of the 95 beats random' was generalised from a top-10 table -- the WORST of the 95 captures -0.8869 at k=1, i.e. anti-predictive.** **LOCAL LABELS DO REACH THE BLIND SPOT, BUT AS A CONDITIONAL RESCUE, NOT A GENERAL WIN (2026-12-28, `wiki/fitted_combiner_result_2026-12-28.json`).** A ridge over the SAME 95 scorers, FITTED on an assay's own SEEN positions, proposes at UNSEEN ones and its top-5 holds **0.747** variants per assay outside **EVERY** scorer's top-20 (30 of 91) -- the FBA motivated-pool lesson, reached by labels rather than scorer choice or depth. **THE MECHANISM IS MEASURED AND IT BOUNDS THE CLAIM: the gain concentrates where the INCUMBENT IS WEAK** (rho **-0.57** at k=20) -- **BUT THAT IS LABEL-PEEKING AND THERE IS NO DEPLOYABLE GATE (`wiki/rescue_selector_result_2026-12-28.json`):** the observable proxy, incumbent quality on the SEEN half, collapses to rho **-0.07**, and a gated policy does NOT beat simply always-fitting (**-0.006** at k=20, 90 held-out units over 77 proteins). **A post-hoc conditioning variable is not a decision rule.** Cross-regime reproduction of the HIV rule that a modality adds where the incumbent is STARVED, not where it is blind. **DO NOT QUOTE the parity-split +0.0950 -- it OVERSTATES:** under a deployment-realistic CONTIGUOUS split the gain is **+0.069** training on the first half (sign-p 0.013) and **+0.005, CI SPANS ZERO**, on the second -- and that dead direction is exactly where the incumbent is stronger (0.6687 v 0.6277), so the asymmetry is the mechanism, not a mystery. Shuffled-train control lands BELOW random. k=1 is tail-driven and unpowered throughout. The k>=5 saturation rail belongs to the PERCENTILE metric, not to captured fraction (random 0.5748 at k=20).

## SCOPED 2026-12-29 -- the closure is narrower than the bullet above states

The compressed rail in `CLAUDE.md` read **"do NOT propose another combination strategy over these
modalities"**. That is broader than this arc's own evidence and it CONTRADICTS the fitted-combiner rail in
the same bullet. All three strategies measured here -- unweighted rank-average, best-single-of-95, diverse
portfolio -- are **FIXED and consult ZERO labels**. The fitted ridge, which reaches variants outside every
scorer's top-20, consults the target assay's own seen positions. So the discriminator this arc measured is
**FITTED vs FIXED, not combination vs single**, and the prohibition as written would forbid the one arm the
same record reports as working.

**The unmeasured cell, therefore NOT closed:** a combiner **fitted on OTHER proteins' labels and applied to a
held-out protein with ZERO target-assay labels**. Every arm here is either label-free-and-fixed (1-3, 6-7) or
label-fitted-on-the-target (4-5). Nothing has tested label-fitted-but-target-blind, which is the DEPLOYABLE
form -- arm 4 works and has no deployable gate precisely because it needs the target's own labels.

**Why it is not run yet, stated as a property of the search and not of the world:** the substrate
(`D:\dna_decode_cache\proteingym\pg_zeroshot`, 963.3 MB, 95 per-assay CSVs) exists **only on server2** --
checked `data/proteingym`, `data/pg_zeroshot`, `D:/dna_decode_cache/proteingym` and `.ortho_work/pg_zeroshot`
plus a recursive find, which returns only scripts, no data. On 2026-12-29 server2 **answers ping with 0% packet
loss but refuses ssh** (`connect to host 192.168.2.53 port 22: Connection timed out`), so the machine is UP and
the service is not. Do NOT report this as "server2 is offline" -- that sends the owner to press a power button
on a running machine. The laptop cannot substitute: parsing 963 MB across 95 assays is heavy work the standing
compute rule sends off-box regardless of whether the data were local.
