# Big idea — name a trait, get the genome edits

<!-- mission-shape: greenfield -->

**The north star, in the user's words (2026-10-04):** *name a trait, get the genome edits.* Four steps:
(1) identify the organism — **SHIPPED** as `dna-identify`; (2) work out which sections jointly make a
phenotype; (3) act in bacteria; (4) **climb to animals**.

**Bacteria are the starting substrate, NOT the subject.** The user, verbatim and three times:
*"who told you we are just concentrating on bacteria? I said that is what we should start with if it is
easier"* and *"our live work must include all life forms specially higher life forms like humans."*
Recorded as standing position `substrate-is-not-the-subject`. A substrate chosen because it is EASIER
does not become the domain, and a substrate-derived exclusion is DEFERRED, never "inapplicable".

**The product is the generative engine; the deterministic catalog was a BRIDGE** built only so there was
a number to compare against. A lookup table cannot generate, so a head-to-head AUROC against it ranks
nothing. **Every discriminative zero-shot negative in this repo is evidence about SCORING, not about
GENERATION.**

## Where this mission actually stands (2026-12-14)

**STEP 4 IS NOT UNRUN. It ran on 2026-11-01 and it is the strongest learned result in the arm set.**
The previous revision of this file said step 4 was *"carried by a declared, unrun arm … still `planned`"*
and that an animal gap *"would still be premature"*. **Both statements are false and were false when
written.** The arm `substrate-change-constructed-eukaryotic-or-human-panel-UNRUN` carries status
**`measured`** — its `-UNRUN` suffix is a declaration-time label the ledger itself flags as stale (it is
the ledger KEY, referenced by 21 files including 3 tests, so it is kept; **read `status`, never the
name**).

Human lentiMPRA (Agarwal 2025, Zenodo 10558183, CC-BY-4.0), the authors' own 10 published folds so the
split is leakage-safe BY PUBLICATION, join rate 1.0000:

| cell | n joined | conv median | GC median | gain | 95% CI | verdict |
|---|---|---|---|---|---|---|
| HepG2 | 61,463 | 0.4853 | 0.2362 | **+0.2471** | [+0.2399, +0.2536] | SUBSTRATE_LIMITED |
| K562 | 98,332 | 0.5237 | 0.2200 | **+0.3016** | [+0.2916, +0.3100] | SUBSTRATE_LIMITED |

**Against the BACTERIAL anchor of +0.0122** (conv 0.3234 − GC 0.3112, whose own paired CI *includes
zero*). The human gain is roughly **20–25× the bacterial gain**, all ten folds agree within ±0.02, and
the bar was frozen before the run (`wiki/eukaryotic_arm_acceptance_bar.json`). Decomposed, because a gain
contrast is only substrate-normalised if the baseline means the same thing on both sides and it does
not: **68% of the widening is the encoder scoring higher, 32% is GC scoring lower** — both point the same
way, which is what makes the reading hold.

**THE CONSEQUENCE, and it is the reason this file was rewritten.** This project's headline conclusion —
*a learned encoder barely beats one GC number, +0.0122, CI includes zero* — is a **BACTERIAL** result
that has been read as a statement about learned representations as a class. On human substrate the same
encoder class gains +0.25 to +0.30. **The negative was substrate-scoped and the substrate where it is
false is the one the north star is aiming at.** That is rail R7 (a kill carries the scope its evidence
supports) failing in the one direction that costs the most.

**Shipped and validated.** 128 registered cells across 8 tracks on PyPI `v0.13.x`; 33
`INDEPENDENT_MEASURED`. Two oracles that would score a design: `forward` (DMS ρ 0.35–0.76) and `fba`
(Keio 0.954 / MCC 0.70–0.74), plus `constraints/`, correct by construction.

**The bacterial generator bottleneck is real and its lever is still unexhausted.** 2026-10-07: the oracle
converts ρ 0.59 into 79% of achievable selection value at k=10. On the bacterial tile substrate a
346-parameter BIOPHYSICAL model never trained on it scores **0.3968**, above every purely learned arm
(conv 0.3234, pyramid 0.3167, GC 0.3112); the only arm whose paired CI excludes zero is the ORTHOGONAL
HYBRID at **0.4254**, and the 3-channel stack measured **0.4404** (verdict WEAK_STACK — a third channel
adds +0.0145 on 10/10 seeds, the fourth is worse). Self-distillation stays **forbidden** until a learned
representation lands (student–teacher agreement 1.0000 on a linear oracle). The paired control against the
comparator sits at median **-0.1232**, so the hybrid's margin is not an artefact of the control. The
SIZE lever is separately measured and does **not** move it: on the fragment rung the best learned set
reaches only **0.185** of that rung's own derived ceiling of **0.7928** — and that 0.185 is a FRACTION of a DIFFERENT
ceiling, so it is **not comparable** with the tile Spearmans beside it (printing it next to 0.4254
invites a false rank) — the second live instance of the commensurability hazard under Honest limits. In the
MOLECULAR regime the orthogonal-modality result is the opposite and it holds: `ESM2+GEMME+ProSST` beats
ESM2-650M by a median **0.056** on **90.5%** of proteins.

**What the modality result does and does not say.** The 2026-10-07 oracle finding stands: the
bottleneck is the **GENERATOR, not the scorer**. What the hybrid corrects is narrower — the *implied LEVER was wrong*, because a third orthogonal channel pays where more parameters do not. The shuffled
control is what licenses reading it as **channel CONTENT** rather than mere extra capacity: shuffling
the added channel moves the paired median to **-0.1232**, i.e. it HURTS. And it **does NOT overturn the G-A encoder-gate negative** — that arm measured a conv encoder against one GC number at +0.0122 with a
paired CI including zero. **Do not quote +0.0122 as a win.**

**The label wall is lower than the record said.** CABBAGE / EMBL-EBI AMR Portal: 1.7M lab-measured
genome–phenotype pairs, CC-BY, 9 of 10 gates pass. **Authority decision, user, 2026-10-09: this reopens
the banked public-label AMR track.** Diversity is measured per-cell and uneven — 3 of 4 scored cells
read `source_concentrated`, and all four rest on a single-country majority: Salmonella ceftriaxone
**0.9775**, Campylobacter ciprofloxacin **0.9637**, Salmonella ciprofloxacin **0.9597** — that is three
cells at 96-98% USA, NOT all four; even the one
cell reading `source_diverse` — E. coli gentamicin — is **58.4%** one country, its largest DATABASE
share only **0.3534**. No BioProject count removes that.

**F3 is CALIBRATED.** `VALID_DIFFERENTIAL_RESPONSE`: median paired drop **+0.0441** on the natural
population (1,135 Arabidopsis accessions) against **0.0000** on the constructed bi-parental cross.
Carrying the artifact's limit verbatim: *"A PASS bounds the INSTRUMENT's differential response. It does
not validate any downstream organism-level prediction."* It rests on **ONE positive and ONE negative panel**, so it bounds the instrument and nothing downstream of it. Live status is `eval/regime.py`'s
`DECONFOUNDER_CALIBRATION` — read that, not this paragraph.

## What must NOT be re-proposed (closed on measured evidence)

- **Zero-shot embeddings on NATURAL populations for ORGANISM-LEVEL g→p.** This is a
  **closed negative on de-confounded EMBEDDINGS over natural populations**, and the live human lane is
  a **CONSTRUCTED eukaryotic panel**, which is a different regime and does not reopen it. 0-for-5 de-confounded,
  corroborated at 24k genomes / 6,740 models (models key on lineage markers; more data does not rescue
  it). **Scope matters and is the whole point:** this is closed for *natural populations*, not for
  eukaryotes and not for constructed panels. The corrected regime map says the discriminating variable is
  **population DESIGN, not organism complexity** — which is exactly why the live eukaryotic lane is a
  CONSTRUCTED panel. CABBAGE does not reopen this.
- **ESM2 scale.** 650M is the peak; 3B and 15B regress. Modality, not parameters.
- **Absolute cross-assay magnitude for the inverse cell.** The field has no method; rank-only
  deployability MATCHES the state of the art rather than falling short.
- **The ETD/thesis-harvest route.** EThOS offline; the manual search found CABBAGE in one query, so
  search volume was never the bottleneck.

**Screen every candidate against `eval/regime.py` and the ten gates in `eval/rejection_gates.py` BEFORE
calling it promising.** `natural × organism × zero_shot` is the one regime that REFUSES; a SUPERVISED
natural-population proposal gets `REQUIRES_DECONFOUNDING` — a condition, not a wall.

## Mission Gaps

### gap: eukaryotic-substrate-scored-against-its-own-incumbents
<!-- strategy-budget: 4 -->

**Step 4, made checkable — and deliberately NOT keyed on artifacts that already exist.** The HepG2 and
K562 results are on disk; a gap pointing at them would retire the instant it was written and buy nothing.
What is genuinely open is that **the human result has no licensed comparator.** Table S6 publishes
per-fold incumbents on these EXACT folds — **means** over the 10 folds: MPRALegNet **0.8333** HepG2 /
**0.8665** K562, Enformer **0.8306** / **0.8497** — but the source **never states the metric**, so
`wiki/eukaryotic_arm_feasibility_2026-11-01.json` carries `metric_unstated: true` AND
`refused_as_verdict_input: true`, and **no number here may be compared against them.** They are
unlabelled magnitudes awaiting a unit. Resolve the metric from the paper's methods and the project can
finally say where it sits against the real state of the art on human sequence; until then conv 0.5237
floats against nothing.

**A second, separate hazard found while checking those figures: the two sides are not the same
statistic.** The incumbents above are fold MEANS; this project reports fold MEDIANS for its own arm
(`medians.conv` 0.4853 / 0.5237). The spread is small here — MPRALegNet's HepG2 median is 0.8347
against a mean of 0.8333 — but a comparison that silently mixes a median with a mean is not a
comparison, and the gap's second artifact must state which statistic it uses on both sides before any
number is put beside another.

Second open item, named rather than buried: **WTC11 REFUSES at join rate 0.0000** (Ensembl-gene-id keys
vs element names; Table S7 rescues 699 of 23,064 = 3.03%), so 23,064 measured human elements remain
unrecovered. Open, not closed.

The budget is the joint highest here on purpose: this is the step the project has been structurally
unable to see, and it is the one lane where a learned representation has already paid.

- file-exists wiki/lentimpra_incumbent_metric_resolved.json
- file-exists wiki/eukaryotic_arm_vs_published_incumbents.json
- file-exists wiki/lentimpra_wtc11_join_recovery.json

### gap: generator-beats-its-baseline-panel
<!-- strategy-budget: 4 -->

The measured bacterial bottleneck. A generator must beat the **mandatory baseline panel** —
mutation-count, BLOSUM62, one-hot ridge, site-independent, shuffled null — on biologically-motivated
splits only (random splits inflate ~3x). Comparators are other GENERATIVE methods or a random-proposal
null, **never the catalog**.

- file-exists wiki/glm_generator_baseline_panel.json
- file-exists wiki/glm_generator_vs_random_proposal_null.json
- test-exit-0 pytest tests/test_glm_edit.py -q

### gap: amr-label-substrate-validated
<!-- strategy-budget: 3 -->

The user's reopen decision, made checkable. CABBAGE's one open gate is G8 (effective lineages, which
needs the assemblies clustered), and its source diversity is unmeasured at the only granularity that
counts — the `database` column is an overlapping aggregator label, not a BioProject.

**Flattering-selection risk, recorded.** The third predicate names the one of four scored cells whose own
`source_concentration_of_scored_set` reads `source_diverse`. Naming the best of four flatters; it is
defensible only because the prose above carries the other three.

- file-exists wiki/cabbage_lineage_metrics.json
- file-exists wiki/cabbage_bioproject_diversity.json
- file-exists wiki/cabbage_scored_cell_escherichia_gentamicin_2026-10-11.json

### gap: trait-to-edit-end-to-end
<!-- strategy-budget: 3 -->

The north star's step 3, reduced to one checkable instance: name ONE bacterial trait, get a ranked edit
set, scored by a validated oracle rather than by the generating model. It must carry the inverse cell's
four shipped rails — no magnitude, per-protein oracle check, regime-B only,
propose-k/assay-k/keep-best — and an explicit statement of what it does not support.

- file-exists wiki/trait_to_edit_demo_2026.json
- file-exists wiki/trait_to_edit_rails_audit_2026.json

### gap: deconfounder-calibrated
<!-- strategy-budget: 1 -->

**RETIRED 2026-12-14 — both predicates are live-MET** (`f3_deconfound_calibration_1001g_2026-10-10.json` and
`f3_ibs_crosscheck_1001g_2026-10-10.json` are on disk). Kept as a retired gap rather than deleted so the
gap-id stays frozen and resume stays idempotent; budget dropped to 1 because a met gap needs no retry
headroom.

- file-exists wiki/f3_deconfound_calibration_1001g_2026-10-10.json
- file-exists wiki/f3_ibs_crosscheck_1001g_2026-10-10.json

## Honest limits of this mission definition

- **The human result is ONE substrate change, not a substrate sweep.** A human lentiMPRA panel differs
  from bacterial tiles in assay, element length (230 bp vs 150 bp), kingdom and library construction.
  The arm cannot say WHICH difference carries the effect.
- **The conv hyperparameters were tuned on the BACTERIAL rung.** Reusing them on human sequence is the
  honest apples-to-apples choice for a method-class comparison; it is **not a tuned human model** and
  must never be reported as one. A tuned human model has never been run.
- **Nothing in the human arm licenses a claim about eukaryotic g→p generally**, and it does not reopen
  the Arabidopsis natural-population negative — constructed variation is a different regime.
- **The bacterial anchor +0.0122 is treated as a FIXED POINT**; its own uncertainty is not propagated
  into the human CI, so a verdict near the boundary is weaker than the predicate makes it look.
- **The gaps are checkable, not sufficient.** `file-exists` proves an artifact landed, not that its
  measurement was sound. The standing surfaces (`cell_registry`, the report card, `eval/regime.py`)
  remain the trust record.
- **Φ bounds proposals, not quality.** Σ budgets = **15** (4+4+3+3+1), so the mission is finite by
  construction; that is a termination guarantee, not evidence that any gap will close. Σ rose from 12
  because step 4 became a real gap instead of a footnote in this section.
- **The commensurability defect is UNBLOCKED but NOT fixed, and the reason the first attempt failed
  was not the one recorded.** The human arm (`substrate-change-constructed-eukaryotic-or-human-panel-UNRUN`
  — the `-UNRUN` suffix is a stale declaration label; its status is `measured`) still sits under the
  ceiling criterion whose text reads *"bacterial promoter activity"*. `ceiling_verdict` takes `best` as
  a max over arm metrics, so a human lentiMPRA number can become `best` on a bacterial criterion.
  **CORRECTED 2026-12-14 — an earlier version of this entry said the K562 result "already exceeds the
  bacterial best 0.5076" and BOTH numbers were wrong as a comparison.** Re-derived live from
  `soraya_runs/arms-ledger.json`: the arm's stored `metric` is **0.4853** (HepG2), its K562 sibling is
  0.5237, and the bacterial best is **0.6405** (`finetuned-promoteratlas-encoder-150bp`) — 0.5076 is one
  specific frozen-embedding arm, not the max. So the structural defect is real and the EXCEEDANCE IS NOT
  REALISED today; it becomes live the moment a human arm clears 0.6405. Quote the ledger, not this line.
  **The earlier revert blamed the wrong cause.** It said the move could not be told apart from a
  regression on a red surface. The real cause was that three scripts resolved "the ceiling criterion"
  by assuming the `ceiling:` namespace held exactly one member — `declare_successor_arms` and
  `freeze_positional_arm_bar` raised, and `positional_arm_memo` **degraded silently**, rendering its
  memo without a DECISIONS verdict and printing nothing. Anchoring all three on
  `ceiling: best achievable prediction of bacterial promoter` — the form the repo's own TESTS already
  used — took the arms-ledger suite from **79 failures to ZERO** (2026-12-14; 512 passed / 8 skipped /
  exit 0). **Two corrections to the first write-up of that number, both found on review.** The 8
  residual failures reported as "pre-existing" were this defect's OWN blast radius, in a FOURTH
  resolver inside `tests/test_positional_arm_record.py` that the three-script fix never touched —
  green at 16/0 on the 2026-12-02 baseline, so "pre-existing" held only against a baseline taken
  seven days into the breakage. And of the 79, **75 are assertions now passing while 4 are guards
  legitimately RETIRED as skips** (their subject, a `planned` arm, is gone) — a fail that becomes a
  skip is not a fix.
  **What the move still costs, measured rather than assumed: 30 further failures.** Roughly thirty
  guards pin the arm's presence *under the bacterial criterion* by name
  (`test_the_eukaryotic_arm_is_still_present`, `test_the_human_arms_metric_is_not_read_as_best`, and
  others). They are not wrong, they are located, and re-pointing them is its own change with its own
  plan. The namespace was the blocker; it is gone. The move is now a scoped piece of work, not a
  blocked one.
- **A second instance of the same hazard is live and is NOT fixed.** The fragment-rung arm's `0.185`
  is a FRACTION of a different ceiling (0.7928), not a Spearman, and sits in the same `max()` as tile
  Spearmans. Its own ledger note says so and names this exact guard-structure question. It is harmless
  today only because 0.185 is far below the bacterial best.
- **Reopening the AMR track is a scope decision the user made, and its scope is narrow:** what CABBAGE
  contradicts is the premise that no usable label substrate exists. It does not reopen the embedding
  negatives and does not change the generative north star.
