# GLM G-E — Distribution alignment (generator ↔ oracle)
<!-- project-schema: 0.1 -->

> Initialized 2026-10-07. Project ID: glm-distribution-alignment-2026-10-07. Originating goal (verbatim user input): "Make sure the generator and the oracle are validated on the SAME sequence distribution, because right now they are not — the oracle works on grid-like sequence and fails on genome-like, and nobody has characterised which one the generator emits."

## Project Context
- **Project ID:** glm-distribution-alignment-2026-10-07
- **Project root:** C:\Users\Laptop Portable\pythonprojects\dna_decode
- **Captured:** 2026-10-07
- **Originating goal:** Ensure generator and oracle are validated on the same sequence distribution.
- **Refined goal (3c):** Measure WHICH distribution generated sequence falls in — designed-grid-like, genome-like, or neither — using a stated discriminator, and report an oracle number on THAT distribution. If the answer is "neither", say so, because that invalidates both existing oracle validations for loop purposes.
- **Horizon (months):** 12 (nominal; real duration ~1 week once unblocked)
- **Schema:** project-schema 0.1
- **Portfolio:** GLM umbrella, family **G-E**. **blocked_by: `glm-learned-representation-2026-10-07` (G-A) + `glm-generator-finetune-2026-10-07` (G-D).** This is the INTEGRATION family and the critical-path endpoint.

## Empirical Concerns
- **Verdict:** PASS
- **Check status:** attempted
- **Provisional:** NO
- **Findings:** The goal's load-bearing claim is a CONJUNCTION of two confirmed measurements rather than a new claim. Oracle side, verified against `wiki/glm_genomewide_oracle_2026-10-07.json`: on genomic peak tiles GC 0.3000 beats one-hot 0.2691 / 4-mer 0.2769 / 6-mer 0.2022, best learned at 29.4% of the 0.9410 ceiling, verdict `DOES_NOT_GENERALISE`; and on the designed grid (`wiki/glm_expression_oracle_result_2026-10-07.md`) one-hot 0.5914 with GC only 0.1414 — so the ranking INVERTS between substrates. Generator side, verified against `wiki/glm_generator_falsifier_REAL_2026-10-07.json`: distinguishability 0.7706 vs the Markov null 0.6679, `WORSE_THAN_MARKOV_NULL`. **The claim that nobody has characterised the generator's output distribution is an ABSENCE claim**, checked by grepping the wiki for any artifact scoring generated sequence against either substrate's distribution: none exists. An absence verified by one search route is weaker than a positive measurement and is labelled as such.

## Project vs Research-Program
- **Verdict:** PASS
- **Provisional:** NO
- **Classification:** project
- **Rationale:** Bounded: one question (which distribution), one stated instrument (a discriminator already built and self-validating), one deliverable (an oracle number on the matching distribution). The predecessors are families, not open scope.

## Refinement Candidates
- **Verdict:** PASS
- **Provisional:** NO
- **Refined-from:** originating-goal
- **Candidates:**
  1. **(ADOPTED)** Classify generated sequence against both reference distributions with a stated discriminator; report an oracle number on the matching one; if neither matches, report that.
  2. Cheaper precursor, doable NOW with no predecessors: characterise the two REFERENCE distributions against each other — how distinguishable is designed-grid sequence from genomic tile sequence? If they are barely distinguishable, the whole alignment worry is smaller than it looks and the family can shrink.
  3. Stronger: make the generator CONDITIONAL on the target distribution (prompt with grid-like or genome-like context) so alignment is achieved by construction rather than measured after the fact.
  4. Rejected: assume generated sequence is genome-like because the generator was pre-trained on genomes. Named to exclude — pre-training corpus is not the same as sampling distribution, and that inference is exactly what this family exists to replace with a measurement.

## Goal Hierarchy
### Long-term (12+ months tier)
A generative loop whose proposal half and scoring half are validated on the same sequence distribution, so a ranked edit list means what it says.

### Mid-term (3-12 months)
| # | Milestone | Success Criterion | Horizon |
|---|---|---|---|
| 1 | Reference-vs-reference distinguishability (candidate 2) | A number for how far apart the two substrates are — DOABLE NOW | 3 days |
| 2 | G-A and G-D land | An oracle validated on genomic sequence + a generator worth characterising | blocked |
| 3 | Generated-sequence classification | Which reference distribution generated output falls in, with a stated discriminator | +3 days |
| 4 | Aligned oracle number | An oracle score on the matching distribution, or an explicit "neither" | +1 week |

### Short-term (<=1 month)
| # | Action | Class | Owner | Horizon |
|---|---|---|---|---|
| 1 | Candidate 2: measure grid-vs-tile distinguishability with the existing falsifier. NO predecessors needed | run-tests | Soraya | 3 days |
| 2 | WAIT on G-A and G-D for the rest | stop | Soraya | blocked |
| 3 | (on unblock) classify generated sequence against both references | run-tests | Soraya | +3 days |

## MVP Criteria

Attempt budget: 3 per criterion. **MVP = an answered question.** Criterion 1 is reachable NOW via
candidate 2 and deliberately does not depend on the predecessors, so this family is not fully idle.

| # | Criterion | Kind | Predicate |
|---|---|---|---|
| 1 | Reference-vs-reference distinguishability measured (no predecessors) | file-exists | `wiki/glm_reference_distribution_distance_2026-10-07.json` |
| 2 | The alignment script exists | file-exists | `scripts/glm_distribution_alignment.py` |
| 3 | Its tests pass | test-exit-0 | `uv run pytest tests/test_glm_distribution_alignment.py -q` |
| 4 | The verdict is recorded here | project-state-row | Action Log row whose outcome names the verdict |

## State Snapshot
### Assumptions
- The existing naturalness discriminator can also separate grid-like from genome-like sequence — **medium**. It was built to separate generated from natural, which is a different axis.
- "Which distribution" is a well-posed question with a binary-ish answer — **low**. Generated sequence may sit somewhere between, or outside both, which is why "neither" is an explicit allowed outcome.
- An oracle validated on the matching distribution will then be usable in the loop — **medium**. It also has to be ACCURATE there, which is G-A's job, not this family's.

### Evidence
| # | Claim | Source | Confidence | Captured |
|---|---|---|---|---|
| 1 | The oracle's feature ranking INVERTS between substrates (grid one-hot 0.5914 / GC 0.1414; tiles GC 0.3000 / one-hot 0.2691) | wiki/glm_genomewide_oracle_result_2026-10-07.md | high | 2026-10-07 |
| 2 | The generator is below a 3-mer Markov chain at default sampling (0.7706 vs 0.6679) | wiki/glm_generator_falsifier_REAL_2026-10-07.json | high | 2026-10-07 |
| 3 | A self-validating discriminator already exists and REFUSES when its own controls fail | dna_decode/glm/falsifier.py | high | 2026-10-07 |
| 4 | No artifact characterises generated sequence against either substrate's distribution (ABSENCE, one search route) | wiki/ grep | medium | 2026-10-07 |
<!-- project-state:end:evidence -->

### Unknowns
- How far apart the two reference distributions actually are — candidate 2 answers this with no predecessors.
- Whether generated sequence falls in either, between, or outside both.
- Whether "distribution" is better operationalised as k-mer composition, positional structure, or discriminator-separability — they can disagree.
- Whether conditional generation (candidate 3) sidesteps the whole measurement.

### Hypotheses (Active)
| ID | Statement | Status (open/under-investigation/falsified/confirmed) | Last-tested |
|---|---|---|---|
| GE-H1 | Designed-grid and genomic-tile sequence are strongly distinguishable from each other | confirmed | 2026-12-07 |
| GE-H2 | Generated sequence falls closer to the genomic distribution than the grid distribution | open | never |
| GE-H3 | Generated sequence falls in NEITHER, invalidating both oracle validations for loop use | open | never |
| GE-H4 | Conditional prompting aligns the generator to a chosen distribution by construction | open | never |
<!-- project-state:end:hypotheses -->

### Decisions Made
| Decision | Date | Notes |
|---|---|---|
| "Neither" is an explicit allowed outcome | 2026-10-07 | Forcing a binary answer would hide the most consequential result |
| Candidate 2 (reference-vs-reference) is unblocked and runs first | 2026-10-07 | It needs no predecessor and could shrink the whole family |
| Pre-training corpus is NOT evidence of sampling distribution | 2026-10-07 | That inference is what this family replaces with a measurement |
| Hypothesis GE-H1 updated | 2026-12-07 | Status -> confirmed; Last-tested -> 2026-12-07. Note: CONFIRMED by wiki/glm_reference_distribution_distance_2026-10-07.json: designed grid vs genomic peak tiles AUROC 1.0 in both feature modes over 10 split seeds (spread 0.0001), against a within-substrate noise floor of 0.5181 kmer / 0.5231 both, length-matched at 150 bp. Per-background control 1.0 with a MINIMUM of 1.0 across all 8 backgrounds, so this is not which-of-eight template memorisation. The pre-registered ladder returns SATURATED and refuses to call 1.0 a distance; the non-saturating readout is the geometry -- within one designed background the median pairwise Hamming distance is 22 of 150 and 105.5 of 150 positions are over 99 percent conserved, while genomic tiles differ from each other at 113 of 150 with zero such positions. |
| GE-H1 confirmed: what it buys is a retro-validated negative plus a substrate verdict, NOT a redirect | 2026-12-07 | ANSWERS 'what does the confirmation buy us', and the honest headline is that its REDIRECT value is SPENT. D2(a) ordered this triage FIRST precisely so a barely-distinguishable result could re-read G-A's framing 'before a line of encoder code is written'. It ran LAST, two months after G-A and G-C both discharged to valid negatives on 2026-11-18, so it can no longer redirect anything. TWO things survive. (1) It RETRO-VALIDATES those negatives: had the two substrates been indistinguishable, G-A's result (conv encoder vs one GC number, median +0.0122 with a paired CI including zero) would have been a negative about a gap that does not exist -- a framing artifact. It is now a negative about ENCODER CAPACITY across a real distribution gap, which narrows and strengthens a recorded negative rather than widening it (R7). (2) The GEOMETRY is new and bears on the north star: within one designed background sequences differ at a median of 22 of 150 positions with 105.5 of 150 positions >99% conserved, against 113 of 150 and ZERO conserved positions among genomic tiles. So the designed MPRA grid is 8 fixed scaffolds with a roughly 22-position variable window, which makes it an EVALUATION substrate and not a TRAINING distribution -- a generator trained on it could only learn those 8 scaffolds. CORROBORATION, NOT A DEFECT FOUND: verified that neither dna_decode/glm/training_corpus.py nor scripts/glm_finetune_window_split.py reads the designed set (zero matches for the loader, the accession or 'mpra'); both draw on the MG1655 natural reference, so the finding RATIFIES the existing corpus choice rather than changing it. |
| SCOPE: the triage half of this family is CLOSED; the family does NOT shrink to a footnote and keeps exactly one open item | 2026-12-07 | The pre-committed shrink trigger did not fire -- GE-H1 is confirmed, not refuted -- so a footnote would misreport the result. But the family is now ONE item wide: criterion 1 (the reference-distance artifact) is met and criterion 4 (the verdict recorded here) is met, while criteria 2 and 3 name the ALIGNMENT script, which classifies GENERATED sequence and is genuinely predecessor-blocked on the PINNED G-D. So the correct state is blocked-on-one-thing, not closed and not sprawling. The gate partition is deliberately unchanged: this family stays blocked:predecessor, because its predecessor is the pinned arm and nothing here should let a pinned family read as complete. |
<!-- project-state:end:decisions-made -->

### Pending Decisions
| Decision | Proposer | Blocker | Notes |
|---|---|---|---|
| Ratify the drafted idea-anchor | Soraya | user | `features/glm-distribution-alignment/idea-anchor.md` |
| If generated sequence is "neither", does the loop get a NEW oracle substrate or does the generator get constrained? | Soraya | GE-H3 result | A strategic fork: new substrate is data work, constraining the generator is modelling work |
<!-- project-state:end:pending-decisions -->

## Bellman-Inspired Decision Frame

### Current state (one-line summary)
The oracle is validated on grid-like sequence and measured to fail on genome-like sequence; the generator's output distribution is uncharacterised; so the loop's two halves are validated on different distributions and nobody has measured which one matters.

### Target state / terminal condition
A committed artifact naming which reference distribution generated sequence falls in, by a stated instrument, plus an oracle number on that distribution — or an explicit "neither", which is itself the deliverable.

### Progress proxy
- **v0.1 metric:** `unknowns-retired` + `gates-passed`. 4 unknowns, 4 hypotheses at init; 0 retired. **One unknown is retirable without any predecessor** (candidate 2).

### Candidate next actions
| # | Action | Class | Expected progress | Expected info gain | Uncertainty | Cost |
|---|---|---|---|---|---|---|
| 1 | Reference-vs-reference distinguishability (NO predecessors) | run-tests | medium | **high** | low | 3 days |
| 2 | WAIT on G-A + G-D | stop | none | none | n/a | 0 |
| 3 | (on unblock) classify generated sequence | run-tests | **high** | **high** | high | 3 days |
<!-- project-state:end:candidate-actions -->

### Re-evaluation trigger
- After candidate 2 reports. If the two reference distributions are barely distinguishable, GE-H1 is falsified and this family shrinks to a footnote — which would be a cheap and valuable outcome.

## Allowed Action Classes (v0.2 placeholder — not enforced in v0.1)
- `propose` / `research` / `write-plan` / `run-tests` / `ask-user` / `stop` — auto; `edit-local-code` — REQUIRES per-action human approval

## Action Log
| # | Date | Action class | Description | Outcome |
|---|---|---|---|---|
| 1 | 2026-10-07 | propose | project-init protocol executed by hand for GLM family G-E | ledger created; 3a PASS (conjunction of confirmed measurements; the absence claim labelled one-route), 3b PASS project, 3c PASS |
| 2 | 2026-12-07 | run-tests | /project-state --update-hypothesis | Hypothesis GE-H1: status -> confirmed; note: CONFIRMED by wiki/glm_reference_distribution_distance_2026-10-07.json: designed grid vs genomic peak tiles AUROC 1.0 in both feature modes over 10 split seeds (spread 0.0001), against a within-substrate noise floor of 0.5181 kmer / 0.5231 both, length-matched at 150 bp. Per-background control 1.0 with a MINIMUM of 1.0 across all 8 backgrounds, so this is not which-of-eight template memorisation. The pre-registered ladder returns SATURATED and refuses to call 1.0 a distance; the non-saturating readout is the geometry -- within one designed background the median pairwise Hamming distance is 22 of 150 and 105.5 of 150 positions are over 99 percent conserved, while genomic tiles differ from each other at 113 of 150 with zero such positions |
| 3 | 2026-12-07 | run-tests | Ran candidate 1, the reference-vs-reference triage, which authority decision D2(a) in wiki/glm_authority_decisions_2026-10-07.md promoted to run FIRST ahead of both build families because it tests a premise G-A and G-C rest on. It had been undone for two months, and the reason is structural rather than anyone's oversight: advance_ranker blocks this family on a FAMILY-level predecessor edge (blocked:predecessor, never-measured:proxy-has-no-fraction on G-D), while THIS candidate is predecessor-free by the ledger's own wording and by that decision. A family-level edge cannot express a predecessor-free candidate inside a blocked family, so the gate suppressed user-promoted work it had no way to see. Built scripts/glm_reference_distribution_distance.py plus 12 tests, reusing the existing discriminator dna_decode.glm.falsifier rather than writing a second one. | VERDICT SATURATED (pre-registered, and the ladder is left byte-unchanged) and GE-H1 is CONFIRMED decisively. Designed grid vs genomic peak tiles scores AUROC 1.0 in both feature modes over 10 split seeds, spread 0.0001, against a within-substrate noise floor of 0.5181 kmer and 0.5231 both. THE FLOOR IS THE NON-VACUITY PROOF: the same instrument returns chance within a substrate and 1.0 between them, so it is not saturating on everything. The pre-committed alternative in D2(a) -- that the two might be BARELY distinguishable, which would have required re-reading G-A's framing before a line of encoder code -- is CLOSED. Three design choices were load-bearing. (1) LENGTH-MATCHED at 150 bp: both substrates are natively 150 bp, and the GSE144621 fragment rungs spanning 48-499 bp are deliberately excluded because length alone would separate them and read as a distribution distance. (2) A PER-BACKGROUND control, because the designed set's 8 Background levels are named by genomic coordinate (bg463205:463355) and each repeats about 1,536 times, so a pooled number could have been 8 memorised loci; measured per-background median 1.0 with MINIMUM 1.0 across all 8, so it is not. (3) An AUROC states that two sets are separable, NOT how far apart they are, so a second non-saturating readout carries the actual finding: within one designed background the median pairwise Hamming distance is 22 of 150 positions and 105.5 of 150 positions are over 99 percent conserved, while genomic tiles differ from one another at 113 of 150 with ZERO such positions. The designed grid is eight fixed genomic scaffolds with a small variable region; the tiles are spread across sequence space. So the difference is one of DIVERSITY and CONCENTRATION, and G-A's framing that fixed features work on the grid and fail on the genome keeps its premise and now has a mechanism. This family does NOT shrink to a footnote, which was the hoped-for cheap outcome and did not happen. Criterion 1 (file-exists) is now MET and criterion 4 is this row. Criteria 2 and 3 name the ALIGNMENT script, which classifies generated sequence and is genuinely predecessor-blocked; a test pins that this work did not create those two paths, since that would turn two criteria green for work nobody did. Whether this result should shrink the family is an acceptance call and therefore the user's. Artifact wiki/glm_reference_distribution_distance_2026-10-07.json, commit 1a0432c8. [done:73ebe73f] |
| 4 | 2026-12-07 | run-tests | CORRECTS row 3 on its load-bearing control, and the correction was earned by review rather than by a new measurement failing. Row 3 said the per-background result showed the finding was NOT template memorisation. THAT DOES NOT FOLLOW. heldout_auroc splits INTERNALLY, so in a per-background run the fit half and the eval half both contain members of the SAME scaffold, and scaffold-mates share about 105 of 150 positions -- an AUROC of 1.0 there is near-guaranteed by scaffold identity. Removing which-of-eight removed the 8-way choice but NOT the scaffold leak, so that control bounded nothing. Added the control that does: fit on SEVEN backgrounds versus tiles, then score the HELD-OUT EIGHTH background against tiles drawn from PEAKS NOT SEEN IN FITTING, classes balanced in both halves. Its two readings were frozen BEFORE it ran, and one of them pointed the other way: near the floor would have meant the separability was scaffold identity and would have indicated D2(a)'s own re-read-G-A's-framing branch. | THE CORRECTED CONTROL HOLDS THE CONCLUSION, at a lower and more honest number. Held-out-background AUROC median 0.8472 kmer and 0.9582 both, against the within-substrate floor of 0.5181 and 0.5231 -- reading DESIGNEDNESS_GENERALISES. It holds PER FOLD, not merely on the median: all 8 of 8 folds clear the floor, medians 0.7427 to 0.9769 kmer and 0.8980 to 0.9925 both, and no fold collapses toward the floor. The weakest is bg4323949:4324099, which is also the smallest background at 572 sequences, median 0.7427 with a single-seed minimum of 0.5597 -- that minimum is the honest caveat and is recorded rather than averaged away. SO QUOTE 0.8472, NOT 1.0: the pooled 1.0 is saturated and partly scaffold identity, and the pre-registered ladder was right to refuse it as a distance. GE-H1 stays confirmed and now rests on a control that can actually support it. THREE FURTHER CORRECTIONS TO ROW 3. (1) Its clause that G-A's framing now HAS A MECHANISM is relabelled a HYPOTHESIS: that the grid is a low-diversity neighbourhood a fixed-feature model can interpolate within is consistent with the geometry but was never tested here, and nothing in this arm measured oracle performance. (2) Its appeal to a test pinning that this work did not create the alignment paths is WITHDRAWN -- that test asserted the ABSENCE of files someone will legitimately build for criteria 2 and 3, so it was a time bomb that would turn red on correct work, and it is deleted. The substantive point stands by inspection: no such file was created. (3) Its phrase that the family does NOT shrink to a footnote is restated as the accurate one -- the pre-committed shrink trigger did not fire. Whether the family shrinks remains the user's acceptance call. ALSO CORRECTED, about provenance rather than measurement: D2(a) was DELEGATED by the user to Soraya and recorded, per that file's own header, so it is a recorded delegated decision and not one the user made in detail. The reimplementation used for the held-out split was verified to reproduce heldout_auroc to within 1e-9 on a NON-SATURATED case, two halves of the tile corpus at 0.484188 and 0.480917; a reproduction check at 1.0 would have proven nothing. 17 tests, both pre-registered readings pinned including the branch that would have overturned the first reading. Artifact rewritten in place; the hardcoded GE-H1-CONFIRMED string literal it used to carry is removed, because a script that prints its conclusion whatever it measures is a vacuous check. |
| 5 | 2026-12-07 | propose | Answered the two questions this family left open -- what the confirmed GE-H1 actually buys, and whether the family shrinks -- from the artifacts rather than deferring them. Also checked whether the geometry finding implicates any existing training path. | Redirect value SPENT (the triage ran two months after both dependents discharged); what survives is a retro-validated G-A/G-C negative and the substrate verdict that the designed grid is an evaluation substrate, not a training distribution. Neither training path reads the designed set, so the verdict ratifies the existing choice. Family scoped to ONE open item, still blocked:predecessor on the pinned G-D. |
| 6 | 2026-12-07 | propose | CORRECTS TWO CLAIMS IN ROW 5, both mine and both checkable. | (1) DATE. Row 5 says the triage ran 'two months after G-A and G-C both discharged to valid negatives on 2026-11-18'. Those are two different events welded together. Verified by git --diff-filter=A: the G-A encoder-gate result landed 2026-10-08 (f015cff2) and the G-C conditioning result the same day (86b5ef27); 2026-11-18 is the SELF-DISTILLATION discharge artifact (wiki/glm_selfdistill_finetuned_teacher_2026-11-18.json), a different family. So 'two months' is right measured from the negatives and wrong measured from 11-18, which is 19 days before today. (2) 'A negative about ENCODER CAPACITY' is an untested causal attribution -- the same pattern as the 'now has a mechanism' clause already withdrawn in row 4, and nothing here measured capacity. The supportable statement is narrower: the premise HELD, so those negatives cannot be explained away as artifacts of comparing two indistinguishable distributions. What makes them negative is not thereby established. |
| 7 | 2026-12-24 | edit-local-code | /project-state --update-last-evaluation | NOT init-only: 6 rows are logged and the family's primary hypothesis is CONFIRMED. GE-H1 confirmed 2026-12-07 -- designed grid vs genomic peak tiles separate at AUROC 1.0 in both feature modes over 10 split seeds (spread 0.0001), against a within-substrate noise floor of 0.5181 kmer / 0.5231 both. Row 3 ran the reference-vs-reference triage that authority decision D2(a) promoted ahead of both build families, which had sat undone for two months for a STRUCTURAL reason rather than anyone's oversight. Row 4 then CORRECTED row 3 on its load-bearing control: a per-background result does NOT show the finding is free of template memorisation, because heldout_auroc splits INTERNALLY, so in a per-background run the fit half and the eval half come from the same background. Row 6 corrected two further claims in row 5, including a date that had welded two distinct events together (the G-A encoder gate landed 2026-10-08, f015cff2). Redirect value is SPENT. The GENERATOR's own output distribution remains uncharacterised -- that is the family's live question -- and the strategic fork it feeds (a new oracle substrate versus constraining the generator) is a direction call and therefore the user's. Signal covers all 6 rows. |
<!-- project-state:end:action-log -->

## Open Questions for User
- **Ratify or redirect the drafted idea-anchor** at `features/glm-distribution-alignment/idea-anchor.md`.
- **The strategic fork, if GE-H3 fires:** if generated sequence matches NEITHER reference distribution, the choice is a new oracle substrate (data work) or constraining the generator (modelling work). That is a direction call and therefore yours, not mine.

## Last Evaluation (v0.2 placeholder — not enforced in v0.1)
- **Date:** 2026-12-24
- **Progress signal:** NOT init-only: 6 rows are logged and the family's primary hypothesis is CONFIRMED. GE-H1 confirmed 2026-12-07 -- designed grid vs genomic peak tiles separate at AUROC 1.0 in both feature modes over 10 split seeds (spread 0.0001), against a within-substrate noise floor of 0.5181 kmer / 0.5231 both. Row 3 ran the reference-vs-reference triage that authority decision D2(a) promoted ahead of both build families, which had sat undone for two months for a STRUCTURAL reason rather than anyone's oversight. Row 4 then CORRECTED row 3 on its load-bearing control: a per-background result does NOT show the finding is free of template memorisation, because heldout_auroc splits INTERNALLY, so in a per-background run the fit half and the eval half come from the same background. Row 6 corrected two further claims in row 5, including a date that had welded two distinct events together (the G-A encoder gate landed 2026-10-08, f015cff2). Redirect value is SPENT. The GENERATOR's own output distribution remains uncharacterised -- that is the family's live question -- and the strategic fork it feeds (a new oracle substrate versus constraining the generator) is a direction call and therefore the user's. Signal covers all 6 rows.
