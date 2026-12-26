# GLM G-B — Self-distillation (BLOCKED by G-A, measured)
<!-- project-schema: 0.1 -->

> Initialized 2026-10-07. Project ID: glm-self-distillation-2026-10-07. Originating goal (verbatim user input): "Adopt AlphaGenome's phase-2 self-distillation — perturb the input and train on the model's own outputs as labels — to manufacture a variant-effect training signal where only reference-sequence labels exist."

## Project Context
- **Project ID:** glm-self-distillation-2026-10-07
- **Project root:** C:\Users\Laptop Portable\pythonprojects\dna_decode
- **Captured:** 2026-10-07
- **Originating goal:** Adopt AlphaGenome's self-distillation to manufacture a variant-effect signal from perturbed inputs labelled by the model's own outputs.
- **Refined goal (3c):** AFTER G-A delivers a higher-capacity oracle, determine whether distilling it on perturbed sequences beats the teacher on held-out REAL MEASURED data by >=0.02 — never on distillation agreement, which a degenerate student also achieves.
- **Horizon (months):** 12 (nominal; real duration ~3 days ONCE UNBLOCKED)
- **Schema:** project-schema 0.1
- **Portfolio:** GLM umbrella, family **G-B**. **blocked_by: `glm-learned-representation-2026-10-07` (G-A) — HARD and MEASURED.**

## Empirical Concerns
- **Verdict:** PASS
- **Check status:** attempted
- **Provisional:** NO
- **Findings:** Verified against `wiki/glm_selfdistill_probe_2026-10-07.json`: a linear student on the same feature basis reproduces its teacher at Spearman agreement **1.0000** with delta_rho **-0.0** at mutation rates 0.02 / 0.05 / 0.10; a properly-trained non-linear student lands **0.5933-0.5992** against the teacher's **0.5963** (straddles, never exceeds); the GC-only non-vacuity control collapses **0.5963 -> 0.1736**; verdict `DEGENERATE_DISTILLATION_BLOCKED_UNTIL_LEARNED_REPRESENTATION` — ALL CONFIRMED. **The EXTERNAL method claim** (AlphaGenome's phase 2 perturbs inputs and trains on the pre-trained model's own outputs, lifting the held-out-region restriction) comes from the DeepMind technical talk `rdBtxtcS4nM`, read in full, and is recorded in `wiki/alphagenome_integration_analysis_2026-10-07.md`. It is a primary-source paraphrase, not a quotation, and is flagged as such.

## Project vs Research-Program
- **Verdict:** PASS
- **Provisional:** NO
- **Classification:** project
- **Rationale:** Bounded and SMALL — once a higher-capacity oracle exists this is a training-loop variant, not a new system. The blocker is a predecessor, not unbounded scope.

## Refinement Candidates
- **Verdict:** PASS
- **Provisional:** NO
- **Refined-from:** originating-goal
- **Candidates:**
  1. **(ADOPTED)** Distil G-A's encoder on perturbed sequences; headline is held-out performance on REAL measured data, >=0.02 over the teacher.
  2. Narrower: use distillation only to SMOOTH the oracle off-distribution, measured as reduced variance on generated sequence, with no claim of improved accuracy. Honest and weaker; also the only version testable without new labels.
  3. Rejected: report distillation AGREEMENT as success. Named to exclude — agreement 1.0000 is exactly what the measured degenerate case achieves.
  4. Rejected: distil without a real-data validation half. Named to exclude — at DeepMind the distilled model is validated on real measured benchmarks, and adopting the first half alone is circular by construction.

## Goal Hierarchy
### Long-term (12+ months tier)
An oracle that is self-consistent under perturbation, so the generative loop can query it off the measured distribution without the score silently degrading.

### Mid-term (3-12 months)
| # | Milestone | Success Criterion | Horizon |
|---|---|---|---|
| 1 | G-A delivers a higher-capacity oracle | A learned encoder exists whose capacity exceeds its own feature span | blocked |
| 2 | Perturb-and-relabel loop implemented | Student trains on teacher-labelled perturbed sequence | +2 days |
| 3 | Real-data validation half | Student scored on held-out REAL measured data, never on agreement | +1 day |
| 4 | Verdict + artifact | Committed artifact stating whether distillation beats the teacher, either way | +3 days |

### Short-term (<=1 month)
| # | Action | Class | Owner | Horizon |
|---|---|---|---|---|
| 1 | WAIT on G-A. No code. The degeneracy is measured, so early work is predicted-void | stop | Soraya | blocked |
| 2 | (on unblock) Reuse `scripts/glm_selfdistill_probe.py` with the G-A encoder as teacher+student | edit-local-code | Soraya | +2 days |
| 3 | (on unblock) Keep the GC-only non-vacuity control — a probe that cannot detect an impoverished student detects nothing | edit-local-code | Soraya | +3 hr |

## MVP Criteria

Attempt budget: 3 per criterion. **MVP = an answered question.** Criterion 1 is the explicit block: it
cannot be met before G-A lands, which is the correct behaviour rather than a defect.

| # | Criterion | Kind | Predicate |
|---|---|---|---|
| 1 | The predecessor's encoder exists (THE BLOCK) | file-exists | `dna_decode/glm/encoder.py` |
| 2 | The distillation probe still passes with the new teacher | test-exit-0 | `uv run pytest tests/test_glm_selfdistill.py -q` |
| 3 | A verdict artifact exists | file-exists | `wiki/glm_self_distillation_verdict.json` |
| 4 | The verdict is recorded here | project-state-row | Action Log row whose outcome names the verdict |

## State Snapshot
### Assumptions
- A conv encoder has capacity its own feature span lacks, so distillation is non-degenerate for it — **medium**. This is the premise the block rests on and it is UNTESTED for the CNN.
- Distillation cannot create information the teacher lacks — **high** (measured: the non-linear student straddled the teacher at 0.5933-0.5992 and never exceeded it).
- Uniform random point substitution is a reasonable perturbation — **low**. A generator's candidates are not uniform, so this tests the method's mechanics rather than the real off-distribution gap.

### Evidence
| # | Claim | Source | Confidence | Captured |
|---|---|---|---|---|
| 1 | Linear student reproduces its teacher at agreement 1.0000 at every mutation rate | wiki/glm_selfdistill_probe_2026-10-07.json | high | 2026-10-07 |
| 2 | A trained non-linear student straddles the teacher (0.5933-0.5992 vs 0.5963) and cannot exceed it | same artifact | high | 2026-10-07 |
| 3 | The GC-only control collapses 0.5963 -> 0.1736, so the probe is non-vacuous | same artifact | high | 2026-10-07 |
| 4 | The method's purpose is to manufacture a variant-effect signal where only reference labels exist | wiki/alphagenome_integration_analysis_2026-10-07.md (primary-source paraphrase) | medium | 2026-10-07 |
<!-- project-state:end:evidence -->

### Unknowns
- Whether a conv encoder's capacity makes distillation non-degenerate, or whether the information bound dominates regardless of capacity.
- What perturbation distribution matches the generator's actual output — unknowable until G-E characterises it.
- Whether the real gain, if any, is accuracy or only off-distribution smoothness (candidate 2).

### Hypotheses (Active)
| ID | Statement | Status (open/under-investigation/falsified/confirmed) | Last-tested |
|---|---|---|---|
| GB-H1 | Distillation is degenerate on a LINEAR teacher with a fixed basis | **confirmed** | 2026-10-07 |
| GB-H2 | Distillation is non-degenerate once the student has capacity the teacher lacks | open | never |
| GB-H3 | A distilled student beats its teacher on held-out REAL data by >=0.02 | open | never |
| GB-H4 | The information bound holds regardless of capacity, so GB-H3 fails for any student | open | never |
<!-- project-state:end:hypotheses -->

### Decisions Made
| Decision | Date | Notes |
|---|---|---|
| G-B is blocked on G-A by MEASUREMENT, not preference | 2026-10-07 | Student-teacher agreement 1.0000; early work is predicted-void |
| The headline may never be distillation agreement | 2026-10-07 | Agreement is what the degenerate case achieves |
| The real-data validation half ships WITH the distillation half or not at all | 2026-10-07 | Adopting the first half alone is circular |
| Resolved Pending Decision row 2: DEFERRED, not closed -- resolved by MEASUREMENT, not authority, because this row's blocker was a RESULT and not a user decision. The stated rule was 'a measured capacity ceiling closes G-B; a merely-weak encoder only defers it'. wiki/glm_encoder_gate_result_2026-10-08.md returns frozen verdict WEAK and is explicit that WEAK is NOT a ceiling: the paired sign test on the same ten seeds finds the +0.0122 median margin NOT DISTINGUISHABLE FROM ZERO (positive on 6 seeds, negative on 4, sign-flipping), while the SAME test resolves the shuffled arm's deficit at p=0.002 with a CI nowhere near zero -- so the instrument can resolve a real difference and did not find one here. The encoder is not capacity-bound either: tests/test_glm_encoder.py learns it to Spearman 0.84 against a ceiling of 1.0. G-A therefore measured a WEAK ENCODER on this substrate under a linear ridge, not a capacity ceiling. SEPARATELY AND MORE CONSEQUENTIAL: G-B's own blocking degeneracy was measured away on 2026-11-18 (wiki/glm_selfdistill_finetuned_teacher_2026-11-18.json, verdict DEGENERACY_DOES_NOT_TRANSFER_TO_THE_LEARNED_TEACHER), so G-B is UNBLOCKED rather than deferred-and-blocked. DO NOT READ THAT AS PROMISING, and this corrects my own first wording of it: the SAME probe scored THREE students against the learned teacher -- linear, MLP and GC -- and none beat it. The best, student_mlp at mutation rate 0.02, reached rho 0.7328 against the teacher's 0.7313, a delta of just +0.0015 against a +0.02 beat margin, and it DEGRADED at higher mutation rates (-0.0718 at 0.05, -0.0751 at 0.1). So distillation HAS been attempted with a capable student and merely MATCHED the teacher; the pre-registered DISTILLATION_HELPS_ON_THE_LEARNED_TEACHER outcome did not fire because nothing beat it, not because nothing was tried. | 2026-12-24 | Auto-linked by /project-state --resolve-pending-decision. Original decision text preserved at Pending Decisions row 2 with the RESOLVED prefix. |
<!-- project-state:end:decisions-made -->

### Pending Decisions
| Decision | Proposer | Blocker | Notes |
|---|---|---|---|
| Ratify the drafted idea-anchor | Soraya | user | `features/glm-self-distillation/idea-anchor.md` |
| RESOLVED 2026-12-24: Whether a G-A negative also closes G-B | Soraya | G-A result | A measured capacity ceiling closes it; a merely-weak encoder only defers it |
<!-- project-state:end:pending-decisions -->

## Bellman-Inspired Decision Frame

### Current state (one-line summary)
UNBLOCKED, AND ALREADY PROBED TO A NEAR-NULL. The degeneracy ban is discharged: self-distillation was blocked because a ridge teacher's predictions lie in the span of its own features, so a same-basis linear student recovered it exactly (agreement 1.0000), and measured 2026-11-18 against a fine-tuned PromoterAtlas teacher that identity does NOT hold -- agreement falls to 0.7322 / 0.7399 / 0.7506 against a 0.99 floor while the ridge positive control still reproduces at 1.0. But the same probe also scored three students (linear, MLP, GC) against that learned teacher and NONE beat it: the best, student_mlp at mutation rate 0.02, reached rho 0.7328 against the teacher's 0.7313 -- a +0.0015 delta against a +0.02 beat margin -- degrading at higher rates. So the honest state is unblocked but unpromising on the evidence in hand, NOT unblocked-and-unexplored.

### Target state / terminal condition
A committed artifact stating whether distilling a higher-capacity oracle on perturbed sequence beats the teacher on held-out real measured data — with the information bound honoured if it does not.

### Progress proxy
- **v0.1 metric:** `unknowns-retired` + `gates-passed`. 3 unknowns, 4 hypotheses at init; **1 hypothesis already confirmed (GB-H1)** before any work, which is what justifies the block.

### Candidate next actions
| # | Action | Class | Expected progress | Expected info gain | Uncertainty | Cost |
|---|---|---|---|---|---|---|
| 1 | WAIT on G-A (no code) | stop | none | none | none | 0 |
| 2 | (on unblock) distil the G-A encoder, real-data headline | edit-local-code | **high** | **high** | high | 2 days |
| 3 | (on unblock) keep the GC non-vacuity control | edit-local-code | low | medium | low | 3 hr |
<!-- project-state:end:candidate-actions -->

### Re-evaluation trigger
- When `dna_decode/glm/encoder.py` exists (criterion 1 flips), re-evaluate immediately.

## Allowed Action Classes (v0.2 placeholder — not enforced in v0.1)
- `propose` / `research` / `write-plan` / `run-tests` / `ask-user` / `stop` — auto; `edit-local-code` — REQUIRES per-action human approval

## Action Log
| # | Date | Action class | Description | Outcome |
|---|---|---|---|---|
| 1 | 2026-10-07 | propose | project-init protocol executed by hand for GLM family G-B | ledger created; 3a PASS (degeneracy figures confirmed), 3b PASS project, 3c PASS; family opens BLOCKED with GB-H1 already confirmed |
| 2 | 2026-10-31 | run-tests | **A probe interrogated this family's BAN MECHANISM, and its HEADLINE WAS WITHDRAWN on review the same day. THIS FAMILY REMAINS BLOCKED and its `blocked_by` clause was never touched.** The ban's reason is mechanical -- a ridge teacher's predictions lie in the span of its own features, so a same-basis linear student recovered it at agreement 1.0000 -- so the decidable question was whether that survives a LEARNED teacher. Built `scripts/glm_selfdistill_learned_teacher.py` with a bar frozen first (`wiki/glm_selfdistill_learned_teacher_acceptance_bar.json`, 5 outcomes, check order, forecast) and ran 3 seeds x 3 rates x 2 teachers on the GSE144621 peak-tile rung, because the 2026-10-07 probe's own GSE108535 element rung is ABSENT from the cache. **WHAT STANDS: the RIDGE ANCHOR replicates the degeneracy at agreement 1.0000 in 9 of 9 cells on a DIFFERENT substrate.** That is an independent replication and is NOT withdrawn. **WHAT WAS WITHDRAWN: the `MECHANISM_DISSOLVES_WITH_LEARNED_TEACHER` reading.** Demonstrated internally rather than argued -- in 9 of 9 conv cells the 1-FEATURE GC student reproduces the conv teacher BETTER than the 600-FEATURE linear student (0.4111 to 0.4567 vs 0.3843 to 0.4475), while the ridge rows show the richer student winning decisively (1.0000 vs 0.73 to 0.75). A strictly more expressive student doing strictly worse at matching the teacher is the signature of a sample-limited or overfitting fit, NOT of a teacher carrying irreducible nonlinear structure. ROOT CAUSE: the arms were MIS-ASSIGNED -- `student_linear` was same-basis relative to the 2026-10-07 ridge teacher by construction, but against a conv teacher it is the POORER student and occupies the control's role, so mirroring `agreement_floor` 0.99 across both arms does not make them commensurable. Review `features/glm-self-distillation/brainstorm.md`; `headline_withdrawn` block added to `wiki/glm_selfdistill_learned_teacher_2026-10-31.json` with the `verdict` field left UNEDITED so the record of what the frozen bar mechanically returned survives. | **NO CHANGE TO THIS FAMILY'S STATE. Still BLOCKED; GB-H1 still confirmed.** The run must NOT be cited on the open user-authority question of whether `HYBRID_ADDS` satisfies forbidden-until-a-learned-representation-LANDS. Whether distillation has anything to GAIN with a learned teacher is now explicitly UNTESTED -- the probe did not establish it either way. Named follow-up, NOT run: add a CONV-CAPACITY student as the agreement arm and demote the linear student to a control, assert the perturbed-set correspondence, raise COPIES to 2, extend the reconcile gate from seed 0 to all three seeds, and re-freeze with the capacity analysis done FIRST. **ITS VOI WAS DOWNGRADED after review**: the authority call stays the user's either way, and the teacher that actually matters -- the 3-channel stack that posted 0.4404 -- is UNREACHABLE because Promoter Calculator is not installed and the on-disk prediction table is a precomputed grid over 44,106 fixed tiles, structurally unable to score a perturbed sequence. Four of my own thresholds in this one session were specified before asking what the arithmetic or the substrate permitted: a control that could not collapse, a drift tolerance below the float32 floor, a beat margin a control could clear, and a memory layout that got the job killed. |
| 3 | 2026-12-24 | edit-local-code | /project-state --update-last-evaluation | THE BLOCK IS DISCHARGED AND THE PREVIOUS SIGNAL IS WRONG. 'Opens blocked by design' described a ban whose mechanism has since been measured away: wiki/glm_selfdistill_finetuned_teacher_2026-11-18.json returns verdict DEGENERACY_DOES_NOT_TRANSFER_TO_THE_LEARNED_TEACHER. The ridge POSITIVE CONTROL reproduced agreement at 1.0, 1.0, 1.0 as required, while the fine-tuned PromoterAtlas teacher's linear student reached agreement 0.7322 / 0.7399 / 0.7506 at mutation rates 0.02 / 0.05 / 0.1 -- all below the 0.99 floor -- with delta-rho -0.0915 / -0.085 / -0.0835. Teacher competence was checked FIRST (rho 0.7313 fine-tuned vs 0.5963 ridge control vs 0.1736 standalone GC, against a 0.3736 competence floor), so a student failing to copy it is not merely copying noise. THIS IS MECHANISM ONLY AND NOT A LICENCE: the outcome DISTILLATION_HELPS_ON_THE_LEARNED_TEACHER was defined before the run and did NOT fire, so nothing here says distillation WORKS -- only that the 1.0000 identity does not hold for a learned teacher. Row 2 (2026-10-31) is itself on record WITHDRAWING its own headline on review the same day. The frame and the Open Questions still say the family does nothing until G-A lands; G-A landed 2026-10-08 as a valid negative. Signal covers both rows plus the 2026-11-18 artifact. |
| 4 | 2026-12-24 | edit-local-code | The block this family was waiting on is DISCHARGED, and both the frame and the Open Questions still told a reader to expect a null from it | AC9 direct-Edit plus this mirror. Old text preserved inline as a visible correction rather than deleted. |
| 5 | 2026-12-24 | research | /project-state --resolve-pending-decision | Pending Decisions row 2: DEFERRED, not closed -- resolved by MEASUREMENT, not authority, because this row's blocker was a RESULT and not a user decision. The stated rule was 'a measured capacity ceiling closes G-B; a merely-weak encoder only defers it'. wiki/glm_encoder_gate_result_2026-10-08.md returns frozen verdict WEAK and is explicit that WEAK is NOT a ceiling: the paired sign test on the same ten seeds finds the +0.0122 median margin NOT DISTINGUISHABLE FROM ZERO (positive on 6 seeds, negative on 4, sign-flipping), while the SAME test resolves the shuffled arm's deficit at p=0.002 with a CI nowhere near zero -- so the instrument can resolve a real difference and did not find one here. The encoder is not capacity-bound either: tests/test_glm_encoder.py learns it to Spearman 0.84 against a ceiling of 1.0. G-A therefore measured a WEAK ENCODER on this substrate under a linear ridge, not a capacity ceiling. SEPARATELY AND MORE CONSEQUENTIAL: G-B's own blocking degeneracy was measured away on 2026-11-18 (wiki/glm_selfdistill_finetuned_teacher_2026-11-18.json, verdict DEGENERACY_DOES_NOT_TRANSFER_TO_THE_LEARNED_TEACHER), so G-B is UNBLOCKED rather than deferred-and-blocked. DO NOT READ THAT AS PROMISING, and this corrects my own first wording of it: the SAME probe scored THREE students against the learned teacher -- linear, MLP and GC -- and none beat it. The best, student_mlp at mutation rate 0.02, reached rho 0.7328 against the teacher's 0.7313, a delta of just +0.0015 against a +0.02 beat margin, and it DEGRADED at higher mutation rates (-0.0718 at 0.05, -0.0751 at 0.1). So distillation HAS been attempted with a capable student and merely MATCHED the teacher; the pre-registered DISTILLATION_HELPS_ON_THE_LEARNED_TEACHER outcome did not fire because nothing beat it, not because nothing was tried. |
<!-- project-state:end:action-log -->

## Open Questions for User
- **Ratify or redirect the drafted idea-anchor** at `features/glm-self-distillation/idea-anchor.md`.
- **Confirm the block is acceptable -- SUPERSEDED 2026-12-24; the premise no longer holds.** The old text read *"this family deliberately does nothing until G-A lands ... the degeneracy is measured, so the expected outcome is a null that costs real time"*. G-A LANDED on 2026-10-08 (a valid negative), and the degeneracy itself was measured away on 2026-11-18: `wiki/glm_selfdistill_finetuned_teacher_2026-11-18.json` returns `DEGENERACY_DOES_NOT_TRANSFER_TO_THE_LEARNED_TEACHER`. So "expect a null" is no longer the right expectation. **This is mechanism only and NOT a licence** -- the pre-registered `DISTILLATION_HELPS_ON_THE_LEARNED_TEACHER` outcome did NOT fire, so nothing says distillation works. Whether to attempt it now is a real open question again, and it is yours.

## Last Evaluation (v0.2 placeholder — not enforced in v0.1)
- **Date:** 2026-12-24
- **Progress signal:** THE BLOCK IS DISCHARGED AND THE PREVIOUS SIGNAL IS WRONG. 'Opens blocked by design' described a ban whose mechanism has since been measured away: wiki/glm_selfdistill_finetuned_teacher_2026-11-18.json returns verdict DEGENERACY_DOES_NOT_TRANSFER_TO_THE_LEARNED_TEACHER. The ridge POSITIVE CONTROL reproduced agreement at 1.0, 1.0, 1.0 as required, while the fine-tuned PromoterAtlas teacher's linear student reached agreement 0.7322 / 0.7399 / 0.7506 at mutation rates 0.02 / 0.05 / 0.1 -- all below the 0.99 floor -- with delta-rho -0.0915 / -0.085 / -0.0835. Teacher competence was checked FIRST (rho 0.7313 fine-tuned vs 0.5963 ridge control vs 0.1736 standalone GC, against a 0.3736 competence floor), so a student failing to copy it is not merely copying noise. THIS IS MECHANISM ONLY AND NOT A LICENCE: the outcome DISTILLATION_HELPS_ON_THE_LEARNED_TEACHER was defined before the run and did NOT fire, so nothing here says distillation WORKS -- only that the 1.0000 identity does not hold for a learned teacher. Row 2 (2026-10-31) is itself on record WITHDRAWING its own headline on review the same day. The frame and the Open Questions still say the family does nothing until G-A lands; G-A landed 2026-10-08 as a valid negative. Signal covers both rows plus the 2026-11-18 artifact.
