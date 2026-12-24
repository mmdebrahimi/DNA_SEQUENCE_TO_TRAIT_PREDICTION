# F-B · Catalog Curation
<!-- project-schema: 0.1 -->

> Initialized 2026-08-31. Project ID: catalog-curation-2026-08-31. Originating goal (verbatim): "Close the measured catalog-completeness gaps, and define the procedure by which a curated biological fact is allowed to enter a shipped catalog."

## Project Context
- **Project ID:** catalog-curation-2026-08-31
- **Project root:** C:/Users/Laptop Portable/pythonprojects/dna_decode
- **Captured:** 2026-08-31
- **Originating goal:** Close the measured catalog-completeness gaps, and define the procedure by which a curated biological fact is allowed to enter a shipped catalog
- **Refined goal:** For each measured gap, land the curation ONLY when (a) every entry is sourced to a named external authority, (b) the recovery is measured against the F-A doubt-layer baseline, and (c) the lock/freeze consequence is stated explicitly and authorized.
- **Horizon (months):** 6
- **Schema:** project-schema 0.1
- **Family of:** dna-decode-2026-05-11 · **blocked_by:** doubt-layer-2026-08-31

## Empirical Concerns
- **Verdict:** PASS
- **Check status:** skipped-by-flag
- **Provisional:** NO
- **Findings:** The goal's factual premises are all measured in-repo and each cites a committed artifact (E1-E3). The specific curation targets — six HIV NNRTI driver substitutions and the `rmt*` methyltransferase family — are named, counted, and attributable to external authorities (Stanford HIVDB; AMRFinder Subclass assignment across 158 cached rows). No premise here depends on an unresolved external fact.

## Project vs Research-Program
- **Verdict:** PASS
- **Provisional:** NO
- **Classification:** project
- **Rationale:** Bounded: two named gaps, a countable set of entries each, and a measurable recovery. Not a program — it does not propose curating the catalog in general.

## Refinement Candidates
- **Verdict:** FAIL
- **Provisional:** NO
- **Refined-from:** originating-goal
- **Candidates:** (FAIL because the originating goal conflates two moves with DIFFERENT authority consequences, and had to be split.)
  - **C1** — HIV NNRTI curation. `hiv_amr.py` is **NOT** in the prospective-lock manifest, so curating it does **not** invalidate the lock or the freeze. Drivers named and counted: V179D x12, A98G x10, H221Y x7, F227C x5, V108I x4, V179E x3. *Falsifier:* an entry lands with no external source citation.
  - **C2** — Gentamicin `rmt` curation. This DOES invalidate the prospective lock AND the reproducibility freeze; it requires an unfrozen revision, its own validation, and a NEW lock. Strictly separate from C1.
  - **C3** — The curation PROCEDURE itself: a written, tested rule for what may enter a shipped catalog. This is the durable deliverable; C1/C2 are its first two instances.
  - **C4 (rejected)** — Curating the 40 unrecorded colour loci. REJECTED for now: fabrication hazard unless every locus is OMIA/literature-sourced, and the colour family is frozen at 19 cells pending a user scope call.

## Goal Hierarchy
### Long-term (12+ months tier)
No curated biological fact enters a shipped catalog without a named source, a measured recovery, and a stated lock consequence.

### Mid-term (3-12 months)
| # | Milestone | Success Criterion | Horizon |
|---|---|---|---|
| 1 | Curation procedure written and testable | a test refuses a catalog entry lacking a source citation | 1 month |
| 2 | HIV NNRTI gap closed (C1) | the 53 missed isolates measured before/after against the F-A baseline | 2 months |
| 3 | Gentamicin `rmt` revision + NEW lock (C2) | v2 lock manifest exists; old lock explicitly retired, not silently broken | authority-gated |
| 4 | Over-call risk bounded, not assumed | S-labelled carriers sought in a NEW source; absence stops being arithmetic | 4 months |

### Short-term (≤1 month)
| # | Action | Class | Owner | Horizon |
|---|---|---|---|---|
| 1 | Write the curation procedure + its refusal test | edit-local-code | Soraya | days |
| 2 | Draft the HIV NNRTI entries with per-entry Stanford citations | propose | Soraya | days |
| 3 | Surface the C1-vs-C2 authority split to the user | ask-user | Soraya | now |

## State Snapshot
### Assumptions
- Curation is the winning framing for the blind spot — **high** (framing sweep: incumbent framing 0 survivors / 2 executed kills; curation framing 3 survivors).
- The HIV drivers are real DRMs, not label noise — **medium** (named in the measured set; not independently re-derived here).
- Specificity cost of the `rmt` fix is unknown, not zero — **high** (see U1).

### Evidence
| # | Claim | Source | Confidence | Captured |
|---|---|---|---|---|
| E1 | `hiv_amr.py` is NOT pinned by the prospective lock | wiki/innovate_blindspot_framing_sweep_2026-08-31.md | high | 2026-08-31 |
| E2 | `rmt` fix recovers +0.369 sens on 131 disjoint isolates | wiki/gentamicin_rmt_disjoint_validation_2026-08-28.md | high | 2026-08-28 |
| E3 | armA is ALREADY counted (24/24 GENTAMICIN); the gap is `rmt*` only | CLAUDE.md accrual correction 2026-08-29 | high | 2026-08-29 |
| E4 | Zero S-labelled `rmt` carriers exist across three datasets | wiki/gentamicin_rmt_label_hunt (63 public carriers, PPV 62/63) | high | 2026-08-28 |
<!-- project-state:end:evidence -->

### Unknowns
- **U1 (SHARPENED 2026-09-02, still open)** — Over-calling risk of the deployed `rmt` rule. The denominator is no longer empty *by absence*: a cache-independent sweep of 20,816 gentamicin-labelled PD isolates found **60** S-labelled carriers — the first ever. But **all 60 come from a single BioProject (PRJNA1322038)**, and a pre-registered `aac(3)` control shows that project calls the undisputed gentamicin determinant R only **2%** of the time vs **97%** elsewhere (and calls no-gene isolates R 86%) → `LABEL_ARTIFACT`; they cannot test the rule. Outside it: **146/146 carriers are R** across 23 BioProjects (was 62/63, cache-bounded). So the rule's evidence is stronger AND its over-call risk is still UNTESTED. Next lever is an INDEPENDENT archive, not PD. `wiki/gentamicin_rmt_specificity_hunt_2026-09-02.md`
- Whether curating HIV NNRTI positions recovers the 53 or merely relabels them.
- RESOLVED 2026-09-01: PARTLY. 1 of 4 conditions is enforced by test (per-MODULE external authority; `tests/test_catalog_provenance.py`, all 8 shipped catalogs already pass). The other 3 -- per-ENTRY sourcing, measurement against the doubt-layer baseline, and reviewing a derivation as biology -- are review discipline. Per-entry is not representable without restructuring the bare `set[str]` catalogs -- **but AMRrules (2026-09-03 prior-art scan) is the existence proof that it IS representable at production scale: 24 fields per rule incl. PMID, ECO `evidence code`, `evidence grade`, `evidence limitations`. The constraint was OUR schema, not the problem.** Stating the split is load-bearing: a green suite checking only the weak condition reads as more assurance than it is.

### Hypotheses (Active)
| ID | Statement | Status (open/under-investigation/falsified/confirmed) | Last-tested |
|---|---|---|---|
| H1 | The blind spot is a curation gap, not a computation gap | falsified | 2026-09-01 |
| H2 | Curation recovery exceeds the F-A doubt-layer baseline | falsified | 2026-09-01 |
| H4 | A literature-anchored (not data-derived) curation could still be worth it | open | (untested) |
| H3 | An empty S denominator can be filled from a new source | open | (untested) |
<!-- project-state:end:hypotheses -->

### Decisions Made
| Decision | Date | Notes |
|---|---|---|
| C1 and C2 are separate decisions with different authority consequences | 2026-08-31 | conflating them would smuggle a lock-invalidating change past a lock-safe one |
| Curation must be measured against F-A, not asserted | 2026-08-31 | this is why F-B is blocked_by F-A |
| Do NOT restrict the gentamicin `rmt` rescue to E. coli; the v2 prospective lock STANDS | 2026-12-07 | DECLINED -- keep the rule organism-agnostic and keep the L2 organism-scope disclosure. The user granted the lock retirement CONDITIONALLY (verbatim: "as long as it is not a mistake or a guess then we should retire it"), and verifying that condition is what declines it. Restricting to E. coli would act on the archive that FAILS this project's own 0.60 source-diversity bar (BV-BRC: 6 sources, largest share 0.664, PPV 0.475) AGAINST the archive that CLEARS it (NCBI-PD: 12 BioProjects, largest share 0.264, 53R/0S, PPV 1.000); under the conservative one-vote-per-BioProject bound a true PPV of 0.475 makes 0-of-12 clean sources p = 1.3e-4. That is a guess, and specifically a guess against our own admissibility standard. NO THIRD ARCHIVE EXISTS to break the tie and the search is recorded: rmt_independent_archive_search_2026-09-03 eliminated three of four candidates STRUCTURALLY (rmt-enriched surveillance conditions on the very outcome whose exceptions we hunt, so it holds zero susceptible carriers by construction; NARMS is a PD feeder, not an alternative; ATLAS/Vivli carries no rmt genotype at all). So no cheap new measurement is available and the call must be made on the evidence as it stands. THE COST IS CONCRETE, not hypothetical: the active lock pins dna_decode/eval/amr_rules.py by sha256 and covers 10 scored cells, so editing it retires the v2 manifest and spends the only accrual on the current clock -- Campylobacter ciprofloxacin, N=426, acc 0.998 -- exactly as the v1-to-v2 retirement spent the 2026-08-24 accrual, which that manifest records in its own cutoff_justification. ALSO CORRECTING THIS LEDGER: the Pending row's own Notes read "Measured: Klebsiella PPV 0.475 vs E. coli 1.000" with no diversity caveat, which is the one-sided framing the 2026-09-04 archive-conflict memo superseded; quote neither level as settled. REVIVAL CONDITION (R7): the whole Klebsiella result turns on ONE control call -- PD's PRJNA1322038 excluded by a pre-registered aac(3) control (2% vs 97%) -- and if that exclusion were wrong PD reads 53R/42S = PPV 0.558 and CORROBORATES the over-call. Re-open on evidence that the control call was wrong, or on a third broad-ascertainment archive. |
<!-- project-state:end:decisions-made -->

### Pending Decisions
| Decision | Proposer | Blocker | Notes |
|---|---|---|---|
| RESOLVED 2026-09-01: Edit a shipped catalog at all (C1)? | Soraya | none -- measured | Answered by measurement, not authority: data-derived curation LOSES to the free doubt layer on every variant tested (recovery 0.000-0.500 vs 0.604) and the 3x variant would drop canonical Y181C. No edit made. `wiki/hiv_nnrti_curation_verdict_2026-09-01.md` |
| RESOLVED 2026-08-31: Gentamicin v2 lock (C2)? | Soraya | none -- authorized + shipped | User-authorized; deployed with symbol_rescue + a NEW lock manifest (prospective_lock_manifest_2026-08-31.json). E. coli N=131 sens 0.523 -> 0.892. `wiki/gentamicin_v2_lock_2026-08-31.md` |
| RESOLVED 2026-12-07 (DECLINED): Restrict the gentamicin `rmt` rescue to E. coli (L1), or keep the L2 organism-scope warning only? | Soraya | **user authority** | Measured: Klebsiella PPV 0.475 vs E. coli 1.000; rule is organism-agnostic in code. An L1 fix invalidates the v2 prospective lock and needs a v3, exactly as the rescue itself did. L2 disclosure shipped 2026-09-03 and is augment-only. |
<!-- project-state:end:pending-decisions -->

## Bellman-Inspired Decision Frame

### Current state (one-line summary)
Both named curation targets are RESOLVED: gentamicin `rmt` shipped under a v2 lock (2026-08-31); HIV NNRTI measured and DECLINED (2026-09-01, loses to the free doubt layer). Only C3, the curation procedure itself, remains open -- and is lower-value now that the first candidate was rejected on measurement.

### Target state / terminal condition
A written, tested curation procedure exists, and each measured gap is either closed under it or explicitly declined.

### Progress proxy
- **v0.1 metric:** `unknowns-retired` + `gates-passed`. 2026-09-01: the family's central question is ANSWERED (curation does not earn its place; measured 3 ways). 2 hypotheses falsified. The MVP criteria as written (a curation PROCEDURE + its refusal test) are now lower-value than when drafted, since the first candidate curation was measured and rejected.

### Candidate next actions
| # | Action | Class | Expected progress | Expected info gain | Uncertainty | Cost |
|---|---|---|---|---|---|---|
| 7 | USER AUTHORITY: restrict the gentamicin rescue to E. coli? Edits the frozen surface + invalidates the v2 lock. L2 warning shipped meanwhile | ask-user | high | med | low | -- |
| 6 | Investigate WHY a full-length rmtB sits at MIC<=1 in Klebsiella (silencing / expression / plasmid context) | research | med | high | high | days || 5 | Adopt an AMRrules-shaped per-entry schema for ONE catalog as a pilot (PMID + ECO evidence code + grade + limitations); costed against touching the frozen surface | propose | med | high | med | days |
<!-- project-state:end:candidate-actions -->
### Retired candidates (record)

Moved out of the ranked table 2026-09-28: these were completed/answered but still sat INSIDE
the marker region, and `advance_ranker` takes row 1 as `next_action` unconditionally -- so a
post-compaction `--advance` re-picked finished work (measured elsewhere: one candidate redone
five times). Kept verbatim; the verdicts are the record.

| # | Action | Class | Expected progress | Expected info gain | Uncertainty | Cost |
|---|---|---|---|---|---|---|
| 1 | DONE 2026-09-01 -- wiki/catalog_curation_procedure.md + tests/test_catalog_provenance.py (18). Resolves U3: per-ENTRY citation is NOT representable (bare set[str] catalogs); per-MODULE authority IS, and all 8 already pass -> a regression guard, not a migration | edit-local-code | med | med | resolved | -- |
| 2 | DECLINED 2026-09-01, retired as a candidate 2026-09-26 -- this repo's own Decisions Made records "HIV NNRTI measured and DECLINED (2026-09-01, loses to the free doubt layer)". The measured L2 doubt layer already flags a susceptible call for a V179F-class carrier without competing with L1, so curating catalog entries here buys nothing the free layer does not. Left OPEN by oversight and re-offered by --advance on every run since; retiring it is the documented replay-skip discipline (a candidate that is journaled done but still listed stays "next" forever) | propose | med | med | declined | -- |
| 3 | DONE 2026-09-02 -- 60 S-labelled carriers FOUND (first ever) over 20,816 labelled isolates; ALL 60 from ONE BioProject and killed by an aac(3) control -> LABEL_ARTIFACT. U1 SHARPENED, not retired | research | high | high | resolved | -- |
| 4 | DONE 2026-09-03 -- BV-BRC (independent on BOTH axes; 162/169 carriers new). 67 S carriers found; control verdict SPECIFIC_TO_RMT. Klebsiella PPV 0.475, E. coli 12/12 clean | research | high | high | resolved | -- |
| 5 | DONE 2026-09-03 -- resolved FREE via PD's AMR_genotypes (an AMRFinder call), joined on BIOSAMPLE not accession: CALLERS_AGREE 66/66; the rule would fire on all of them | run-tests | high | high | resolved | -- |
### Re-evaluation trigger
- **Default:** after any action class fires.
- **Family-specific:** re-evaluate the moment F-A produces a measured baseline — that is what unblocks this family.

## MVP Criteria
- `file-exists wiki/catalog_curation_procedure.md`
- `test-exit-0 uv run pytest tests/test_catalog_curation_procedure.py -q`

Attempt budget: 3.

## Allowed Action Classes (v0.2 placeholder — not enforced in v0.1)
- `propose` / `research` / `write-plan` / `run-tests` / `ask-user` / `stop` — auto; `edit-local-code` — per-action approval.

## Action Log
| # | Date | Action class | Description | Outcome |
|---|---|---|---|---|
| 1 | 2026-08-31 | propose | ledger created (project-init protocol applied by hand) | blocked_by doubt-layer-2026-08-31 |
| 2 | 2026-09-01 | edit-local-code | scripts/hiv_nnrti_mutant_catalog.py -- deconfounded NNRTI derivation | built; NNRTI was the only HIV class without one |
| 3 | 2026-09-01 | run-tests | measure curation vs the F-A doubt-layer baseline, 3 ways | NO-SHIP: every variant recovers < the free flag's 0.604 |
| 4 | 2026-09-01 | edit-local-code | fix self-to-self CompMutList parsing defect (L234L/K238K/M230M/R72R) | headline was flattering by 8->5 additions before the fix |
| 5 | 2026-09-01 | edit-local-code | C3: wiki/catalog_curation_procedure.md + tests/test_catalog_provenance.py | 4 conditions from 2 executed instances (gentamicin shipped / NNRTI declined); 1 enforced, 3 review discipline -- split stated explicitly |
| 6 | 2026-09-02 | run-tests | inverted rmt specificity hunt over PD AMR_genotypes + aac(3) project control | 60 counter-examples found and killed by the control (LABEL_ARTIFACT); PPV outside 146/146; v2 validation verified uncontaminated (0 overlap) |
| 6 | 2026-09-26 | edit-local-code | Retired candidate 2 ("Draft HIV NNRTI entries with citations") as DECLINED -- direct-Edit to the candidate table (no /project-state op exists for it), mirrored here per AC9 | The ledger's own Decisions Made already recorded "HIV NNRTI measured and DECLINED (2026-09-01, loses to the free doubt layer)", but the candidate row was left OPEN, so --advance re-offered it on every run since. Retiring it is the documented replay-skip discipline; the measured cost of not doing it is a candidate redone five times. catalog-curation now has exactly ONE genuinely open candidate (6: why a full-length rmtB sits at MIC<=1 in Klebsiella) plus one USER AUTHORITY row (7) [done:f27dbd43] |
| 12 | 2026-09-28 | propose | Drafted a HOLD recommendation on candidate #7 (restrict the gentamicin rmt rescue to E. coli) for user ratification | RECOMMEND HOLD -- the evidence MOVED since that row was written and now argues against acting. NCBI-PD shows Klebsiella rmt carriers 53R/0S across 12 BioProjects (largest share 0.264) which CLEARS the repo's own 0.60 source-diversity bar, while the BV-BRC over-call that motivated the row (PPV 0.475) FAILS that bar at 66% single-source concentration with 98.4% of its susceptible carriers from one study. Restricting would edit the FROZEN surface and invalidate the v2 lock on contradicted evidence. The L2 organism_scope warning already ships and states the contradiction, so the safe direction costs nothing. Remains a USER AUTHORITY call; not acted on | 
| 13 | 2026-10-05 | run-tests | dna-identify cross-check on the 16 Klebsiella x meropenem false negatives + 14 true-positive controls (Docker Mash; prediction registered BEFORE reading output, and the runner reports INDETERMINATE_CONTROLS_FAILED if the controls do not resolve so a uniformly-abstaining router cannot pass by accident) | CORROBORATED by an independent route. All 16 FN ABSTAIN (above_max_distance, 0.1129-0.1339 -- inside the 0.10849-0.13386 band thresholds.py records for K. aerogenes); 0 called klebsiella_pneumoniae. Controls 12/14 called klebsiella_pneumoniae at 0.0011-0.0090, an order of magnitude closer. PARTITION AGREEMENT WITH THE GENBANK LABELS 30/30, zero disagreements -- and the 2 abstaining controls are exactly the 2 K. aerogenes true positives the memo had flagged unexplained. HONEST SCOPE: identify is a CLOSED-SET router over 14 organisms so it establishes NOT-pneumoniae, not aerogenes specifically; and it is sequence-comparison, so it is independent of the ANNOTATION, not of the evidence class. Artifact wiki/meropenem_fn_identify_crosscheck_2026-10-05.json; runner scripts/meropenem_fn_identify_crosscheck.py |
| 14 | 2026-10-05 | research | Explain the 2 K. aerogenes TRUE positives the species audit left unexplained (offline, cached AMRFinder runs) | BOTH explained and they are NOT one class. GCA_003951185.1 is called R by ompK35_G41TfsTer32 -- a LONE PORIN truncation, its only counted carbapenem determinant. GCA_003951605.1 is called R by blaNMC-A, a genuine class-A carbapenemase. BEARS ON THE OPEN LONE-PORIN AUTHORITY FORK AND POINTS THE OTHER WAY: CLAUDE.md records all 3 AR Bank false positives as porin-only (arguing to stop counting a lone porin), but GCA_003951185.1 is a lone-porin call that is RIGHT -- dropping it converts a true positive into a false negative. n=1 against n=3: NOT offered as settling the question, but the fix now has a measured cost on the same arm and the decision should weigh both numbers, not the FP count alone |
| 15 | 2026-12-07 | stop | Resolved Pending Decisions row 3 (the gentamicin organism-scope authority call) by verifying the user's stated condition against the artifacts rather than acting on the grant. Read the two archive results, the independent-archive search, and the active lock manifest's own pinned-file list and cost record. | DECLINED, and the frozen surface is byte-unchanged: verify_lock re-verified ok=True, drifted=[], missing=[]. The restriction would have rested on the archive that fails our own source-diversity bar while the archive that passes it says 53R/0S, and it would have spent the Campylobacter N=426 accrual. The L2 organism_scope disclosure already ships and already refuses to state the PPV without naming the contradicting archive, which is the correct response to genuinely contradictory evidence: disclose, do not narrow. Full grounds + the revival condition are in the Decisions Made row. |
| 16 | 2026-12-24 | edit-local-code | /project-state --update-last-evaluation | Both named curation targets are RESOLVED and the family is effectively closed on measurement; the previous signal's 'blocked on F-A by construction' is SUPERSEDED, because F-A (the doubt layer) shipped and is what this family was measured AGAINST. Gentamicin rmt shipped under a v2 lock 2026-08-31 (E. coli N=131, sens 0.523 -> 0.892). HIV NNRTI curation was BUILT and then DECLINED 2026-09-01 on its own measurement: every variant recovers LESS than the free doubt layer's 0.604 incumbent, and a self-to-self CompMutList parsing defect had been flattering the headline from 8 additions to 5 before the fix. An inverted rmt specificity hunt found 60 counter-examples and killed all of them with an aac(3) project control (LABEL_ARTIFACT); PPV outside is 146/146 and the v2 validation is verified uncontaminated (0 overlap). The organism-scope authority call was DECLINED 2026-12-07 by verifying the user's stated condition against the artifacts rather than acting on the grant. Only C3 (the curation procedure itself) remains, and it is lower-value now the first candidate was rejected on measurement. NOTE: the Open Questions section still asks C1 and C2, which this ledger's own Pending Decisions record as RESOLVED. Signal covers rows 1-15. |
| 17 | 2026-12-24 | edit-local-code | Marked Open Questions C1 and C2 ANSWERED -- this ledger's own Pending Decisions already record both as RESOLVED, so the section was asking the reader two questions the file answers four rows below (AC9 direct-Edit + this mirror; Open Questions has no op) | AC9 direct-Edit plus this mirror. Old text preserved inline as a visible correction rather than deleted. |
<!-- project-state:end:action-log -->

## Open Questions for User
- **C1 -- ANSWERED 2026-09-01 by MEASUREMENT, not authority.** May a curated biological fact enter the shipped `hiv_amr.py`? It may, and it should not here: data-derived curation LOSES to the free doubt layer on every variant tested (recovery 0.000-0.500 against the 0.604 incumbent), so the question was settled by the measurement rather than by a grant. Recorded in this ledger's own Pending Decisions.
- **C2 -- ANSWERED 2026-08-31: AUTHORIZED AND SHIPPED.** Is the gentamicin v2 lock authorized? Yes -- user-authorized and deployed with `symbol_rescue` plus a NEW lock manifest (`wiki/prospective_lock_manifest_2026-08-31.json`), taking E. coli N=131 sensitivity 0.523 -> 0.892. The v1 lock and the 2026-06-13 reproducibility freeze are RETIRED, not broken. Recorded in this ledger's own Pending Decisions.

## Last Evaluation (v0.2 placeholder — not enforced in v0.1)
- **Date:** 2026-12-24
- **Progress signal:** Both named curation targets are RESOLVED and the family is effectively closed on measurement; the previous signal's 'blocked on F-A by construction' is SUPERSEDED, because F-A (the doubt layer) shipped and is what this family was measured AGAINST. Gentamicin rmt shipped under a v2 lock 2026-08-31 (E. coli N=131, sens 0.523 -> 0.892). HIV NNRTI curation was BUILT and then DECLINED 2026-09-01 on its own measurement: every variant recovers LESS than the free doubt layer's 0.604 incumbent, and a self-to-self CompMutList parsing defect had been flattering the headline from 8 additions to 5 before the fix. An inverted rmt specificity hunt found 60 counter-examples and killed all of them with an aac(3) project control (LABEL_ARTIFACT); PPV outside is 146/146 and the v2 validation is verified uncontaminated (0 overlap). The organism-scope authority call was DECLINED 2026-12-07 by verifying the user's stated condition against the artifacts rather than acting on the grant. Only C3 (the curation procedure itself) remains, and it is lower-value now the first candidate was rejected on measurement. NOTE: the Open Questions section still asks C1 and C2, which this ledger's own Pending Decisions record as RESOLVED. Signal covers rows 1-15.
