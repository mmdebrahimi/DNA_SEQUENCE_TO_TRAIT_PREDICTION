# Plans Index
<!-- Auto-maintained by /save-plan. Do not edit manually. -->

## [plan_file: executed_plans/Genome_Map_Virulence_Overlay_Plan/technical-plan.md] 2026-06-19
**Summary:** Genome-map v1 5th overlay tier — `virulence-determinant`: where a curated VirulenceFinder allele is present in ONE E. coli/Shigella genome, surface it behind the SAME coordinate-join integrity gate + a presence-only wall as the AMR determinant tier (presence, never a learned pathogenicity claim), with the deterministic pathotype-resolver call shown SEPARATELY as the genome-level overlay. Offline-degrades without blastn; D:-free on this host (native blastn + committed VF DB).
**Key decisions (v2, post-/brainstorm — 3 criticals folded):**
- C1: `genome_pathotype_call` mirrors the FULL deployed `resolve_call` contract (qc_pass from `assembly_qc.qc_verdict` + `support_gene_count` AND `cross_axis_support` from a per-gene-coverage map) — else a low-QC genome silently over-claims COMMENSAL/CONFIDENT. `insufficient_context` only when FASTA/VF unavailable.
- C2: the tier surfaces ALL called VF alleles (DB has 4942; cluster mapping keeps ~23) — only clustered hits feed the resolver; capture the DB SHA; tier label says "curated VF allele present", not pathotype.
- C3: `run_canonical_vf` gains an `all_hits` coord-retaining mode (best-hit + `-max_target_seqs 5` lost tandem copies) + interval dedup.
- Empirically-pinned coord-join: `makeblastdb` WITHOUT `-parse_seqids` → `sseqid` = the exact FASTA header = the same token AMRFinder reports → the shared `build_contig_name_map` works for both overlays (`-parse_seqids` would mangle it); minus-strand normalize; LIVE integration fixture pins it.
- M1 non-unique-contig detection + M2 VF metrics ISOLATED from the AMR `all_joins_symbol_fallback` + the AMR GO/NO-GO spike gate. New `virulence_organism_in_scope` helper (E.coli/Shigella). Frozen AMR surface byte-untouched (READ-only).

**Status:** executed — shipped 2026-06-21. Open Q A/Q5 ratified YES (pathotype call included, C1 QC-gated) + Q B ratified AMR-wins. All 5 steps landed; 26 new tests (1494 passed, 0 regressions excl. test_models_foundation; frozen AMR surface byte-unchanged). Live verification on cached E. coli ST131 (GCA_002180195.1) via native blastn + committed VF DB: virulence_status=FULL, 27 virulence-determinant features (2690/2691 high-confidence coord joins, 0 symbol-fallback), all-called-allele coverage incl. unclustered (terC/iucC/sat/iha/gad) + tandem copies (terC×2, gad×2), genome pathotype call ExPEC_COMPATIBLE/LOW_CONFIDENCE (separate), DB sha e94e6c6d4dae1ca6; AMR side unchanged (23 determinant-phenotype features). New module `dna_decode/genome_map/virulence_overlay.py`; `vf_runner.run_canonical_vf(all_hits=True)` + `per_hit`/`db_sha`; tier `virulence-determinant` at TIER_PRECEDENCE[1]; `scripts/genome_map.py --no-virulence`.

---

## [plan_file: plans/Two_Machine_Operating_Contract.md] 2026-05-26
**Status:** active (in force; first production test = cef audit-aware closeout integration)
**Summary:** Durable operating contract between Codex (Precision 7780) + Claude (GTX 860M). Ratifies Codex's 2026-05-26 division-of-labor proposal + 5 amendments from same-day /brainstorm round.
**Key decisions:**
- 2 lanes: Codex = execution; Claude = discovery + planning + contract-lock conversion
- Handoff gate = workflow STATE (not a permanent 3rd lane) with 5 mandatory checks (push status / pull / sync check / locked-parameter coverage / contract tests run)
- `Contract Locks` section mandatory in every locked-design memo; each parameter MUST point to a regression test OR `KNOWN_DIVERGENCE_TARGETS` marker; empty target = unacceptable
- Single-commit rule: lock + enforcement target land in the SAME commit (historical splits grandfathered)
- Source-of-truth artifact ownership (NOT author): Claude owns planning contracts; Codex owns execution artifacts; cross-lane proposals land as `provisional`
- 5 falsification triggers in §6 (the contract's own falsification test)
- Pinned by 8 self-tests at `tests/test_two_machine_operating_contract.py`

---

## [plan_file: plans/EP_4_Pathotype_Idea_Anchor_Draft.md] 2026-05-26
**Status:** candidate (pre-staged; trigger = cef audit-aware closeout pushes to origin)
**Summary:** Ready-to-paste `/idea-anchor` candidate sentence for E. coli pathotype prediction (Rank 1 EP-4 entry per `plans/EP_4_Non_AMR_Phenotype_Candidates.md`). Bridges the scoping memo to the actual planning-chain invocation.
**Key decisions:**
- Sentence shape mirrors v1 "Honest AMR resistance predictor" framing: genome FASTA → multiclass pathotype call (EPEC/EHEC/ETEC/UPEC/EAEC/commensal) + audit-grade provenance + CGE VirulenceFinder side-by-side comparison
- CGE VirulenceFinder benchmark choice is the direct analog of AMRFinderPlus comparison for AMR
- Concentrated mechanism (pathotype = acquired-gene clusters) → reuses NT mean-pool + XGBoost architecture per 2026-05-17 cross-drug finding
- 3 pre-emptive risks named: label inconsistency on EnteroBase, multiclass audit-framework extension, external-benchmark-discipline-lift decision

---

## [plan_file: plans/Cef_Audit_Aware_Packet_Design.md] 2026-05-26
**Status:** active (IN FLIGHT on Precision 7780 per Codex 2026-05-26 ask)
**Summary:** Smallest-credible design for the cef audit-aware closeout that matches cipro release discipline without reopening broader scope. 5 artifacts; ~3.5-4 hr Precision 7780 compute; zero MODEL architecture change + one new drug-agnostic merge component (~150-300 LOC).
**Key decisions (post-/brainstorm revision 2026-05-26):**
- D1: `signal_quality = clean_count / len(merged)` (matches cipro; not heuristic clean/(clean+opacity+suspect))
- D2: SUSPEND threshold LOCKED at 0.40 (matches cipro 2026-05-17 calibrated value; supersedes heuristic 0.50)
- D3: 4 canonical example strains: R + S + 562.28389 (FP miss) + 562.7695 (FN miss) — both misses surfaced for release honesty
- D4: Pre-committed release-wording branches per verdict (RUN_FULL_AND_CLEAN / MIXED / SUSPEND_CONDITION_4)
- D5: JSON schema contract pinned to `pipeline._load_audit_verdict`'s expectations: top-level `gate_verdict` + per-strain `noise_class` + `mic_tier` + `primary_mechanisms` (plural list) + `co_resistance_modifiers`
- D6: After this ships → EP-4 pathotype prediction is the next jump per the trait-decoding roadmap

---

## [plan_file: plans/Trait_Decoding_Roadmap.md] 2026-05-26
**Status:** candidate (long-horizon spine; doesn't fire as a single execution)
**Summary:** Connective tissue between current v0/v0.1 ship state and original 2026-05-11 goal ("DNA input → phenotype/trait identification at gene level"). 7 phases with per-phase terminal claims + dataset prerequisites + architecture-transferability bets + phase-transition gates.
**Key decisions:**
- Phase 0 (cipro cached) ✓ → Phase 1 (cipro genome-input) ✓ → Phase 2 (multi-drug E. coli; cef in flight) → Phase 3 (multi-organism Klebsiella) → Phase 4 (non-AMR bacterial phenotypes; pathotype prediction recommended) → Phase 5 (multimodal DNA + image/RNA) → Phase 6 (eukaryotic; fungal → plant → human GWAS)
- Each phase requires `/idea-anchor + /project-init` when it fires
- Phase ∞ (decode arbitrary trait from DNA) is aspirational; not a literal target

---

## [plan_file: plans/EP_4_Non_AMR_Phenotype_Candidates.md] 2026-05-26
**Status:** candidate (gated on cef audit-aware closeout)
**Summary:** First conceptual jump out of AMR per the trait-decoding roadmap Phase 4. Surveys 6 candidate bacterial non-AMR phenotypes (growth rate / pathotype / biofilm / plasmid stability / lactose / metabolic auxotrophy) + ranks.
**Key decisions:**
- Rank 1: **pathotype prediction** (EnteroBase substrate; multiclass EPEC/EHEC/ETEC/UPEC/EAEC/commensal) — concentrated mechanism + huge public dataset + clinical relevance + minimal architectural change
- Rank 2: biofilm formation (mixed mechanism; defer until EP-1.5 architecture decision)
- Rank 3-6: skipped — too AMR-adjacent OR too easy OR no buyer signal

---

## [plan_file: plans/Cef_V0_1_Promotion_Slice_Plan.md] 2026-05-26
**Status:** partially superseded (by plans/Cef_Audit_Aware_Packet_Design.md Steps 2-5)
**Summary:** Pre-execution cef promotion plan. PARTIALLY superseded by Codex's overnight ship (Codex went bigger than mini N=12 reuse — built fresh 67-strain cohort) + the higher-fidelity Cef_Audit_Aware_Packet_Design.md.

---

## [plan_file: plans/DNA_Decoder_v0_1_Genome_Input_Cipro_Plan.md] 2026-05-25
**Status:** executed (Codex on Precision 7780; cross-path concordance 4/4)
**Summary:** Codex's authoring of the v0.1 cipro genome-input slice 1 plan; shipped 2026-05-25 with full validation.

---

## [plan_file: plans/Post_V0_EP_Ladder_Plan.md] 2026-05-25
**Summary:** LOCKED EP ladder from cipro v0 (step 0) toward the long-term goal "DNA input → phenotype/trait identification at gene level." Convergent recommendation across 3 /brainstorm + 1 /probe + 1 /review rounds. Supersedes the misframed "Commercial Discovery Prerequisites" draft from earlier this session (NOT saved).
**Key decisions:**
- D1: Use Evidence Packet labels (EP-0, EP-1A/B/C, EP-1.5, EP-2, EP-2.5, EP-3) per the 2026-05-15 framing reset; "Phase" labels stay retrospective-only.
- D2: Each EP has an explicit terminal claim to bound scope (resolves the 2026-05-11 unbounded "decode any DNA" problem per-EP).
- D3: EP-2 (multi-drug) forks by mechanism class — cef (concentrated) reuses v0 arch; tet (distributed) requires EP-1.5 architecture decision first.
- D4: EP-1C honest-output framework generalization is its own EP, not background.
- D5: EP-1B external benchmark is its own EP (10 public AST-labeled E. coli genomes vs AMRFinderPlus + RGI).
- D6: EP-4+ (non-AMR / eukaryotic / multimodal) = separate `/idea-anchor + /project-init` cycles per paired dataset; NOT roadmap commitments.
- D7: "Commercialize" REMOVED from ladder — it's a downstream outcome, not a development phase.

---

## [plan_file: plans/v1_Horizon_Framing_Plan.md] 2026-05-24
**Summary:** Drafts the "AI DNA decoder tool at maturity" framing as input for a future `/idea-anchor` + `/project-init` cycle. Resolves the long-overdue Pending Decisions row from 2026-05-17 ("/idea-anchor + /project-init proper entry"). NOT auto-invoking those skills; producing the candidate sentences + scoping doc the user can run them against. 3 candidate framings (1=Honest AMR predictor, 2=Bacterial G2P platform, 3=Multimodal decoder) + 7 open questions + ready-to-paste /idea-anchor invocation.
**Key decisions:**
- D1: 3 framings cover narrow / medium / broad scope; user picks one before /idea-anchor fires
- D2: Recommended Framing 1 (Honest AMR resistance predictor) — tightest alignment with v0 + v0.1 paths, honest-output discipline as moat
- D3: v1 success criteria (6 hard gates) + v1 explicit non-goals + v2+ horizon candidates
- D4: Pending answers from user on framing / timeline / compute / honest-output gate / ship vehicle / license / co-authorship

---

## [plan_file: plans/v0.1_Ingestion_Contract_Plan.md] 2026-05-24
**Summary:** v0.1 ingestion contract covering BOTH candidate paths (Path G = real-genome-input cipro decode; Path C = cef-cached expansion). Planning-only. 7 design decisions + 5 risk flags + 5-wave sequencing.
**Key decisions:**
- D1: Both paths share the v0 JSON output schema (additive, not breaking)
- D2: leave_one_accession_out CV mandatory for any new training
- D3: Top-K=10 mechanism recovery is target, NOT hard gate (matches v0 relock)
- D4: Path G compute defaults to Precision 7780 (GTX 860M can't fit NT v2 100M)
- D5: Path C gated on BV-BRC cef categorical-MIC feasibility check
- D6: --audit-merge-json required for canonical reporting (carries from v0)
- D7: Per-genome scoring; batch mode is v0.2+

---

## [plan_file: plans/Cipro_Post_Falsifier_Ship_Path_Technical_Plan.md] 2026-05-22 (EXECUTED 2026-05-23)
**Summary:** Verdict-conditional ship-path plan locked the response to all 4 falsifier outcomes BEFORE results landed. Codex on Precision 7780 ran the falsifier 2026-05-23 — verdict FAIL. Step F (FAIL branch) fired: v0 shipped 2026-05-24 with documented scope-limit. v0 spec RELOCKED to match the cached-strain implementation. Pre-commitment discipline (verdict-vs-budget LESSON 2026-05-14) prevented motivated-reasoning around the FAIL result.
**Key decisions (executed):**
- D1: Pre-commit verdict-conditional response before results land
- D2: PASS + FAIL both ship v0 — only attribution_scope_confidence default differs (FAIL fired)
- D3: Saturation gate + lineage-confound are co-causes, not either/or
- D4: Mash-cluster gated on PASS — DID NOT FIRE (verdict was FAIL)
- D5: Pre-written commit-message templates per branch
- D6: Schema lock between Codex's runner + Claude's consumer

---

## [plan_file: wiki/cipro_bounded_falsifier_coordination_plan_2026-05-22.md] 2026-05-22
**Summary:** Comprehensive coordination plan for the cipro bounded-falsifier experiment between Claude (GTX 860M laptop) + Codex CLI (Precision 7780, RTX 3500 Ada). Codex executes the falsifier; Claude owns subset selection + leakage check + scope-limit doc template. 12 sections covering roles, naming convention, 12-strain subset (4 ERS control / 4 ELX-family failure / 4 all-negative-Δ), parallel leakage check (<5s), diagnostic exports spec (saturation_flag via baseline_proba_R + max_abs_delta), Mash-cluster gating, v0 ship-or-document-scope-limit fork, verdict matrix.
**Key decisions:**
- D1: 12-strain subset = 3 buckets × 4 strains, each testing a distinct failure mode (control / failure / negative-delta)
- D2: Leakage check on `GCA_025200635.1` runs BEFORE/PARALLEL to falsifier, blocks interpretation if LOSO same-genome leakage present
- D3: Diagnostic exports add logit deltas + max-abs-Δ across all genes — disambiguates saturation from lineage confound (the gap /brainstorm caught)
- D4: Mash-cluster work GATED on PASS verdict only — saturation diagnosis supersedes
- D5: FAIL path ships v0 WITH documented `attribution_scope_confidence` field — symmetric success outcome per north star
- D6: Codex owns runner mechanics; Claude owns subset + leakage check + v0 scope-limit doc; disagreements default to Codex's spec on runner, Claude's plan on subset

---


## [plan_file: Phase2_Framing_Brainstorm_Technical_Plan.md] 2026-05-17
**Summary:** Apply 5 /review edits to `plans/Phase2_Framing_Brainstorm_Plan.md` to convert it from "framing brainstorm with implicit preference" → "framing brainstorm with explicit 3-candidate slate + decision gates." User-confirmed scope: add classifier-tier Candidate 3; Candidate 1 merge sentence permits Months-including-Databricks budget. 2 steps, documentation-only.
**Key decisions:**
- D1: Documentation-only plan — no code changes; downstream code work after /idea-anchor + /project-init in separate session
- D2: Third candidate is classifier-tier (post-feasibility-census A1), not exit-tier — user-confirmed via AskUserQuestion
- D3: Candidate 1 merge sentence permits full-budget scope (Months including Databricks) — user-confirmed
- D4: Strip `(preferred)` label; framing brainstorm exposes choice, doesn't pre-rank
- D5: Open Questions Q1-Q3 promoted to gate (heading + intro paragraph)
- D6: Honest Read on User Intent reframed as hypothesis-to-confirm, not premise

---

## [plan_file: Phase2_Framing_Brainstorm_Plan.md] 2026-05-17
**Summary:** Pre-/idea-anchor ideation pass capturing the Phase 2 anchor search space, axis critique (A1-D3), missing anchors, and 2 candidate /idea-anchor sentences after Phase 1 closeout 2026-05-17.
**Key decisions:**
- D1: Axis menu structured by tier (Product / Research / Horizon / Meta), not by topic — makes timeframe + artifact + success-metric trade-offs visible
- D2: Generative-ideation v2.1 payload pattern — output is critique + generation in one round (axis critique + missing anchors + cross-domain analogs + sub-problem decomposition + 2 candidate anchors + user-intent read)
- D3: Stopping discipline preserved — brainstorm produces framing options NOT commitments; no Phase 2 experiment fires; fresh /idea-anchor + /project-init required before action
- Preferred candidate: audit-first AMR evidence-packet system absorbing A2 (audit-as-product) + B2 (4th-mechanism falsifier) + label-quality cartography
- Honest user-intent read: epistemic infrastructure (knowing when evidence is valid), not AUROC chasing

---

## [plan_file: EP1_EP2_Cross_Drug_Synthesis_Plan.md] 2026-05-17
**Summary:** Single-deliverable plan to write the cross-drug architectural-finding synthesis from EP1 (cipro) + EP2 (cef + tet). Closes Phase 1 evidence collection internally. External publication deferred per EP1 closeout discipline.
**Key decisions:**
- D1: One deliverable (`wiki/ep1_ep2_cross_drug_architectural_finding_*.md`); no new code
- D2: Internal scope only (PC1=`internal_closeout` unchanged)
- D3: Defined stopping rule — synthesis closes Phase 1 evidence collection
- D4: Residual uncertainty explicitly listed (cef mechanism question, tet failure-mode disambiguation, Stage 1 architectural verdict, BV-BRC cef feasibility, per-gene NT windows, Bakta annotation, mean+max preflight v3)
- D5: Cef cross-tab from `Cef_Mechanism_Audit_Plan.md` cited as corroborating evidence ONLY; synthesis stands without it

---

## [plan_file: Cef_Mechanism_Audit_Plan.md] 2026-05-17 (revised post-brainstorm round 3 — reduced to 3 steps)
**Summary:** Smoke-runner bug fix + per-strain JSON sidecar + cheap cef NT-vs-mechanism cross-tab diagnostic. Reduced 2026-05-17 from 8 steps to 3 after /brainstorm round-3 framing critique caught scope re-inflation, threshold substitution, Mash-clade-at-N=12 degeneracy, and "rigor theater" evidence-object pattern. The cef audit is now appendix-tier corroborating diagnostic, NOT a decision-bearing framework — the cross-drug architectural finding is captured in EP1+EP2 verdicts; primary deliverable moved to `plans/EP1_EP2_Cross_Drug_Synthesis_Plan.md`.
**Key decisions:**
- D1: Cef audit is appendix-tier, NOT decision-bearing (round-3 reframing)
- D2: Smoke-runner bug fix + JSON sidecar is the only load-bearing step (serves future EPs beyond cef)
- D3: Dropped framework discipline disproportionate to N=12 — PC pre-conditions, Mash-clade baseline, evidence-object schema, attribution preflight, 4-cell decision matrix all DROPPED
- D4: External publication still deferred per EP1 closeout
- 3-step structure: Step 1 (bug fix + JSON sidecar) → Step 2 (re-fire cef smoke) → Step 3 (NT-vs-mechanism cross-tab; appendix-tier interpretation only)
- Plan revision history: v1 (rejected 11 steps) → v2 (3 steps) → v3 (re-inflated 8 steps after round-2 detail accumulation) → v4 (this revision, 3 steps after round-3 framing critique)

---

## [plan_file: Cipro_Decision_Bundle_Technical_Plan.md] 2026-05-17
**Summary:** Implementation blueprint for the post-SUSPEND_CONDITION_4 decision bundle, scoped down per /review reductions: collapse Tier 0 Steps 1-2 into one script, drop Bakta + circular variants, defer mean+max preflight v3.
**Key decisions:**
- 12 steps across 5 waves: Wave 0 (3 parallel foundation refactors) → Wave 1 (5 parallel test+consumer) → Wave 2 (2 parallel tests) → Wave 3 (manual census+manifest run) → Wave 4 (conditional label-sensitivity LOSO)
- Critical path: Step 1 → Step 7 → Step 9 → Step 11 → Step 12 (5 waves; 3 code + 2 runtime); max parallelism = 5 agents (Wave 1)
- /review reductions absorbed: collapse census + manifest into one script (Step 7), drop Bakta smoke + mechanism completeness + 3 of 5 manifest variants + --ignore-gate flag, defer mean+max preflight v3 to a conditional follow-up
- Pre-conditions PC1 (D9 framing lock) + PC2 (D4 numeric threshold) are user-locked BEFORE Wave 3 runs (not enforced by code)
- Source plan drift flagged: `plans/Cipro_Decision_Bundle_Plan.md` still contains un-reduced spec; should be edited in-place before /execute-plan per 2026-05-14 HIGH-salience lesson

---

## [plan_file: Cipro_Decision_Bundle_Plan.md] 2026-05-17
**Summary:** Tier-0 cheap decision bundle on N=38 + BV-BRC MIC census, fired BEFORE any Databricks burst or per-gene NT diagnostic. Replaces the rejected binary Path A vs Path B framing after SUSPEND_CONDITION_4 verdict landed 2026-05-17.
**Key decisions:**
- D1: Replace binary A/B with 4-tier decision bundle (Tier 0 cheap → Tier 3 large spend gated)
- D2: BV-BRC census must cover multiple phenotype policies (HIGH_R/HIGH_S + CLSI-strict + EUCAST-strict)
- D3: Frozen label-policy manifest before any relabeling experiment (single source of truth, no hand-coded overrides)
- D4: Primary estimand for relabeling = per-strain error concentration + rank-order stability, NOT max AUROC
- D5: Mean+max attribution preflight v3 is a closeout falsifier (Tier 1), not a fork-decider
- D6: Curated baseline informational run needs 3rd verdict field `given_suspended_gate: INFORMATIONAL_ONLY`
- D7: Bakta 4-strain smoke selection requires a negative-control strain (borderline_S no-mech)
- D8: Mechanism completeness — AMRFinder differential test first, manual blastn only on discordant rows
- D9 (open tradeoff): Phase 1 EP1 deliverable framing ("publish" vs "ship working classifier") affects Tier 2/3 weights — user must lock before Tier 3 fires

---

## [plan_file: Return_Decision_Tree_Patch_Plan.md] 2026-05-16
**Summary:** Apply the /review synthesis's 3 surgical correctness fixes + structural restructure to `wiki/return_decision_tree_2026-05-16.md`, plus the one-line `-u` flag fix to `run_stage1b_detached.bat`. Implementation-ready under 4 steps; max parallelism 2 (doc + bat are independent).
**Key decisions:**
- D1: Eng correctness patches come FIRST, restructure SECOND (sequenced Step 1 → Step 2 because both modify the same doc file)
- D2: `-u` flag (not `PYTHONUNBUFFERED=1` env var) for the .bat fix — explicit + tighter blast radius
- D3: Merge enumerated 8 sub-steps into 4 actual steps; adjacent same-file ops serialize anyway
- D4: Don't touch the running Stage 1b process; Step 3 affects FUTURE relaunches only

---

## [plan_file: Sidework_Sequence_Ship_Path_Plan.md] 2026-05-13 (decisions locked 2026-05-14)
**Summary:** Delta from `Sidework_Sequence_Plan.md` after `/review` (2026-05-13) + post-save `/brainstorm` (2026-05-14). Resolves the load-bearing B-scope problem (B-B locked: drop clade-only from smoke; 12 unique MLST → singleton clades make clade-only degenerate). Fixes deterministic-hashing reproducibility bug. Narrows ARCHITECTURE.md to per-line judgment. Locks --per-class=20. Excludes wiki/GATE_A_REPORT.md from C scope.
**Key decisions (all locked 2026-05-14):**
- B-resolution = B-B (drop clade-only from smoke; 4 variants) (D1)
- Step C scope = 13 files (11 originals + LESSONS_LEARNED + docs/ARCHITECTURE.md with per-line judgment); wiki/GATE_A_REPORT.md NOT in scope (D2)
- Step C is edit-then-stage, not stage-only (D3)
- `mlst_to_clade_id` helper lives in `dna_decode/data/cohort.py` (D4)
- Test scope = 1 parametrized in tests/test_data_cohort.py + 1 integration in tests/test_pipeline_cli.py (both files exist; extend) (D5)
- Drop `fallback_counter: dict`; use deterministic hashing (D6)
- Multi-scheme MLST + scheme-collision: scheme-aware tuple hash via `zlib.crc32` (NOT Python `hash()` — process-salted) (D7)
- Step M demoted out of wave graph (D8)
- Time-box C to 30 min (D9)
- B commit message includes numerical before/after of clade-only AUROC (D10)
- Post-populate slow tests gate the smoke gate (D11)
- Step D `--per-class 20` locked (N=40 with 5R margin) (D12)
- Register `slow` pytest marker (D13)

---

## [plan_file: Sidework_Sequence_Plan.md] 2026-05-13
**Summary:** Ordered work to do while NT v2 100M populate runs in background (~45 min remaining). Brainstorm-revised after Codex critique surfaced under-scoped C, mixed-scope TODOS hunks, and B's deeper-than-15-min reality.
**Key decisions:**
- Sequence A → C → E → B; D optional last (D1)
- C scope = current-state files only; skip archived plans + project_state snapshots (D2)
- TODOS.md hunk staging via `git add -p` across A, C, E (D3)
- B = narrow scope (helper extraction + unit test); defer per_clade_baseline strain-keying (D4)
- pytest discipline during populate = CPU-only target tests via `-m "not slow"` (D5)
- Auto-memory user_environment.md update is separate from C (D6)

---

## [plan_file: Phase2_Decision_Gate_Plan.md] 2026-05-13 (Step 1/2 updated 2026-05-14 for B-B lock)
**Summary:** Split the originally-conflated "12-strain decision gate" into a 12-strain smoke/falsification gate (4 variants, clade-only dropped per B-B lock 2026-05-14) + a tiered N=50 → N=150 staged decision gate (local screen → Databricks burst). Stage 2 acceptance: NT ≥ best classical + 5 pp AUROC AND top-10 NT attribution includes gyrA / parC / parE (biological-plausibility check).
**Key decisions:**
- 12-strain = smoke gate, tiered N=50 → N=150 = staged decision gate (D1)
- Fix clade-only `hash(mlst) % 10` placeholder BEFORE running smoke gate (D2)
- Keep 12-strain smoke at existing 5 variants — no RF/TabPFN/SNP-table additions yet (D3)
- Document the smoke result as smoke, not decision (D4)
- Tiered Option-C threshold: N=50 local screen "any positive lift" → N=150 Databricks "5 pp + biology check" (D5)
- TODOS additions for 4 deferred /research items; SNP-table scope corrected to "parse AMRFinderPlus POINT* rows" per Codex 2026-05-13 (D6)

---

## [plan_file: NT_Deferral_Docs_Cleanup_Ship_Path_Plan.md] 2026-05-13
**Summary:** Scope-tightened delta from `NT_Deferral_Docs_Cleanup_Plan.md` after `/review` synthesis — drops D1's `/save-plan` hedge (already disproven on disk), trims the over-prose `[BLOCKED]` bullet, sharpens the deferral annotation, attempts cheap NT revision retrieval before recording the gap, and adds an explicit untracked-file staging note.
**Key decisions:**
- Drop the `/save-plan` hedge — direct manual edit only (D1)
- Trim `[BLOCKED]` bullet to ≤3 sentences + separate Environment line (D2)
- Attempt NT revision retrieval before recording the gap (D3)
- Sharpen "gate failed" → "equivalence test failed at model load" (D4)
- Step 3 explicit `git add` reminder for untracked plan file (D5)

---

## [plan_file: NT_Deferral_Docs_Cleanup_Plan.md] 2026-05-13
**Summary:** Docs-only follow-up to commit `d4a4652` — apply the three issues surfaced by `/brainstorm` against the just-shipped NT AutoModel refactor deferral: stale plans-index, conflated TODOS scope, missing reproducibility metadata.
**Key decisions:**
- Re-run `/save-plan` before manual index edit (D1)
- Split the TODOS entry into specific (BLOCKED) + general (OPEN) (D2)
- Lean reproducibility metadata, one line (D3)
- Diagnostic spike deferred, NOT killed (D4)

---

## [plan_file: Audit_Calibration_NT_AutoModel_Ship_Path_Plan.md] 2026-05-13
**Summary:** Scope-reduced delta from `Audit_Calibration_NT_AutoModel_Plan.md` after `/review` synthesis — 5 steps / 4 waves → 2 commits, 2 waves. Drops dual-verdict columns (institutionalization risk), drops wiki update (no text to replace), splits NT refactor into a separate gated commit (equivalence test required).
**Key decisions:**
- Asymmetric warning banner replaces dual-verdict columns (D1)
- Drop wiki/GATE_B_REPORT.md update entirely (D2)
- Split NT refactor into a separate, gated commit (D3)
- Keep default-semantics test as the regression lock (D4)
- thresholds_block(rules) helper, not inline string list (D5)
**Status:** Commit 1 shipped (473b8eb); Commit 2 deferred 2026-05-13 — equivalence test failed at model load (AutoModel.from_pretrained state_dict mismatch on NT v2 100M trust_remote_code checkpoint). See plans/NT_Deferral_Docs_Cleanup_Plan.md and TODOS.md [BLOCKED] NT AutoModel swap.

---

## [plan_file: Audit_Calibration_NT_AutoModel_Plan.md] 2026-05-13
**Summary:** Fix a credibility bug in the just-shipped audit cohort generator (`scripts/audit_cohort.py`) — the "GO" verdict was emitted under silently-relaxed thresholds; defaults produce "WARN" — AND simultaneously replace `NucleotideTransformerModel`'s `AutoModelForMaskedLM` with `AutoModel` to eliminate the `output_hidden_states=True` workaround.
**Key decisions:**
- Audit report header MUST surface threshold values (D1)
- Two verdict columns — Phase 1 production + Gate B infra-only (D2)
- Pin default semantics in tests (D3)
- NT switches to `AutoModel`, not `AutoModelForMaskedLM` (D4)
- Pooling-strategy tag stays "single_seq_mean" (D5)
**Status:** Commit 1 shipped (473b8eb); Commit 2 deferred 2026-05-13 — equivalence test failed at model load (AutoModel.from_pretrained state_dict mismatch on NT v2 100M trust_remote_code checkpoint). See plans/NT_Deferral_Docs_Cleanup_Plan.md and TODOS.md [BLOCKED] NT AutoModel swap.

---

## [plan_file: BVBRC_Genome_Metadata_Adapter_Plan.md] 2026-05-12
**Summary:** Wire `BVBRC_genome.csv` (BV-BRC Genomes-tab export) into the cohort path as a new adapter module, bypassing the wrong-contract `pilot.fetch_ncbi_assembly_quality` scaffold and feeding the existing `--assembly-metadata` wire that `cohort.candidates_from_bvbrc_ast` already accepts.
**Key decisions:**
- Bypass the scaffold instead of implementing it (D1)
- New CLI flag rather than overloading existing `--assembly-metadata` (D2)
- Coverage-log line surfaces ID-namespace mismatches early (D3)
- `fetch_ncbi_assembly_quality` stays scaffolded (D4)

---

## [plan_file: Ecoli_G2P_Phase1_Closeout_Plan.md] 2026-05-12
**Summary:** Wrap up the stalled `/execute-plan` epilogue for `Ecoli_G2P_Phase1_Ship_Path_Plan.md` — toolchain restore, doc reconciliation, first authoritative test pass, archive, state cleanup, push, final report.
**Key decisions:**
- Selective expansion over hold scope (D1)
- Real-data validation = Phase 2 entry criterion, not Phase 1 closeout (D2 — pending)
- Toolchain restore approach: uv vs pip (D3 — pending)
- Archival convention: status-header + git tag recommended (D4 — pending)
- `/documentation` before commit (D5)
- Retrospective re-derivation, not skip (D6)
- Test outcome recorded, not gated (D7)
- Delete both state files at end (D8)
- `.claude/execute-plan-state/` added to `.gitignore` (D9)

---

## [plan_file: Ecoli_G2P_Phase1_Ship_Path_Plan.md] 2026-05-12
**Summary:** Contracted path to ship Phase 1 of `Ecoli_G2P_Platform_Technical_Plan.md`. Captures the `/review` synthesis verdict (HOLD scope + selective contraction within remaining steps) plus the deferred Wave 3.5 hardening fixes from the post-Wave-3 `/brainstorm`. Estimated remaining work: ~700 LOC across 5 implementation steps + 4 hardening edits.
**Key decisions:**
- HOLD scope, do not expand (D1)
- Reorder — Step 15 (smoke + fixtures) BEFORE Step 14 (CLI) (D2)
- Step 14 collapses to one `scripts/pipeline.py` with subcommands (D3)
- Step 13 visualization uses matplotlib + TSV export, NOT pygenometracks (D4)
- Step 17 leaderboard collapses to a shell loop over `pipeline.py train` (D5)
- Step 16 docs trimmed to README + ARCHITECTURE.md only (D6)
- Apply Wave 3.5 hardening BEFORE Step 14 wiring fires (D7)
- Add quantization-fidelity micro-step (selective addition) (D8)

---

## [plan_file: Gene_Presence_AUROC_Bug_Fix_Plan.md] 2026-05-14
**Summary:** Strengthen the diagnostic, confirm the strain-unique-identifier-domination hypothesis on real data, then add a `gene_symbol` column to `AnnotationTable` so the gene-presence smoke variant returns a non-degenerate AUROC at N=12.
**Key decisions:**
- Add `gene_symbol` column to AnnotationTable; do NOT rewrite `gene_id` (preserves embedding cache key + fixes parse_gff3/parse_genbank asymmetry) (D1)
- Strengthen diagnostic before mounting F: drive (absolute counts + per-prefix namespace breakdown + side-by-side dual-extractor AUROC) (D2)
- Strengthen synthetic falsifier with strain-unique-blocks + shared-core LOSO + all-zero held-out row case (D3)
- Add `INDETERMINATE_IDENTIFIER_OOV` smoke verdict as defense-in-depth guardrail (D4)

---

## [plan_file: Stage1_N40_Cipro_Engineering_Screen_Plan.md] 2026-05-14
**Summary:** Run a 4-experiment matrix (NT-XGBoost gate + NT-logreg sanity + k-mer-XGB classical + NT+k-mer-fusion-logreg diagnostic) under LOSO on the N=40 cipro cohort (effective N=38) with paired bootstrap CI, MLST diagnostic appendix, and a 3-bucket verdict to decide whether to spend Stage 2 N=150 Databricks burst budget.
**Key decisions:**
- Restore NT-XGBoost as primary gate-bearing head; add NT-logreg as sanity-check baseline; fusion is diagnostic-only NOT gate-bearing (D1)
- All variants run with `calibrate=False` for primary AUROC (uniform calibration discipline matching smoke-gate; calibration is small-N footgun) (D2)
- Add diagnostic appendix: MLST distribution + per-strain LOSO predictions + paired bootstrap CI (B=1000) + 3-bucket verdict (≥5 pp CLEAN / 3-5 pp NOISY / <3 pp FAIL) (D3)
- Gene-presence + AMRFinderPlus POINT* baselines explicitly out of scope; result packet notes 'best classical' is bounded (D4)

---

## [plan_file: Stage1_Refactor_And_Test_Hardening_Plan.md] 2026-05-14
**Status:** executed
**Summary:** Convert the /review synthesis into a 3-step refactor: pre-commit decision rules in the Stage 1 plan, reduce `scripts/stage1_n40_cipro.py` to thin orchestration over existing infrastructure, and pin the two critical untested behaviors (fusion-exclusion from gate + `calibrate=False` discipline).
**Key decisions:**
- Treat Stage 2 burst as atomic; pre-commit deterministic per-bucket actions (CI-lower-bound rule converts borderline NOISY PASS → FAIL) (D1)
- Refactor runner to reuse existing infrastructure: `leave_one_strain_out_cv` for NT variants, factored `dna_decode/eval/loso_kmer.py` for k-mer + fusion, `_train_baseline_logreg(calibrate=False)` for logreg path (D2)
- Replace silent mean-fallback on `ClassifierTrainingError` with re-raise; eliminate the failure-masking pattern (D3)
- Add fusion-exclusion + `calibrate=False` discipline regression tests; pin /brainstorm-flagged failure modes (D4)
- Loud MLST handling (raise on None instead of "unknown" fallback) + bootstrap-skip-count reporting (D5, D6)

---

## [plan_file: Stage2_N150_Prep_Plan.md] 2026-05-14
**Summary:** Resolve the three deferred Stage 2 decisions (annotation source, AMRFinderPlus integration, Databricks vs local) and ship the infrastructure needed for a Stage 2 N=150 cipro decision-gate run, so the gate runs cleanly once Stage 1 PASSes.
**Key decisions:**
- Annotation source = Bakta re-annotation for cross-strain stable gene symbols (defer Roary; accept-degenerate rejected) (D1)
- AMRFinderPlus POINT* SNP-table baseline IS in scope for Stage 2 (gyrA/parC/parE textbook signal; load-bearing comparator) (D2)
- Compute = Databricks burst for N=150 NT populate (~3-5 hr A100); local CPU for everything else (Bakta + AMRFinder + analysis) (D3)
- Stage 2 cohort = N=150 expanded from gate_b_cohort.parquet (67 strains) via audit-cohort pipeline with relaxed assembly-quality thresholds (D4)

---

## [plan_file: Stage2_Docker_Tools_Install_Plan.md] 2026-05-14
**Summary:** After user starts Docker Desktop, install Mash + Bakta + AMRFinderPlus via pinned Docker images, write a single tools/docker_runner.py Python orchestration module (NOT .sh wrappers), and smoke-validate on K-12 + one cipro-R strain. Resolves the Phase A.1 / A.2 / A.5 install steps from Stage2_N150_Prep_Plan.md.
**Key decisions:**
- Docker (containers) — NOT WSL2 Ubuntu (D1)
- One Python tools/docker_runner.py module — NOT three .sh wrappers (D2)
- Pin Docker image tags — NOT :latest (D3)
- Correct AMRFinderPlus invocation: amrfinder_update for DB, --database (not --database_path), --mutation_all <file> takes a path (D4)
- Stage Bakta DB on C: drive if room; verify before flagging install complete; record versions+SHA digests (D5)
- Smoke-test on TWO strains: K-12 (binary works) + one cipro-R (POINT-row parsing actually exercised) (D6)

---

## [plan_file: EP_4_Pathotype_Discovery_Closeout_Memos_Plan.md] 2026-05-27
**Status:** executed (2026-05-27; commits 272e90d + bdc4c1e on origin/main)
**Summary:** Two-step sequential execution of the remaining discovery-machine actions for the EP-4 pathotype project: NCBI Pathogen Detection `host_disease` facet audit + EP-1 SUSPEND-gate reuse feasibility memo. User overrode the prior "deferred until Gate A signal" recommendation.
**Outcome:** Step 1 → HONEST-GAP (programmatic facet access blocked; 3 manual paths documented at `research_outputs/ncbi-pathogen-detection-host-disease-facet-2026-05-27.md`). Step 2 → ADAPTED_REUSE (falsifier not triggered; 7/7 noise-class symbols have direct pathotype analogs; workhorse-side reuse recommendation at `research_outputs/ep1-suspend-gate-pathotype-reuse-feasibility-2026-05-27.md`). Step 4 conditional ledger update fired the Step 2 side (Decisions Made +1, Action 5 retired); Step 1 Pending Decision NOT retired (HONEST-GAP path).
**Key decisions:**
- D1: Override the "deferred until Gate A" recommendation — execute now; accept the risk that if Gate A fails, the memos become reference docs rather than direct inputs
- D2: Discovery memos are feasibility-grade (1-page verdict + analogy table), NOT implementation specs — the v0 contract belongs on the workhorse per the handoff doc
- D3: Single commit covering both memos — narrow blast radius
- D4: Conditional project-ledger update only if either memo produces a clean go/no-go verdict that retires a Pending Decision or updates a Hypothesis status

---
## [plan_file: Expression_Context_Acinetobacter_Meropenem_Plan/] 2026-06-10
**Status:** executed
**Summary:** Add a deterministic expression_context signal (ISAba1-upstream-of-blaOXA-51 junction) that crosses the Acinetobacter x meropenem EXPRESSION abstain floor (ABSTAIN->R), validated on an independent cohort before opt-in promotion.
**Key decisions:**
- PRIMARY detector = the EXACT frozen falsifier rule (same-contig + OXA-upstream 400bp, no ISAba1-orientation); orientation is a default-off refinement requiring re-falsification.
- Promotion gate: s_upgrades==0 AND r_rescues>=1 AND n_S>=15 + Wilson 95% upper bound reported (guards against an inert detector).
- Promotion is experimental OPT-IN, never default-on; default-on deferred until n_S materially larger.
- Override ships behind explicit genome/accession input + registry enabled:false/experimental:true; cohort-infeasibility HARD kill gate de-risks Step 1 first.

---

## [plan_file: Decoder_Suite_Validation_Report_Card_Productionization_Plan/] 2026-06-10
**Status:** executed
**Summary:** Productionize the Anchor-4 v0 decoder-suite provenance-disjoint validation report card into a standing capability — data-driven accession-manifest leakage registry, self-persisting census powering JSON, and auto-derived shipped-decoder grid, preserving the cell-state machine + honest per-cell tier + no-aggregate-headline rule.
**Key decisions:**
- Accession-manifest registry (new `dna_decode/eval/cohort_manifest.py`) replaces the hardcoded 3-parquet leakage exclusion; pre-exec /brainstorm hardened it to EXACT-self identity + fail-closed INCOMPLETE_MANIFEST.
- Checked-in shipped-decoder-surface registry replaces ad-hoc row derivation (fixes E.coli-oxacillin over-enumeration + other-kingdom under-enumeration) + coverage test vs CLI drug catalogs.
- Census self-persists via a group->organism normalizer refusing capped/error rows; 7th LABEL_CONFOUNDED cell-state added.
- Steps amended post-/brainstorm (audit-notes only) — re-run /technical-plan before /execute-plan to fold C1/C2/M1/M2 into the Implementation Steps.

---

## [plan_file: Clonality_Disclosure_Layer_Plan/] 2026-06-11
**Status:** executed (archived to executed_plans/; commit 6837836; tests 1000→1053, 0 regressions; Docker Mash run deferred to manual verification)
**Summary:** Add a lineage-disclosure layer to the provdisjoint report card — per-cell raw_N + effective_lineage_N@{0.001,0.005} + cluster-weighted sens/spec (Wilson CI + effective-N) + graded lineage annotation + reframed honest tier — because the report-card metrics are clonality-inflated (every SCORED R class <20 effective lineages; meropenem FN was one clone from one BioProject). Disclose, do NOT hard-dedup-and-demote.
**Key decisions:**
- Whole-cohort greedy-representative clustering (chaining-resistant), NOT single-linkage; mixed-label clusters -> DISCORDANT category, never majority-voted.
- Cluster-weighted sens/spec MUST render with Wilson CI + effective-N (point estimate alone is a honesty inversion).
- Genome completeness-gate + partial-cohort flag; canonical join key across the 3 sidecars; recompute with original rule-path args + assert raw reconciles.
- Probe×2 + brainstorm (Claude-only, codex hook-blocked) vetted; toolkit-validated check=clean/waves=clean.

---

## [plan_file: Oxford_Cohort_External_Revalidation_Plan/] 2026-06-14
**Status:** executed (2026-06-15; archived to executed_plans/; code + 86 offline tests shipped, manual network/Docker run deferred)
**Summary:** Re-validate the FROZEN v0.5.0 deterministic AMR decoder (cipro/cef/gent) on an INDEPENDENT non-US measured-MIC E. coli cohort (Oxford PRJNA604975 pilot; Spain PROBAC PRJEB62601 fallback), landing results in a separate external_validation namespace without touching the frozen report card.
**Key decisions:**
- Fix C: separate `wiki/external_validation_*.json` + own roll-up (`build_external_validation_report.py`); frozen report card + compute_lineage_metrics byte-unchanged (collision avoided)
- Step 1 Gate-0 preflight = real assembly→BioSample resolver + persisted cache + fail-closed if >5% tuning accessions unresolved or any BioSample overlap
- Decoder reused UNCHANGED: pinned `independent_cohort_validate._conf`, canonical drug-name map before breakpoints_for, exact `organism="Escherichia_coli_Shigella"`
- Artifacts carry `evidence_tier=external_clinical`; clonality math reused inline in the roll-up

---

## [plan_file: Oxford_MIC_Ingester_Plan/] 2026-06-15
**Status:** executed (2026-06-15; archived to executed_plans/; code + 77 offline tests shipped, live network/Docker run deferred)
**Summary:** Build the ingestion layer (MIC-table ingester + alias→BioSample crosswalk + label-emission + one-command live driver) that turns the Oxford PRJNA604975 MIC table into the {BioSample: R/S} labels the shipped external-revalidation arm consumes, gated so every verdict covers exactly the scored cohort. Decoder + 5 frozen files byte-unchanged.
**Key decisions:**
- W0 empirical probe FIRST pins the unverified MIC-table schema + crosswalk feasibility before the ingester codes against it
- Single run-scoped `cohort_manifest_external_<run_id>.json` is the handoff consumed by preflight (exact-set mode) + scorer (drift-guard) + roll-up; project-wide preflight demoted to a non-scored `external_project_probe_*` diagnostic
- Crosswalk hard-fails (with field provenance) on 1-MIC-key→>1-BioSample + cross-field collisions; operator-aware MicValue censoring (CENSORED_HIGH_R/S vs CENSORED_EXCLUDED)
- Roll-up refuses glob-all by default + skips hard_fail cells; driver gates roll-up on required-drug completion (primary invariant)
- Modifies 4 shipped arm modules additively (external_mic_labels/preflight/revalidate/roll-up); 5 FROZEN files untouched

---

## [plan_file: TMP_SMX_External_Validation_Cell_Plan/] 2026-06-16
**Status:** executed
**Summary:** Add trimethoprim-sulfamethoxazole as an honestly-validated EXPERIMENTAL decoder cell, scored by a scorer-local `(>=1 sul) AND (>=1 dfr)` rule on the in-hand Oxford + Sci234 measured-MIC cohorts, with no edit to any frozen file.
**Key decisions:**
- TMP-SMX only — cefepime dropped (0.986 ceftriaxone-concordant; reused {CEPH,CARB} rule mis-calls the distinguishing cef-R/fep-S stratum; CLSI SDD gray zone).
- Scorer-local AND-rule in the non-frozen external-validation arm (frozen DRUG_RULE cannot express AND-across-two-gene-families); reuse frozen classify_tier with non-frozen cotrimoxazole breakpoints.
- Single-cell top-level external_validation_* artifact branded EXPERIMENTAL_SCORED/scorer_local; strata-reproduction (sul+dfr high-R, others low) is the SCORED-vs-INDETERMINATE gate.
- Frozen files byte-unchanged (guarded by a no-leak test).

---

## [plan_file: TB_AMR_Decoder_RIF_INH_On_CRyPTIC_Plan/] 2026-06-17
**Summary:** First M. tuberculosis decoder cell — deterministic WHO-catalogue RIF+INH determinant rule, lineage-collapsed on CRyPTIC as a labelled knowledge-baseline (pinned barcode caller, NOT de-novo SNP distance), with an in-scope independent post-2023 gold-set arm.
**Key decisions:**
- VCF call rule = FILTER==PASS + GT non-reference (no GCP FORMAT key); REGENOTYPED_VCF used for the callability denominator.
- Lineage collapse via a pinned SNP barcode (Coll/Napier) feeding clonality.cluster_weighted_confusion (NOT de-novo SNP-distance + representative-dedup).
- WHO_CATALOGUE_ON_CRYPTIC_KNOWLEDGE_BASELINE label gated on the full per-drug prevalence-preserving cohort + callability (uncallable window → ABSTAIN, never S-by-absence).
- New non-frozen dna_decode/organism_rules module (TMP-SMX overlay pattern); frozen E. coli surface byte-untouched + leak guard. Independent gold-set arm scored separately as INDEPENDENT_VALIDATION.

**Status:** executed (as-built 2026-08-13) — **the plan's premise was REFUTED by its own Step 8.** It was written to test whether the pFBA regulatory lift was a solver artifact; the pre-committed rule fired `IS_A_SOLVER_ARTIFACT` and the label was WRONG. An unplanned re-solve probe (`scripts/fba_infeasibility_probe.py`) showed a non-optimal solve here is deterministic ATPM-maintenance infeasibility = genuine essentiality (39/39 deterministic; each the canonical catabolic gene for its carbon source; 38/39 experimentally essential there). All three claims STAND, the commit claim now with a mechanism instead of a bare count. Also found: `switch_accuracy` failed OPEN on dropped cells, and the 08-12 regulatory artifact had been invalid JSON since it was written. Suite 3,407 passed (+40). See `wiki/fba_infeasibility_finding_2026-08-13.md` + `executed_plans/FBA_Conditional_Essentiality_Remediation_Plan/execution-log.md`.

---

## [plan_file: features/genome-map/technical-plan.md] 2026-06-17
**Summary:** Genome Map v1 "Bakta honesty report" — a personal single-genome tool that re-tiers Bakta's own annotation for honesty (4 evidence tiers) + overlays AMRFinder determinant call-outs behind a hard join-quality gate, with a DB-labelled unknown rate; bacterial-AMR-only spike with a prevent-wrong-inference GO/NO-GO gate.
**Key decisions:**
- Reuses existing Bakta runner + AMRFinder runner (_run_amrfinder) + GFF parser; a shared ##FASTA-stripping loader (Bakta GFF carries an embedded FASTA block parse_gff3 chokes on).
- Determinant->feature join via DeterminantHit (raw main.tsv coords/protein) > symbol-fallback w/ join_confidence; symbol-fallback EXCLUDED from determinant-phenotype + G1 (the gene-symbol-trap guard; all-fallback -> NO_GO).
- A Wave-0 tool-surface manifest (Bakta vocab + AMRFinder headers) gates the tier + overlay steps; map retains raw fields + classification_reason so G1 computes from the map alone.
- TB/fungal out of the v1 spike (VCF-vs-GFF contract); no frozen-surface edit; offline-safe via the shared loader.

**Status:** executed — all 7 steps shipped 2026-06-18; live 3-genome spike verdict **GO** (`wiki/genome_map_spike_verdict_2026-06-18.md`). Package `dna_decode/genome_map/` + `scripts/genome_map_{tool_surface,spike}.py`; 79 tests; frozen AMR surface byte-unchanged. First end-to-end Bakta proof on this host (tool-surface manifest `wiki/genome_map_tool_surface_2026-06-18.json`).

---

## [plan_file: Evidence_Contract_Registry_MVP_Plan/] 2026-06-26
**Summary:** A checked-in, test-enforced Evidence-Contract Registry (`cell_id`-keyed, spanning AMR+PGx+typing+viral) that declares each shipped cell's claim/evidence-tier/validation-slice/provenance/abstention-vocab/falsifier-ref/incoming-gate/demotion-rule, with the validation report card reading from it.
**Key decisions:**
- New `dna_decode/data/cell_registry.py` keyed by `cell_id=track:organism:target`; AMR rows are a PROJECTION that must equal the frozen `shipped_decoder_surface` (additive, frozen surface byte-unchanged).
- Abstention is a shared VOCABULARY (enum collapsing the 10 in-tree terms), NOT a shared confidence scale; no aggregate health score / no fused call (anti-theater guardrails from /brainstorm).
- Falsifiers/incoming-gate/demotion are DECLARED only (executable monitor + #8 acquisition are separate, out-of-scope bricks).
**Status:** as-built (v0.1 shipped 2026-06-26) — `dna_decode/data/cell_registry{,_vocab}.py` + `tests/test_cell_registry.py` (15 tests). **67 cells across 5 tracks** {amr 25 (projected verbatim from frozen surface via `canonical_cell_key`), viral 29 (HIV-1 26 + SARS-CoV-2 3 — the CLI-routable-but-surface-absent invisibility gap), pgx 3, typing 6, finder 4}; `CellContract` carries `track`+`route` (brainstorm C2 split); `cli_routable_manifest()` derived LIVE from the CLI drug/gene/TRAIT catalogs (brainstorm C1 per-route manifest, drift-proof); `build_validation_report_card.py` now reads its AMR grid from `cell_registry.surface_index()` (brainstorm C3 — == frozen surface by construction, 0 card-behavior change). Coverage + consistency + no-numeric-confidence guards green; frozen AMR surface byte-unchanged; 0 regressions. **DEFERRED:** TB-cell (script-only, not a `--drug` route); folding viral/pgx/typing INTO the card's rendered grid (the card stays AMR-only display).

---

## [plan_file: ProSST_Structure_Scorer_Hybrid_Plan/] 2026-07-18
**Status:** executed
**Summary:** Build a ProSST structure scorer (fed by free AlphaFold structures, reusing the existing `fetch_alphafold_pdb`) that emits a `{mutation: score}` table into the already-built `rank_average_hybrid` slot — closing the structure modality path (the biggest measured lever, ESM2+ProSST +0.05) and validating whether our own ProSST reproduces ProteinGym's ProSST-2048 column then realizes the per-category lift.
**Key decisions:**
- Reuse `fetch_alphafold_pdb` + `StructureMethodUnavailable` + the `esm_if` table-fed seam pattern; new `prosst_scorer.py` mirrors `structure_scorer.py`.
- Validate reproduction of ProteinGym's `ProSST-2048` column (Spearman >= 0.70) as the PRIMARY bar, then the per-category hybrid lift as secondary (honest-limit framing per the MSA-T lesson: report final n; powered evidence = the N=95 sweep).
- Recommend pre-quantized ProteinGym structures + masked-marginal scoring (transformer-only, avoids torch_geometric; matches ProteinGym's protocol to reproduce +0.05).
- Real forward runs on Kaggle T4 (structure stack, same posture as ESM-IF); gain is small (+0.05 on one cell) — nice-to-have flagged against the labels-not-models north star.

---

## [plan_file: FBA_Conditional_Essentiality_Remediation_Plan/] 2026-08-13
**Summary:** Remediate two published FBA conditional-essentiality claims that rest on unaudited foundations (the pFBA regulatory lift may be a solver artifact via NaN-to-essential coding) plus one factually false honest-limits sentence, then re-derive both claims under a pre-committed verdict set.
**Key decisions:**
- New pure `dna_decode/fba/solver_audit.py` records WHICH cells were non-optimal, not just counts — the committed 39-cell count cannot be crossed against the 33-gene commit set because only counts were kept.
- The NaN-to-essential coding at `fba_regulatory_conditional_test.py:106` is NOT "fixed" — it is load-bearing for reproducing every committed number, and is quarantined behind a new `abstain_nonoptimal` arm instead.
- Claim C's verdict is pre-committed BEFORE the run (CONFIRMED / IS_A_SOLVER_ARTIFACT / PARTIALLY_SURVIVES) per the project's verdict-vs-budget lesson; the abstained null must be recomputed on the abstained denominator or the control is invalid.
- "Commit" is NOT redefined to mean multi-condition-only — that would rest the headline on 8 genes and swap one over-claim for an under-powered statistic; the memo gets a stratified table instead.
- `continuous_readout` + `deployable_threshold` + `rate_matched_null` become condition-parametric (3rd/4th/5th instances of the hardcoded-4 bug class that caused the retraction; all three currently fail SILENTLY via `ratios.get(c, {})` → "degenerate: one class only").
- Label-threshold sweep scoped OUT: Step 3 makes `GeneFitness.t` reachable, but the sweep can move the 217-gene denominator and belongs in its own plan once the metrics it consumes are trustworthy.
**Status:** executed

---

## [plan_file: Colour_Cell_Family_Freeze_Plan/] 2026-08-26
**Summary:** Freeze the animal colour/plumage family at 19 cells, make each cell's contract state its real substrate-screen verdict, and make adding a 20th cell fail loudly — after the screen found 40 of 65 loci (62%) record no causal variant at all, leaving 7 of 19 cells unvalidatable as written.
**Key decisions:**
- The freeze is ATTENTION/SCOPE, not enforcement — a guard test is ratifiable by editing one literal, which is intentional friction, and the plan says so rather than claiming a hard invariant.
- `FROZEN_COLOUR_ROUTES` is a hand-listed literal, but the cross-check that guards it is DERIVED from the live catalogs — without that derived test this reintroduces the hardcoded-exclusion-list bug for a fourth time in this repo.
- Step 1's package relocation is FORCED, not gratuitous: `dna_decode/data/colour_cell_freeze.py` cannot import from `scripts/`, so the screen's pure logic must move in-package; the byte-identical-JSON assertion proves it is a pure move.
- 7 cells' `demotion_rule` strings promise a promotion path that cannot work ("get a cohort") — corrected to state the real precondition, since a cohort is necessary and NOT sufficient when zero causal variants are recorded.
- The 7 unscreenable cells keep `evidence_tier=KNOWLEDGE_BASELINE` — no existing tier fits (`NO_FREE_SOURCE` is about labels, `NOT_CENSUSED` means never-scored), and adding one touches the report-card state machine. Left as an Open Question.
- The CURATE branch (recording causal variants for the 40 unrecorded loci) is deliberately EXCLUDED — it means writing curated biological facts into shipped catalogs, a fabrication hazard unless every locus is sourced and verified. Needs its own plan; not foreclosed.
- The freeze guard must be proved NON-VACUOUS by simulating a 20th cell — the exact defect caught twice already this session (a vacuous control fixture; a substring retraction guard).
**Status:** executed (archived to executed_plans/Colour_Cell_Family_Freeze_Plan/)

---

## [plan_file: ECOFF_Anchored_Tiering_Evaluation_Only_Technical_Plan/] 2026-09-11
**Summary:** Measure whether an ECOFF (wild-type) anchor agrees with our genotype calls better than the clinical breakpoint, without touching the frozen surface.
**Key decisions:**
- Scope is EVALUATION ONLY -- adopting ECOFF anchoring would edit `dna_decode/data/mic_tiers.py`, which is sha256-pinned in the v2 prospective lock, retiring it and restarting the prospective clock; that is a user-authority call and the plan stops at the measurement that informs it.
- `classify_tier` takes breakpoints as a PARAMETER, so both arms run without editing the frozen module -- the TMP-SMX overlay precedent.
- ECOFF is binary WT/NWT with no intermediate zone, so Step 4 builds a SEPARATE `classify_wildtype` rather than passing an ECOFF in as `clsi_s`, which would typecheck while silently misleading.
- ECOFF values must be FETCHED from EUCAST with `source_url` + `verbatim_quote` per entry, never recalled -- a wrong ECOFF would produce a fully self-consistent, entirely wrong evaluation.
- Feasibility gate (Step 2) precedes the frozen bar (Step 3) deliberately, and names `DEGENERATE_ECOFF_BELOW_PANEL` in advance: Oxford's ciprofloxacin panel bottoms out at 0.125, so a lower ECOFF would make every isolate non-wild-type and the anchor discriminate nothing.
**Status:** candidate

---
## [plan_file: Contract_Number_Provenance_Sound_Decoy_Control_Typed_Provenance_Kinds_Plan/] 2026-09-27
**Summary:** Make the standing contract-number audit's clean verdict mean something: replace an underpowered random decoy sample with a deterministic full-pool control, then type the 34 unverifiable numbers by provenance kind instead of citing them blind.
**Key decisions:**
- The decoy control shipped in `42ffe1f` is UNDERPOWERED and its grades are not trustworthy -- `essentiality:any:essentiality`'s seven numbers match 7/7 against at least six completely unrelated artifacts while the k=10 sample reported 0/10, so a `0/10` grade does not mean "no decoy matches"; an underpowered grade is worse than no grade, which is why Step 1 comes first.
- Second confound in the same function: a cell citing N artifacts is scored against a haystack of N concatenated files while each decoy is a single file, so multi-citation cells get inflated discrimination for free. Fixed by size-matching the haystack via consecutive non-overlapping N-sized groups over the sorted pool -- deterministic, no sampling.
- The 34 unverifiable numbers are NOT one class and must not be treated as 34 defects: four kinds (real measurement with artifact / enforced-by-test with no artifact by design / external reference value that no artifact of ours should carry / structural non-measurement the extractor mis-captures -- a Zenodo DOI prefix `10.5281`, kb lengths `5.1` and `4.6`).
- `ADJUDICATED_BENIGN` cannot absorb the last two kinds -- it holds 1 entry and a test pins `len(...) <= 5`; growing it per-number would repeat the hand-enumerated-exclusion-list trap this repo has hit five times. Fix is a small number of typed patterns plus a per-number provenance kind.
- Fully sequential by design, not by accident: Steps 1-2 edit the same two files and Step 4 edits the live evidence surface, matching the HIGH-salience prior decision on `[plan_file: Oxford_Cohort_External_Revalidation_Plan/technical-plan.md]` that forced sequential mode for contract-bearing files.
**Status:** as-built — all 5 steps ran; 3 deviations forced by measurement (HIGH band 0 -> <5%, essentiality MODERATE not LOW, citation rule admitted/rejected against expectation) plus 2 coverage defects found and deliberately left unfixed. See executed_plans/Contract_Number_Provenance_Sound_Decoy_Control_Typed_Provenance_Kinds_Plan/execution-log.md

---

## [plan_file: Constraint_Hierarchy_Type_A_Laws_Clade_Specialization_And_Kill_Count_Reporting_Plan/] 2026-10-01
**Status:** executed — archived to executed_plans/Constraint_Hierarchy_Type_A_Laws_Clade_Specialization_And_Kill_Count_Reporting_Plan/
**Summary:** A non-frozen `constraints/` package: universal biological laws, two-axis (taxonomic x regime) specialization with explicit precedence, kill-count reporting so an inert filter can never pose as a control, and consolidation of five duplicated codon tables onto one clade-aware source.
**Key decisions:**
- Canonical codon table lives in a new non-frozen `dna_decode/constraints/` package (the `experimental_drug_rules.py` additive-overlay precedent); `table_for` REFUSES an unknown clade rather than defaulting to standard, because a wrong table is worse than a declared unknown.
- NCBI translation tables 2/4/6 are `[unverified]` and gated behind `UnverifiedTableError` until each ships with `source_url` + `verbatim_quote`; only tables 1 and 11 (identical codon assignments) are usable at v1.
- The regime axis is IMPORTED from `dna_decode/eval/regime.py` and never re-declared, so the two bucket axes cannot become a second source of truth for regime.
- Kill-count reporting derives three states (`active` / `inert` / `not_evaluated`) and `assert_no_silent_inert()` forces acknowledgement, encoding the two historical retractions where a zero-removal filter was presented as a control.

---

## [plan_file: Transfer_Benchmark_And_Regime_Transfer_Axis_F1_Phase_0_Plan/] 2026-10-01 (body rewritten to v3 2026-10-03)
**Status:** as-built — executed 2026-10-03, archived to `executed_plans/`. Four recorded deviations in `execution-log.md`: the plan's pinned genotype file is TRUNCATED (`geno_v2.txt` shipped instead, and the plan's "511 markers" was read off the truncated file); the cross-panel transfer control was DROPPED not deferred (representation-incompatibility, knowable without running); `structure_only_baseline` was DEMOTED from verdict rival to diagnostic on a measurement; `WITHIN_GROUP_UNSCORABLE` became a required verdict once `min_n=30` proved the binding floor.
**Summary:** Every learned number in this repo was measured with the held-out unit being a position, a study, or a protein -- never an organism, and `eval/regime.py` cannot express that; this builds the verdict SHAPE (unordered `split_unit` + narrow `organism_transfer`, held-out-group k-shot harness, fail-closed leakage audit, five-control gauntlet) as thin orchestration over the existing `dna_decode/deconfound` package, and ships `TRANSFER_POSITIVE_UNMEASURED` as a first-class verdict because no cross-organism substrate exists on disk.
**Key decisions:**
- Rewritten IN PLACE across v1 -> v2 -> v3 per the save-once rule (a post-review rewrite is an in-place edit, not a new plan folder). v1's scope was measured unachievable: every on-disk panel (Bloom yeast 1008 individuals, BXD mouse 198, Arabidopsis MAGIC 703) is a single constructed population, so a held-out-organism fold has nothing to hold out.
- No new de-confounding mathematics anywhere: `cv_r2`, `within_group_r2`, `group_centered_association`, `permutation_null`, `cluster_from_distance` and `r2` are imported lazily from `dna_decode/deconfound`, and an AST scan asserts `eval/transfer*` imports no `sklearn.*`/`scipy.*` symbol. The gauntlet lives in `eval/` rather than `deconfound/` because that package imports its whole export surface eagerly, so the alternative would place transfer code in the import path of all 8 existing consumers.
- `within_group_r2`'s `min_n=30` is the BINDING group-size floor, not `MIN_SCORED=10`: measured at 6 groups x 20 the within-group cell returns `(nan, 0 groups used)` while the pooled cell returns a confident `-0.4230` on identical data. So the k grid is DERIVED as `min_group_size - max(MIN_SCORED, WITHIN_GROUP_MIN_N)` (raising when the cap drops below 1), and `WITHIN_GROUP_UNSCORABLE` is a required verdict whose pooled-cell fallback is closed by test.
- The falsifier has two live arms plus one regression arm: A1 Bloom scoring-core control (`is_transfer_evidence=False`), B synthetic pure-structure negative (the only arm exercising live machinery on a known negative), C Arabidopsis verdict replay barred from PASS and required to return NEGATIVE despite the candidate winning global r2. The v2 cross-panel control is DROPPED -- its result is knowable without running it, since the three panels use mutually unmappable identifier schemes.

---

## [plan_file: Closed_Set_Organism_Identification_Router_V0_Plan/] 2026-10-04
**Status:** executed 2026-10-04 (as-built, 6 deviations) — archived to executed_plans/; see execution-log.md. dna-identify ships: LOO 211/211, out-of-set abstention 44/48=0.9167, two measured limits in the contract.
**Summary:** Step 1 of the project's north star does not exist — given a DNA sequence, identify what organism it is — because all 44 CLI traits REQUIRE the caller to name the organism, so the pipeline's first step is currently a human typing the answer in; this builds a closed-set Mash router over the organisms the tool actually supports, with abstention, emitting both downstream consumer tokens.
**Key decisions:**
- CLOSED-SET router with abstention over the organisms enumerable from `cell_registry` (41 organism tokens / 115 cells), explicitly NOT open-world taxonomy: open-world would need a ~1 GB RefSeq sketch and would answer a question no consumer asks, and abstention is the safe failure for a router whose output selects a downstream rule.
- The router emits BOTH consumer tokens (`amrfinder_organism`, `registry_organism`) because the two vocabularies disagree BY CONSTRUCTION — verified live, `amrfinder -l` accepts its own 32-value list (`Escherichia`, `Klebsiella_pneumoniae`) while the registry takes different tokens (`Escherichia_coli_Shigella`, `Klebsiella`), and `external_cohort_revalidate.py` already carries them as two parameters. A single emitted string satisfies neither. Separately, `cell_registry` holds three spellings of E. coli, so a canonical vocabulary is a prerequisite (additive translation layer, no cell renamed).
- `mash dist` against a reference sketch built from LOCAL cached genomes (1,129 on D:, ~13 taxa across 80 cohort dirs) so v0 needs ZERO download; `mash screen` is deliberately unused because its verified surface documents it for read/contig MIXTURES, and FASTQ input is a named non-goal.
- Thresholds are PARAMETERS in Step 3 and frozen only in Step 4 AFTER the distance-distribution analysis, per the two recorded cases in this repo where the pre-registered bar was itself the error (a NET ceiling policing a DIRECTIONAL failure; a `+4 hits` bar unachievable by construction). The lesson applied is "do the mechanism analysis, THEN freeze" — not "do not freeze".
- Tier fixed at `FAITHFUL_TO_TOOL` in advance because cohort-directory labels are PROVENANCE, not wet-lab identification; per-organism reporting is mandatory (the reference set is E. coli/Klebsiella-dominated, so a pooled accuracy would measure cohort composition) and an out-of-set abstention control FAILS the run at 0% abstention.

---
## [plan_file: Meropenem_FN16_Species_Composition_Audit_Plan/] 2026-10-05
**Status:** executed
**Summary:** `Klebsiella × meropenem` is a SCORED cell on the standing trust surface reporting acc 0.683 / sens 0.467 / spec 0.900 (tp=14 fp=3 tn=27 fn=16, N=60) whose 16 false negatives were attributed to the frozen rule being "blind to porin-loss-mediated R" — an attribution that is measurably false, leaving the cell's dominant error mode with no explanation at all.
**Key decisions:**
- Scope is DIAGNOSE + DISCLOSE, never re-score. The 10 `provenance_disjoint_validation_*.json` artifacts are named frozen units of the reproducibility freeze, so changing a published SCORED number is a user authority call — surfaced in Open Questions, deliberately not taken. Changing the meropenem rule (the lone-porin over-call) is the other authority fork and is an explicit non-goal.
- The leading hypothesis is a SPECIES-COMPOSITION artifact, grounded by reconnaissance rather than assumed: all 16/16 FN carry only `ampC-Kaer`/`ampC_Kaer-1` (Subclass=CEPHALOSPORIN) with ZERO `ompK*` rows — so the porin account fails twice over (the rule does count porins, and these isolates have no porin call) — and 3 of 3 sampled FN resolve to *Klebsiella aerogenes* from their own GenBank ORGANISM field while sampled TPs are *K. pneumoniae*. Same defect class the repo recorded 2026-10-04 for the AR Bank genus-named panel, but found inside a frozen-era provenance-disjoint cell.
- RECONCILE BEFORE ATTRIBUTE: the audit reuses `compute_lineage_metrics.reconcile_raw_metrics` + `ReconcileMismatch` (not a rebuild) and must reproduce the committed confusion exactly before any cross-tab is trusted. Verified feasible while planning — the deployed `call_resistance` over the 60 cached runs already reproduces `tp=14 fp=3 tn=27 fn=16, 0 abstain`, so the whole diagnosis is offline with no fetch.
- Generalization is scoped by MEASURED substrate, not assumed: species composition is auditable for all 10 provdisjoint cohorts (refseq complete everywhere) but confusion reconciliation is possible for only 7 — kleb gentamicin (3/60), tetracycline (33/60) and ceftriaxone (54/60) have incomplete cached AMRFinder runs, so they report composition with `outcome_crosstab: null` and a stated reason rather than attributing outcomes on a partial run set.
- The disclosure is namespace-separate and augment-only, mirroring the source-concentration layer: its own artifact, loader and rendered section under a `species_composition` key, never fed into `load_scored()` (the documented shared-key overwrite trap), verified by a before/after diff asserting 27 cells and zero non-species field changes. Adding a 7th `DISCLOSURE_LAYERS` entry is deliberately excluded — that tuple is enumerated against CLI renderers by test, and whether a cohort-composition caveat belongs on every call is left as an open question rather than guessed.

---
## [plan_file: Cross_Organism_Essentiality_Transfer_Ladder_V2_Coverage_Primary_Plan/] 2026-10-05
**Status:** executed
**Summary:** The project's north star ends at *climb to higher life forms*, and the entire empirical basis for that step is ONE measurement — the E. coli-tuned conserved-core essentiality decoder applied UNCHANGED to human (BAGEL CEGv2 vs NEGv1) at AUROC 0.5805 against a 0.5 null — which cannot separate continuous decay with phylogenetic distance from a cliff at the eukaryote boundary; this builds a 5-rung ladder that can.
**Key decisions:**
- **`coverage_lift` replaces AUROC as the primary metric**, measured not assumed: the decay is SILENCE not error (83.1% of human essentials score exactly 0; 11 of 13 patterns have P(hit|non-essential)=0.0000), so AUROC is a tie-mass statistic — and its two components move in OPPOSITE directions across the two existing rungs (coverage 0.3789→0.1689 while precision-where-it-fires 0.3684→0.9583), so AUROC hides both. `coverage_lift` is class-conditioned, therefore base-rate robust and genuinely cross-rung comparable, which AUROC is not (BAGEL is two curated extremes at base rate 0.431 vs E. coli genome-wide 0.0928). Verified values: E. coli 0.3125, human 0.1633.
- **A W0 schema probe is a serialising Wave-0 gate before any parser exists** (precedent `scripts/oxford_w0_probe.py`), and `parse_or_refuse` RAISES on a missing or unverified schema record. v1 wrote parsers from prose and that failed twice in one session: a candidate source was the wrong shape entirely (501 rows of `Disruption phenotype`, no product column) and a Goodall xlsx whose row 0 is a TITLE silently mis-joined to 3936/372 against the true 351/3432.
- **v1's per-rung functional-class vocabulary is DELETED on evidence** — it was flagged as a second adjudication system, then measured unable to adjudicate (three defensible bars spanning two verdict bands, `wiki/essentiality_missed_vocabulary_2026-10-05`). Replaced by a narrow 6-word phrasing floor whose every word is provenance-gated to appear in the decoder's own `_CORE` regexes, enforced at import. Host-specific absence (141/566 = 0.2491) is ~2.5x the phrasing gap (57/566 = 0.1007), so the ladder is not invalidated — but ~10% of the human miss has nothing to do with phylogeny and is subtracted before any rung is scored.
- **The frozen bar is honestly relabelled a descriptive-consistency lock, NOT a frozen-before-the-numbers endpoint test** — it is derived from the two rungs that motivated the question, so it cannot also test them. Thresholds stay PARAMETERS in Step 1 and are frozen in Step 6 only after the distribution analysis, per the ratified `dna-identify` pattern.
- Scope is DIAGNOSE the regime, never retune the decoder: `sha256(core_decoder.py)` is pinned by test because a per-organism synonym layer would destroy the transfer condition; extending `_CORE` with the phrasing vocabulary is the named follow-on and ends the experiment, so it is a separate plan.

---

## [plan_file: GLM_Portfolio_Decompose_2026-10-07.md] 2026-10-07
**Status:** candidate
**Summary:** Decomposes the GLM north star ("name a trait, get the genome edits") into five bounded families G-A..G-E, each with its own ledger, drafted idea-anchor, feature record and falsifier.
**Key decisions:**
- Namespace `G-*` and a SEPARATE umbrella, because `F-A`..`F-E` / `F1`..`F4` are taken by live work and the existing umbrella's terminal condition explicitly excludes a learned predictor.
- Two families start in parallel (G-A learned representation, G-C condition conditioning); G-D is hardware-blocked; G-B and G-E are downstream, though G-E holds an unblocked family-closing measurement.
- Each family's MVP is an ANSWERED QUESTION, not a won bet — a measured negative reaches the bar.
- Portfolio falsifier named in advance: if G-A and G-D both close negative, the live question routes to the existing F-E label-acquisition family rather than to a sixth GLM family.

---

## [plan_file: GLM_G_A_And_G_C_V2_Build_Plan/] 2026-10-08
**Summary:** Build G-A (learned representation) and G-C (condition conditioning) — the two GLM families cleared to start — with the revisions forced by an adversarial review and three now-settled authority decisions.
**Key decisions:**
- G-C's primary arm must carry `sequence × medium` interactions: a medium indicator on a linear ridge learns only a global per-medium offset, so the two-model comparator was strictly more expressive and the v1 design was rigged against itself.
- G-A freezes its training protocol in a frozen dataclass and goes multi-seed (≥10 leave-peak-out seeds, verdict on the median), with the GC baseline re-derived over the SAME seed list rather than reusing the seed-0 0.3000.
- Both MVP bars gain two validity predicates (`null_clean`, `registered_protocol_used`) because the original four were all satisfied by a broken run writing a null-result artifact.
- The grid arm is demoted to a consistency check only: the designed grid separates from genomic sequence at AUROC 1.0000 via element-vocabulary recombination (median 13bp shared block, no constant scaffold), so grid performance is not evidence of transferable grammar.

---

## [plan_file: F3_Phylogeny_Deconfounding_Calibrated_Instrument_Plan/] 2026-10-09
**Status:** as-built
**Executed:** 2026-10-09 | **Verdict:** `blocked:positive_control_not_fold_compatible` (pre-registered) | **Archived:** `executed_plans/F3_Phylogeny_Deconfounding_Calibrated_Instrument_Plan/`
**Deviations:** control selection moved from pc1 to BY-CONSTRUCTION (pc1 measured unfit); fixed percentile replaced by a guard-selected sweep; one verdict state added
**Summary:** Build a phylogeny de-confounding instrument — a grouped-CV seam threaded through `eval/genomic_prediction.py`, a genotype-derived grouping module, and a double control that can fail in both directions — rather than another panel result; the deliverable does not ship until it is calibrated.
**Key decisions:**
- The reuse seam is `folds`: the permutation null already consumes the same `folds` object as the measured run, so passing grouped folds makes the null grouped BY CONSTRUCTION, and no null can silently bound a different quantity than the metric it is compared against.
- The verdict criterion is DIFFERENTIAL, not "the positive control falls to its own null" — a natural panel may carry structure AND real functional signal, and a correct de-confounder removes the former while leaving the latter, so an absolute bar would condemn a working instrument.
- The control pair is SELECTED by Step 1's measurement, not named in advance: there is no cached natural-population Arabidopsis genotype matrix (phenotypes only; the only cached Arabidopsis genotypes are the CONSTRUCTED `arabmagic` multi-parent panel), which falsified the premise this plan was proposed on.
- Step 1 is an integrity gate, not a presence check — a genotype matrix is parsed in full and any gzip fully decompressed, because `file exists` is not `file intact` and a head-only read passes exactly the truncated files that later fail.
- `blocked:no-structured-panel` is a legitimate pre-registered terminal (the essentiality-ladder `INDETERMINATE_INSUFFICIENT_RUNGS` shape); fetching the 1001G genotype matrix is scoped OUT and is a user authority call.
- The grouping module refuses on BOTH a dominant cluster (>0.60) and over-splitting (>0.50 singletons) — the Mash threshold work guarded only against the former, and its minimize-variance-ratio rule was monotonically biased toward singletons.

---

## [plan_file: GLM_Ceiling_Arm_Accounting_Correction_Plan/] 2026-10-12
**Status:** as-built (partial) — Steps 1, 2, 4 executed 2026-10-12; Step 3 SKIPPED as already-satisfied (negative `neg-5ad65fa5`, recorded 2026-10-09, already carries the unrunnable scope AND the revival condition, so a second record would duplicate it); Step 5 NOT RUN — authority-gated, awaiting a user decision.
**Summary:** Correct two self-contradictions in the pyramid-arm memo, close the test gap the new constant opened, record the substrate-infeasibility as a revivable scoped negative, and stage the one arms-ledger move that needs user authority.
**Key decisions:**
- Step 3 (record the scoped negative with its revival condition) is ordered BEFORE the authority-gated arms-ledger step, so the expensive 4-decade arm survives with a dated revival trigger under EVERY option -- the reversible safety work precedes the irreversible-in-spirit act.
- Step 5 is AUTHORITY-GATED with three named branches (A kill-within-criterion / B split-criterion / C hold) and must not auto-execute; `/execute-plan` reaching Wave 2 without a recorded user decision must stop, not pick a default.
- The commit (Step 4) runs BEFORE the gated step rather than after, resolving an intra-wave file overlap the wave checker found -- making the commit depend on the gate would have blocked three reversible corrections behind an authority decision.
- Step 1 research found a fourth, unreported defect: `PYRAMID_WIDTHS` has ZERO test references, so the `validate_widths` refusal that makes the 4-decade arm infeasible is unpinned by any test.

---

## [plan_file: Promoter_Activity_Substrate_Ladder_And_The_Mechanistic_Baseline_Plan/] 2026-10-12
**Status:** candidate — 6 steps / 3 waves; Steps 1-2 finalize measurements that were still RUNNING when the plan was written, Step 4 is authority-gated.
**Summary:** Finish and verify two in-flight measurements, settle whether a 346-parameter biophysical model genuinely beats the learned encoder or merely re-encodes GC, split the ceiling criterion onto the substrate it was computed from, and register the two substrates found on disk with their leakage controls fixed in advance.
**Key decisions:**
- Span is treated as a CLOSED direction on this substrate, twice-disconfirmed: four spans from 1.10 to 2.18 decades sit within noise, and LegNet (DREAM-2022 winner, 0.979 on 150 bp) deliberately CAPS its receptive field at 79 bp with no dilated convolutions. A width-1 branch is additionally proven order-blind (3e-8 under a composition-preserving shuffle).
- The criterion is scoped by SUBSTRATE + CEILING, not by sequence length — the frag library is also bacterial promoter data but carries its own measured 0.4583 ceiling, so "150 letters" would quietly stand in for "the 0.941-ceiling library".
- The biophysical-baseline headline (provisional median 0.3856 vs encoder 0.3234) is held UNPUBLISHED pending a full-set recompute: it rests on a non-random file-order subset, and the plan pre-commits to RETRACTING rather than footnoting any move over 0.02.
- Step 3 isolates the question that actually matters — does the mechanistic feature ADD to GC, or re-encode it — as a 2-feature paired test, because a null there is itself a real result.
- Both substrates the user proposed were already cached (321,123 fragments at 48-499 bp; a designed sigma70 library) after I had told them the longer-sequence work needed data we did not have; Step 6 records the census so the frag library cannot be lost again.

---

## [plan_file: Claim_Guardrails_Plan/] 2026-10-13
**Status:** executed
**Summary:** Stop rung-scoped and door-closing claims from escaping as global facts, by making the absent field impossible, the judge's payload factual, and the trigger harness-bound.
**Key decisions:**
- Per-file orphan detection was KILLED by evidence during research — the fragment files are referenced at `dna_decode/glm/genomewide.py:48-49`, so they are not orphans; the real defect is `size_lever` present on 1 of 4 census rungs, which makes an absent field read as a global statement.
- The symmetry/utilization verdict is surfaced in `scripts/project_status.py` — the surface `CLAUDE.md` already instructs running before ANY scope claim — rather than in a new standalone CLI.
- The external review payload gains a numbered `## Load-Bearing Claims` block so the reviewer can challenge the FRAMING, not only the proposal (measured: it caught the claims surfaced as uncertain, and could not catch the ones stated as settled background).
- Stop-hook feasibility is unverified on this build, so it is a probe step (Step 1) and the closing-claim check ships INERT with `--print-settings`; arming the live `settings.json` stays a user decision.

---
## [plan_file: Tile_Substrate_Selection_Value_And_The_Untried_Hybrid_Arm_Plan/] 2026-10-14
**Status:** executed
**Summary:** The live `ceiling:` criterion asks for the best PREDICTION of promoter activity while the project's own 2026-10-07 measurement concluded the scoring half is adequate and the generator is the bottleneck — so measure what the tile rung's best scorer (0.3968 against a 0.941 ceiling) is actually worth to a CHOICE, and run the one untried combination of the learned conv encoder with the biophysical scalar.
**Key decisions:**
- The selection-value run is deliberately NOT declared as a ceiling arm — an arm is a candidate approach to raising the metric, whereas this is a decision instrument about whether that metric matters; filing it as an arm would make the ledger claim an improvement attempt that was never attempted.
- Generator work is explicitly out of scope: `features/glm-generator-finetune/` already carries a technical plan that is DEFERRED BY DESIGN with a named unblock trigger, so proposing it here would be the repo's recorded orientation error #3.
- Neither existing arm persists per-tile predictions (`scripts/glm_encoder_gate.py` deliberately does `r.pop("predictions")` — "one float"), so a single shared Step-2 prediction table feeds both measurements instead of each re-fitting independently, with the published reconcile anchors (gc seed 0 = 0.3000, max_tx = 0.3968) recomputed FROM the persisted vectors as the proof it reads the same substrate.
- A prior recorded decision conflicts and is left unresolved rather than overridden: `wiki/decisions-log.md` 2026-10-13 found the fragment rung attractive once its ceiling was corrected to 0.79, while this session measured only 3.30% of its 321,123 rows above 2x the median — different quantities, both able to hold, and no step here touches that arm.

---
## [plan_file: CABBAGE_G8_Closure_Lineage_Corrected_Effective_N_For_The_Four_Scored_Cells_Plan/] 2026-10-17
**Summary:** Close the one open label gate (G8) on the project's strongest label substrate by computing minority-class effective lineage counts for the four scored CABBAGE cells and feeding them into the existing code-owned `rejection_gates.g8_dedup_collapses_balance`, which returns INSUFFICIENT_DATA today because nothing supplies `min_effective_lineages` -- written into a namespace-separate sidecar because two of the four cells collide exactly with keys already in `wiki/provdisjoint_lineage_metrics.json`.
**Key decisions:**
- The sidecar is namespace-separate (`wiki/cabbage_lineage_metrics.json`, schema `cabbage-lineage-metrics-v1`) because the collision is MEASURED, not hypothetical: the CABBAGE cells key on `amrfinder_organism` and the provdisjoint lineage file already holds `Campylobacter x ciprofloxacin` and `Escherichia_coli_Shigella x gentamicin`, so a shared-key write would silently overwrite two provdisjoint cells.
- Clustering by determinant profile is explicitly forbidden as circular -- the portal's pre-computed AMRFinderPlus tree is the cheap-looking lineage proxy, but the decoder's prediction is a function of those same determinants, so lineages must come from genome distance (Mash) at the fixed (0.001, 0.005) thresholds with NO threshold search.
- `min_effective_lineages` is defined as the MINORITY class's effective lineage count, on G8's own "smallest class" wording; the majority class is ~100x larger and is not separately clustered, and because lineage count is not monotone in isolate count this is recorded as a scoped reading rather than a proof.
- Merge-or-refuse semantics are defined BEFORE the first increment (per the 2026-10-14 lesson that staged writes over a shared artifact are silently lossy), and a G8 TRIP is pre-committed as a valid finding about the substrate rather than a failure to tune away.

---
## [plan_file: Mission_Reconciliation_A_Native_Clonality_Route_Plan/] 2026-10-18
**Status:** as-built
**Executed:** 2026-10-19 — 8 of 9 steps built (sequential; parallel mode refused because the git
toplevel was the HOME repo, whose origin is an unrelated project). **Step 6 NOT RUN by the plan's own
pre-commitment**: it fires only on Step 5 exit 0, and Step 5 returned exit 2 `INSUFFICIENT_DATA`
(`data/raw/` is empty with D: offline), so the G8 bar is deliberately unamended. **D2 is still
outstanding.** Three plan-level errors were corrected during execution and are recorded in
`.claude/execute-plan-state/Mission_Reconciliation_A_Native_Clonality_Route_Plan.json`: Step 1's
producer check was unsatisfiable for 4 predicates, Step 2's "all four cells are 96-98% USA" is false
for the chosen cell (58.4%), and Step 4's clause 3 is logically implied by clause 1 so the plan's
clause-3 test was unconstructible. Plan folder left in place, not archived.
**Summary:** v1 with D1-D7 answered: the crosscheck bar is now DERIVED from the committed lineage table rather than asserted, the arm-kill option is withdrawn because code refuses it, and the versioning recommendation is reversed to `git init` in place on measured evidence. Saved IN PLACE over v1 per the save-once rule (v1 preserved as `technical-plan.md.v1bak`); nine steps, three waves, max parallelism 5.
**Key decisions:**
- The crosscheck bar is DERIVED from the gate's own arithmetic, not asserted. All 20 cell-threshold pairs in `wiki/provdisjoint_lineage_metrics.json` give minority effective-lineage counts `2,4,5,6,7,9,11,13,14,14,14,15,16,16,17,19,21,23,23,24` against a bar of 3 -- **19 PASS, exactly 1 TRIP, median 14** -- so v1's "identical verdict per cell" clause is nearly VACUOUS on its own and all discriminating power sits in one pair (`Klebsiella x ciprofloxacin @ 0.005`, minority 2). v1's `ARI >= 0.80` is unanchored (nothing in `g8_dedup_collapses_balance` consumes partition similarity) and `cluster count within 25%` binds only where verdict-identity already binds harder; both are DEMOTED to reported diagnostics. The three gate clauses are now: verdict identity (necessary, labelled nearly-vacuous, with the 19/20 base rate stamped in a `non_vacuity` block) + exact equality of the minority count on the three pairs within +/-2 of the bar + **the TRIP must reproduce**, because a method that turns the project's only real negative into a PASS manufactures lineage diversity and a bar that cannot fail on its one real negative is theatre.
- The arm-kill option v1 offered does not exist. `arms_ledger.kill_arm` requires the arm's OWN executed evidence and refuses redundancy reasons, routing a no-evidence kill to explicit user authority -- R6 working as designed. Withdrawn from the plan and from this entry; the ceiling stays `blocked:untried-arm`, which is the honest state, and reaching `plateau` by declining to declare would buy a verdict through scope reduction.
- D6 is reversed on a measured fact: the live `.gitignore` carries 4 `!soraya_runs/` negations and the sg8 clone carries 3, missing `!soraya_runs/constraint-expiry.json`. Committing the live copy into sg8 under sg8's rules would silently drop the R9 constraint registry (10 registered scope cuts), reproducing the exact defect the live `.gitignore` comment says was fixed on 2026-10-10. `git init` in place also fixes the anchoring bug hit live this session -- `git rev-parse --show-toplevel` resolves to the home directory, where a different project's `wiki/plans-index.md` sits. `git reset --hard` / `clean -fd` / `checkout .` are FORBIDDEN in that step and grep-guarded; only a mixed `git reset origin/main` is permitted.
- v1's single Step 4 is SPLIT into freeze-the-bar (offline: no drive, no sourmash, no network -- runnable today) and run-the-measurement (drive-gated), so the bar lands even though D: and E: are offline and Step 5's expected outcome today is exit 2 `INSUFFICIENT_DATA`. The `.gitignore` negations have meanwhile **never been verified by git** -- asserted by comment only, because there is no repository to run `check-ignore` against, which Step 9 makes testable for the first time.
- One decision remains genuinely outstanding: **D2**, accepting `sourmash` as an admissible G8 distance source conditional on Step 5 clearing the frozen bar. It is the only item `ask_gate` classified affirmatively (`user:acceptance-bar`). D1/D3/D4/D5/D7 are answered and encoded in the steps.

---

## [plan_file: Discharge_The_Queued_Sampling_Sweep_G_D_Unblock_Trigger_Plan/] 2026-10-20
**Status:** as-built (partial) — Steps 1-2 executed 2026-10-20 (`validate_comparison_mode` + its wiring into `scripts/glm_generator_falsifier.py`; invalidation memo `wiki/glm_sweep_invalidation_2026-10-20.md`). **Steps 3-6 blocked:substrate** — the `E:` volume detached mid-execution and the 4.33 GiB GENERator-1.2B weights lived on `E:/hf_cache` with no C: copy. The sweep artifact does NOT exist, so G-D's unblock trigger is **still undischarged**; resume conditions in `TODOS.md`.
**Summary:** The sampling sweep is not a new idea -- it is a queued, pre-registered action and the named unblock trigger for GLM family G-D, and it has never produced a valid artifact. Six steps, five waves, max parallelism 2; critical path 1 -> 3 -> 4 -> 5 -> 6.
**Key decisions:**
- **Relocated from a new measurement to discharging an existing predecessor.** `project_state/glm-umbrella-2026-10-07.md:18` has G-D `blocked_by: sampling sweep + 8 GB GPU`, and `features/glm-generator-finetune/technical-plan.md:21` names the sweep artifact as the unblock trigger. `wiki/plans-index.md:708` already records that proposing generator work while that deferred plan stands "would be the repo's recorded orientation error #3" -- this plan discharges the predecessor and explicitly does NOT start fine-tuning (Step 6).
- **The comparator and the decision rule are taken from the record, not invented.** The Markov null's `0.5990` (`kmer`) / `0.6679` (`both`) and the verdict `WORSE_THAN_MARKOV_NULL` are confirmed in the ledger against `wiki/glm_generator_falsifier_REAL_2026-10-07.json`, and the premise rule is verbatim from the feature plan: if the sweep clears the null, "this family's premise weakens materially". An earlier draft derived a fresh equivalence band; that was dropped because the band would have measured the NULL's seed spread rather than the uncertainty of the GLM-minus-null difference, which is systematically too narrow.
- **The real blocker was never the hardware.** The 8 GB GPU gates fine-tuning, not the sweep -- the sweep is CPU inference and was runnable all along. It was blocked by the sampling knobs being INERT (fixed 2026-10-20, `wiki/glm_temperature_knob_2026-10-20.md`), so any sweep run before that fix could not have varied sampling. The 2026-10-19 attempt was doubly invalid: dead knob AND `conditional=False` against the aligned promoter set.
- **Mode mismatch becomes a contract refusal, and the grid is downward-only on a measured argument.** Step 1 refuses all four invalid `(natural_set, conditional)` pairings including `both` (the runner builds prompts from `kinds[0]` only). The grid sweeps temperature DOWN because the uniform control scores `0.9408` against the GLM's `0.7237`, so flattening moves toward the worst arm on record; `top_k` is deferred to keep levers attributable. Carried honest limit: `baselines.py:92` has no conditional Markov variant, so the null is unconditional while the GLM is conditioned -- the comparison handicaps the null and a GLM loss is understated.

---

## [plan_file: Close_The_Pre_Grid_Defects_In_The_Sampling_Sweep_Instrumentation_Plan/] 2026-10-21
**Status:** executed — archived to `executed_plans/` 2026-10-21; all six steps landed, none skipped or blocked. Sits ahead of Steps 4-6 of `Discharge_The_Queued_Sampling_Sweep_G_D_Unblock_Trigger_Plan/`, whose Step 3 anchor is in flight; two of these fixes change how that plan's grid is read, so this one lands first.
**Summary:** Four defects in the instrumentation that gates the temperature grid, found by review before the grid ran; two would have silently voided or gutted it. Six steps, three waves, max parallelism 3; critical path 1 -> 3 -> 6.
**Key decisions:**
- **The geometry fix is structural, not a value edit.** The artifact records `positional_bins` as `a.bins` (`glm_generator_falsifier.py:258`) while the `--compare-to` projection records `None` unless the mode is positional/both (`:129`). Measured: a `--modes kmer` run against its own kmer-only baseline refuses with `{'positional_bins': (10, None)}`. Changing the one literal would fix today's divergence and leave the mechanism -- two parallel hand-written views of the same run -- intact, so Step 1 single-sources both sites through `geometry_from_args(a)`.
- **The grid's knob-exclusion rule needed three states, not a bool.** Step 4 of the live plan excludes any point whose `knob_verified_end_to_end` is false; verification is gated on `requested_non_default` (`:170`), which is False at T=1.0, so the real in-flight anchor artifact records all three knob fields false and a literal reading excludes the comparator the other two points are measured against. The plan's own gate 2 (`:110`) was already correctly scoped to NON-DEFAULT points -- the rule existed in three places and disagreed with itself, so Step 2 gives it one code-owned definition (`sweep_gates.verdict_eligibility`) and Step 4 aligns the prose.
- **An over-claim from the review was corrected before planning, not after.** The review said the Markov-null cross-check was unspecified; the live plan already specifies it against the recorded `0.5990` / `0.6679` (`:102-103`). What is actually missing is that it is prose rather than a coded gate, and that it never compares anchor-vs-grid-point. `null_reproduced` covers both, at `tol=0.0` because the null reproduced to four decimals across two independent runs.
- **Scope held to instrumentation.** This plan does not run the grid, touch the pre-registered comparator, or widen the grid. The seed replicate (no generation-variance floor exists: every point uses seed 7, and the only noise figure is the discriminator's natural-vs-natural self-control) and T=1.2 (the uniform control rules out the LIMIT of flattening, not mild flattening) are left as Open Questions rather than folded in, because widening a pre-registered grid after seeing the anchor is what pre-registration exists to prevent.

---

## [plan_file: Make_The_Tile_Chain_S_Substrate_Legible_And_Classify_Its_Wall_Plan/] 2026-10-21
**Status:** executed — archived to `executed_plans/` 2026-10-21; all five steps landed, none skipped or blocked. Verification Signal 2 (the measurement the whole wall classification rests on) landed stronger than specified: the tile load not only got past, it reproduced the published `44106` tiles and `0.9410` ceiling, so the `E:` copy is the published substrate rather than a file of the right name. The `promcalc` half stays `data-absent` with a reachable-but-user-gated regeneration path.
**Summary:** A pre-registered run has sat unexecuted since 2026-10-17 behind a substrate nobody had located; measurement splits the blocker into two dependencies with different wall classes -- the MPRA peak-tile data present on `E:` but addressed at `D:`, and the promcalc predictions absent from every attached drive. Five steps, three waves, max parallelism 2; critical path 1 -> 3 -> 4.
**Key decisions:**
- **The scope is diagnosis and legibility, not execution.** The plan does not run the pre-registered comparison, regenerate promcalc, install its toolchain, or touch the frozen acceptance bar -- it makes the two walls legible and records which class each belongs to.
- **Routing reuses `external_root` rather than adding a second resolver, and `allow_discovered` stays False.** `resolve_external_root(configured, *, allow_discovered=False, required=())` already refuses to substitute by default; auto-adopting `E:` would convert a loud missing-ROOT into a quiet missing-DATASET, which is the failure that module was written about. The operator passes `--mpra-cache` explicitly.
- **A correction to my own prior VOI answer is recorded in the plan, not buried.** I asserted the substrate was present on the strength of `E:/PythonProjects/dna_decode_cache/mpra`; that is the raw MPRA data, not the promcalc input the chain consumes, and `scripts/glm_tile_predictions.py:282` calls `load_peak_tiles()` with no arguments so it takes `D:/dna_decode_cache/mpra` unconditionally and dies with an unhandled `WinError 21`.
- **The plan's central claim rests on one run, and the plan says so.** Verification Signal 2 -- that `--mpra-cache E:/PythonProjects/dna_decode_cache/mpra` gets PAST the tile load and fails only on the absent promcalc input -- is what decides the wall classification. If it fails for a third reason, Step 3 must say the classification is unsupported rather than classify on argument.
- **Three decisions left as Open Questions rather than folded into scope:** whether regenerating promcalc here is worth the `REFUSED_ANCHOR_MISMATCH` risk, whether `allow_discovered=True` is ever right for the MPRA cache specifically, and whether a frozen pre-registration's stale `execution_notes` may be corrected in place.

---
## [plan_file: Regenerate_The_Promcalc_Substrate_And_Run_Its_Pre_Registered_Comparison_Plan/] 2026-10-22
**Summary:** The tile chain's two substrate dependencies are now cleanly separated and exactly one is left -- the chain gets past the tile load and fails on only promcalc -- so this plan restores that input by regenerating the per-site mechanistic decomposition locally and runs the EXISTING frozen pre-registered comparison over it, adding no arm and no new acceptance bar.
**Key decisions:**
- **The frozen reconcile block IS the validity anchor, and no new bar is written.** `PREREGISTERED["reconcile"]` already holds `max_tx_median` 0.3968 +/-0.02 and `gc_seed0` 0.3000 +/-0.01; a regenerated table that reproduces `max_tx` median within tolerance IS the published substrate, and one that does not makes stage C refuse rather than score a different substrate. `PREREGISTERED` is not edited -- if the result is `NO_GAIN` that is the answer to the pre-registered question and it ships as the answer.
- **A bounded smoke gate sits between provisioning and the long run, and it is what paid off.** Step 4 verifies the header equals `SITE_FIELDS` and the per-tile site count is ~73 before Step 5 commits the wall-clock; Risk Flag 1 (`promoter_calculator` version drift, marked `[unverified]` because the version used for the 2026-10-12 run is recorded nowhere) then MATERIALIZED as two independent breaks on 1.2.4 and the gate caught both in 24 s.
- **Stage B must NOT import `dna_decode`, so it gets a self-contained reachability check and its first-ever tests.** The module's docstring stated that boundary and nothing enforced it (`grep -rln promcalc_decompose tests/` returned nothing); Step 2 adds AST guards rather than regexes, because the module legitimately MENTIONS `dna_decode` twice without importing it and a regex cannot tell those apart.
- **SEQUENTIAL execution is recommended over the computed 2-way parallelism.** Wave 0 offers only two parallel steps, and `/data/*` is gitignored with force-added files, which makes a worktree's absent-data failure set unreconcilable against the parent -- the same reason the 2026-10-21 tile-chain plan ran sequentially. The one real cost is Step 5's wall-clock, which no worktree parallelism shortens.
- **Four decisions left as Open Questions rather than folded into scope:** where the regenerated output should live, whether the lost 88.4% shard set is recoverable, whether the `orthogonal-modality-stack` arm runs here or next (scoped OUT -- a new arm is a separate pre-registration), and whether `promotercalculator` should be version-pinned.

---

## [plan_file: Amend_The_SOTA_Scan_Five_Wrong_Claims_And_Guard_The_Scope_Error_Plan/] 2026-10-23
**Status:** executed
**Summary:** Three wrong claims and one wrong accounting sit in two committed, pushed `wiki/` artifacts (`wiki/ai_genomics_sota_scan_2026-10-22.{md,json}`) and in a pushed commit-message body; an adversarial review of that scan found them, and this plan amends them and guards the one whose error class this project has already paid three months for.
**Key decisions:**
- C-1 is the load-bearing fix: both external benchmarks are ZERO-SHOT LOG-LIKELIHOOD probes while the encoder gate is a FITTED model whose artifact mentions likelihood zero times, so "reproduce" is withdrawn in favour of "consistent in direction".
- C-2 is WITHDRAWN rather than answered: the code pins the v2 model id at five sites, the non-v2 id does not resolve publicly, and the local snapshot equals upstream HEAD.
- M-1 corrects the component split to an enumerated 4 clean / 3 absent / 2 composites, since `dG_total` and `dG_bind` sum over the absent terms.
- Sequential execution recommended over the computed 2-way parallelism; Step 3's guard is the only item beyond the review's literal scope, and dropping it is left open.

---

## [plan_file: Reconcile_The_Three_Disagreeing_Registries_And_Re_Scope_The_Stack_Arm_Plan/] 2026-10-23
**Status:** candidate - 7 steps / 4 waves; no new measurement arm, no frozen-unit change. Amended at save time with three executor-ratified decisions, two of which went against the emitted draft.
**Summary:** Three registries that record what has been measured contradict each other, and in one session that drift produced three successive recommendations to redo already-executed work; this reconciles them, closes the guard gap that let a wrong derived ratio through, and re-scopes the orthogonal-stack arm on its own executed evidence without killing it.
**Key decisions:**
- The two string-level registry guards originally specified were WITHDRAWN after being run against the historical state: one fired on NOTHING (rung key `fragments_LB` vs arm `fragment-rung-...`, a singular/plural mismatch) and the other on ALL FOUR planned arms. Replaced by one referential-integrity check over a new `measured_by` field, because a reference either resolves or it does not.
- `largest_n_measured` records **150000**, the literal largest N any measurement used; 321,123 would be false, and the consumer renders this field verbatim beside a separate `verdict`, so the nuance belongs in `size_lever`.
- The PromoterAtlas successor question is PREMATURE rather than expensive: a recorded, still-open circularity question (its `urtecho2018` head may have been fit on GSE108535) must be settled first, which is now Step 6. The arm stays `planned` either way (R6).
- The existing `test_no_rung_INHERITS_another_rungs_ceiling` compares the ceiling FIELD across rungs and therefore cannot see a wrong derived RATIO -- which made a one-line arithmetic check the plan's primary verification signal, authored to FAIL before the fix.

---

## [plan_file: Measure_The_Stacking_Question_Instead_Of_Arguing_It_And_Correct_Two_Published_Over_Claims_Plan/] 2026-10-26
**Status:** executed — archived to `executed_plans/` 2026-10-26 (all 7 steps; see its `execution-log.md`). Outcome: the pre-registered prediction was FALSIFIED — stacking verdict `WEAK_STACK`, a third channel adds +0.0145 on 10/10 seeds with a CI excluding zero.
**Summary:** A run was declined on an orthogonality argument inside a script whose own frozen bar records that the orthogonality number is `not_a_gate` and that a prediction a combine will fail is not a substitute for measuring it; this pre-registers a stacking bar, makes the arm able to express the stacking question at all, adds the decomposition combos, runs it, and corrects two over-claims already published in commit e96b5591 and umbrella ledger row 17.
**Key decisions:**
- The stacking bar is an ADDITIVE `PREREGISTERED` key, never an edit: `test_frozen_bar_mirrors_the_decomposition_arm` pins margin 0.02 / min_seeds_winning 8 / comparator max_tx, and retro-fitting the answered question's bar is the failure being avoided.
- `predicted_outcome` and `negative_scope` are written BEFORE the run, because a negative IS the prediction (decomposition<->max_tx +0.7812 against gc<->max_tx +0.5508, and gc-as-third already lost 0.4217 vs 0.4254).
- Four things around the generic `COMBOS` loop are hardcoded to the 2-channel -- the paired statistics, `verdict()`, the missing-scorer guard and the orthogonality pair -- so a new combo would otherwise land as a median with no CI that no verdict judges.
- `max_tx <-> decomposition` measures +0.7812, so the published 'redundant by construction' claim is false as stated; what survives is that gc<->conv at +0.4593 is comparably orthogonal to the working pair at +0.3862 and gc-as-third still lost.
- The ceiling arm is narrowed, never killed, on a negative (R6: an arm dies only by its own executed evidence).

---

## [plan_file: Close_The_Verdict_Vocabulary_Defect_The_Review_Found_And_Scope_The_Positive_Finding_Plan/] 2026-10-26
**Summary:** A post-ship review of the stacking measurement found one defect that matters -- `stacking_verdict_for` returns `WEAK_STACK` for any statistic with `median > 0`, so a gain that reproduced on 10 of 10 seeds and positive noise at 4 of 10 receive the same machine-readable verdict -- plus two claims that are scoped wrongly.
**Key decisions:**
- The defect is in the PRE-REGISTRATION, not only the code: `PREREGISTERED["stacking"]["verdicts"]["WEAK_STACK"]` reads 'gain > 0 but below the margin or the seed count', so the code implements the frozen definition faithfully and the fix edits a frozen bar after the result is known.
- What makes that edit legitimate is a blocking NEUTRALITY GATE plus the reuse of the already-frozen `min_seeds_winning` (8) instead of a new threshold: Step 4 proves the changed field set is exactly `{stacking_verdict_detail, honest_limits, preregistered}` and that no measured verdict moved, and if one did the response is to revert Steps 1-3 rather than argue the result forward.
- The new key `INDETERMINATE_GAIN_NOT_REPRODUCIBLE` joins the existing `INDETERMINATE_*` family and must also enter the aggregate precedence tuple -- otherwise an arm whose every combo is unreproducible-positive falls through to `NO_STACK`, re-creating the same defect at the aggregate level.
- The aggregate detail string names only the combos that cleared (`hybrid_conv_maxtx_gc -> NO_STACK` is in `stacking_per_combo` but absent from the string), while `render_md`'s per-combo table already lists losers -- so the JSON path is fixed to do what the markdown path does, reusing `sorted(per)` from the fallback four lines below.
- The published 'orthogonality argument got the direction backwards' claim is scoped, not withdrawn: `scripts/glm_tile_predictions.py:357-358` passes one `dec` dict to both `tile_features()` and `max_tx_scalar()`, so the counterexample is a reduction/superset pair rather than two modalities, and the caveat moves up beside the positive headline instead of sitting only in the negative's scope.
- The CI estimand finding is RECORDED AND DELIBERATELY NOT FIXED: the interval is a normal approximation on the mean with z=1.96 while the point estimate is the median and t(9)=2.262 is correct at n=10, but re-derivation under t leaves all three conclusions intact and `promcalc_decomposition_arm.paired` is shared with the published parent arm, so a fix moves parent numbers and needs its own pre-registration.
- Sequential execution over the computed 3-way parallelism in wave 4, because `data/promcalc/tile_predictions/` is gitignored so a worktree cannot see the tables and its Step-4 baseline would be unreconcilable.
- Four decisions left as OPEN QUESTIONS rather than folded into scope: whether the untested new-modality-family direction becomes a `planned` arm, whether a bar inherited from a different question was ever right here, whether committing is authorized, and whether `verdict()`'s parent `WEAK_GAIN` branch -- which carries the identical conflation and produced the PUBLISHED `HYBRID_ADDS` -- should move too.

---

## [plan_file: Correct_Two_Wrong_Claims_I_Committed_And_Make_The_Next_Check_Runnable_Plan/] 2026-10-28
**Status:** executed — 2026-10-28 at FULL scope (all 8 steps); archived to `executed_plans/Correct_Two_Wrong_Claims_I_Committed_And_Make_The_Next_Check_Runnable_Plan/` with an execution log recording six deviations. Commit 1a9a0ef3 — amended 2026-10-28 after a pre-exec review: Step 3 gained the classifier-extraction detail plus a byte-identical equivalence proof, the self-contradicting read-only step split into 7 (report) + 8 (correct), and the plan renumbered to 8 steps. `/save-plan` ran BEFORE that review, so the fix is an in-place edit rather than a second save, per the save-once rule.
**Summary:** Commit b28fa8dc recorded an honest refusal of the lentiMPRA published metric but wrapped it in two claims that are wrong, plus one inherited over-claim, all sitting in the surfaces a future session reads first.
**Key decisions:**
- Scope the docstring's claim to the rows the parser actually READS, rather than asserting what the sheet contains -- every row that is not a cell type, `test fold`, or numeric is skipped silently.
- Replace the decisive-next-check (the header row carries no metric) with the rows the parser DISCARDS, and record the superseded wording verbatim rather than overwriting it.
- Ship `unparsed_rows()` so the real check is runnable code, proven non-vacuous by a planted caption that `published_incumbents()` drops and it returns.
- Separate cannot-COMPARE from cannot-RUN: the metric is not the eukaryotic arm's blocker, and correct the out-of-repo resume checkpoint, which the next session reads first.

---

## [plan_file: Amend_The_Saved_Correction_Plan_So_Its_Two_Defects_Cannot_Ship_Plan/] 2026-10-28
**Status:** executed
**Summary:** The plan saved at `plans/Correct_Two_Wrong_Claims_I_Committed_And_Make_The_Next_Check_Runnable_Plan/technical-plan.md` is sound in intent and carries two defects that would bite during execution, plus five smaller ones.
**Key decisions:**
- Close the two execution-blocking defects: make the `unparsed_rows()` step's classifier extraction explicit (the parser's predicates are STATEFUL, so sharing them rewrites a test-pinned loop) and give it the missing byte-identical equivalence proof.
- Split the step whose `Files:` declared read-only while its body authorised prose edits -- the toolkit requires a numeric `### Step N:`, so this renumbers that plan to 8 steps and the arms ledger never enters any `Files:` line.
- Five medium corrections: drop `superseded_claim` from the runtime return value (a payload that grows a field per correction is unbounded -- history belongs in the memo), remove an unsourced numeric interval from a provenance-discipline memo, and move the shared-global-path constraint into the step that writes it.
- Re-validate via the toolkit rather than hand-editing the wave table, and declare a `**Status:**` on the index entry -- 38 existing entries carry one and the prior entry did not.

---
## [plan_file: Record_The_Fragment_Rung_Measurements_In_Its_Family_Ledger_And_Scope_Two_Negatives_Plan/] 2026-10-30
**Status:** executed
**Summary:** The fragment-pyramid rung produced three measurements over 2026-10-28/29 -- a 10-seed Kaggle T4 run, an independent server1 replication, and a 40-seed null extension that pooled to 50 seeds -- and none of them is recorded in any family ledger; they exist only as wiki/ artifacts and commit messages, invisible to advance_ranker and to every fresh session.
**Key decisions:**
- Step 1 records the rung's measured history in G-A (`glm-learned-representation-2026-10-07`) as one Action-Log row, quoting the POOLED 50-seed null median +0.0242 (which FAILS the 0.02 bar) rather than the flattering fresh-seed 0.0191, and surfacing bar re-specification as an acceptance-bar decision rather than taking it.
- Step 2 appends a boundary (not a revision) to G-C: `NO_GAIN` is evidence from a substrate where the eukaryotic mechanism that would make condition-conditioning pay is structurally absent.
- Step 3 extends the existing sigma70 statement at `promcalc_decomposition_arm.py:14` in place with the eukaryotic non-transfer consequence, rather than starting a second copy elsewhere.
- Sequential execution chosen over the computed 3-way parallelism: worktree isolation is the wrong shape for three minute-scale edits in a shared tree.

---
## [plan_file: Frame_Conditioning_Does_Corpus_Window_Position_Explain_PromoterAtlas_0_5076_Plan/] 2026-11-01
**Status:** as-built - all 7 steps executed 2026-11-05; verdict FRAME_PARTIAL, unresolved against FRAME_EXPLAINS. Result `wiki/promoteratlas_frame_result_2026-11-01.md`. DIVERGED from the plan in two recorded ways: the grader carries an eighth outcome (INDETERMINATE_ABSORPTION_NOT_ATTRIBUTABLE) the plan did not name, pending user ratification; and `in_window_full` is implemented as UNION coverage, which is the definition the plan's own pinned 8,239 figure was measured with rather than the "entirely inside one" its prose says. NOT yet moved to executed_plans/: tests/test_frame_window_ordering.py hardcodes the plans/ path, and the pending ratification would amend this plan.
**Summary:** The linear experiments showed that removing the detection direction does not cost the atlas channel; this asks the same question from the other side — hand the baseline the exact positional rule that built the pretraining corpus, and see whether the gain survives.
**Key decisions:**
- Three cells in increasing strength: C1 asks whether the encoder KNOWS corpus membership, C2 whether handing the frame to the GC baseline absorbs the atlas margin, and C3 -- the strongest -- stratifies on in-window vs out-of-window tiles, which controls for frame membership BY CONSTRUCTION and so does not require the frame to be linearly modellable.
- Step 1 reproduces the authors' `extract_promoter_regions` INCLUDING two apparent defects (a gene skipped by the `start < 200` guard does not update the running `last_end`; the reverse branch compares against the previous gene's START), each pinned by a test that fails if a future edit tidies it -- because the question is what the corpus CONTAINED, not what it should have contained. **It does NOT claim EXACT reproduction** (amended 2026-11-01): the upstream function threads `last_end` in FILE order, the cached annotation's rows are not coordinate-ascending, and the authors read GenBank rather than this GFF3 -- so row ordering is an explicit parameter defaulting to sorted, the divergence is measured at 26 windows and 146 tiles, and every pinned figure is labelled with the ordering it came from.
- Every frame feature locates tiles by direct sequence search and never reads the substrate's `start`/`end`: measured agreement is 1193/43061 = 2.77% with offsets in families (+1976/+1977/+1978, +776/+777), so the stated coordinates would yield a fully self-consistent and entirely wrong frame.
- Step 4 (the grader) sits in Wave 0 rather than beside the bar, because it is a pure function over a dataclass -- so every outcome's reachability is proven BEFORE any measurement exists, and the reachable set must EQUAL the check order rather than merely be contained in it.
- Sidecar extraction carved nothing: `Implementation Steps` is on the extract denylist since `waves` parses it.

---
## [plan_file: Clear_The_Three_Blockers_The_Frame_Conditioning_Review_Found_Plan/] 2026-11-01
**Status:** executed
**Summary:** One of the three is live code and the other two are amendments to an unexecuted plan, and the first one is larger than the review estimated because routing a loader through its owner means satisfying the owner's stricter column contract in seven test fixtures.
**Key decisions:**
- Steps 1 and 2 are deliberately kept separate rather than merged, so that adding the guard's exemption row is a distinct reviewable act and the guard can be observed FAILING between them -- which proves the row is doing real work rather than papering over a live second reader of the substrate.
- The loader regression is fixed by routing through the substrate's registered owner rather than by exempting it: measured, `load_peak_tiles` already returns all 46,713 rows including the 936 `random` and 470 `neg_control` rows at 150 base pairs, byte-identical to what the second loader produced, so the violation dissolves instead of being traded away.
- The window-ordering divergence is MEASURED into its own artifact rather than asserted, and a zero symmetric difference between the two orderings is pre-committed as a reportable finding meaning the second blocker was not real -- so there is no incentive to tune the comparison until it finds something.
- The plan corrects two claims made by the review that prompted it: the "roughly a ten-line change" sizing is wrong because seven of nine test fixtures break against the owner's eight-column contract, and the "an ALLOWED_MENTIONS entry would be the wrong fix" claim is only half right because the guard matches the bare pattern `\bGSE\d+` across whole files including docstrings.

---
## [plan_file: Correct_The_Amendment_Plans_Two_Defects_And_Settle_Its_One_Open_Choice_Plan/] 2026-11-01
**Status:** executed
**Summary:** Deliberately small: all three corrections are edits to one plan document, the chain is now two planning cycles deep with no code changed, and the only live defect in it stays red until that plan is executed.
**Key decisions:**
- All three corrections turn out to be edits to a SINGLE file, because the stale index bullet is rewritten when the corrected plan is executed rather than now -- so the plan is two steps, not three, and says so instead of inflating the decomposition.
- The failing substring test is replaced with a syntax-tree assertion following `tests/test_amr_uncounted.py` lines 145-158, a convention already used in 8 test files; the correction adopts a house pattern rather than inventing one, and records that a text search was rejected rather than overlooked.
- The output-location question resolves to giving the ordering comparison its OWN script rather than adding a flag to the committed probe, because a forgotten flag silently rewrites an artifact two documents cite while duplication fails loudly -- the cheaper failure is named explicitly.
- The plan records its own disproportion as a high-severity risk: the chain is two planning cycles deep with no code changed, the red ownership guard is still red one plan away, and a fourth review cycle on the same subject should be read as a signal to stop planning and execute.

---
## [plan_file: Positional_PromoterAtlas_Arm_Does_Position_Resolved_Latent_Structure_Beat_The_Mean_Pool_Plan/] 2026-11-01
**Summary:** Tests whether a position-resolved reduction of the SAME frozen PromoterAtlas latent beats the masked-mean-pool incumbent at median Spearman 0.5076 by the rung's inherited 0.02 margin -- the last `planned` arm on the tile-chain ceiling criterion, declared under R6 and previously planless.
**Key decisions:**
- The plan narrows the arm against its own declared rationale, which I wrote: peak tiles carry no TSS or promoter register, so the arm CANNOT test the -35/-10 spacing claim, and position is relative to an arbitrary 150 bp window rather than to a promoter frame.
- Because of that, anchor-free channel AUTOCORRELATION is a declared CO-PRIMARY beside 10-bin means rather than a second shot at the same hypothesis -- spacing is translation-invariant, so bins cannot target it and autocorrelation can; both are judged at a Bonferroni-corrected two-primary level written into the bar, with four named secondaries explicitly ineligible as the arm's result.
- A PARITY gate is the thing that makes every later number comparable to 0.5076: the global mean is derived from the stored equal-size bin means and must reproduce the committed `tile_embeddings_native150_n44106.npy` and its per-seed scores, and `bin_means` REFUSES a ragged final bin rather than truncating, because a silent ragged bin breaks that recovery quietly.
- Strand is handled as a declared empirical variant rather than a guess: tiles are near-balanced 21,821 plus / 22,285 minus and plus/minus are measured NOT to be reverse-complement pairs (2.6% RC overlap, zero sharing a peak), so the orientation convention of `seq` is unresolved by the data and is inferred from a performance difference -- a 1-bit inference, flagged as such.
- Clearing the last planned arm may flip `ceiling_verdict` to `met`, which is a substantive change to a criterion declared 2026-10-09 rather than bookkeeping, so Step 6 stops and surfaces it instead of recording it in passing.

---

## [plan_file: Declare_And_Run_All_Three_Successor_Arms_And_Convert_The_Guards_From_State_Pins_To_Invariants_Plan/] 2026-11-02
**Status:** as-built — Steps 1-7 EXECUTED and committed (53e64c61..3a85a638 range; declare arms, repair the constraint rail, decompose the scorer, convert the guards to invariants, re-render the memo, freeze and score the as-given arm at ASGIVEN_TIES 0.5086). Steps 8-14 are SUPERSEDED: live measurement refuted two of their premises (`ExpressionPredictor.from_pretrained` is unusable under torch 2.7.1, and the clone ships FIVE heads not four, which moves the correction to alpha/5).
**Superseded by:** Finish_The_Three_Successor_Arms_The_Expression_Heads_And_Fine_Tune_Halves_Re_Grounded_In_What_The_First_Seven_Steps_Measured_Plan/ (for Steps 8-14 only; Steps 1-7 stand as executed)
**Do not re-execute:** its execution-state file was renamed to `.superseded` so `/execute-plan` on this path starts fresh rather than resuming the refuted design.
**Summary:** The authority call left open by the positional arm's execution is answered — declare all three named successor arms under R6 and run them, rather than accept `ceiling_verdict = met` as the criterion's terminal, and clear the four pieces of residue that execution left behind.
**Key decisions:**
- Declaring any arm restores a non-empty `planned` set, so `ceiling_verdict` returns to `blocked:untried-arm`; four of the eight red guards go green on their own and re-pinning the rest becomes an ordinary re-pin rather than the escalation it would otherwise have been.
- The guards are converted from EXACT-STATE pins to INVARIANT pins plus a historical-metric SUBSET pin, so they survive declaration and all three subsequent measurements instead of needing three more re-pins.
- The expression heads are geometry-locked to 86 bp — all four `fc1.weight` are `(64, 11008)` and `11008 = 128 x 86`, against a 150 bp substrate — so the arm needs a windowing decision frozen in its bar before any head output is scored, measured against a true per-window recompute.
- The as-given arm's bar is explicitly NOT a blind pre-registration (its 0.5086 was already visible as the positional run's ineligible secondary) and therefore predicts a TIE rather than a win, with a single primary so no second rung can be fished.
- The fine-tune's compute route and seed/epoch budget are derived from a measured probe rather than an estimate, and its bar pre-commits the distinction between a budget-limited null and a representation-limited one.

---

## [plan_file: Finish_The_Three_Successor_Arms_The_Expression_Heads_And_Fine_Tune_Halves_Re_Grounded_In_What_The_First_Seven_Steps_Measured_Plan/] 2026-11-02
**Status:** superseded
**Superseded by:** Two_Unattended_Windows_Tonight_S_10_12_Hours_And_The_10_Day_Vacation_Run_Plan/ (for Steps 5-8 only; Steps 1-4 stand as executed)
**Do not re-execute:** its execution-state file was renamed to `.superseded` so `/execute-plan` on this path starts fresh rather than resuming the four steps the two-windows plan took over.
**Summary:** Supersedes Steps 8 through 14 of the successor-arms plan, redesigning the two model-touching arms -- the five shipped expression heads and the fine-tuned encoder -- against facts measured at planning time rather than inherited from research notes, after the as-given arm closed at `ASGIVEN_TIES` and all eight converted invariant guards went green.
**Key decisions:**
- `ExpressionPredictor.from_pretrained` is REFUTED as the loader and cannot be used at all: measured, `ExpressionPredictor()` raises `UnpicklingError` under torch 2.7.1 because its `__init__` calls `torch.load` with the 2.6+ `weights_only=True` default against a checkpoint embedding a Linux `pathlib.PosixPath`, independently of a second defect in the same two lines (the base path is relative). The arm therefore builds the head module itself, which is why Step 1 exists as a shared module rather than two copies.
- There are FIVE expression heads, not four, so the multiplicity divisor moves: all five carry `fc1.weight` `(64, 11008)` and base weights byte-identical to the frozen base at 124/124 tensors, maxdev 0.000e+00. The plan declares all five and corrects at alpha/5 under the standing instruction to leave no stones unturned, stating the honest cost in advance (a five-way correction makes the arm HARDER to pass), and records the `tslpred-kosuri2013` head's endpoint mismatch -- it predicts translation, not transcription, and uniquely carries `log_transform: True` -- as a limit rather than as grounds for dropping it.
- Head loading reuses `atlas_embed.audit_checkpoint`, which disassembles every pickle with `pickletools.genops` WITHOUT executing it, then loads behind the existing `PosixPath` alias. Measured: all five heads PASS that audit unchanged, so no allowlist edit is needed. The obvious alternative was tried and provably cannot work -- torch keys its allowlist on `__module__`.`__name__`, the checkpoints were pickled under numpy 1.x as `numpy.core.multiarray.scalar`, and numpy 2.4.4 exposes that object at `numpy._core.multiarray`, so the two names can never meet.
- The fine-tune is anchored to the base checkpoint's OWN pretraining recipe (`learning_rate: 0.001`, `patience: 25`, `batch_size: 1024`, `n_epochs: 2000`, read from its `config` key) rather than to invented hyperparameters, with any deviation named in the artifact; its compute route and seed/epoch budget still come from a measured probe, and its bar pre-commits the distinction between a budget-limited null and a representation-limited one.
- A state-dictionary element count for the base gives 1,847,492 against the pinned `EXPECTED_PARAMS = 1,847,428`, which looks like a drifted checkpoint and is NOT: the 64-element gap is eight rotary `inv_freq` BUFFERS, and the live refusal gate counts `model.parameters()`, which excludes buffers. The trap is written into Step 1 beside the constant because Steps 2 and 3 both re-verify the checkpoint.

---

## [plan_file: Two_Unattended_Windows_Tonight_S_10_12_Hours_And_The_10_Day_Vacation_Run_Plan/] 2026-11-02
**Status:** as-built
**Note:** Steps 1-6 executed 2026-11-03; Steps 7-8 are carried forward by Score_And_Record_The_Three_Successor_Arms_When_The_Runs_Land_And_Close_Two_Dormant_Resume_Hazards_Plan/. Execution DIVERGED: the plan recorded D: as attached with 823.8 GB free and it was not attached at execution time, which killed the first heads launch in one second until MPRA_CACHE was repointed at the verified C: copy.
**Summary:** Converts the four remaining successor-arm steps into two self-contained DETACHED runs sized to two unattended windows -- roughly 10-12 hours on 2026-11-02 and roughly 10 days from 2026-11-04 to 2026-11-13 -- because the binding constraint is ATTENDANCE rather than compute: Claude executes only when invoked, so nothing that needs a mid-flight hand can be scheduled into either window.
**Key decisions:**
- The ten-day window runs ONE long-horizon fine-tune rather than three runs at three epoch budgets. Training is sequential and deterministic given a seed, so a long run with per-epoch validation CONTAINS every shorter budget as a prefix: the frozen budget's verdict comes off the same seeds and the same data order, and the longer budgets are free. Three separate runs at E, 2E and 4E would cost 7E per seed for strictly less information, and the flat tail is what closes the budget-limited reading EMPIRICALLY instead of by inference from a subsample curve.
- A Kaggle route is rejected for the vacation window on OPERATIONAL grounds, not cost. Retrieving a kernel's output requires someone to run `kaggle kernels output`, and across ten days nothing will invoke Claude -- so a Kaggle run would finish on day one and sit unread until the 13th, while the 9-hour-per-kernel cap means the full horizon needs a chain something has to advance. A detached local run writes to disk continuously and needs nobody.
- The durable model-weights mirror targets C:, deliberately INVERTING the standing D: rule, and the argument is measured rather than tidy. `run_tile_conv_detached.bat` records six deaths of long unattended jobs on this host: four `STATUS_IN_PAGE_ERROR (0xc0000006)` while torch memory-mapped 4.33 GB off the USB volume, two with no event on any of 118 logs -- and the single ~12 h job that reached `rc=0` kept its data on C:. At 88 MB the mirror is 0.3 percent of C:'s 30.3 GB free, so the rule's purpose (keeping a chronically-full C: clear) is not violated and the bulk caches stay on D:'s 823.8 GB.
- Both windows use `Start-Process`-detached launchers rather than harness background shells, because the harness memory reaper already killed one job while the session sat idle. The existing launcher convention is copied rather than re-derived, including the sentinel-redirect order (`>>"%SENTINEL%" echo EXIT=%RC%`, redirect FIRST -- the natural ordering makes `cmd` read the digit before `>>` as a file handle and leaves the sentinel EMPTY, recorded as measured on a real run).
- A four-state status surface distinguishes `COMPLETE` / `FAILED` / `RUNNING` / `DEAD_NO_SENTINEL`, the last specifically because two of the six recorded deaths left no trace anywhere, so a reader returning after days can tell an unexplained death from a clean finish. The collector REFUSES a verdict in that state, returning `INDETERMINATE_RUN_DIED` rather than reading a partial curve as evidence.
- Two decisions stay with the user and one expires: D1, the sleep setting, which no code can enforce and which is marked `[unverified]` rather than assumed; and D2, whether to keep the 6-hour ceiling and accept Kaggle or derive it from the actual window and run locally -- answerable only until the fine-tune bar is frozen.

---

## [plan_file: Score_And_Record_The_Three_Successor_Arms_When_The_Runs_Land_And_Close_Two_Dormant_Resume_Hazards_Plan/] 2026-11-03
**Status:** active
**Note (2026-11-04):** Steps 1-5, 7 and 8 are executed; Steps 6 and 9 wait on the fine-tune run, which is now training on **server2** rather than this laptop. The host change is the execution's largest divergence and it is not a preference: this laptop hard-powered-off three times in eighteen hours under exactly this load, twice while on AC at 100%, destroying a result sidecar and git's own branch ref as 41-NUL-byte files. server2 has the same torch 2.7.1+cu118 and the same four threads, so the run is relocated rather than altered; retrieval is `scripts/retrieve_server2_finetune.py`. Measured there at ~45 min/epoch, the 7-epoch verdict budget plus the three nulls lands in ~68 h and the 21-epoch horizon just fits the 180 h ceiling. Two arms are already recorded MEASURED (as-given 0.5086 `ASGIVEN_TIES`, heads 0.1178 `HEADS_NO_GAIN`); the fine-tune arm stays `planned` and the ceiling verdict stays `blocked:untried-arm`, which is correct rather than incomplete.
**SERVER2 WENT DOWN 2026-11-04 ~21:10 UTC, mid-epoch-2, and the recovery is already armed.** Unreachable on both ping and SSH while server1's HTTP endpoint still answered 200, so the network was fine and the host itself dropped; cause unknown and NOT diagnosable from here. The epoch-1 checkpoint (`seed_0.pt`, val rho +0.6045) was written before it fell, and every epoch writes one atomically (tmp + os.replace), so a resume costs at most the epoch in flight. `scripts/watchdog_finetune_arm.py` was registered on server2 as a SYSTEM task ~20 minutes earlier and its schedule was MEASURED to repeat indefinitely (`<Interval>PT30M</Interval>`, no `Duration`, no `EndBoundary`), so it survives reboots and will relaunch the run within 30 minutes of server2 coming back, resuming from that checkpoint. Nothing here can power the machine on. **It was NOT moved to this laptop, deliberately:** the per-epoch checkpoints would make its crashes survivable (~22 min lost each), but driving a host that hard-powers-off into ~15 more power cuts over ten days is how a git ref and a result sidecar were already destroyed as 41-NUL-byte files, and that is damage to the user's primary machine rather than to this arm. On return: `scripts/retrieve_server2_finetune.py` reports what exists, and `D:\finetune_arm_run\watchdog.log` on server2 is a 30-minute-resolution timeline of its uptime and the run's state.
**Divergences from the plan body, both argued in the code:** (1) Step 2 said `run_completed` must refuse a `BOUNDED_BY_WALL_CLOCK` status, and it deliberately does not -- a run bounded in the INELIGIBLE diagnostic tail has every seed past the frozen budget and a readable verdict, so voiding it would discard a result over epochs the bar already declared cannot be the arm's result; `budget_reached` owns the case where a bound actually cost a seed or an epoch, and tests pin both directions. (2) Step 2 said `split_equality` reads the HEADS bar's `n_test_per_seed`; it reads `data/promoteratlas/local_reconcile_2026-11-01.json`, because the heads bar's own `comparator.source` names that artifact and its per-seed copies are byte-identical to it, so the heads bar is the DERIVED copy and reading the primary avoids coupling two frozen bars.
**Leader change, recorded because the ledger's `best` field cannot say it:** recording the as-given arm moved `best` from the atlas arm (0.5076) to as-given (0.5086), and both guards that exist to catch that fired. The constants were re-pinned naming the new leader, per those guards' instructions -- but the +0.0010 lead is NOT a demonstrated gain: the arm's paired CI is [-0.0068, +0.0004], contains zero, and is about seven times the margin by which it leads. Read the two as joint leaders at ~0.508.
**Summary:** Covers what happens when the two detached runs land, and moves everything that does NOT depend on them forward now -- correcting a dependency error in the plan it supersedes, since a reader of an artifact does not depend on that artifact existing, only running it does.
**Key decisions:**
- The fine-tune run artifact contains no verdict and nothing can currently produce one: `finetune_arm_run.py` emits per-seed, per-epoch curves while the frozen bar classifies on a bootstrap interval that is nowhere in the artifact. The arm therefore needs a SCORER that computes the paired bootstrap of per-seed frozen-budget values against the committed atlas per-seed and runs the bar's five gates in declared order. The superseded plan called this a "collection" and did not name it.
- The fine-tune's `split_equality` gate inherits the HEADS bar's committed `n_test_per_seed`, because the fine-tune bar carries no such reference and both bars record `frac` 0.25 and `n_seeds` 10 over the same 44,106 tiles through the same `leave_peak_out_indices`. The "no split gate" alternative is FORECLOSED, not merely weaker: `split_equality` is declared in the frozen bar's `check_order` and `build_bar` RAISES on `reachable_outcomes() != set(OUTCOMES)`, so dropping it would make `INDETERMINATE_SPLIT_MISMATCH` unreachable and the frozen bar internally inconsistent.
- Three arms need recording across three DIFFERENT schemas with three different metric paths (`rung.median_spearman`, `arm_metric`, and a field the scorer must create). A collector assuming one shape would silently read `None` for two of three, so an unrecognised schema REFUSES rather than falling through to a default extractor. The as-given arm is already finished at `ASGIVEN_TIES` while the ledger still reads `planned`, so the collector can be exercised on REAL data for one arm immediately rather than only on fixtures.
- Two dormant resume hazards are live and one has now recurred: the `Finish_The_Three...` state file has Steps 5-8 pending and is not neutralised, while the two-windows plan took over exactly those four steps. Having caught this by hand twice, the plan converts it into a guard test rather than fixing it a third time.

---
## [plan_file: Run_The_Re_Routed_Fine_Tune_Arm_On_Kaggle_T4_And_Score_It_Plan/] 2026-11-14
**Status:** candidate
**Summary:** Takes `finetuned-promoteratlas-encoder-150bp` from `planned` to a graded verdict on the frozen bar, closing the ceiling criterion's last untried arm, now that the route has been re-decided from `local_cpu` to `kaggle_t4`.
**Key decisions:**
- The frozen-bar route edit carries a proof rather than a claim: every one of the 19 non-route keys in `wiki/finetune_arm_acceptance_bar.json` is byte-identical, and the 129.6 h ceiling is left exactly as frozen and simply stops binding, because it bounds a LOCAL projection and the run is no longer local.
- The knobs Kaggle cannot supply (`--smoke`, `--wall-hours`, `--ckpt-dataset`) are BAKED at build time, because a Kaggle script kernel receives no environment variables at all -- the defect found while researching this plan, and the whole reason Step 2 exists.
- The T4 per-epoch cost is MEASURED by a smoke push into a throwaway checkpoint directory before the full run is sized; the local 1568.1 s/epoch figure was measured on 4 CPU threads and does not transfer in either direction.
- Registration is a separate act from measurement: `measure_arm` mutates memory only, so Step 6 re-reads the ledger off disk and compares sha256, and an `INDETERMINATE_*` verdict is left UNREGISTERED rather than given a fabricated metric to clear `blocked:untried-arm`.

---

## [plan_file: Run_The_Fine_Tune_Arm_As_A_Bounded_Chained_Sequence_Plan/] 2026-11-15
**Status:** active
**Execution note (2026-11-16, superseding the 11-15 note below; itself supersedes an earlier 11-16 note written while link 3 was still in flight):** Steps 1-6 are complete and Step 7 (chaining) is PRODUCING. Links 1, 2 and 3 (`pa-finetune-chain-s1` at a 1.0 h ceiling, `-s2` and `-s3` at 8.0 h) have all completed and reconciled `LINK_OK`; link 4 (`pa-finetune-chain-s4`) is in flight and is sized to FINISH the arm. **RESUME IS PROVEN three sessions running**, by two routes that share no code: the reconciler reports `epochs_added_by_this_link` 29 then 30 against the prior totals, and the kernel log independently records `seed 4: resuming at epoch 5 (5 recorded)`. The baked mount hint has now been wrong in all three chained sessions and the recursive fallback has absorbed it all three times, which retrospectively justifies leaving it a HINT. **Nine of ten seeds now stand complete at the frozen 7-epoch budget** -- 0.6557 / 0.6453 / 0.6307 / 0.6879 / 0.6442 / 0.6102 / 0.6214 / 0.6196 / 0.7070, median **0.6442**, read from the bar's own `frozen_budget.value` rather than recomputed. Note the median moved DOWN from the 0.6505 that four seeds showed. It is still NOT comparable to the 0.5076 comparator: nine seeds of ten, **ZERO of the three required shuffled-label nulls have run and the null is a GATE**, and the bar's verdict is a paired bootstrap needing all ten. `verdict_secured` is false and the arm correctly still reads `planned` / `blocked:untried-arm`. **The 11-16 rate correction slightly OVER-shot.** Session three measures 960.0 s/epoch over 26 epochs across 5 seeds -- BELOW session two's 990.0 s over 25 -- so the pooled estimate over 51 epochs across 9 seeds is 974.7 s and the three measurements (923.6 / 990.0 / 960.0) describe a BAND, not a trend. The live margin is ~2.87 h, not the ~2.4 h the previous note stated: 28 epochs remain, two independent derivations agree they cost ~8.1 h (they agree to 0.28%), and 11.00 h of quota remain before the 11-21 refresh. **Link 4 is configured to terminate on COMPLETION rather than on the clock**: `--horizon-epochs 7` equals the frozen budget, which `verdict_secured` accepts (`>=`) while phase 3 skips (`>`), so the ineligible extension phase never runs and ceiling headroom is free when unused -- hence a 9.5 h ceiling as insurance. **The dominant uncertainty is now the null:** 21 of the 28 remaining epochs are null epochs and a null epoch has NEVER been timed. Detail: `wiki/finetune_arm_session3_2026-11-16.json`.

**Execution note (2026-11-15):** Steps 1-6 are complete; Step 7 (chaining) is in flight as Kaggle session `pa-finetune-chain-s2`. State file at `.claude/execute-plan-state/Run_The_Fine_Tune_Arm_As_A_Bounded_Chained_Sequence_Plan.json` carries the resume procedure and the full divergence list. **Three of the plan's own claims were overturned by measurement during execution.** (1) The plan's highest-severity risk -- the gradeable prefix exceeding one week's GPU quota -- resolves NEGATIVE: the 1276.04 s/epoch rate it was sized from is a single-epoch smoke measurement that overstates steady state by ~28% (measured 923.6 s over three consecutive epochs), so the prefix costs ~24.2 h against 28.1 h remaining and FITS this week. (2) The `[unverified]` checkpoint-mount assumption failed in TWO independent ways -- Kaggle flattens the uploaded directory level away, and the mount is not at `/kaggle/input/<slug>` -- so selection is now by filename with a recursive fallback, and the round trip is confirmed end to end. (3) Verification item 5 names a top-level `bounded_by_wall_clock` field that does not exist on `run()`'s record; the property lives in `status` plus `phases[i].bounded_here`, so the criterion's intent is met and only its field name was wrong. Also corrected: the Problem Statement's "134.7 h total" full horizon is 380 TRAINING-ONLY epochs and excludes the 21 required nulls, which make it 142.14 h. `run()` has now executed on Kaggle for the first time and self-terminated gracefully.
**Replaces:** Step 4 of `Run_The_Re_Routed_Fine_Tune_Arm_On_Kaggle_T4_And_Score_It_Plan/` (that plan's Steps 5-8, the scoring and registration half, still stand). Also supersedes an unsaved "Harden The Fine-Tune Smoke Into A Faithful Rehearsal" plan, which has no index entry because it was never saved.
**Summary:** Reach a gradeable verdict on `finetuned-promoteratlas-encoder-150bp` by running it as several self-bounding Kaggle sessions that resume from per-epoch checkpoints, rather than the single session the measured rate has ruled out.
**Key decisions:**
- The plan exists because a first reading was WRONG and the correction is the premise: `run()` calls `plan_run` only when `horizon_epochs is None`, so supplying the horizon bypasses planning entirely and the record stamps `"horizon supplied by the caller, not planned from the ceiling"`. `plan_run` refusing at 8.0, 9.0, 10.5 and 12.0 h against the measured 1276.04 s/epoch does NOT mean the arm cannot run on Kaggle.
- Chaining is safe because of three properties read at their call sites rather than assumed: `advance()` breaks on `time.time() >= deadline` and sets `bounded`, so a session self-terminates GRACEFULLY and the kernel writes its artifact instead of relying on Kaggle preserving output after a kill; `_write_curve` fires inside the per-epoch loop, so progress persists per EPOCH not per seed; and the resume branch READS a prior curve that already reaches the requested depth.
- A bounded stop inside the budget phase is NOT gradeable, and that is by design rather than a defect: the scorer's `budget_reached` gate returns `INDETERMINATE_BUDGET_EXHAUSTED` until every seed reaches 7 epochs, so roughly the first four sessions produce no verdict and Step 7 tracks cumulative epochs rather than per-session verdicts.
- The horizon flag DEFAULTS to `None` so an un-flagged build still refuses exactly as today -- the refusal is correct for anyone who has not chosen to chain -- and the 8.0 h session ceiling is held deliberately conservative against a GPU session cap that is still `[unverified]`, because a ceiling above the true cap loses the artifact while a low one only costs throughput.
- The binding constraint may be the WEEKLY quota rather than the session cap: the gradeable prefix is 91 epochs = 32.3 h, against a commonly-cited ~30 h weekly allowance, which Step 4 resolves before Step 6 spends a session.

---

## [plan_file: Resolve_The_Scoring_Frame_Confound_Behind_The_Bacterial_Versus_Human_Gap_Plan/] 2026-11-16
**Summary:** Produce the three measurements that decide whether the 20-25x bacterial-versus-human gain ratio is a SCORING-FRAME artifact rather than a kingdom difference -- the published conv on the active frame, the strongest arm re-scored from committed per-tile predictions, and the human label's own distributional shape.
**Key decisions:**
- Step 3 creates its OWN frozen pre-registration rather than extending `scripts/glm_encoder_gate.py::PREREGISTERED`. The active frame breaks that bar's reconcile anchor BY CONSTRUCTION -- GC seed 0 is about -0.04 there, not the pinned 0.3000 -- so sharing the dict would both retroactively rewrite a commitment and force `INDETERMINATE_RECONCILE_FAILED`.
- Step 2 needs NO training and NO `D:` volume. The strongest arm's per-tile predictions are already committed under `data/promoteratlas/` (10 seeds, ~11,000 held-out tiles each, lengths matching the committed split), and arm identity is assigned by reconciling the pooled recompute against the committed per-seed series -- as-given median 0.5086, atlas median 0.5076 -- never by filename.
- Step 3 reconciles on the POOLED frame first and only then scores the active frame, because the pooled frame is the one carrying a published anchor. Validating on the frame being questioned would prove nothing about the data or the split.
- Step 4 reuses the existing MD5-verifying `scripts/fetch_lentimpra.py` with `--dest` overridden to a local path, and deliberately does NOT invent a human `active` flag -- lentiMPRA publishes none, so the comparison is on distributional shape and best-single-threshold recoverable share only.
- The plan touches no frozen unit, no arm `metric`/`status`/`verdict`, and neither eukaryotic arm artifact. Re-interpreting a published verdict is an authority call and is left as Open Question 1.

---
## [plan_file: Resolve_The_Scoring_Frame_Confound_Behind_The_Bacterial_Versus_Human_Gap_V3_Plan/] 2026-11-16
**Status:** candidate
**Summary:** Produce the three measurements that decide whether the 20-25x bacterial-versus-human gain ratio is a SCORING-FRAME artifact rather than a kingdom difference -- rebuilt around the 2026-11-16 retraction, so the vacuous single-threshold statistic is replaced by a quantile-binned reproducibility curve that bins on one replicate group and scores agreement inside the OTHER, leaving the binning variable and the scored pair with no measurement in common.
**Key decisions:**
- The replacement statistic is selection-independent BY CONSTRUCTION, not by care. It uses the newly-read nested sub-replicate design (`RNA_exp_sum_{1,2}_{1,2}`, all four columns numeric on 44,106 of 44,106 tiles, each group summary verified as exactly the mean of its own two sub-columns) and ships with an `attenuation_null` that holds the design fixed. A curve that cannot come out flat on three unrelated distributions fails Step 1 before Steps 2-4 can cite it.
- The published eukaryotic `verdict` needs NO reinterpreting, so the authority call the previous draft reserved for it does not exist: `verdict_detail` is a comparison of two measured numbers that stays true whatever the frame work finds, and the frame result lands inside `honest_limits[0]` and strengthens `honest_limits[1]` rather than contradicting either.
- Keeping the strongest arm's active-frame score a diagnostic is still right but NOT for commensurability -- the ledger already files a human lentiMPRA score (0.4853) under a criterion naming *bacterial* activity against the *bacterial* 0.941 ceiling (R11). The reason is intrinsic: a range-restricted score is not a candidate for "best achievable prediction" of the population the criterion names.
- The substrate re-framing decision moves into Step 3's frozen bar as a total `framing_recommendation` map, one entry per verdict, fixed before the run; and the retracted 0.8194 is kept rather than deleted, with Step 5 adding `never_cite_for_provenance` because the contract-number audit verifies by whole-number presence and would otherwise certify it.
- v1 is UNTRACKED in git (R12), so this landed as a sibling `_V3_` folder rather than an in-place overwrite that would have destroyed the only copy. Consolidating to one folder requires committing v1 first and is a separate git action.

---

## [plan_file: Normalize_The_Active_Frame_Result_By_Its_Own_Ceiling_And_Make_Link_4_Launch_Ready_Plan/] 2026-11-17
**Status:** active

**Summary:** Yesterday's scoring-frame work established that a pooled correlation must be read against its own frame's noise ceiling, but the two artifacts it produced do not themselves apply that rule, and the omission makes a specific wrong inference available -- the same 13,217-parameter conv encoder reaches 34.4% of the pooled 0.941 ceiling and only 16.9% of the active 0.9690 ceiling, so the active-frame margin grows over GC because the comparator collapses rather than because the encoder improved.

**Key decisions:**
- The normalization lands in `wiki/glm_active_frame_regrade_2026-11-17.json`, NOT in `wiki/glm_active_frame_gate_2026-11-16.json`, because the latter is a recorded run result committed at `eb0963eb`; a recorded measurement is not rewritten to carry a later reading.
- The G-A arm `conv-3width-13k-params-150bp` gains a SCOPE field only -- `status`, `metric` and `evidence` stay byte-identical and that is asserted by test. This is explicitly not a verdict change: the gate artifact already self-flags `conditions_on_the_outcome: true` and `not_a_ledger_candidate: true`, and the umbrella's own blocked_by says a learned representation landing is a different fact from G-A being terminal-met.
- Reuses the existing owner of ceiling normalization, `scripts/glm_genomewide_oracle.py` (which computes `fraction_of_ceiling` and ships the bar `fraction_of_ceiling_for_GENERALISES: 0.50`), rather than inventing a second spelling -- and names which ceiling each fraction uses, because that file documents "Do not compare the two fractions" for fractions taken across substrates.
- Link 4 of the finetune arm is validated to the point of `--self-test` against the existing `ft-ckpt-s3` checkpoint dataset and explicitly NOT pushed: the push is outward-facing, spends the user's Kaggle quota, and is blocked until the 2026-11-21 refresh regardless. A failing self-test is a successful outcome for the plan, surfacing breakage four days early.

---


## [plan_file: Run_The_Never_Run_Strain_Designer_And_Measure_The_Oracle_Decay_Curve_Plan/] 2026-11-18

**Status:** active

**Amended in place 2026-11-18** (NOT re-saved — the save-once rule prescribes in-place edit plus a Status update rather than a second artifact; a mechanical re-save would have created a `_Plan_2` duplicate of a committed, mid-execution plan). Four prose claims that the primary-source reading refuted were corrected: the distance-decay phenomenon is NOT established for accuracy (the cited result measures training-data influence), the expression-to-growth law is only half parameter-free, the K-pattern comparator is simulated rather than real DMS, and the 2005 lactate validation is unverified from primary source. **All four were Problem Statement / Risk Flags / Open Questions prose — zero were inside a step contract**, and the toolkit confirms waves and footer unchanged, so the executable body and the in-flight execution are unaffected.

**Summary:** The ranked research memo produced an ordered work list whose first two items are now grounded and whose third is not; this plan runs the built-but-never-run growth-coupled strain designer, measures the oracle's accuracy decay against distance from its training data, and probes whether the expression-to-growth law is testable with local data instead of scheduling a test that may be unrunnable.

**Key decisions:**
- `dna_decode/fba/design.py` is already CLI-wired (`fba/cli.py:155,159`) and already tested (`tests/test_fba_design.py`) yet has ZERO result artifacts in `wiki/`, so this is a run-it item rather than a build; `cobra` is absent so it cannot execute today, while the iML1515 model IS present at `~/.cache/dna_decode/fba/iML1515.xml.gz` (620,180 bytes).
- Two solver paths, and the cheap one carries a measured defect recorded at `pyproject.toml:140-147` -- the bounded enumeration is exhaustive only at depth 1 and blind to designs whose members are individually unremarkable. The `[design]` extra is therefore declared as an arm AT PLAN TIME (Step 3) so that a thin Step-2 result PROMOTES the MILP path rather than cancelling it; SCIP is required, not optional, because the GLPK big-M fallback returned `unbounded` on iML1515 (measured 2026-08-07).
- H2's decay curve runs on the local MPRA substrate (GSE108535, 10,898 pairs at 150 bp) because NO protein DMS table is local -- a search under `data/` returns one reference FASTA with no measured values. The artifact must state that the result does not transfer to the protein DMS regime, where the published K=2 / K=4 / K=5 extrapolation pattern was measured.
- Item 3 gets a read-only substrate-reachability probe (Step 7) rather than a scheduled test, because the promoter-strength-PAIRED-WITH-growth-rate dataset the published parameter-free law needs is not verified present locally; the probe decides whether a fetch is warranted and fetches nothing.
- Both install steps may touch `uv.lock`, which is a frozen reproducibility unit, so any lock diff is reported explicitly rather than committed as incidental; disk is at 95% (25 GB free), surfaced as a Care pre-check and not a gate.

---

## [plan_file: Fix_The_Pool_Rule_Producer_Detection_And_Diagnose_The_Two_Zeros_As_One_Defect_Plan/] 2026-11-19
**Status:** as-built
**Summary:** The two zero-design products in the 2026-11-19 pool-restriction result are ONE defect with two faces, and the deeper half was unrecorded at the time: producer detection was done by stoichiometric sign (`r.metabolites[met] > 0`), which is invalid for reversible reactions, so the rule both over-excludes (formate: it cut `PFL`, the only fermentative route) and mis-identifies (acetate: the four reactions it excluded are not among the 14 that sign-detection returns for `ac_c`).
**Key decisions:**
- Replace sign-based producer detection with a FLUX-ROLE test: a reaction is load-bearing iff deleting it collapses the achievable product to <= `FLUX_TOL`, built on the existing `product_range_at_growth` + `apply_knockout` rather than a new FBA call.
- ADDITIVE ONLY in `dna_decode/fba/design.py` — no existing signature changes and no behaviour change to `find_coupled_designs`; the new `build_candidate_pool` feeds the existing `gene_ids` argument, so pool construction stays caller-driven.
- Three verdict branches pre-registered BEFORE the run (`fix-recovers-designs` / `fix-changes-pools-but-not-outcomes` / `no-pool-change`), modelled on the HIGH-salience in-module prior where a pre-committed rule fired `IS_A_SOLVER_ARTIFACT` and the label was WRONG.
- Step 5 augments the committed generality artifact in a namespace-separate key and asserts its original `results` block is byte-equal to `git show HEAD:<path>`, so no measured number moves.
- Sequential execution: Steps 1 and 3 share a script, Step 5 edits a committed evidence artifact, and gitignored `data/` leaves a git worktree with no substrate.

---

## [plan_file: Measure_The_Generator_Noise_Floor_As_A_Paired_Delta_In_One_Session_Plan/] 2026-11-20
**Status:** as-built
**Summary:** The carried +0.0271 "fine-tuning made it worse" delta is one draw versus one draw -- generation is seeded (`HFGenerator(seed=0)`, falsifier CLI `--seed` default 7, which `run_arm` never passes), so both committed arms are a single sample at seed 7. This measures the delta's own sampling variation by scoring zero-shot plus all three epoch checkpoints at a shared seed set and judging the paired per-seed deltas.
**Key decisions:**
- The band is derived from the PAIRED per-seed delta, never from one arm's seed spread. `Var(A-B) = Var(A)+Var(B)-2Cov`, and v1's one-arm version is the documented anti-pattern in `feedback_tolerance_band_from_the_tested_quantity` whose first recorded instance was this same generator.
- ONE session, no gate. The whole 2026-10-31 run was 944 s (138 s per scoring, 578 s training), so the "expensive second phase" v1 gated does not exist; the gate also ran backwards, since a noisy instrument argues for more draws, not fewer measurements.
- The frozen surface is untouched: bar 0.6679, `verdict()`, and `EPOCHS`/`LR`/`BATCH`/`DTYPE`/`LORA` unchanged. The variant ships as `DIAGNOSTIC_METHOD_VARIANT` with its own reading function, because epochs 1-2 are not `method_frozen.epochs = 3`.
- Seed pairing bounds GENERATION noise ONLY. All four scored models come from one training trajectory, so training-run variance stays unmeasured and the memo must say so.

---

## [plan_file: Bound_The_Training_Variance_That_Dominated_And_Decide_If_The_Delta_Is_Resolvable_At_All_Plan/] 2026-11-21
**Status:** candidate
**Shelved 2026-11-21, not executed.** A prior-art scan (wiki/generator_family_prior_art_2026-11-21.md) found the problem solved repeatedly on E. coli by ADVERSARIAL and DIFFUSION generators with wet-lab validation (WGAN-GP 45.8% functional), while Absorb & Escape names the autoregressive failure mode as inability to capture global DNA structure. So this plan would decompose variance INSIDE the generator family the literature says to leave. It remains valid and runnable -- it can still CLOSE the resolvability question -- but it cannot move the surviving +0.1186 null gap. Direction decision deferred to the user.
**Summary:** The paired sweep returned DELTA_NOT_ESTABLISHED and its pre-registration had named TRAINING variance as the term it does not bound -- which turned out to dominate: epoch 3 at generation seed 7 drifted 0.0413 from the committed arm, larger than the 0.0271 effect under test, with differing loss curves under the same method and seed. This separates measurement variance (across generation seeds at fixed training) from training variance (across training runs at fixed generation seed) to decide whether a delta this size is resolvable at all under single-run training.
**Key decisions:**
- Measured cause, not speculation: there is NO torch seeding anywhere in the kernel while the training data order IS deterministic, so the drift is LoRA adapter init plus cuDNN nondeterminism and training runs are currently unlabelled. Step 2 adds `torch.manual_seed(train_seed)` before `get_peft_model`.
- Deterministic algorithms are deliberately NOT forced: residual cuDNN nondeterminism IS part of training variance, which is the quantity being measured, so suppressing it would change the measurement. Seeding the init only makes runs labelled and distinct, which is all the decomposition needs.
- The zero-shot row is REUSED from the predecessor grid rather than re-scored, because line 447 scores the pristine MODEL_ID and the row is therefore training-independent; one cell is re-scored in-run as a reuse check that ABORTS on mismatch. Saves 9 scorings (~21 min).
- TRAINING_VARIANCE_DOMINATES is the outcome that CLOSES a question rather than refining one, and the bar says so in advance -- with the loss-curve reproducibility check as the guard against an unfalsifiable reading, since if the seeds did not separate the runs the decomposition is void.
- HONEST SCOPE LIMIT, carried as the first Open Question: this plan cannot move the robust finding (the generator loses to a 3-mer Markov chain at 10 of 10 seeds, mean gap 0.1186). A redirect decision is open before the ~1.9 h run.

---

## [plan_file: Is_The_Markov_Chain_Defeat_A_Property_Of_The_Bacterial_Substrate_Or_Of_Generators_Plan/] 2026-11-21
**Status:** as-built
**Archived to:** executed_plans/Is_The_Markov_Chain_Defeat_A_Property_Of_The_Bacterial_Substrate_Or_Of_Generators_Plan/
**Outcome:** Primary geometry read CHAIN_IS_WEAKER_ON_HUMAN unanimously and was then MEASURED to be an adaptor artifact; secondary geometry read CHAIN_IS_COMPARABLE because the two cells contradict. Question NOT ESTABLISHED either way — a legitimate pre-registered outcome.
**Summary:** The generator's one robust failure is losing to a 3-mer Markov chain (worse than its own seed-matched null at 10 of 10 seeds, mean gap +0.1186), and every measurement of it sits on ONE substrate: 4,340 E. coli upstream-of-CDS PROXY windows at 150 bp. The eukaryotic arm already measured that substrate as the weaker one (SUBSTRATE_LIMITED, 2026-11-01: conv encoder 0.4853 on human HepG2 lentiMPRA vs 0.3234 bacterial, human gain CI [+0.2399,+0.2536] entirely above the bacterial +0.0122). So this asks whether the Markov-chain defeat is a property of the bacterial substrate or of generators, by measuring each substrate's null-minus-self-control margin.
**Key decisions:**
- NO neural generator, by design. Adding one needs a new base model (the current generator is GENERator-v2-prokaryote-1.2b-base, prokaryote-locked), which would confound "is this substrate better" with "is this model family better". The Markov null plus uniform control characterise the OPPONENT for free, CPU-only, locally.
- The decision quantity is the WITHIN-SUBSTRATE margin (null minus self-control), never a raw cross-substrate level. Taken from the predecessor memo's rule that only a within-substrate contrast crosses a substrate boundary; the substrates also differ in length (230 vs 150 bp), which changes a k-mer discriminator's job directly. The prohibition is frozen into the bar with a test behind it.
- The substrate is already on disk at data/mpra_human (72 MB, 2026-11-16), so Step 1 verifies provenance rather than fetching. An earlier draft said ABSENT because usable_cells() defaults to the detached D: path -- the third instance in one session of declaring something absent that lived at a different path.
- The natural set is lentiMPRA sequences with the authors' published 10-fold assignment, so the fit/eval split is the publisher's rather than invented; the bacterial corpus and falsifier CLI are left byte-identical.
- Verified untouched before planning: the falsifier, corpus module and generator CLI contain ZERO references to human data, so human distinguishability has genuinely never been measured.

---

## [plan_file: Can_This_Instrument_Resolve_The_Generator_Question_At_All_Plan/] 2026-11-21
**Status:** `candidate` — partially executed and AMENDED 2026-11-21. Steps 1-3 ran; Step 4 ran in
part (the artifact now records its seed); Steps 5 and 6 are recommended struck. The plan's central premise
is answered and not in the direction it assumed, so read
`wiki/glm_instrument_reconciled_2026-11-21.md` before executing anything here.
**Correction:** Steps 2-4 were executed at `n_generated=400` while the committed kernel froze `n=120`
(`scripts/kaggle/glm_paired_sweep_kernel.py:45`), so their first results described a geometry no committed
artifact uses. Re-run at n=120 the harness reproduces the grid at 20 of 20 cells. Two consequences for the
key decisions below: Step 2's `margin` is not a valid subtraction (it pairs a 600-vs-120 AUROC with a
300-vs-300 one) and is replaced by a floor in the null's own geometry; and the premise behind Steps 4-6 --
that splitting the seed buys precision -- is answered by the across-seed spread being the SAMPLING NOISE of
a held-out AUROC (Mann-Whitney benchmark 0.0409 against the grid's own 0.0410), so a seed-role split has
nothing to remove.
**Summary:** Measure the noise floor the committed grid never recorded, decompose the across-seed variance into the part a seed-role split can remove, and freeze a bar before any re-run number exists.
**Key decisions:**
- Step 1 single-sources `build_natural` into `dna_decode/glm/corpus.py` so Steps 2/3/4 cannot grow a second description of the corpus, which is the hazard `geometry_from_args` already exists to prevent.
- Step 2 emits a per-seed `{seed, null, ceiling, margin}` row per mode; margins may be negative and must not clamp, and the script refuses unless it reproduces the committed ceilings 0.5447/0.5865 at seed 7.
- Step 3 uses the Markov null as a free variance probe across three arms (all-coupled, generation-only, corpus-only) rather than spending GPU time to learn whether the seed split is worth wiring.
- Step 4 splits `--seed` into `--corpus-seed`/`--gen-seed`/`--split-seed`, each defaulting to the master, and adds an additive `"seeds"` artifact block -- none of the nine `COMPARISON_GEOMETRY_FIELDS` is a seed, so the comparison contract is untouched.
- Step 5 freezes the acceptance bar (`NO_WINNABLE_REGION`, `DECOUPLING_HELPS`, `DECOUPLING_INERT`, `INDETERMINATE`, first-match-wins) before Step 6's re-run kernel can produce any number; Step 6 is built and offline-tested but execution stays gated and needs a FRESH Kaggle slug.
- Scope deliberately excludes adding a generator ceiling criterion to `soraya_runs/arms-ledger.json` until the criterion question is settled.

---

## [plan_file: Score_The_Checkpoint_On_Both_Eval_Sets_And_Measure_What_The_Orthology_Filter_Costs_Plan/] 2026-11-23
**Summary:** Run the committed step-6000 checkpoint against the sequence-withheld set and the orthology-free set, with the Markov null and uniform on both, and report the admissibility verdict per set.
**Status:** executed — shipped 2026-11-24, all 4 steps, sequential mode (toolkit said parallel-eligible; overridden because `data/` is gitignored so a worktree carries neither the MG1655 cache nor the checkpoint, and Step 2's declared `Depends on: none` hid a real import dependency on Step 1). Q1 ADMISSIBLE on all four sets at 3600 predictions, so the committed EVAL_SET_UNINFORMATIVE_BELOW_UNIFORM does NOT stand; replaced by a resolved NEGATIVE (order-3 chain beats the model on 3 of 4 sets; committed +0.0192 -> powered -0.0191, sign flipped). Q2 UNRESOLVED_CONTRAST_SPANS_THE_MARGIN (-0.015372, CI [-0.030708, -0.001625], derived 0.01-nat margin). |C| = 648 entries / 634 distinct, not 6. Re-pretrain arm declared + blocking under `generator-ceiling:`; retiring it is a user call. 0 regressions, +129 tests, sentrux clean. Archived to executed_plans/.

**Key decisions:**
- Scoped to measuring the NEAR-ORTHOLOG LEAK SIZE, not to producing a beyond-k-mer verdict. `scripts/glm_beyond_kmer.py:246-250` already records that no eval-side shortcut can be both orthology-free and representative, so the plan's own Problem Statement states it cannot deliver the verdict the question wants.
- The admissibility gate is EXTRACTED, not invented: it already exists inline at `scripts/glm_beyond_kmer.py:228-245`. Step 1 lifts it into `dna_decode/glm/eval_admissibility.py` with `model_ce_nats` OPTIONAL, so a candidate eval set can be screened from the null alone with no checkpoint loaded.
- Set A (the 3,349-window withhold) is NOT persisted -- the manifest records only `withheld_union_size` -- so Step 2 recomputes it via the pure `falsifier_eval_windows` and REFUSES unless it reproduces exactly 3,349, which is the geometry-drift tripwire.
- Step 3 parameterises the ONE scorer with `--eval-set` rather than forking a second script, and its first test is behaviour-preservation: the default path must still reproduce diffusion 1.4098 / null 1.4291 / delta +0.0192.
- Step 4 declares the representative re-pretrain (excluding draft E. coli) as a `cost_tier: large` arm under R6 at declaration time, so a cheap eval-side result cannot retire it as redundant. Declared, NOT run.

---

## [plan_file: Price_The_Re_Opened_Epigenomics_Goal_On_Measured_Compute_And_Measured_Substrate_Plan/] 2026-11-24
**Summary:** Turn a completed T4 capacity measurement plus a verified-reachable ENCODE API into a decidable go/no-go on the goal abandoned 2026-05-12, without building or training anything.
**Status:** executed

**Key decisions:**
- Prices BOTH missing halves and then stops: it produces the memo that discharges `encode-roadmap-regulatory-goal-unsized-on-cloud`, a measured ENCODE substrate census, and a gate-screen verdict from the project's own rejection gates — but does NOT build, train, fine-tune, or fetch training data.
- Step 2 sources the published training budget BEFORE Step 3 places the measured capacity beside it, so "sufficient" becomes a reading rather than a claim. Every figure carries `source_url` plus a `verbatim_quote`, or is recorded `unsourced: true` with no number, mirroring the refusal discipline in `dna_decode/data/ecoff_catalog.py`.
- Step 1 counts aligned-signal FILES and distinct `biosample_ontology` terms separately from the 3,582 EXPERIMENT total, because the two differ by roughly an order of magnitude and conflating them would inflate the substrate; the probe refuses rather than reporting zero when `total` is absent.
- Two high-severity risk flags are carried deliberately: the `file-exists` expiry fires on the memo's EXISTENCE so a pessimistic memo expires the constraint too, and the 31,509-steps-per-session figure is partly a function of the chosen model rather than of the reference architecture.
- Step 4 records the `regime.py` cell (`natural_organism_supervised`, `REQUIRES_DECONFOUNDING`) WITHOUT editing `regime.py`, and Step 5 leaves the old `local-gpu-vram-blocks-dna-lm-finetune` record's `resolved` flag untouched — both are separate authority calls.

---
## [plan_file: Build_The_Metric_And_Its_Frozen_Bar_Before_Any_Regulatory_Model_Plan/] 2026-11-25
**Summary:** Build the measuring instrument and its frozen bar BEFORE any regulatory-activity model, because one 9-hour session is 0.926 epochs (3.09/week) so a convergence-shaped bar is unreachable, and a pooled correlation over 128 bp bins is carried by the locus main effect — so a model could post a flattering number while learning no tissue specificity at all.
**Status:** candidate

**Key decisions:**
- Step 1 BINDS to the existing owner `dna_decode/deconfound/deconfound.py` rather than reimplementing the statistic: `group_centered_association` already returns the pooled figure BESIDE the conditioned one in a single call, and `within_group_r2` / `permutation_null` supply the floor and the null.
- The primary measurement is WITHIN-LOCUS across-tissue, never pooled — this project has measured the pooled failure twice (FBA pooled AUROC ~0.59 reachable with ZERO conditional signal; Arabidopsis within-group r² −0.13 against a pooled Spearman of 0.22).
- The frozen bar is sub-epoch-settleable by construction, and `refused_comparisons` names the comparison to reference performance because its numerator (the reference's wall-clock and step count) is unpublished.
- The bandwidth probe is redesigned around RANDOM access: the sequential requirement computes to 9.01 MiB/s and is trivially met, so a sequential probe would pass and teach nothing.
- Deliberate non-goals: no model trained, the bigWig→tensor ingestion pipeline SCOPED not built, no third `intended_layer` added to `rejection_gates.py`, the five frozen files untouched.

---

## [plan_file: EncodeMultiBiosampleRegulatorySignal/] 2026-11-26
**Summary:** Run a metadata-only ENCODE screen for a plausible same-assay, same-assembly, multi-biosample regulatory signal cohort, without downloading bigWigs or training a model.
**Status:** candidate

**Key decisions:**
- Treat ENCODE as a candidate, not a confirmed substrate; a metadata shortlist does not establish shared-bin signal coverage.
- Require at least 30 distinct biosample accessions and two tissue terms only as a necessary prefilter; report donors and replicates separately.
- Keep histone targets separate and RNA-seq contextual; do not treat assays as interchangeable regulatory-region activity.
- Do not change the frozen acceptance bar, rejection gates, or model code, and do not download signal tracks in this plan.

---

## [plan_file: Close_Three_Scorer_Defects_Without_Touching_The_Frozen_Bar_Plan/] 2026-11-29
**Status:** executed
**Summary:** Close two reproduced false-positive paths and one misattributing refusal in `scripts/regulatory_arm_score.py`, fixed scorer-side so the acceptance-bar amendment and its outcome-neutrality proof stand unchanged.

**Key decisions:**
- Fix scorer-side only and leave `wiki/regulatory_activity_acceptance_bar.json` untouched, so the amendment's byte-identical decision-key proof and its recorded pre-amendment sha256 remain valid.
- Kill the vacuous-pass defect at `panel_complete` by treating a present-but-unscored member as unscored, rather than patching the comparison loop where it surfaced.
- Compare the SIGNED observed statistic, matching the bar's own `primary_measurement` wording ("Spearman", not "|Spearman|"), which routes anti-predictive results to `NO_CONDITIONED_SIGNAL` without inventing a threshold the bar does not freeze.
- Keep `quantile(|draws|, 0.95)` as the two-sided permutation-null ceiling, measured stricter than a signed one-sided gate (0.09379 vs 0.08691) and therefore the safe direction.
- Carry a negative observed statistic as a non-verdict-bearing `diagnostics` note rather than adding a fifth outcome to a pre-registered bar, which would not be outcome-neutral.
- Require every new test to be observed failing against pre-fix code, because a test written after the fix and never seen red is not evidence it would have caught the defect.

---
## [plan_file: Diffusion_Arm_Eval_Axis_Reconcile_Plan/] 2026-12-02
**Status:** active — execution in flight 2026-12-02/03; Steps 0-7 and 10 delivered; Step 8 (axis resolution) IS delivered -- scripts/glm_axis_resolution.py + tests committed and wiki/glm_axis_resolution_n120_2026-12-03.json reads RESOLUTION_MEASURED (the n60 replicate stopped short and its own guard fired, verdict INCOMPLETE_FEWER_REPLICATES_THAN_DECLARED), so this line's 'not written' was stale from 2026-12-03; Step 9 (regulatory re-grade) BLOCKED on a user authority call (the bar's `panel_order` lists its own designated primary `kmer_ridge`, so the primary is compared against itself). Save-time amendments appended 2026-12-03.
**Summary:** Reconcile two density measurements of the SAME masked-diffusion checkpoint that disagree in sign (in-distribution +0.0233 nats ahead of the best Markov order; orthology-free -0.0191 behind at n=3600), then pre-register and measure the sample-fidelity and resolution axes the arm has never had. 11 steps, 2 waves, max parallelism 4.

**Key decisions:**
- REUSE `scripts/glm_beyond_kmer.py` rather than re-deriving its eval-set construction or its `left_only` arm. It shipped 2026-11-22, already records the k=4-saturation insight, and already solved the information-asymmetry problem; today's `glm_diffusion_learned_anything.py` is a partial duplicate using the framing that script ranks second.
- Score the 2x2 of {in-distribution, orthology-free} x {left_only, bidirectional} from ONE scorer with eval set as the only free variable, and emit NO single headline figure.
- Gate the whole plan on a pre-registration (`wiki/glm_eval_axis_preregistration_2026-12-02.json`, committed 6a74bfc4) whose P3 predicts we also LOSE at k=5 -- so adopting k=5 cannot be metric-shopping, and a falsified P3 means dropping k=5 rather than celebrating it.
- Never retire the distinguishability axis; new axes are reported beside it, never in place of it.
- Do NOT compare density across architectures: the diffusion figure is an ELBO upper bound while an autoregressive one is exact, and tokenizer scale differs.
- Compute the infill-ladder statistic over GENERATED POSITIONS ONLY. Measuring the whole sequence at a low masking fraction returns the noise floor trivially, because the sequence is then mostly real -- a false clean result.
- Keep the `sample()` refactor behaviour-preserving, pinned by the existing CPU bit-identity test; CUDA bit-identity is asserted nowhere and is named as an undetectable risk.
- Treat a `REGULATORY_SIGNAL` verdict from the arm re-grade as a headline claim needing its own falsification pass, not a result to publish from this plan.
- Four open questions are left as user authority: whether k=5 joins the grading, which eval set grades the arm, whether the duplicate instrument is deleted or subordinated, and when the regulatory ledger is seeded.

---

## [plan_file: Nothing_Checks_A_Panel_Member_S_Direction_Plan/] 2026-12-05
**Status:** as-built — executed 2026-12-06, all 8 steps; archived to `executed_plans/Nothing_Checks_A_Panel_Member_S_Direction_Plan/`. THREE deviations from the plan as written, each recorded in that folder's `execution-log.md`: orientation is declared once per PANEL rather than per member; the plan's claim that the GLM `shuffled_null` is randomized is FALSE (no member of that panel is seeded, so the measurable arm is ONE member repo-wide, not two); and the disclosure landed under its own top-level key rather than as a family inside the probe's case list. Open question 1 (should the direction verdict become a fifth GATE, which would amend a frozen pre-registration) and open question 2 (the misleading comment at `scripts/regulatory_arm_first_score.py:313-317`) are BOTH STILL OPEN — user authority. **TWO CRITICAL FINDINGS were open in the deliverable itself and are now CLOSED (2026-12-06, `wiki/panel_direction_hardening_2026-12-06.md`): nearness became TWO tests with either sufficient (OR, not AND — under AND the committed member's threshold invariance dies), a centre near neither reference is no longer decided on a ratio (**420 of 653 pre-fix decisive verdicts were unearned; 0 of 233 now**), and references are resolved BY NAME when a declaration governs the call. Open question 2 (the misleading comment) is RESOLVED by annotation — the claim is untouched, a pointer added, AST-proven comment-only. **Open question 1 (the fifth gate) was ANSWERED 2026-12-06 — NO, with a tripwire instead; `wiki/regulatory_panel_threshold_kind_2026-12-06.md`. The 'STILL OPEN' wording earlier in this entry is superseded.** Historical framing kept: **Open question 1 (the fifth gate) is now RIPE rather than merely frozen:** the correctness objection is measured away, the instrument question is not, and amending `check_order` remains user authority. Historical framing follows.** (review pass 2026-12-06, detailed in the archived `execution-log.md`): `classify_member_direction` can return a decisive verdict about a member that concentrates on NEITHER reference (measured: a member 0.08 from the forbidden reference, 11x the conditioning cost, is called INVERTED; 22 such centres in one scan), and the declaration’s named references are read only for `.randomized`, so swapping the caller’s `expected`/`forbidden` flips the verdict unchecked. Shared root: no absolute scale — the conditioning cost never enters the module. **This makes open question 1 NOT RIPE rather than merely frozen:** a gate would inherit that false-positive window.
**Summary:** Give every acceptance-bar panel member a declared expected direction, and measure whether its value actually points that way — as a disclosure that never alters a verdict. 8 steps, 4 waves, max parallelism 3.

**Key decisions:**
- DISCLOSURE, NOT A GATE. The bar's `check_order` is `['panel_complete', 'group_floor', 'permutation_null', 'primary_decision']` and its `frozen_before` is "any human regulatory-activity model score", so inserting a fifth check would amend a frozen pre-registration. Every output is namespace-separate, following the doubt-layer and lineage-disclosure precedent: it qualifies a verdict and never changes one.
- Build it PANEL-NEUTRAL, on a measured census rather than an assumption. Of 24 `wiki/*acceptance_bar*.json` only ONE declares a real baseline panel; the other "panel" matches are a 1000 Genomes genotype cohort size or the word in prose. A second real panel exists outside the bars (`MANDATED_PANEL` in `scripts/glm_baseline_panel_ce.py`), and the two disagree on orientation — regulatory treats higher association as better, the GLM panel's `paired()` treats lower cross-entropy as better. That n=2-with-opposite-conventions is what makes an orientation parameter load-bearing rather than ceremony.
- The direction check is its OWN function and its OWN declaration table, never folded into `panel_is_complete` or `panel_reachability`. That docstring already records the cost of folding a different question into a function named for one: it "made a function named `..._is_complete` answer a different question" and silently voided a drift guard.
- SPLIT THE MEASURED HALF FROM THE DECLARED HALF. Only 2 of the 6 members across both panels are randomized (`locus_label_shuffled`, `shuffled_null`), so only those can have their direction measured by redrawing; the 4 deterministic fits get a declaration about their definition. Reporting a declaration as a measurement is the over-claim this repo tracks.
- The verdict is decided by which reference the draw distribution concentrates on, scaled by its own spread — NOT by whether the member exceeds the primary. A member legitimately above the primary only means the primary failed; the defect is a member that proxies the quantity the primary is structurally below.
- Fix the classifier's tolerance as a function of each distribution's own spread BEFORE running it on real numbers, and keep both committed cases (the inverted member and the correctly-shaped null) as a paired regression, so a later tolerance change has to move both.
- The shared contract must not know its consumers: declarations live beside each panel and are passed in, and a test forbids `panel_direction` importing `regulatory_baselines`, `regulatory_metric`, `glm_baseline_panel_ce` or anything under `scripts/` — the one real cycle risk.
- Prove the guard FIRES and the disclosure is augment-only BY DIFF, not by assertion: flipping the declaration must fail the integration test, and the two probe reports must differ only in the new `panel_direction` key.

---
**Status:** as-built (BLOCKED AT STEP 2, premise RETRACTED) — executed 2026-12-07; Step 1 shipped, Steps 2-7 NOT shipped, plan left in `plans/` rather than archived. **The plan's central premise is FALSE and the correction is the deliverable: the `path:needle` repair is VACUOUS.** `evaluate` substring-matches the WHOLE ledger and the predicate cell that names the needle lives in that same file, so the needle matches itself and the criterion becomes unconditionally TRUE — measured, all six rewritten predicates still passed with every Action Log line deleted. A fail-CLOSED bar would have become fail-OPEN, which is worse than the prose it replaced and is the exact defect class this repo's own rule gate names (`n_examined` / VACUOUS). The edits were applied, measured and **reverted unpushed**; nothing vacuous reached main. No needle fixes it (`project-state-row` is a whole-file test by construction; the backticked form is mangled by the parser and a `wiki/*.json` target reads as empty string), so criterion 4 needs a SECTION-SCOPED match inside `evaluate` — the acceptance-bar surface, in a repo not pushed from here, a **user authority call, left open**. **A SECOND defect was found that the plan did not know about: all five `test-exit-0` criteria are prefixed `uv run`, which `classify_predicate_command` rates `uncertain`, and `make_gated_runner` returns None for any non-SAFE command — so they NEVER RUN and can never be satisfied.** Corrected baseline: **14 of 24 criteria can never be true** (9 malformed prose + 5 parked commands), the 8 that are met are ALL `file-exists`, so each of these five bars reduces entirely to "do these files exist". The plan's high-severity risk to the `glm-generator-finetune` pin **never existed** — its criterion 2 is parked, so it cannot reach `mvp-reached` on any path, independent of criterion 4 and of `ArmsLedger`. Shipped: `scripts/mvp_predicate_needles.py` + 23 tests, kept as a read-only DIAGNOSTIC, and `wiki/mvp_bar_predicate_vacuity_2026-12-07.{md,json}`.
**Summary:** Nine acceptance criteria now parse but cannot be evaluated; make the eight that are derivable evaluable, refuse the one that is not, and add a check so a prose predicate cannot ship silently again. 7 steps, 4 waves, max parallelism 3.

**Key decisions:**
- NEEDLE DERIVATION IS ITS OWN READ-ONLY STEP, with an explicit ambiguity rule and a refusal. `mvp_criteria.evaluate` partitions a `project-state-row` arg on `:` and returns False when the pattern half is empty, so a prose predicate is permanently unmet. The repair names a literal the ledger can be searched for, derived from each family's own verdict artifact — never hand-picked. A bare `WEAK` is REJECTED because it also matches `WEAKEST`; the backticked form occurs exactly once, at the frozen-verdict declaration. Where the verdict artifact is ABSENT (`wiki/glm_self_distillation_verdict.json`), the script refuses rather than guessing: inventing a token would redefine the bar, which is the harm the whole line of work exists to prevent.
- GROUP THE REWRITES BY LEDGER, NOT BY PREDICATE SHAPE. The three shapes (one verdict predicate per ledger, plus `null_clean=true` and `registered_protocol_used=true` in two ledgers) would naturally split into two steps, but that puts two steps on the same two ledger files. Regrouped by ledger, the intra-wave file overlap is zero.
- THE NEW CHECK'S SCOPE IS DERIVED, NOT ALLOWLISTED. A predicate is in violation only when a needle is derivable for it, which means that ledger's verdict artifact exists. That keeps self-distillation out of the violation set today and makes the check fire automatically the moment its artifact lands. A hand-written exemption list would under-cover by construction. `n_examined` carries the count so a check that examined nothing reports VACUOUS, which the gate treats as failure.
- REGISTER THE RESIDUAL FIDELITY GAP RATHER THAN CLOSE IT. `evaluate` substring-matches the WHOLE ledger while every one of these predicates says "Action Log row", so a verdict token appearing in Decisions Made satisfies a criterion that asks about the Action Log. Narrowing that means editing `evaluate` — the acceptance-bar surface a prior session declined to touch — so it becomes a constraint with an expiry test, not a silent scope cut.
- STEP 7 MEASURES THE CONSEQUENCE INSTEAD OF ASSERTING IT. Only two things are hard assertions: `glm-generator-finetune` must not return `mvp-reached`, and `ArmsLedger` must still name the untried arm. The other families' post-change verdicts are RECORDED, because `glm-condition-conditioning` and `glm-learned-representation` carry recorded terminal verdicts (`NO_GAIN`, `WEAK`) and may legitimately now read reached — pinning an expected value would be asserting the outcome the step exists to find out. No `ceiling:`-tagged MVP criterion exists in any of the three ledgers (measured, 0 occurrences), so auto-optimize resolves to `skip:no-ceiling-criterion` and will not newly fire.

---
## [plan_file: Conditioning_Matched_CDS_Frame_Capacity_Ladder_Plan/] 2026-12-09
**Status:** candidate
**Summary:** Kill the unconditional re-score arm (the knob contract refuses it, and is right), replace it with a cheap duration-matched conditioning arm, then a full-duration chained arm — all GPU work on Kaggle. 9 steps, 8 waves, max parallelism 2.

**Key decisions:**
- THE DECLARED CHEAP ARM CANNOT WORK, AND KILLING IT IS STEP 1. `dna_decode/glm/knob_contract.py::validate_comparison_mode` refuses `natural_set='cds'` without `--conditional`, and its stated reason is exactly the failure the arm was meant to diagnose: an unconditional sample has no frame anchor, so codon phase is arbitrary, frame-periodic structure smears across all three phases, and the run reads "no frame capacity" regardless of the truth. The conditioning mismatch can therefore only be closed from the TRAINING side. This RETRACTS a recommendation made in conversation the same day, and the kill record says so rather than letting the arm read as merely unrun.
- ONE VARIABLE PER ARM. Arm A trains conditioning-matched at the SAME 6,792 optimizer steps the confounded run reached, so conditioning moves and duration is held; Arm B trains conditioning-matched at full duration, so duration moves given conditioning. The step cap is applied directly rather than via the wall-clock rate gate, because a faster per-step time would otherwise let the gate change duration too and answer neither question.
- **ARM B CANNOT BE ONE KAGGLE SESSION — THE CONCLUSION STANDS, THE PREMISE IS REPLACED (amended 2026-12-12).** The original read *"41.9 h against a ~9 h GPU cap"*; **that cap was never measured** (`wiki/kaggle_session_limits_2026-11-15.json` — six probe routes failed, community figures disagree at 9 h / 12 h / 24 h), so do NOT restate it. The bullet's own promise to measure the levers first was kept, and **both answers changed the arithmetic without changing the verdict.** (1) **Padding was the whole lever:** `wiki/glm_cds_sizing_probe_2026-12-10.json`'s fastest cell is bs=2 + `padding="longest"` at **0.3618 s/step vs 1.6834 at max_length-512 — a 4.65x speedup** — because every conditioned pair tokenizes to exactly 101 tokens, so longest-padding emits no padding at all. (2) **Batch size does not exist as a lever:** bs=4 and bs=8 are *"BOTH OOM on the T4 (14.56 GiB, 14.54 GiB already in use)"*. Three epochs over the probe's own corpus is **88,287 steps = 532.4 min = 8.87 h**, not 41.9 h.
  **8.87 h IS TRAINING ALONE, AND THAT IS WHAT CARRIES THE VERDICT.** `sec_per_step` is measured inside `time_cell`, so it excludes corpus build, model load and the SCORING GRID — and scoring is the larger half. Derived from `glm-cds-capacity-v1`'s own log: its rate gate capped training at 6,792 steps x 1.709 s = 193.5 min, leaving 236.5 min of its 430 min budget, in which it COMPLETED a 20-cell grid — so a cell costs **at most 11.8 min**, and a 30-cell grid is **<=355 min**. Arm B is therefore **532.4 + <=355 = <=887 min ≈ 14.8 h**, and its TRAINING ALONE (532.4 min) already exceeds the kernel's own `TIME_BUDGET_MIN = 430.0` before a single scoring cell runs.
  **So no cap is needed for the conclusion, which is why it survives the retraction.** Against the project's own record — a longest-COMPLETED session of **8.57 h**, itself a LOWER bound because it self-terminated at its own 8.0 h design ceiling rather than being cut off — 14.8 h is not marginal. The sizing artifact's own honest limit says it outright: *"Do NOT plan Arm B as one unattended 3-epoch session on this projection."* The verified **30.0 h WEEKLY quota** bounds the week, not the session. **The chained/resume design is therefore REQUIRED, not merely prudent**, and reusing `_ckpt_path` / `CKPT_NAME_RE` / `reconcile_finetune_session.py` stands. **Hold 8.87 h loosely either way:** it extrapolates **8 timed steps to 88,287 — ~11,000x** (`PROBE_STEPS = 8`), a projection from a rate, not a measured duration. (The retired `41.9 h` was the COMPARATOR's anchor, 1.709 s/step x 88,317 steps; the probe's own max_length cell reads 41.3 h — near-identical, different corpora.)
- KAGGLE FOR ALL GPU WORK; server1 excluded on measured grounds, not silently. server1 is a GTX 1070 (Pascal, CC 6.1, 8 GB) whose measured VRAM budget already carries ~6.9 GB, has no OS-level shell from this laptop, and cannot run bitsandbytes (CC >= 7.0); the T4 has already run this exact kernel to completion. Recorded as an Open Question so it can be overruled.
- THE COMPARATOR MUST NOT MOVE. The confounded `glm-cds-capacity-v1` result is Arm A's baseline, so the builder is parameterized rather than forked and a golden sha256 test asserts the no-argument emission still matches the committed kernel byte-for-byte.

---
## [plan_file: Local_Dry_Run_Harness_And_The_Two_Arm_A_Blockers_Plan/] 2026-12-12
**Status:** as-built
**Executed:** 2026-12-12 (sequential, all 6 steps) -> `executed_plans/Local_Dry_Run_Harness_And_The_Two_Arm_A_Blockers_Plan/`
**Why as-built, not executed:** execution diverged from the plan in four recorded ways, each in
`wiki/glm_cds_dryrun_2026-12-12.json`. (1) Step 6's premise was FALSE -- the plan and its /save-plan
amendment both said to correct the session cap "to the documented 12.0 h", but
`wiki/kaggle_session_limits_2026-11-15.json` records `gpu_session_cap.status == UNRESOLVED` and lists
that very 12.0 h figure under `unverified_claims_in_this_repo`; the honest correction was written
instead. (2) The plan's Pre-Change Baseline was stale (it said 14 failed / 6759 passed; the recorded
`wiki/suite_baseline_2026-12-02.txt` says 43 failed / 10,010 passed / 148 skipped). (3) Step 5 named
`scripts/kaggle/glm_cds_cond_kernel.py` as if it existed -- the cond template had never been emitted,
so that kernel was CREATED here. (4) `MAX_SEQ` and `STEP_CAP` were left UNSET by the plan and are now
armed from the measurement (101 / 6792), which required retargeting the guard that required them to
be None. Scope also grew past the plan: a fourth defect replay (the BOS rail itself), the scoring
plumbing exercised under a canned result, and a seed-major scoring grid.
**Summary:** A sizing probe took four Kaggle submissions to produce one measurement, and all three failures were detectable locally in seconds with no GPU; this builds a dry-run that drives the EMITTED kernel locally and clears the two Arm-A blockers through it before the next submission.
**Key decisions:**
- Root cause is fork-by-copy with no shared core — three templates at 553/684/543 lines, 95% identical-line overlap between two of them, eleven functions defined in all three; one defect class produced three instances in three days and a fourth class is live at six occurrences across four files.
- The narrow extraction is deliberate: manifest geometry and the frame-sanity check move beside `build_conditioned_cds_pairs` so the code that CREATES the layout is the code that REPORTS it, rather than extracting all eleven shared functions. Step 3 carries an explicit trigger to widen it if the same edit has to be made three times without deleting anything.
- The dry-run uses the REAL cached `DNAKmerTokenizer` and stubs only the model forward and the PEFT wrap, because a stub tokenizer is the same defect shape the plan exists to fix — the existing `FakeTok` tests have no special tokens and could never surface the BOS mismatch.
- Two Arm-A blockers are cleared in-plan: `encode_conditioned` passes `add_special_tokens=False` to both halves while `generate.py:229` prepends BOS at inference, and Arm A moves conditioning and pad-masking together, so a bare-CDS pad-masked control arm at the same 6,792 steps restores the one-variable contrast and is the only direct test of the pad-loss hypothesis.
- Reuse is the repo's own `BAKED_*`/env override pattern at `build_promoteratlas_finetune_kernel.py:258-290`, whose inertness argument is load-bearing: the Kaggle kernel-push API has no env field, so the overrides are inert remotely and active locally by construction.

---
## [plan_file: Unsquat_The_Reserved_Ceiling_Namespace_Without_Costing_The_Auto_Optimize_Rail_Plan/] 2026-12-14
**Status:** as-built (NOT archived — Step 3 is deliberately outstanding, so the folder stays in `plans/`)
**Executed:** 2026-12-14 (sequential, 4 of 5 steps) -> commit `10d29da5`; record at `wiki/arms_ledger_namespace_fix_2026-12-14.json`
**Result:** 79 failures -> **ZERO** across 20 arms-ledger test files (512 passed / 8 skipped / exit 0). Of the 79, **75 are assertions now passing and 4 are guards legitimately RETIRED as skips** (their subject, a `planned` arm, is gone). An earlier write-up said "-> 8, all 8 pre-existing": those 8 were this defect's own blast radius in a FOURTH resolver (`tests/test_positional_arm_record.py`), green at 16/0 on the 2026-12-02 baseline, so "pre-existing" held only against a baseline taken seven days into the breakage. Both corrections came from post-execution review, not from the run that reported them.
**Why as-built:** four divergences. (1) The plan named ONE defect site; re-grep at execute time found THREE, and the third (`scripts/positional_arm_memo.py`) failed SILENTLY rather than raising. (2) The plan's 88/372 baseline was stale by one commit; the live 79/430/4 was measured and used instead. (3) The anchor as planned broke 5 synthetic fixtures using generic `ceiling:` keys, so a fallback was added accepting a lone bare criterion. (4) Step 3 was built, MEASURED at +30 failures from ~30 guards that pin the eukaryotic arm's old location by name, and REVERTED — the namespace collision was the real blocker and is now gone, so that move is scoped work rather than blocked work.
**Mode note:** sequential, overriding the toolkit's parallel verdict — a worktree holds tracked content only, while Step 5's verification reconciles a test count against a main-checkout baseline over ~4 GB of gitignored `data/`.
**Summary:** `scripts/declare_successor_arms.py:115` raises unless exactly one criterion key starts with `ceiling:`; the ledger has two, so one key cascades into 88 test failures across the 19 arms-ledger-reading files, red since commit `2ffab24d` on 2026-12-07.
**Key decisions:**
- The plan DIVERGES from the review's own recommendation. The review said to rename the squatting criterion off `ceiling:`, as the in-repo regression guard instructs. Measurement then showed `optimize_driver.py:226` filters on that exact tag and its comment states the rule — "Tagging a criterion `ceiling:` IS the opt-in" — so a rename silently drops the GENERator capacity question out of auto-optimize (rail R12), the precise rail that exists to stop an expensive arm being cancelled by a cheap one.
- Two parts of the system hold contradictory assumptions and the plan resolves which wins: `declare_successor_arms` treats the `ceiling:` namespace as single-tenant, while `optimize_driver` builds a plural ceiling set by design. The fix makes the narrower consumer name its target instead of inferring it from namespace uniqueness.
- The R5/R6 half is measured as SAFE either way: `ArmsLedger.all_ceiling_verdicts()` iterates every criterion without filtering, so `blocking()` protection survives a rename; only the R12 trigger is lost. That distinction is what makes the divergence decidable rather than a preference.
- The fix overrides a written regression guard that was earned — the same squat previously took down 125 tests — so Step 2 re-points that guard to the stronger invariant and records which side won, rather than deleting it.
- Step 3 re-applies the human-substrate criterion reverted earlier on 2026-12-14, under the `ceiling:` tag so R12 still sees it. The earlier revert's stated reason (a red surface where a regression could not be told from noise) is discharged by Steps 1-2; the real blocker was that the new criterion was a third squat on the same reserved namespace.

---

## [plan_file: Settle_Whether_Score_Only_Base_Is_A_Stable_Instrument_Before_Buying_The_Base_Arm_Plan/] 2026-12-19
**Status:** candidate
**Summary:** The CDS duration contrast now CLEARS at n=45 but Arm B's OUTCOME is still unassigned, because the base arm that would assign it refused its reconcile gate after measuring that base's percent-closed is kernel-shape dependent by 4.77 points.
**Key decisions:**
- Buy a ~0.78 h reproducibility probe BEFORE the ~3.88 h arm: pin base at its own score-only value (0.97500, artifact-grounded from the refused run's returned `arm_base_cds_s11.json`) rather than the chain value that caused the refusal.
- Reject n=23 on sizing: its half-width against the 3.00 equivalence bound is 2.94, a cushion of 1.02x, against a 5-point pilot sd that this project saw err 3.27x one day earlier. n=45 is the floor at 1.47x.
- Refresh-gate the full 45-cell buy rather than squeeze it into a 6 percent quota margin; cancel it outright if the probe does not reproduce, since averaging a non-reproducible instrument answers nothing.
- Assemble a seed-matched grid for any base-vs-l3 look instead of extending the grader, which correctly refuses mismatched seed sets.

---

