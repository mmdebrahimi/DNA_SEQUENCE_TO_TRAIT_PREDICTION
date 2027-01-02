# TODOs

Deferred work and post-Phase-1 polish.

See also: `plans/Ecoli_G2P_Phase1_Ship_Path_Plan.md` for the contracted ship-path plan (archived 2026-05-12); `FUTURE_FEATURES.md` for Phase 2+ ideas.

## Host constraint with an expiry test — added 2026-11-04

This laptop hard-powered-off three times in eighteen hours (11-03 18:22, 11-03 ~22:0x, 11-04 ~12:0x),
the last about two minutes after a 4-thread torch job started, with the battery reporting 100% on AC.
No BugCheck, no minidump, no WHEA error. It cost two artifacts, both left as full-length files of 41
NUL bytes: a result sidecar and git's own branch ref. Leading hypothesis, labelled as one: the power
path plus a battery that reports full and cannot carry load.

**Standing constraint:** do not give this host a multi-day CPU-saturating job. The fine-tune arm runs
on server2 instead (same torch 2.7.1+cu118, same 4 threads, so relocated rather than altered).

- [ ] **Expiry test — run this to RETIRE the constraint, do not let it become a permanent belief.**
      After the adapter and battery are checked: run a 2-hour 4-thread torch load on AC, then confirm
      zero unexpected shutdowns in the System log (`Kernel-Power 41` / `EventLog 6008`) across the
      window. If it passes, delete this section and the constraint with it.
- [ ] Worth checking while it is open: whether the two surviving NUL-file incidents share a disk, since
      both were on `C:` and the one long job that ever reached `rc=0` here also kept its data on `C:`.

## Phase 2 — Entry criteria (gate before any Phase 2 work)

- [ ] Real-data smoke: one E. coli genome end-to-end with prediction + attribution captured (no ground-truth comparison required at entry)
- [ ] Full test suite passes on real deps (`uv run pytest tests/ -v` — 287 tests as of 2026-05-12)

## Phase 2 — Real-data validation (deferred from Phase 1)

- [ ] Real-data pilot gate against a downloaded BV-BRC AST TSV — confirm ≥150 strains per drug for cipro / ceftriaxone / tet after broth-microdilution + assembly-quality filters.
- [ ] End-to-end `pipeline.py ingest → train → attribute` on the pilot-validated cohort; record CV AUROC + Tier 1-3 fractions per drug.
- [x] Mash CLI install on the target machine — RESOLVED 2026-05-15 via Docker route (`quay.io/biocontainers/mash:2.3--hb105d93_10` pulled + smoke-validated on 2 cipro-R strains; cross-distance 0.0324, self-distance 0; see `wiki/stage2_install_artifact_2026-05-15.md`). `tools/docker_runner.py` invokes; `compute_mash_distances(..., use_docker=True)` routes through it. Native binary on PATH also still works (Linux/WSL2 `apt install mash`).
- [x] GPU constraint observed 2026-05-14: actual hardware is GTX 860M (4 GiB Maxwell, CC=5.0, 2014). 4-bit Evo via bitsandbytes requires CC ≥ 7.0 — structurally unavailable. DNABERT-2 blocked by Triton 3.x state_dict incompat. NT v2 100M works locally (slow, ~9 min/strain). Larger-cohort runs (≥150 strains) gated on Databricks burst.

## Phase 2 — Starter genome set (infrastructure smoke; NOT a model-quality test)

For the one-genome / few-genome end-to-end smoke that gates Phase 2 entry. Useful for proving the ingestion → annotation → embedding → cache → train → attribute pipeline runs against real NCBI data. **Not** suitable as a model-quality test — cross-lineage R/S contrast confounds clade signature with resistance signal, which is exactly the trap the clade-only-baseline gate is supposed to detect.

| Strain | Assembly accession | Role |
|---|---|---|
| K-12 MG1655 | `GCF_000005845.2` | Reference baseline (non-pathogenic, well-annotated) |
| O157:H7 Sakai | `GCF_000008865.2` (verify via NCBI Datasets) | Pathogenic comparison |
| ST131 EC958 | `GCF_000285655.3` (verify via NCBI Datasets) | Multidrug-resistant clinical lineage |

Download via:
```bash
datasets download genome accession GCF_000005845.2
```

- [ ] Phase 2 real model-quality test needs **within-lineage** susceptible+resistant pairs (or clade-stratified cohort), NOT the cross-lineage trio above. Use the trio for infrastructure smoke only.

## Phase 2.5 perf hardening (deferred from Gate B prep)

- [ ] **`load_bvbrc_ast` is slow on real BV-BRC AMR exports** — Python pandas engine (sep=None) + iterrows() over 50K+ rows takes minutes. Audit cohort generator skips --ast on real data because of this. Fix: peek at first line to detect separator → use C engine; replace iterrows with vectorized ops. Surfaced 2026-05-13 during audit_cohort.py run.
- [x] **Embedding cache populate is per-sequence on GPU** — RESOLVED 2026-05-13. Added `_embed_window_batch` to `FoundationModel` base + override in `NucleotideTransformerModel` with mask-aware mean pooling. `cache.populate()` now chunks pending pairs into `EMBED_BATCH_SIZE=4` groups (tuned for 4 GiB VRAM on GTX 860M; raise to 32+ on larger GPUs). Regression test `test_nt_embed_window_batch_matches_per_sequence` confirms numerical equivalence with per-sequence path within rtol=1e-4. Empirical speedup on GTX 860M Maxwell was modest (~20%) — kernel-launch overhead is small fraction of compute-bound forward pass on this GPU; speedup would be 5-25× on Ada/Ampere hardware.
- [ ] **[BLOCKED] NT AutoModel swap** (`foundation.py:239`) — `AutoModel.from_pretrained` fails at load on the NT v2 100M `trust_remote_code` checkpoint with state_dict shape mismatch (`Linear[4096, 512]` vs `Linear[512, 2048]`). InstaDeep's `trust_remote_code` defines architecturally distinct AutoModel vs AutoModelForMaskedLM variants. Deferred indefinitely per `plans/Audit_Calibration_NT_AutoModel_Ship_Path_Plan.md` Commit 2 gating rule.
  - Environment at failure: `transformers==5.8.0`, `torch==2.11.0`, `python==3.11.5`, os=`Windows 10`, cuda=`available`, NT revision=`f34324c6fde36a4f635f0f1f06cac5d25acd6798` (HF cache at `F:\hf_cache\hub\` via `HF_HOME` env var), loader=`AutoModel.from_pretrained(trust_remote_code=True)`.
  - Revisit when: InstaDeep ships an AutoModel-compatible checkpoint, OR project drops `trust_remote_code` in favor of a manual reimplementation.
- [ ] **[OPEN] NT hidden-state hardening** (`foundation.py:259`) — current code calls `model(**inputs, output_hidden_states=True)` then takes only `hidden_states[-1]`. Drop intermediate-layer materialization for a low-risk speedup. AutoModel swap is blocked (see above); diagnostic spike needed to check whether the loaded `AutoModelForMaskedLM` exposes a base-encoder accessor (`.base_model` / `.encoder` / `.nucleotide_transformer`) returning final hidden state directly. Defer until NT becomes critical-path during Phase 2 smoke.
- [ ] **[OPEN] Cache-integrity validation before `.complete` sentinel** (`refseq.py:_unpack_ncbi_datasets_zip` + `download_genome`) — current code writes extracted files non-atomically then drops `.complete` sentinel. `is_cache_complete()` checks only sentinel presence, not file content. Surfaced 2026-05-13: `GCA_003204155.1/genome.fna` had a 4,100-byte block of binary garbage starting at byte 1,159,168 (likely partial overwrite from a prior interrupted run); `.complete` was still present so subsequent `download_cohort_genomes` calls skipped it for weeks. Suggested fix BEFORE `.complete` is written: (a) `SeqIO.parse(fasta)` smoke-parse succeeds, (b) sequence alphabet ⊆ `{A,C,G,T,N}`, (c) file size within plausible range for the organism, (d) cross-check extracted `genome.fna` bytes against the genomic `.fna` member inside the cached `package.zip`. Recovered manually for the 12-strain mini-cohort run; permanent fix deferred.

## Phase 2 — Decision gate prerequisites and deferred classifier variants

Per `plans/Phase2_Decision_Gate_Plan.md` (saved 2026-05-13). Tiered N=50→N=150 staged path with Option-C threshold (≥5 pp AUROC delta AND top-K attribution includes gyrA / parC / parE).

- [ ] **[OPEN] Real clade-only baseline (Stage 1 prerequisite, NOT smoke gate)** (`scripts/pipeline.py:285`, `dna_decode/eval/clade_baseline.py`, `dna_decode/data/cohort.py`) — originally framed as smoke-gate prerequisite; **rescoped 2026-05-14** to Stage 1 N=50+ per B-B decision lock (smoke gate drops clade-only entirely; 12 unique MLST → singleton clades → AUROC ≈ 0.5 regardless of fix). Stage 1 scope:
  - **Replace `hash(s.mlst) % 10` placeholder** with `mlst_to_clade_id` helper in `dna_decode/data/cohort.py` (deterministic via `zlib.crc32`, scheme-aware; see `plans/Sidework_Sequence_Ship_Path_Plan.md` D7 pseudocode).
  - **Auto-disable with warning on sparse cohorts.** Empirically verified 2026-05-14 on `gate_b_cohort.parquet`: **61 unique MLSTs across 67 strains** (unique_mlst_fraction=0.910). At Stage 1 N=50 sampled from this, sparsity will remain ≥0.85 — clade-only stays degenerate even after the parsing fix. Pattern: `if unique_mlst_fraction > 0.8: logger.warning("Clade-only baseline disabled: insufficient lineage reuse (fraction={f:.2f} > 0.8)"); skip_clade_baseline = True`.
  - **Coarser binning escape hatch.** ST-level grouping is too fine for the cohort's MLST diversity; consider binning to (a) scheme name only (`ecoli_achtman_4` vs `Escherichia_coli_1` — only 2-3 groups), OR (b) Mash clusters at ANI≥99% (true lineage grouping). Without coarser binning, clade-only stays degenerate at any cohort size up to gate_b's 67-strain limit.
  - **Strain-keying semantics fix** in `predict_clade_only` / `per_clade_baseline` — current code assigns same clade AUROC to every strain in a clade group regardless of LOSO-fold structure. Separable concern flagged by /review 2026-05-13.
- [ ] **[OPEN] Add Random Forest wrapper to `classifiers.py`** — for Stage 2 decision gate (N=150). Field-standard downstream classifier on frozen DNA-FM embeddings per the 2025 Nature Communications benchmark (research_outputs/sota-bacterial-amr-prediction-small-cohorts-2026-05-13.md). Straightforward sklearn-style wrapper alongside existing XGBoost path.
- [ ] **[OPEN] Add TabPFN wrapper to `classifiers.py` with PCA-to-≤2000-feature step; pin package version** — for Stage 2 decision gate. NT outputs 512-dim → fits TabPFN-2.6's 2000-feature envelope directly, but PCA still recommended for stability + reproducibility (and to fit older TabPFN-2's 500-feature limit if package falls back). McElfresh NeurIPS 2024 shows TabPFN beats XGBoost on ≤1250-sample regime (rank 4.88 vs 8.30). Pin exact TabPFN version for reproducibility.
- [ ] **[OPEN] Add SNP-table feature variant — parse AMRFinderPlus output (`--organism Escherichia --mutation_all`) for POINT* rows** — for Stage 2 decision gate. AMRFinderPlus already emits point mutations as `gyrA_S83I` / `parC_S80I`-style rows (Method column = `POINT`, `POINTP`, `POINTX`, or `POINTN`) when run with the right flags. Treat as binary features alongside existing gene-presence. Cipro-specific classical baseline: gyrA / parC / parE rows are the textbook resistance signal. Scope: hours (parsing existing AMRFinder output), not days (no variant-calling pipeline needed).
- [x] **XGBoost calibration overcorrection at N≤20 training** (`dna_decode/models/classifiers.py:train_xgboost_classifier(..., calibrate=True)`) — RESOLVED 2026-05-14 via Stage 1 refactor. Stage 1 + smoke gate now pass `calibrate=False` at all 3 gate-bearing call sites (NT-XGBoost, NT-logreg, k-mer-XGB); `_train_baseline_logreg` in `classical_baselines.py` gained a matching `calibrate: bool = True` kwarg that returns raw `LogisticRegression` without the `CalibratedClassifierCV` wrapper when False. Pinned by 3 calibration-discipline tests. Long-run decision (re-enable at N=50 vs guard at N≥30) deferred until Stage 2 N=150 cohort lands; at that scale calibration CV has enough samples per fold and the question becomes empirical.
- [x] **Gene-presence + XGBoost AUROC=0.000 root cause resolved 2026-05-14.** Two compounded mechanisms: (1) `parse_gff3` was extracting strain-unique GFF3 `ID=gene-b0001` identifiers into `gene_id`, so cross-strain vocab overlap was 0.00%; (2) at 0% overlap, every test row is all zeros and XGBoost predicts the training class prior, which under LOSO on a balanced cohort always opposes the held-out label → perfect rank inversion. Fix: added `gene_symbol` column to `AnnotationTable` (populated from GFF3 `gene=` attribute) + `_extract_gene_ids` now prefers `gene_symbol`. Added `INDETERMINATE_IDENTIFIER_OOV` guardrail in smoke runner (median overlap < 20% → mark indeterminate rather than report misleading AUROC). Post-fix overlap = 10.84% — still below threshold because RefSeq GFF3 only carries `gene=` for ~11% of CDSs. Result correctly marked INDETERMINATE on this cohort. NT-XGBoost (0.750) + k-mer (0.694) unaffected; smoke verdict still PASS. See `plans/Gene_Presence_AUROC_Bug_Fix_Plan.md` + commit log.
- [ ] **[OPEN] Gene-presence vocab coverage is data-limited for RefSeq GFF3** — surfaced 2026-05-14 during the AUROC=0.000 fix. After the `gene_symbol` fix, median cross-strain vocab overlap is only 10.84% because RefSeq GFF3 carries `gene=` for ~11% of CDSs (the rest are hypothetical / unannotated proteins with only strain-unique `ID=gene-bXXXX`). Options for Stage 1+: (a) **Bakta re-annotation** — Bakta typically calls more gene symbols + uses cross-strain stable locus tag schemes; (b) **Roary / OrthoFinder pan-genome clustering** — assigns orthogroup IDs that DO generalize across strains; (c) **Stick with RefSeq + accept gene-presence is structurally uninformative at small N for this annotation source** — gate gene-presence to INDETERMINATE in all cohorts using RefSeq GFF3 alone. Decision needed before Stage 1 N=50 if gene-presence is intended as a comparator.
- [ ] **[OPEN] Lineage-leakage check on the 12-strain NT smoke result** — surfaced 2026-05-14 via /brainstorm. The smoke gate used LOSO on the 12-strain cohort where 11 of 12 strains have unique MLSTs (one strain has a singleton; MLST diversity is structural). LOSO at this MLST diversity doesn't actually control for lineage signal — held-out strains land in clades unseen during training, so any classifier that learns lineage memorization scores well via "this is a novel lineage" embedding distance, not biology. Decision: before treating the +5.6 pp NT lift as "real signal," overlay MLST scheme + ST onto the embedding PCA/UMAP plot (the planned diagnostic step) AND check whether NT-XGBoost's per-strain probability tracks resistance OR lineage. If lineage tracks better than resistance: the smoke result is confounded. Not blocking Stage 1 entry; informs Stage 2 design (Mash-clustering-stratified CV may be required).
- [x] **Stage 1 quantitative success criterion locked 2026-05-14: (b) ≥3 pp AUROC lift over best classical baseline under LOSO at N=40.** Acknowledged: this is inside the ±0.10 noise floor at N=40 — Stage 2 (N=150 Databricks burst) tightens to the (c) Option-C threshold (≥5 pp + biology check via gyrA/parC/parE attribution). Stage 1's role is engineering screen + go/no-go for spending N=150 burst budget, not final ship gate.
- [x] **Stage 1 runner + 4-experiment matrix shipped 2026-05-14** (`scripts/stage1_n40_cipro.py`, 11 unit tests at `tests/test_stage1_n40_cipro.py`). Matrix: NT-XGBoost (primary gate) + NT-logreg (sanity check; flags plumbing-bug if it beats XGBoost per H13) + k-mer-XGB (classical comparator) + NT+k-mer-fusion-logreg (diagnostic only, NOT gate-bearing). Gate formula: `max(NT-XGBoost, NT-logreg) − k-mer-XGB ≥ 3 pp`. All variants use `calibrate=False`. Paired bootstrap CI (B=1000) on the gap. Verdict labels: ≥5 pp CLEAN / 3-5 pp NOISY / <3 pp FAIL. Per-MLST breakdown + per-strain LOSO predictions table in result packet. Gated on N=40 NT populate completion (running 2026-05-14 PM).
- [x] **Stage 1 runner refactor + test hardening shipped 2026-05-14** (`scripts/stage1_n40_cipro.py`, `dna_decode/eval/loso_kmer.py`, `dna_decode/eval/cv.py`, `dna_decode/models/classical_baselines.py`, +13 tests at `tests/test_stage1_n40_cipro.py`). Stage 1 runner is now thin orchestration over `cv.py` (NT variants via `leave_one_strain_out_cv`) + new `loso_kmer.py` module (k-mer + fusion runners shared with smoke gate). New: `CVResult.strain_ids` alignment-contract property; `CONTIG_SEPARATOR` module constant; `_train_baseline_logreg(..., calibrate=False)` calibration-skip branch. Verdict semantics frozen as pure function of point gap; `stage2_action` is a separate decision-layer field (`BURST_STAGE_2` / `HOLD_STAGE_2_CI_DEGENERATE` / `ALTERNATIVE_POOLING_RERUN` / `PIVOT_TO_BAKTA`) per the plan's Verdict-Time Pre-Commitments table. `compute_gate_outcome` validates `strain_ids` alignment (NT-vs-k-mer mismatch raises; fusion mismatch suppresses fusion-outperforms note diagnostic-only). Exit 0 only when `stage2_action == BURST_STAGE_2`. 399 tests passing (was 386 baseline; +13 covering fusion-exclusion, calibration discipline at all 3 gate-bearing sites, stage2_action mapping, MLST loud handling, alignment validation).
- [x] **Stage 2 prep plan + cohort builder + supporting infrastructure landed 2026-05-14 PM.** Plan at `plans/Stage2_N150_Prep_Plan.md` (4 phases A-D; resolves Bakta vs Roary vs accept-degenerate, AMRFinderPlus integration scope, Databricks vs local compute, cohort source). Cohort built at `data/processed/stage2_n150_cipro_cohort.parquet` (147 strains, 72R/75S — 3-strain shortfall vs target 150 is the natural BV-BRC ceiling at N50≥50K + contig_count≤500 + MLST-present + assembly_accession filters). Builder: `scripts/build_stage2_n150_cohort.py` with label-stratified MLST-balanced selection (per-class). Diagnostic: `scripts/diagnose_bvbrc_mlst_gaps.py` (layer-by-layer cohort-shortfall profiler). Defensive patches: `parse_gff3` parent→CDS gene_symbol propagation (`annotations.py`, 3 tests) for Bakta-style GFF3; `leave_one_*_out_cv` loud-fail on unassigned strains (`cv.py`, 2 tests) for Stage 2 Mash-clade-out CV. `VariantResult` internal length-consistency invariant in `compute_gate_outcome` (2 tests). Suite: 420 passing (was 399 + 14 epilogue + 7 from this stretch). Phase A.1/A.2/A.5 installs (Bakta + AMRFinderPlus + Mash) pending user-side Docker Desktop startup.
- [x] **HDF5 populate checkpoint-flush per strain shipped 2026-05-14 PM** (`dna_decode/models/cache.py:populate`, commit f9ed79f). After each strain's chunked-write batch, `f.flush()` pushes the HDF5 superblock + EOA marker forward to disk. Failure-mode cost: ~last-strain recompute (~10-15 min) instead of full-populate loss (~8 hr). Pinned by `test_populate_flushes_hdf5_per_strain_for_usb_hiccup_resilience` (monkeypatched h5py.File spies on flush calls; asserts >=N strains → >=N flushes).
- [x] **Mash pairwise distance refactor** (`dna_decode/eval/phylogeny.py:compute_mash_distances`) — SHIPPED 2026-05-15 (commit 77b504b). Single `mash sketch -o sketch.msh <all-fastas>` + single `mash dist sketch.msh sketch.msh`. 2 invocations vs prior N*(N-1)/2 (10,731 at N=147 → 2). New `use_docker=True` kwarg routes through `tools/docker_runner.run` (pinned image `quay.io/biocontainers/mash:2.3--hb105d93_10`). 19 regression tests (was 13) including batched-call-count pin proving N→2 regardless of cohort size.
- [x] **Bakta install + DB landed 2026-05-15.** `oschwengers/bakta:v1.11.4` pulled + DB v6.0 light extracted to `C:/Users/Farshad/dna_decode_stage2/bakta_db/db-light/` (4.0 GB; Zenodo DOI 10.5281/zenodo.14916843; MD5 verified). Workaround documented: `bakta_db download` AMRFinder dep-check fails when invoked via `--entrypoint /opt/conda/bin/bakta_db` (skips conda activation) — wrap in `--entrypoint /bin/bash -c "bakta_db ..."`. K-12 + cipro-R annotation smoke deferred to post-Stage-1 (CPU-heavy ~5-30 min/strain).
- [x] **AMRFinderPlus integration landed 2026-05-15** (install + smoke). `ncbi/amr:4.2.7-2026-03-24.1` pulled; DB at `C:/Users/Farshad/dna_decode_stage2/amrfinder_db/latest/` (240 MB, version `2026-03-24.1`). Smoke verified on ST131 cipro-R substrate `1328433.3 / GCA_000522345.1`: `mutations.tsv` 668 rows; **textbook QRDR detected** (`gyrA_S83L` + `gyrA_D87N` + `parC_E84V` — all QUINOLONE-class POINT rows). Codex-flagged invocation pattern confirmed: `amrfinder -n <fna> -O Escherichia --database /db/latest --mutation_all /out/mutations.tsv -o /out/main.tsv`. Parser-into-smoke-runner integration tracked separately under EP2 / EP3 design.
- [x] **EP2 cef + tet smoke runner generalization** — PARTIALLY DONE 2026-05-17. Output strings templated on `--drug` shipped (`scripts/smoke_gate_12strain_cipro.py` lines 264, 272, 341). NT-XGBoost runner falls back to `ast_labels` iteration when `cohort.per_drug_strain_ids[drug]` missing — lets mini cohorts built outside `build_cohort()` drive the smoke runner. Both cef + tet smokes fired 2026-05-17 (cef PASS 0.833 = 0.833; tet FAIL anti-predictive 0.400 vs 0.722 k-mer; H17 falsified). Mechanism-aware baselines (AMRFinder POINT + Bakta gene-presence wiring per source plan Step 3) REJECTED via /review + /brainstorm rounds 1-3 — wrong instrument for the lineage-vs-mechanism question at N=12 ±0.19 CI. Reduced to a cheap NT-vs-mechanism cross-tab diagnostic in `plans/Cef_Mechanism_Audit_Plan.md`. Rename `smoke_gate_12strain_cipro.py` → `smoke_gate_12strain.py` still pending (tech debt; see below).
- [ ] **[OPEN] EP3 attribution audit-runner build** — surfaced 2026-05-15 by Codex post-reset implementability review. `dna_decode/interp/mutagenesis.py` has primitives (`gene_level_mutagenesis`, `AttributionReport.fraction_fail`, `build_attribution_report`) + `scripts/pipeline.py attribute` emits one-strain output, but no cohort-level audit runner. Cipro version SHIPPED 2026-05-16 as `scripts/cipro_attribution_preflight.py` (v2 expanded loci + signed-positive-delta + frequency aggregation; INCONCLUSIVE_MISS on cipro mean-pool). Cef + tet versions deferred to Phase 2 if attribution becomes critical. Required for cef attribution port: replace `CIPRO_LOCI_BY_MECHANISM` with `CEF_LOCI_BY_MECHANISM`; same gene-level ISM logic; ~80% reusable.
- [ ] **[OPEN] `/project-state` candidate-actions refresh feature gap** — surfaced 2026-05-15. v0.3 `--refresh-frame` updates only current-state + target-state; the Bellman frame's `### Candidate next actions` table has its own end-marker but no skill flag to refresh it via the byte-preserving anchor-based mutation pattern. Falls back to direct Edit. File as v0.4 feature request.
- [ ] **[OPEN] `scripts/stage1_n40_cipro.py` exit-code-vs-stage2_action mismatch** — surfaced 2026-05-15 13:12 EDT after Stage 1 verdict landed. CLAUDE.md gotcha says "Exit 0 ONLY when stage2_action == BURST_STAGE_2"; observed exit code 0 with stage2_action == ALTERNATIVE_POOLING_RERUN (verdict FAIL). Either runner bug (should have exited 1 per spec) OR CLAUDE.md doc drift. Trace `compute_gate_outcome` → exit-code mapping; verify against `plans/Stage1_N40_Cipro_Engineering_Screen_Plan.md` Verdict-Time Pre-Commitments table.
- [x] **Stage 1b ALTERNATIVE_POOLING_RERUN design + execution** — SHIPPED 2026-05-16. `aggregate_strain_features` already supported "mean+max" (1024-dim concatenation). Refactored `stage1_n40_cipro.py` to take `--aggregation` flag (default `mean+max`). Stage 1b verdict packet at `wiki/stage1_n40_cipro_mean-plus-max_2026-05-16.md`: NT-LR 0.673 vs k-mer 0.648 (gap +2.5 pp, still BELOW 3 pp threshold; CI [-20, +23]). NT-XGB 0.615 (recovered from 0.568 with mean-pool). Verdict FAIL but per-variant recovery confirms pooling matters. PIVOT TRIGGER condition 4 (curated AMR baseline) remained untested; Stage 1b closed.
- [x] **H13 follow-up: NT-logreg AUROC 0.100 anti-predictive at Stage 1 N=38** — RESOLVED 2026-05-15 → 2026-05-16. Root cause: feature-scaling, NOT row-order / label / class-mapping. NT embeddings are 512-dim dense floats with arbitrary per-dim scale; unscaled LR with default L2 regularization overwhelmed by feature magnitudes + lineage-tracked. Fix: `_train_baseline_logreg(..., scale_features=True)` wraps LR in `sklearn Pipeline(StandardScaler, LR)`. K-mer + gene-presence (binary 0/1 features) intentionally do NOT scale. Stage 1b 2026-05-16 with scaled-LR recovered NT-LR from 0.100 → 0.673 (57-pp recovery). Pinned by test at all 3 gate-bearing call sites.

## Phase 1 closeout follow-ups (deferred audit debt; 2026-05-17)

Surfaced during the EP1 closeout + /brainstorm framing critique. ALL items are appendix-tier maintenance, NOT Phase 1 reopen triggers per the narrowed stopping rule.

- [ ] **[OPEN, appendix-tier]** Cef NT-vs-mechanism cross-tab (`plans/Cef_Mechanism_Audit_Plan.md` Step 3). Cheap diagnostic (~1 hr CPU): per-strain join of `(true label × NT-XGBoost prediction × AMRFinder β-lactamase hit)`. Corroborates cef PASS at 0.833 but does NOT change the EP1+EP2 synthesis. May or may not fire; synthesis is defensible without it.
- [ ] **[OPEN, deferred]** Mean+max attribution preflight v3 (per `plans/Cipro_Decision_Bundle_Technical_Plan.md` Step 2 + Step 4). Refactor: add `aggregation` kwarg to `gene_level_mutagenesis` at `dna_decode/interp/mutagenesis.py:124,142`; add `NotImplementedError` shield to `saturation_mutagenesis` for non-mean. ~2 hr coding + ~10 min runtime. Closes the cipro attribution audit trail by testing whether mean+max pooling recovers QRDR loci in top-K=20 (v1/v2 mean-pool both missed). Deferred per /brainstorm round 3 framing critique — closeout falsifier, not Phase 2 entry-grade.
- [ ] **[OPEN, deferred]** Smoke runner silent-variant-drop bug fix (`plans/Cef_Mechanism_Audit_Plan.md` Step 1). `scripts/smoke_gate_12strain_cipro.py:374-382` had `try/except Exception` swallowing variant failures silently; today's cef + tet smoke reports both missing gene-presence row. Fix: re-raise on unexpected errors; render `INDETERMINATE_<reason>` rows; emit per-strain predictions JSON sidecar. ~1 hr. Picks up when convenient.
- [ ] **[OPEN, deferred]** `smoke_gate_12strain_cipro.py` → `smoke_gate_12strain.py` rename (existing tech debt; EP2 source plan Step 2). Output strings templated on `--drug` 2026-05-17; only the filename + script header remain cipro-named. Cosmetic; not blocking any downstream work.
- [ ] **[OPEN, deferred]** Bakta cohort-wide annotation (~7.6 hr CPU; toolchain validated 2026-05-15 but never run cohort-wide). Required for any future Phase 2 gene-presence-feature experiment that wants Bakta annotations over RefSeq. Deferred indefinitely; not on Phase 2 critical path.
- [ ] **[OPEN, deferred]** Cipro Stage 1 pure architectural verdict isolated from cohort noise. The N=38 Stage 1 FAIL was confounded by cohort label-noise (per EP1 closeout merge audit). Pure architectural test would need either a clean N=40 cipro cohort with strict-MIC labels OR a re-run on the 7 CLEAN_R + decisive S subset (degenerate at N=8). Deferred per EP1 closeout PC1=`internal_closeout` discipline; resurrected only under Phase 2 if cohort expansion is feasible (gated on BV-BRC strict-MIC feasibility census).
- [ ] **[OPEN, deferred]** Tet failure-mode disambiguation. Tet 0.400 anti-predictive could be (a) architectural mismatch on distributed mobile-element signal (most likely per cross-drug pattern), (b) tet-cohort label-noise carryover (not audited), or (c) N=12-calibration interaction (less likely). Cheap re-fire option: scaled-LR variant on tet mini-cohort (~30 min). Full tet mechanism × MIC audit option: ~1-2 days. Both deferred; current evidence supports the architectural-mismatch story without further disambiguation.

## Phase 2 entry (deferred to fresh session per stopping rule)

- [x] **BV-BRC strict-MIC 4-drug feasibility census** — SHIPPED 2026-05-18 as `scripts/bvbrc_strict_mic_4drug_census.py`. Runs against BV-BRC AST data (cipro + cef + tet + gentamicin) through 6 stages at TWO label-quality bars (strict-MIC = HIGH only with 4× safety margin; relaxed-MIC = HIGH + DECISIVE). Output: `wiki/bvbrc_strict_mic_4drug_census_2026-05-18.{md,json}`. **Headline finding: NO drug clears N=150 per-class at either bar.** Cipro 17R/4S, cef 66R/2S, tet 1R/0S, gent 2R/132S. Structural bottleneck is `assembly_accession` (96% drop on cipro strict-MIC), NOT MIC strictness — relaxed-MIC barely helps because the few DECISIVE strains also lack downloadable accessions. Reshapes Phase 2: categorical N=147 cipro cohort is the v0 substrate (already built; Databricks burst populating NT cache 2026-05-18); cef may be v0.1 substrate if cef-S labels are backfilled from other sources (PATRIC/NARMS/EuSCAPE — deferred); tet + gent dropped from candidate list; 4th-mechanism-class falsifier needs a new candidate. Per `/review` 2026-05-18: strict-MIC was the WRONG question for the project's goal — the audit framework downstream is the cohort-quality gate.

## v0 decoder tool (2026-05-18 — UX + criteria LOCKED at `wiki/decoder_v0_ux_and_success_criterion.md`)

Project north star clarified 2026-05-18: "AI DNA decoder tool, not papers — failure-tolerant iteration." Supersedes the Phase 2 framing brainstorm 3-candidate slate. v0 = CLI via `pipeline.py predict` (cipro-only); v0.1 = cef.

- [x] **v0 spec LOCKED 2026-05-18.** CLI via `pipeline.py predict`, LOSO AUROC ≥ 0.70 bar (lower than Phase 1 ≥0.80 — strict-MIC isn't feasible), cipro v0 / cef v0.1, JSON + markdown sidecar. 5 success criteria; 3 fully green via 24 tests (16 unit + 6 E2E with synthetic fixtures); 2 gated on Databricks cache landing.
- [x] **`pipeline.py predict` v0 rewrite shipped 2026-05-18.** Emits v0 JSON schema: prediction + calibrated_probability + confidence_tier (HIGH/MEDIUM/LOW) + top_k_attribution (gene-level ISM + Tier 1-5) + audit_verdict (SUSPEND propagation from merge-gate JSON sidecar) + provenance. Markdown sidecar auto-generated alongside. New CLI args: `--annotations`, `--card-path`, `--amrfinder-path`, `--audit-merge-json`, `--top-k`, `--output-md`, `--no-attribution`. 16 unit tests at `tests/test_pipeline_predict_v0.py` + 6 E2E tests at `tests/test_pipeline_predict_e2e.py`.
- [x] **`cmd_train` pickle provenance fields added 2026-05-18.** `training_cohort` + `trained_on` + `n_strains` + `auroc_lomo_clade_out` (None placeholder). Enables predict's provenance block.
- [x] **`dna_decode/data/mic_tiers.py` shared module shipped 2026-05-18.** Single source of truth for per-drug breakpoints + AMRFinder Class filter + loci-by-mechanism catalog + classify_gene_symbol helper. Drugs: cipro/cef/tet/gent. 76 unit tests at `tests/test_mic_tiers.py`. `bvbrc_strict_mic_4drug_census.py` migrated to use it; cipro_*.py scripts left cipro-specific by design.
- [x] **README v0 quickstart section added 2026-05-18.** Between "Phase 1 quickstart" + "Phase 1 success criteria".

- [ ] **[OPEN, gated on Databricks cache landing]** E2E v0 smoke against real N=147 cipro cache. When Databricks burst completes:
  1. `pipeline.py train --drug ciprofloxacin --model nucleotide_transformer --cache <path-to-N147.h5>` → trained model + provenance pickle
  2. `pipeline.py predict --strain-id <held-out> --model-path <pkl> --cache <h5> --annotations <gff> --audit-merge-json <merge.json>` → v0 JSON+md
  3. Verify: LOSO AUROC ≥ 0.70 (v0 criterion #2); top-K attribution hits known cipro mech gene (gyrA/parC/parE) on ≥50% of held-out R strains (v0 criterion #3).
- [ ] **[OPEN, deferred to v0.1]** Cef-S label backfill from PATRIC / NARMS / EuSCAPE. BV-BRC strict-MIC has 66 HIGH_R + 2 HIGH_S — heavily R-skewed. Without S backfill, cef can't be a viable v0.1 substrate. Gating step: identify a source with sufficient HIGH-MIC cef-S strains + downloadable assemblies.
- [ ] **[OPEN, deferred]** 4th-mechanism-class substrate search. Gentamicin (originally proposed as the aminoglycoside 4th-class) is infeasible at strict-MIC (2R / 132S; opposite skew from cef). Architectural-finding falsifier (H17) needs a NEW candidate: colistin mcr-family (concentrated plasmid signal — expected to PASS), aminoglycoside aac/aph (mostly plasmid — borderline), trimethoprim dfrA (concentrated — expected PASS). All require BV-BRC strict-MIC feasibility check before commit.
- [ ] **[OPEN, drift-prevention only]** Migrate `scripts/cipro_mechanism_audit.py` + `scripts/cipro_mechanism_phenotype_merge.py` + `scripts/cipro_curated_baseline.py` to use the shared `mic_tiers.py` catalogs (currently use cipro-specific hardcoded constants). 80+ existing dedicated tests preserve the cipro-specific entry points; migration touches them. Worth doing when actually running cef/tet/gent audit work. Skip for v0 (cipro-only).
- [ ] **[OPEN, drift-prevention only]** Prototype drug-agnostic `scripts/mechanism_audit.py` using shared `mic_tiers.py`. Replicates `cipro_mechanism_audit.py` orchestration parameterized over `--drug`. Useful once a cef cohort exists (v0.1 prep); speculative until then.
- [ ] **[OPEN, pre-existing — surfaced by /brainstorm 2026-05-18]** `scripts/populate_cache.py:171-176` doesn't pass `pooling_strategy` to `EmbeddingCache(...)` → cache tagged with `DEFAULT_POOLING_STRATEGY = "single_seq_mean"` (per `dna_decode/models/cache.py:44`) but `NucleotideTransformerModel._embed_window_batch` (`foundation.py:286-306`) uses mask-aware mean pooling. Numerically equivalent for batch_size=1 (the documented populate pattern; mask is all-ones), so no functional impact, but the cache-metadata tag misrepresents the actual pooling provenance. Fix: pass `pooling_strategy="mask_aware_mean"` in populate_cache.py when model is NT. Surfaced by Codex during v3 Databricks notebook adversarial review; v4 notebook's Cell 16 verification fix (C1) sidesteps this by reading the EXISTING cache attrs, but a fresh populate still tags incorrectly.

## Operational gotchas captured in CLAUDE.md (2026-05-18)

- [x] **Databricks `/dbfs/` FUSE mkdir Errno-5 EIO workaround** documented in CLAUDE.md gotchas + cross-project memory at `~/.claude/projects/.../memory/feedback_databricks_dbfs_fuse_mkdir_bug.md`. Working notebook template: `C:/Users/Farshad/Downloads/Stress_Load_decoder_fixed_2026-5-18.py`. Working storage on `/local_disk0/` + final push via `dbutils.fs.cp`.
- [x] **AMD Polaris GPU not viable for modern PyTorch** documented in CLAUDE.md gotchas + cross-project memory at `~/.claude/projects/.../memory/feedback_gpu_arch_verify_before_setup.md`. Verify GPU architecture tier BEFORE setup work; visual confirmation is cheapest gate.

## External-cohort re-validation arm (2026-06-15)

Code + offline unit tests shipped; the network/Docker run is a deferred manual step. Frozen surface untouched (Fix C namespace separation).

- [x] **External-cohort re-validation arm shipped 2026-06-15** — `dna_decode/eval/biosample_resolver.py` + `dna_decode/data/external_mic_labels.py` + `dna_decode/data/external_cohort_genomes.py` + `scripts/external_cohort_preflight.py` + `scripts/external_cohort_revalidate.py` + `scripts/build_external_validation_report.py` (+ 6 test files). Scores the FROZEN v0.5.0 decoder on an independent measured-MIC E. coli cohort (pilot Oxford `PRJNA604975` / fallback Spain PROBAC `PRJEB62601`) in a SEPARATE `wiki/external_validation_*` namespace. Plan: `plans/Oxford_Cohort_External_Revalidation_Plan/technical-plan.md`.
- [x] **Oxford MIC-INGESTION layer shipped 2026-06-15** — config-driven MIC-table ingester `dna_decode/data/external_mic_ingest.py` + alias→BioSample crosswalk w/ conflict taxonomy `dna_decode/data/external_crosswalk.py` + W0 empirical probe `scripts/oxford_w0_probe.py` + label driver `scripts/build_oxford_labels.py` (emits `cohort_manifest_external_<run_id>.json`, ABORTS on crosswalk HARD CONFLICT) + one-command live driver `scripts/run_oxford_revalidation.py`. Additive: operator-aware MIC censoring (`MicValue` in `external_mic_labels.py`), `read_run_records_for_project` (`biosample_resolver.py`), exact-set preflight mode (`external_cohort_preflight.py`), scorer manifest drift-guard + run-id (`external_cohort_revalidate.py`), run-scoped roll-up (`build_external_validation_report.py`). The 5 frozen files stay byte-unchanged. Runbook: `wiki/oxford_revalidation_runbook.md`. Plan: `plans/Oxford_MIC_Ingester_Plan/` (→ `executed_plans/`).
- [ ] **[OPEN, manual post-build step]** Run the actual external re-validation (network + Docker required). Fastest path = the one-command driver `scripts/run_oxford_revalidation.py` (chains W0 probe → ingest → crosswalk → labels → preflight → per-drug scorer → roll-up). Or run the stages by hand: (1) `oxford_w0_probe.py` — empirical reachability/MIC-openness probe; (2) `build_oxford_labels.py --run-id <id>` — ingest + crosswalk-resolve + emit `cohort_manifest_external_<id>.json` (aborts on HARD CONFLICT); (3) `external_cohort_preflight.py --project <PRJ> --cohort-name <name>` (exact-set mode) — Gate-0 BioSample-level leakage + assembly-availability go/no-go; (4) on preflight PASS, `external_cohort_revalidate.py --cohort <name> --drug <drug> --labels-dir D --preflight-json P.json` per drug; (5) `build_external_validation_report.py` for the run-scoped roll-up. Step 3 is the empirical go/no-go — only proceed past it if leakage is clean and assemblies are reachable.

## Animal colour/plumage family — frozen at 19 (2026-08-26)

The family is frozen (`dna_decode/data/colour_cell_freeze.py`; adding a 20th cell trips
`tests/test_colour_cell_freeze.py`). Screen + memo: `dna_decode/pigment/substrate_screen.py` →
`wiki/colour_cell_substrate_screen_2026-08-26.{md,json}`. The three items below were left deliberately
unresolved by `plans/Colour_Cell_Family_Freeze_Plan/technical-plan.md` and are **user calls**, not
executor tasks.

- [x] **Colour-cell substrate screen + family freeze shipped 2026-08-26.** `substrate_screen.py` derives
  per-cell scoreability from the committed catalogs (40 of 65 loci record no causal variant; 7 of 19 cells
  record none for any locus → unvalidatable as written; 14 of the 25 recorded variants are indel/structural
  → off-panel for any SNP array; only donkey + roe deer fully SNV-tractable). Gates **G9** (causal variant
  unrecorded) + **G10** (variant class off-panel) added to `wiki/negative_results_map_2026-06-13.md`. All 19
  `CellContract.incoming_data_gate` values now name the real gate; 7 false cohort-only `demotion_rule`
  promises corrected. 19 CLI `TRAITS` validation strings carry their screen verdict.
- [ ] **[OPEN, user call] Curate the 40 unrecorded loci.** Recording a concrete causal variant for each
  would convert the 7 unvalidatable cells to screenable. Deliberately excluded from the freeze plan: it
  means writing curated biological facts into shipped catalogs, which is a fabrication hazard unless every
  locus is OMIA/literature-sourced and verified. Needs its own plan with that sourcing discipline pinned.
  Not foreclosed.
- [ ] **[OPEN, user call] Should the 7 unscreenable cells drop below `KNOWLEDGE_BASELINE`?** No existing
  `EvidenceTier` fits — `NO_FREE_SOURCE` is about *labels*, `NOT_CENSUSED` means "never scored". The freeze
  kept `KNOWLEDGE_BASELINE` and carries the distinction in `incoming_data_gate` instead. Adding a tier
  (e.g. `UNSCOREABLE_AS_WRITTEN`) touches the report-card state machine.
- [ ] **[OPEN, user call] Should `donkeycolor` / `roedeercolor` be exempt from the freeze?** Both are
  fully SNV-tractable (clear G9 and G10), so they are genuinely promotable if a cohort appears. The freeze
  currently covers all 19 uniformly.
- [ ] **[OPEN, deferred] `coatcolor` (dog) is the family's only measured cell but still tiers as
  `KNOWLEDGE_BASELINE`.** Its measured result now *is* on the trust surface (the CLI validation string
  reports black 160/161 = 0.994 + blue/grey 11/31 + every other base colour unscorable, per
  `wiki/dog_coat_darwins_ark_measured_2026-07-30.md`), so the memo's under-claiming complaint is addressed
  in prose. What is unresolved is whether "measured on one colour, unscorable on the rest" warrants a tier
  of its own — same state-machine question as the unscreenable-cell tier item above. A full-colour measured
  tier needs a substrate that genotypes CBD103/ASIP/TYRP1-bs directly (Embark/VGL panel or WGS), not
  imputed SNVs.

## Contract-number audit — coverage defects + residuals (2026-09-27)

`scripts/contract_number_audit.py` reports `NOTHING_TO_ADJUDICATE 0/176 across 19 cells`
(`wiki/contract_number_audit_2026-09-27.json`). The first two items are KNOWN defects shipped alongside
that verdict, so it is weaker than it reads. Triage of all 34 numbers:
`wiki/contract_number_provenance_triage_2026-09-27.md`.

- [ ] **[OPEN, user call] Boundary-guard the artifact-side matcher.** The prose side uses `DECIMAL_RE`
  (`(?<![\w.])` / `(?![\d.])`); the artifact side is a raw substring test, so `2.1` matches inside `72.1`.
  4 of the clean numbers rest on nothing else — phage `0.862` / `0.291` and salmserovar `0.900` are
  legitimately derived, `finder:any:forward` `0.5115` is genuinely unresolved. Fixing it flips the verdict
  to `ADJUDICATION_REQUIRED` with 4 candidates, which re-grades the standing trust surface — an authority
  call, not an executor task.
- [ ] **[OPEN] `DECIMAL_RE`'s `(?![\d.])` lookahead hides numbers before a sentence-final period.** The
  lookahead exists to reject version strings like `1.2.3` and also skips 4 real numbers (cyp4f2 `0.8125`,
  pointfinder `0.9967`, mlst `0.2694`, resfinder `0.7786`), so they are never checked at all. A 5th,
  essentiality `0.580`, was hidden until a Step 4 citation displaced the period in front of it — which is
  how this was found — and now checks clean. Narrowing it must be pinned by a test that still rejects a version string.
- [ ] **[OPEN] 9 numbers in 3 cells remain `unverifiable`** — `pgx:human:cyp2d6`,
  `typing:Streptococcus_pneumoniae:pneumoserotype`, `typing:human:pigment` cite no `wiki/` artifact. Each
  needs either a citation whose decoy rate clears the bar, or an explicit kind.
- [ ] **[OPEN] 6 cells are LOW-discrimination** (`finder:Escherichia_coli:pointfinder`, `pgx:human:cyp4f2`,
  `pgx:human:slco1b1`, `pgx:human:ugt1a1`, `typing:Escherichia_coli:serotype`, `typing:Klebsiella:ktype`)
  — their cited artifact's numbers appear in ≥50% of size-matched unrelated artifacts, so the citation
  records provenance but verifies little. A more specific artifact would fix it; the grade bands
  (HIGH <5%, LOW ≥50%) are asserted, not derived.

## Constraint layer — deferred clade properties + follow-ups (2026-10-01)

- [ ] **Four clade properties REFUSED by the provenance gate** — `splicing_applies` (eukaryote), `operon_polycistronic` (bacteria/archaea), `hgt_acquisition_possible` (bacteria), `ploidy` (eukaryote diploid+). Declared with the evidence each needs in `dna_decode/constraints/specializations.py::DEFERRED_CLADE_PROPERTIES`. Unblock = a citable per-clade statement supplying `source_url` + `verbatim_quote`; `register()` refuses a `sourced` constraint without both. **Do NOT fill these from recall** — that is the fabrication hazard the gate exists to stop (same refusal that rejected a volunteered ECOFF value).
- [ ] **Retire the ad-hoc frozen-surface `git diff --quiet` check, or make it assert path existence first.** It was pointed at `dna_decode/data/amr_rules.py`, which does not exist (real path `dna_decode/eval/amr_rules.py`), so it exited 0 regardless. `dna_decode/eval/prospective_lock.py` sha256-pins the correct five files and is the real authority; the manual command should either be dropped or check the path resolves before claiming it is unchanged.
- [ ] **Add a further NCBI translation table only when an organism needs it.** `constraints/codon_tables.TABLES` holds tables 1/2/4/6/11 as the verbatim NCBI `AAs`/`Base1-3` strings and DERIVES the 64-codon map, so adding one is a fetch-and-paste from `https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi` rather than hand-typing 64 entries. No shipped cell needs one today (all use standard assignments); the trigger is a non-standard-code organism entering a cell — measured impact at `wiki/constraint_kill_count_2026-10-01.json` (341 of 476 clean real *M. genitalium* G37 CDS are false-nonsense under table 1).

## Transfer axis — F1 Phase 0 residuals (2026-10-03)

- [ ] **`transfer_positive` is `TRANSFER_POSITIVE_UNMEASURED` and that needs a SUBSTRATE, not code.** Every genotype-phenotype panel on disk (Bloom BYxRM, BXD mouse, 19-parent Arabidopsis MAGIC) is a single constructed population with no internal organism axis, so a held-out-organism fold has nothing to hold out. Unblock = a panel with ≥2 organisms sharing a feature ontology; `scripts/transfer_benchmark_falsifier.py` already accepts a live substrate and will score it unchanged. **Cross-PANEL hold-out is NOT a substitute** — the three loaders produce panel-specific marker matrices with no shared feature space, orthology projection or coordinate map, so a zero result would prove feature-space incompatibility rather than a transfer floor. Current state is a measured absence, not an omission; do not re-propose the cross-panel arm.
- [ ] **8 of 9 regimes carry no held-out-ORGANISM evidence** (was 8 of 8; the essentiality transfer ladder promoted `constructed × organism × deterministic_catalog` to `held_out_organism` on 2026-10-06, and the restated count in `regime.py`'s prose is now DERIVED from the live table so it cannot go stale again). `organism_transfer` stays populated honestly rather than optimistically, so promoting any further row requires a real split, and `screen_proposal(..., claims_organism_transfer=)` will attach a refuting condition to any claim beyond the cited evidence. Re-derive with `uv run python scripts/regime_map.py` rather than trusting a written-down count.
- [ ] **The CLAUDE.md growth ceiling is effectively SATURATED — the next addition needs real compression, not a bump.** After the 2026-10-06 ladder entry the file sits at **35,052 words against the 35,400 ceiling**: ~350 words of headroom (a diet since the 2026-10-03 note bought room, and two subsequent plans have spent most of it — re-derive with `scripts/claude_md_weight.py`, never from this sentence). `scripts/claude_md_weight.py` reports **39 bullets / ~25,000 words PROVABLY stored elsewhere in `wiki/`** and refuses to call a bullet compressible unless its cited file resolves, so the diet is available and safe to start; the top three candidates alone (serovar O-axis 2,349 / TB cell 1,937 / serovar wet-lab 1,826 words) are each fully backed by cited artifacts. **Raising `WORD_CEILING` is the reflex the guard exists to stop** — and if a diet does land, LOWER both constants in `tests/test_claude_md_growth_ceiling.py` or the guard silently stops guarding.
- [ ] **Clean up the `D:/dna_decode_cache/bloom/` genotype files.** `BYxRM_GenoData.txt` is a truncated download (exactly 1 MiB; 511 of 11,623 marker rows; final row 626 fields instead of 1009) and `geno_direct.txt` is a 199-byte HTTP 403 page saved under a genome filename. The intact file is `geno_v2.txt` (23.7 MB). `assert_genotype_file_intact` now refuses a ragged matrix, so nothing can silently consume them — but any plan or script still naming the truncated path should be repointed.

## Cross-organism essentiality ladder — residuals (2026-10-06)

- [ ] **Three of five rungs are `WALL_SCHEMA_UNVERIFIED`, and two of them have no recorded URL at all.** The verdict is `INDETERMINATE_INSUFFICIENT_RUNGS` (2 scored, `min_rungs=3`) purely because *S. cerevisiae* (SGD `phenotype_data.tab`), *S. aureus* (NTML Nebraska) and *P. aeruginosa* (PLOS GOLD PA14) are absent locally. **`absent_locally` is NOT `unreachable`** — SGD has a URL recorded and simply has not been fetched; **NTML and PLOS GOLD have NO URL in-repo, so their reachability is a HYPOTHESIS, not a measured wall** (`wiki/essentiality_label_wall_2026-07-28.md` records seven dead routes for essentiality labels generally, so do not assume either way). Unblock = fetch + run `scripts/essentiality_ladder_w0_probe.py`; a verified schema says a parser CAN be written, not that the labels are correct. The technology-matched **bacterial** sub-ladder is the PRIMARY test and tops out at three rungs, so its power is low even when filled — disclosed, not solved.
- [ ] **`load_annotation(on_duplicate=...)` defaults to `"last"` because that reproduces the published numbers — switching to `"first"` is a USER AUTHORITY call.** Duplicate gene symbols in the E. coli annotation make the join order load-bearing: `mrcB` scores 2.0 on its first occurrence ("peptidoglycan glycosyltransferase") and 0.0 on its last ("PBP-1Bgamma"). It is the only symbol that differs, worth exactly 1/3432 = 0.0003 (coverage_lift 0.3122 vs the committed 0.3125), which is how the reconcile gate caught it. `"first"` is arguably the better rule, and adopting it would move two already-published numbers; recorded rather than taken.
- [ ] **The ladder's bar is a DESCRIPTIVE-CONSISTENCY LOCK, not an endpoint test, and it says so in the artifact.** `plateau_tol=0.06` / `cliff_drop=0.12` are derived from measured permutation noise on the **two rungs that motivated the question**, so a bar built from them cannot also test them. If a third rung lands, decide deliberately whether to re-freeze the bar on rungs that did not motivate it rather than inheriting these values silently.
- [ ] **`coverage_lift_adjusted` deliberately UNDER-corrects and that is permanent until the catalogue grows.** The phrasing floor is 57/566 = 0.1007 against host-specific absence 141/566 = 0.2491, so the true catalogue-bug share sits somewhere in ~0.10–0.25 and vocabulary overlap cannot narrow it. The adjustment ships beside the raw lift as a FLOOR; closing the band needs catalogue work (`_CORE` pattern vocabulary), not a better statistic.

## Phylogeny de-confounding (F3) — residuals (2026-10-09)

**STATUS MOVED 2026-10-10: the instrument is now `CALIBRATED_ON_ONE_PANEL_PAIR` / `VALID_DIFFERENTIAL_RESPONSE`** (`wiki/f3_deconfound_calibration_1001g_2026-10-10.md`), superseding the 2026-10-09 `blocked:positive_control_not_fold_compatible` memo this section was written against. `eval/regime.py::DECONFOUNDER_CALIBRATION` remains the machine-readable status — read it rather than this prose. **A grouped number is interpretable as de-confounded only on a panel whose DESIGN resembles the calibrated ones; it bounds the INSTRUMENT and validates no downstream organism-level prediction, and the positive arm's sign test is two-sided p=0.0703, so the DIFFERENTIAL criterion is what was met, not significance.** The residuals below that survive the calibration are still open.

- [x] **RESOLVED 2026-10-10 — the positive control got its substrate.** 1001 Genomes (1,135 natural *Arabidopsis* accessions + AraPheno) replaced `dgrp`, giving median paired drop **+0.0441** (7 of 8 traits) against **0.0000** on the constructed bi-parental cross (4 of 8). Two premises recorded here died on measurement: there is no cached natural-population *Arabidopsis* genotype matrix (that part was right), and **`pc1` cannot select a structured panel** — it measures LD + structure and ranks a bi-parental cross top, so controls are selected BY CONSTRUCTION from each panel's `design` field. Original entry, for the record: The only cached natural-population panel (`dgrp`, 205×12365) has **no rung on the whole percentile ladder that is both fold-compatible (largest cluster ≤ 1/k) and not mostly singletons**: p1–p30 are 66–84% singletons, p40–p50 fail both bounds, p60 is 0.522 against a 1/5 fold share. The three constructed crosses (bloom, arabmagic, bxd) each have such a rung, so the harness is exercised — only the positive control cannot run. Unblock = acquire a natural-population panel whose relatedness is not concentrated in one clump (the 1001-Genomes genotype matrix is the named candidate and is **not on disk** — `data/arabidopsis/` holds phenotypes only, and the only cached Arabidopsis genotypes are the *constructed* `arabmagic` panel). `scripts/f3_deconfound_calibration.py` will score a live substrate unchanged.
- [ ] **Five calibration constants are ASSERTED, not derived** — `MIN_TRAITS_FOR_SIGN_TEST`, `MAX_TRAITS`, `IBS_PERCENTILE_LADDER`, `MAX_LARGEST_CLUSTER_FRACTION`, `MAX_SINGLETON_FRACTION`. They are stated as asserted in `eval/panel_structure.py` rather than hidden; deriving any of them is open work, and the repo's own standing rule applies — do the mechanism analysis BEFORE freezing a bar, since a threshold frozen early silently encodes a fraction of something unreachable.
- [ ] **The between-control comparison is two-sample, not paired, because the two controls carry different traits.** Only the within-control sign tests are paired. A substrate that let both controls run on a shared trait would strengthen the design; today's shape is disclosed, not solved.
- [ ] **IBS-greedy-representative is ONE grouping, so an `INVALID_INSENSITIVE` verdict would be ambiguous** — it could not distinguish the grouping's blindness from the instrument's insensitivity. A second, independent grouping (or a planted-structure recovery check on the real panels) is the resolution, and is not built.
- [ ] **`design` is recorded by construction, not measured.** It is the control selector precisely because `pc1_variance_fraction` — the one *measured* structure statistic — was shown unfit for selection (it sums LD and population structure, so it ranks the bi-parental cross above the one natural population). `pc1_excess` uses 3 permutations at 1200 subsampled markers: enough for an ordering, **not** an effect size. Raising either would make the corroboration quantitative.

## Tile-rung selection value + the hybrid arm — residuals (2026-10-14; STACKING measured 2026-10-26)

Two measurements on the GSE144621 peak-tile rung: `SELECTION_IS_THE_BOTTLENECK` (`wiki/glm_tile_selection_2026-10-14.md`) and `HYBRID_ADDS` (`wiki/glm_tile_hybrid_arm_2026-10-14.md`). Instruments: `scripts/glm_tile_predictions.py` (one aligned per-tile table, reproducing all four published medians to <3e-5) → `scripts/glm_tile_selection.py` → `scripts/glm_tile_hybrid_arm.py`. **No decoder change, no CLI trait, no console entry point, no `cell_registry` contract.** `soraya_runs/arms-ledger.json` holds 11 arms, **8 measured / 3 planned** (re-derived from the ledger 2026-10-26); `ceiling_verdict` stays **`blocked:untried-arm`** — a cheap arm winning does not settle the ceiling question.

- [ ] **Re-run the selection measurement with the HYBRID as primary scorer — named and deliberately NOT run.** It is **no longer** the best measured arm — the 3-channel `conv` + `max_tx` + `decomposition` stack measures **0.4404** (2026-10-26), against this hybrid's 0.4254 and `max_tx`'s 0.3968, and Step 3's bar was frozen with `primary_scorer: max_tx` before any number was read, so asking whether the new best scorer clears the *same unchanged* bar is legitimate and cheap. It needs its own pre-registered run, **not** a retrofit into a committed artifact.
- [ ] **An authority fork, not an executor task: does a learned component contributing only IN COMBINATION satisfy the self-distillation ban's precondition** (*"forbidden until a learned representation lands"*)? The two verdicts pull opposite ways on the criterion question — selection says keep improving prediction, the hybrid says a learned component now helps — and both argue against the prediction-side pivot that was proposed before they ran. **This does NOT overturn the G-A encoder-gate negative:** that gate asked whether the conv beats one GC number (still no, CI includes zero); this asked whether it carries anything the *biophysical scalar* lacks (yes). Both hold.
- [ ] **Both selection bars are ASSERTED, not derived** (the per-trial ceiling arm that normalises them IS derived). The k=10 result is a near-miss, not a collapse — 0.4807 median with 2 of 10 seeds clearing 0.50 — and **the k-trend is monotone (0.388 at k=2 → 0.485 at k=10 → 0.537 at k=20), so the current oracle DOES clear the bar at k=20.** The answer is conditional on how many candidates the loop can afford to assay; do not quote a flat verdict on the scorer.
- [ ] **The selection number is an UPPER BOUND on the loop's selection value, and a DIFFERENT bound from the designed grid's 0.7937, not a stricter one.** The candidate pool is MEASURED peak tiles selected from ChIP peaks — enriched for real promoters relative to the genome, so selection is easier here than on random sequence — while a generator's candidates sit off this distribution where no label exists. The cross-seed means pool over leave-peak-out splits of ONE experiment; the designed-grid anchor pooled over element axes. **Different pooling units — do not compare the two numbers as if they were rungs of one ladder.**
- [ ] **The hybrid is one rung, one experiment, one combine rule, and its two inputs may share split-induced error.** `max_tx` and `conv` are both fitted by ridge on the same split, so their errors may correlate through the split rather than the biology; the measured orthogonality of that pair is Spearman median 0.3862 between the two prediction vectors — **and reading that as the REASON the rank-average pays is REFUTED as of 2026-10-26** (`wiki/glm_tile_stack_arm_2026-10-26.md`): pairwise Spearman between prediction vectors does not order channels by whether they stack, because `decomposition` — the channel MOST redundant with `max_tx` (+0.7812) — is the one that ADDS (+0.0145, 10/10 seeds, CI95 [0.0108, 0.0172] excluding zero) while the less-redundant `gc` (+0.5508) SUBTRACTS (-0.0039, 4/10). The 0.3862 figure stands as a measurement of the pair; the screen built on it does not. The combine is label-free and parameter-free, so like the inverse cell **it RANKS and does not dose.** A negative elsewhere would not show that no learned representation can add — only that THIS encoder with THIS scalar does not.
- [ ] **A third channel ADDS and the verdict is still `WEAK_STACK` — acting on +0.0145 needs a NEW bar, not a relaxed old one.** `decomposition`-as-third gains **+0.0145** over the 2-channel hybrid on **10/10 seeds, CI95 [0.0108, 0.0172] excluding zero** (`wiki/glm_tile_hybrid_arm_2026-10-26.json`), clearing the 8-seed bar outright and missing only the **inherited** 0.02 margin. That margin was copied verbatim from the parent bar and recorded AS an inheritance, so **it is deliberately not being revisited** — the open question is a different one: how large a gain is worth a channel's cost, pre-registered on its own evidence. Do not read `WEAK_STACK` as "no third channel adds".
- [ ] **`WEAK_STACK` is an AGGREGATE over three superset combos against ONE pre-registered bar** — a multiple-comparison exposure the artifact states in its own `honest_limits`. Read `stacking_per_combo` (`decomposition` +0.0145/10-of-10 WEAK_STACK, `gc`+`decomposition` +0.0103/9-of-10 WEAK_STACK, `gc` alone -0.0039/4-of-10 NO_STACK), never the aggregate alone. Tightening this needs either one combo per bar or a correction stated before the run. **PARTLY DISCHARGED 2026-10-26:** the aggregate's `stacking_verdict_detail` used to name only the combos that CLEARED -- `hybrid_conv_maxtx_gc -> NO_STACK` sat in `stacking_per_combo` and appeared nowhere in the string -- so the instruction to read the per-combo block was being defeated by the very field a programmatic reader consumes. Every combo is now named with its own verdict on every return path. **What REMAINS is the statistical half**: three combos still face ONE pre-registered margin and the aggregate is still best-of, which needs either one bar per combo or a multiplicity correction stated BEFORE a run, not after.
- [ ] **The paired CI brackets the MEAN while every headline is the MEDIAN, and `z=1.96` is the wrong critical value at n=10 — MEASURED, and deliberately NOT fixed.** `scripts/promcalc_decomposition_arm.py::paired` builds a normal approximation on `fmean(d)` with z while reporting `median(d)` beside it (two estimands), and at n=10 the correct value is `t(9)=2.262`, so published intervals are ~15% narrower than their nominal level. **Re-derived under t: the conclusion survives on all three combos** (`decomposition` [0.0103, 0.0177], `gc`+`decomposition` [0.0030, 0.0165] still exclude zero; `gc` still includes it), with sign tests corroborating independently (p=0.00098 / 0.0107 / 0.828) — so nothing published is wrong. It is untouched because `paired()` is SHARED with the published parent arm, so a fix moves parent numbers: this is its own pre-registered change, not a cleanup. Recorded as `honest_limits` item 8 on the artifact.
- [ ] **A pre-registered verdict definition was NARROWED after the result was known — the one time that was accepted, and the precedent is bounded on purpose.** As published, `WEAK_STACK` fired on `median > 0` ALONE, so this result (+0.0145 on 10/10 seeds, CI95 [0.0108, 0.0172] excluding zero) and positive noise on 4 of 10 with a CI spanning zero returned the SAME machine-readable verdict — the identical collapse `INDETERMINATE_STACKING_NOT_MEASURED` exists to prevent one key away, guarded there and not here, in the same function. A fourth key `INDETERMINATE_GAIN_NOT_REPRODUCIBLE` now separates them. **Two things bound it and both are mechanical:** no new threshold was introduced (the condition reuses the already-frozen `min_seeds_winning`), and the change was OUTCOME-NEUTRAL — proven by diffing the regenerated artifact against a pre-change copy, with every measured verdict unchanged and the whole `arms` block byte-identical. Had one moved, the edit was to be reverted rather than defended. **Do not read this as licence to adjust a frozen bar after a result**; read it as the narrow case where neutrality is checkable and was checked.
- [x] **[DONE 2026-10-27 — USER-AUTHORISED] SIX R6 RAIL TESTS WERE RED IN THE WORKING TREE, caused by the 2026-10-26 ledger edit EARLIER IN THIS SAME ARC, and deliberately left untouched.** `tests/test_arms_ledger_stack_arm.py` (4) pins the stack arm as `planned` with `metric is None`, seven measured arms and four planned; `tests/test_tile_chain_next_md_record.py` (2) pins `status == "planned"` and the NEXT.md prose `stays \`planned\``. The arm is now `measured` at 0.4404 with its own artifact, so all six fail. **They are NOT caused by the verdict-vocabulary change** — those tests read `soraya_runs/arms-ledger.json` and `NEXT.md`, neither of which that change opens. The prior run updated the equivalent rail in `tests/test_tile_chain_substrate_wall_amendment5.py` and missed these two files, then reported '0 regressions' against a SUBSET rather than the full suite — which is how a full-suite run surfaced them and a 135-test run did not. **Why not just fix them:** their docstrings say they exist so that *'a later reader does not tidy the ledger by demoting a substrate-blocked arm'*, so editing them to go green is precisely the act they interrupt. The transition is defensible (R6 — the arm left `planned` by naming its OWN executed evidence, exactly as amendment5 was rewritten to require), but updating a rail is a call on the project's guard structure, not executor work.
  **RESOLVED 2026-10-27, user-authorised ("use your best judgement").** Re-pinned to the state that
  exists, which is the one case re-pinning is the answer rather than a rewrite-away: the guards went
  red because their SUBJECT legitimately moved, by the only route R6 permits — the arm RAN. Every
  invariant is preserved and TWO are now STRONGER. `evidence == ""` moved off the one arm that used to
  carry it onto EVERY planned arm (`test_every_PLANNED_arm_still_has_an_empty_evidence_string`, with
  an explicit non-vacuity guard), and the NEXT.md rail now demands BOTH halves of the record — that
  holding it `planned` through a sibling's `NO_GAIN` was right per R6, AND that it later ran to 0.4404
  — so a discharged blocker stays distinguishable from a tidied-away arm. **Mutation-proven over the
  LIVE ledger, restored byte-identically after each of three mutations:** restating the metric
  0.4404 -> 0.9999 is caught by 3 tests, demoting `measured` -> `planned` by 7, and parking a wall
  classification in a planned arm's `evidence` by 1 — that last being exactly the thing the prior run
  nearly did. 17 -> 18 tests, all green.
- [ ] **A channel from a NEW modality family is still untested, and that is now the live lever.** The four scorers span only TWO families — `conv`+`gc` are composition, `max_tx`+`decomposition` are two readings of the same Promoter Calculator output. The pre-registered `negative_scope` said a negative would close these four scorers on this rung and not stacking in general; the result is narrower still (one of the four adds), so the untested direction is a genuinely different family, not a fifth reading of the same two.
- [ ] **`_short_arm` is `[inferred]` in production.** Both new guards stayed silent on the real run (`_short_arm` and `_skipped_combos` absent, because all 10 tables carry all four channels), so `INDETERMINATE_SHORT_ARM` is exercised only by `test_main_REFUSES_a_SHORT_ARM_end_to_end_under_MUTATION`. That is the honest state of a refusal that has never fired on data — not a pass.

## Host-state gap — restore `data/` before trusting the suite (2026-10-19)

Measured this date: `uv run pytest tests/ -q` → **102 failed / 6438 passed / 232 skipped**. Cause is ENVIRONMENT, not code. `D:` enumerates as a removable drive with no media (no `E:` either), the `data/` junction is gone, and `data/` is now a real C: directory with `raw/` and `processed/` EMPTY. **The drive-letter-alias mechanism the README documents (`subst D: X:\`) does NOT apply here — checked 2026-10-19: the only other letter is `S:`, already a `subst` alias of the empty `C:\Users\Laptop Portable\sync`, so the data is not sitting under a re-enumerated letter.** It has to come back from `origin/main` (tracked files) or be re-fetched (caches).

- [x] **Restore the 61 tracked files missing locally — DONE 2026-10-19 via `git restore --source=HEAD` (4.45 MB); they were in git all along, absent only because the vanished `data/` junction took the worktree copies with it.** Re-verified 2026-10-21: **0 tracked files under `data/` are missing**, and `config/datasources.yaml`, `.github/workflows/tests.yml`, `.claude/testable-modules.md` and `.claude/skills/dna-decode-demo/SKILL.md` are all present. `git commit -a` no longer records deletions. This took the suite from 101 failures to 22.
- [ ] **Re-run `scripts/sourmash_vs_mash_crosscheck.py` once `data/raw/` carries the cohort `selected.tsv` manifests.** It returned exit 2 `INSUFFICIENT_DATA` on 2026-10-19 (all 10 cohorts blocked, 0 of 20 pairs observed), so the `(0.001, 0.005)` clonality thresholds remain **ASSUMED** for the sourmash route. Until it clears `wiki/sourmash_vs_mash_crosscheck_bar.json`, do not treat a sourmash partition as interchangeable with a Mash one.
- [ ] **Re-populate the gitignored-class caches that lived on D:** `data/amrfinder_runs/` (empty; this is why `tests/test_readme_quickstart_output.py` fails on the README's own ceftriaxone example) and `data/refseq_cache/` beyond the ~4.0 GB still present.
- [ ] **Only ONE failure now wants an uninstalled optional extra** (`openpyxl` in `tests/test_essentiality_ladder_w0_probe.py`). **Corrected 2026-10-21:** `torch` 2.7.1 and `transformers` 5.14.1 are INSTALLED (verified by import), so the 3 `tests/test_forward_prosst.py` and 1 `tests/test_models_foundation.py` entries this item listed are stale and ~172 previously-unrunnable tests now RUN. `openpyxl` is deliberately NOT installed — the workbook it would parse is itself absent, so installing it only converts a misleading import error into the honest data error. The guard gap still stands: a dep-gated test should `skipif` on the import, the way the NT remote-code drift skip does. **Do not confuse this with the data gap** — the other 7 failures in `test_models_foundation.py` are `FoundationModelError: Config not found: config/datasources.yaml`, i.e. the missing tracked file, not a dep. Counting `ModuleNotFoundError` *occurrences* in tracebacks rather than failing *tests* inflates this to 13; an exception chain prints the cause more than once.
- [ ] **`CLAUDE.md`'s literal-`D:`-path census is stale and understates the exposure by ~70%.** It records *"429 occurrences across 197 files name a literal `D:/` path (389 of them `D:/dna_decode_cache`)"* as of 2026-10-19; measured 2026-10-21 over `*.py`/`*.md`/`*.json`/`*.yaml`/`*.bat` there are **672 occurrences of `D:/dna_decode_cache` across 344 files naming some literal `D:/`**. The argument that clause supports — a drive-letter change silently points all of them at nothing — gets *stronger*, so nothing downstream is wrong. **Not corrected in place**: `CLAUDE.md` has 1 word of headroom, and a digits-only swap would assert a count measured with a possibly different include-set than the original, which is an apples-to-oranges correction wearing an authoritative number. Re-measure with a stated method when the authority fork above is settled.
- [ ] **`tests/test_advertised_commands.py::_FOREIGN_FLAGS` now whitelists `--ignore` for prose that no longer exists.** Its inline comment says `--ignore` *"appears in the sentence saying it is NOT needed any more (the suite went green)"* — that sentence was removed on 2026-10-19 when the green claim was corrected, and `--ignore` is now in **zero** scanned docs. Harmless (a dead entry in a set subtraction), but it is the same drift class the guard exists to catch; drop the entry, or re-add it with the live justification.
- [ ] **AUTHORITY FORK — `CLAUDE.md` headroom is effectively exhausted.** The 2026-10-19 breach (35,567 words against the 35,460 ceiling) was **closed by commit `25041c8`**, which compressed that session's own additions to pointers; measured **2026-10-21 the file is 35,459 words — ONE word of headroom** and `tests/test_claude_md_growth_ceiling.py` passes. So the guard is green and binding absolutely: the **2026-10-20, 2026-10-21 and 2026-10-23 /documentation passes all declined a CLAUDE.md addition** for this reason, routing them to `CHANGELOG.md` / `LESSONS_LEARNED.md` / `TODOS.md` instead. **The 2026-10-23 decline is the first one where the content is a RESULT rather than a process note**, and it is worth pricing: a ~50-word pointer recording that the promcalc decomposition arm closed `NO_GAIN` **while beating GC by +0.08** is exactly the anti-over-compression rail CLAUDE.md's orientation-error section exists to carry, and the file now has no room for it. That pass did land one **word-neutral** correction (the `GENERator` model id, three spellings reduced to the pinned one), which is the only kind of CLAUDE.md edit an executor can still make. The addition's content lives in `CHANGELOG.md`, `LESSONS_LEARNED.md` (2026-10-23) and `wiki/promcalc_decomposition_arm_2026-10-23.json`. `scripts/claude_md_weight.py` (run 2026-10-21) reports **43 compression candidates = 24,038 words** provably stored elsewhere in `wiki/`, the largest being the TB-cell bullet at 1,937 words with all 10 of its citations resolving. Per that guard's own docstring, raising the number and compressing **other** sessions' bullets are both USER AUTHORITY calls, so an executor can only hold the file flat. `PYTHONIOENCODING=utf-8 uv run python scripts/claude_md_weight.py` lists the compression candidates.

## GLM tile chain (hybrid primary) — BOTH substrate walls are now closed (updated 2026-10-23)

Plan `plans/Make_The_Tile_Chain_S_Substrate_Legible_And_Classify_Its_Wall_Plan/technical-plan.md`, all 5 steps landed. **Still true: the frozen pre-registration `wiki/glm_tile_hybrid_primary_acceptance_bar.json` (2026-10-17) is UNEXECUTED, and none of its figures may be quoted as a result.** What changed is that "blocked" became two named dependencies with *different wall classes*, and as of 2026-10-23 **both are discharged** — the MPRA half by a one-argument code fix (2026-10-21) and the promcalc half by an isolated install plus a 770-minute stage-B run to full coverage. **Do not read that as the bar having run**: the arm that ran is the separately pre-registered `promcalc_decomposition_arm` (verdict `NO_GAIN`, `wiki/promcalc_decomposition_arm_2026-10-23.json`), which is a different frozen question. Artifacts: `wiki/tile_chain_substrate_wall_2026-10-21.{md,json}` + `wiki/promcalc_toolchain_probe_2026-10-21.json`.

- [x] **MPRA peak-tile table — CLOSED, and it was a code defect, not a missing dataset.** `scripts/glm_tile_predictions.py` called `load_peak_tiles()` with no arguments, so it took the hardcoded `D:/dna_decode_cache/mpra` default unconditionally and died on an unhandled `PermissionError: [WinError 21]`. The loader had always accepted `cache_dir` and stage A already exposed `--cache-dir`; this was the one un-parameterised call. It now takes `--mpra-cache`, and with `--mpra-cache E:/PythonProjects/dna_decode_cache/mpra` the chain prints `tiles 44106 | ceiling 0.9410` — **both** published anchors (`EXPECTED_TILES`, `EXPECTED_CEILING`) reproduced exactly, which is what makes that copy the published substrate rather than a same-named lookalike.
- [ ] **Pass `--mpra-cache data/mpra` (and `--in-dir data/promcalc`) — the substrate is now mirrored REPO-LOCAL on `C:`, so the chain needs no removable volume.** Measured 2026-10-23: `wmic logicaldisk` lists only `C:` and `S:` — **neither `D:` nor `E:` resolves** — while `data/mpra` (96 MB) and `data/promcalc` (159 MB) are **real directories, not junctions**. That mirror is why the overnight run completed. The CLI default is still the hardcoded `D:` path (one of many such literals — see the FUTURE_FEATURES entry on mirroring heavy artifacts off removable media), so a bare invocation exits with a readable diagnosis — the configured path, its ABSENT status, and every discovered candidate with its contents — instead of a `WinError 21` traceback, but it does not run. **NEXT.md's "`D:` is pinned permanently" (2026-10-21) is scoped, not retracted: the disk-signature binding fixes which LETTER the disk gets when present and cannot keep it attached.** For a candidate that holds `mpra`, the directory to pass is `<candidate>/mpra`, not the candidate itself.
- [x] **AUTHORITY FORK — the promcalc INSTALL — DISCHARGED 2026-10-23, and the probe's constraint held exactly.** The env is isolated at `C:/Users/Laptop Portable/tools/promcalc_env` carrying **sklearn 1.9.1** while the project env still resolves **1.8.0** (both verified by import), which is precisely the `isolation_required: true` that `ENV_ABSENT_DEPS_SATISFIABLE_HERE` always carried. **The documented target `D:/tools/promcalc_env` was never the path** — read a probe's constraint as binding and its location as advisory. Stage B then ran 7 workers for **770 minutes** to full coverage: 44,106 / 44,106 tiles, 0 errors, `sites_per_tile_mean` 73.0, 3,183,603 site rows in its own shard (the arm loads **3,219,785** across both shards — two different quantities at a similar value, so name the shard when quoting either). `MIN_FREE_GB` (5.0) is still **ASSERTED** rather than measured, but the completed sweep now bounds it from below — the output is ~158 MB gzipped across two shards.
- [x] **The decomposition arm's own anchor gate PASSED, so its negative is VALID rather than indeterminate.** `gc_seed0` reproduced at 0.3000 within 0.01 and `max_tx_median` at **exactly** 0.3968 within 0.02 (sourced from `wiki/promcalc_vs_learned_2026-10-12.json`), and the feature-permuted control came back clean at 0.0342 against a 0.05 ceiling. **This does NOT discharge the hybrid-primary bar's anchor gate** — that is a different frozen artifact requiring committed per-seed headroom within 0.01 on 9 of 10 seeds, and `REFUSED_ANCHOR_MISMATCH` stays a live outcome for it.
- [ ] **The 12th expiry constraint's stated limitation HAS NOW MATERIALISED — the scheduled human re-check is DUE, and `check_all` will never raise it.** `glm-tile-chain-promcalc-substrate-absent` is `file-exists` against the configured `D:/dna_decode_cache/promcalc/decomposition.csv.gz`; the data actually landed **repo-local at `data/promcalc/decomposition{,.part-01}.csv.gz`**, so the test cannot fire and the constraint now reads blocked while its blocker is gone. This is the exact case its own rationale named (the R9 pattern, where the compute that eventually arrived was cloud and a local-VRAM test could never have fired) — the honest limit was recorded *and* was the one that bit. **Retire it on the drive-independent evidence:** the probe verdict is now `ENV_PRESENT` in substance, and `glm_tile_predictions.py --in-dir data/promcalc` gets past the decomposition load. Retiring a constraint is a user authority call, so it is left open and flagged rather than taken.
- [ ] **Commit `tests/test_promcalc_chain_stage_c.py` — 27 tests, all passing, and currently UNTRACKED.** `scripts/promcalc_chain_stage_c.py` and `run_promcalc_chain_detached.bat` are both committed, so a fresh clone gets the unattended chain **without the guard that pins its load-bearing property**: the primary test asserts that a non-zero validator leaves stage C **never invoked** (not scored-and-flagged), and is verified non-vacuous against a scratch copy with only that gate removed — which reports `SCORED` on a rejected table. Same class as the already-open "`wiki/glm_sweep_anchor_2026-10-20.json` is untracked" item below: the artifact that justifies the shipped thing did not ship with it. `.claude/testable-modules.md` already describes the file, so the registry points at something a clone does not have.
- [ ] **Re-run the hybrid-primary bar now that its substrate exists — but as its own pre-registered run.** This is the follow-up that has been blocked since 2026-10-17, and the blocker was substrate, not merit. **The `orthogonal-modality-stack-promcalc-plus-N-channels` arm is now `measured` (2026-10-26), metric 0.4404, verdict `WEAK_STACK`** — holding it `planned` through the decomposition's `NO_GAIN` was correct per R6 (an arm dies only by its OWN executed evidence) and it now has that evidence. Note which scorer to carry forward: no longer `max_tx` (0.3968) or the 2-channel hybrid (0.4254) but the 3-channel `conv` ⊕ `max_tx` ⊕ `decomposition` stack (0.4404, `wiki/glm_tile_stack_arm_2026-10-26.md`) — and the hybrid-primary bar names `max_tx`, so swapping the primary scorer is a new pre-registration, not an edit to the frozen one.

## GLM sampling sweep — the ANCHOR is done; the swept points are not (updated 2026-10-21)

Plan `plans/Discharge_The_Queued_Sampling_Sweep_G_D_Unblock_Trigger_Plan/technical-plan.md`. **Steps 1-2 shipped** (the `validate_comparison_mode` contract + wiring, and `wiki/glm_sweep_invalidation_2026-10-20.md`). **Step 3's reproduction anchor is now DONE** — `E:` was reattached, the run went CPU-only from `E:/hf_cache`, and it reproduced the recorded 2026-10-07 baseline **exactly**: all six rows bit-identical at `positional_bins=6` (`kmer` GLM 0.7237 / null 0.5990 / uniform 0.9408; `both` GLM 0.7706 / null 0.6679 / uniform 0.9641), `WORSE_THAN_MARKOV_NULL` in both modes. Artifact `wiki/glm_sweep_anchor_2026-10-20.json`. **Steps 4-6 (the swept points) have NOT run, so GLM family G-D's unblock trigger is still UNDISCHARGED** (`features/glm-generator-finetune/technical-plan.md:21`) — the anchor is the T=1.0 comparator, not a swept point.

- [ ] **Commit `wiki/glm_sweep_anchor_2026-10-20.json` — it is currently UNTRACKED.** The bins-10 sibling is committed; the valid bins-6 anchor is not, so a fresh clone has the retained-as-uncomparable run and not the reproduction that justifies it.
- [ ] **Run Steps 4-6 (the T<1.0 grid points) while `E:` stays attached.** The sweep is **CPU inference** and needs no GPU — the 8 GB GPU blocker in `project_state/glm-umbrella-2026-10-07.md:18` gates *fine-tuning*, not this. The one hard requirement is the 4.33 GiB `model.safetensors` under `E:/hf_cache`, and **attachment is per-session and never inherited**, so this can re-block without warning. Alternative route: mirror the weights to a C: cache, at the cost of disk on a drive measured at ~54 GB free (see the FUTURE_FEATURES entry on mirroring heavy weights off removable media).
- [ ] **Launch via `run_glm_anchor_detached.bat` (or `scripts/glm_run_lock.py run`), never a bare `python scripts/glm_generator_falsifier.py`.** Two concurrent torch jobs is this host's access-violation hazard, and the lock only holds if the launcher uses `run` — `acquire` records the pid of the short-lived launcher process, which is dead by the time a second launch looks, so the lock is reclaimed as stale and the second job starts (measured). Do not "simplify" the batch file to `acquire` + `release`.
- [ ] **Pass `--bins 6` explicitly on every comparison run.** The runner default is 10 and the recorded baseline is 6; an earlier anchor attempt burned a full generation pass on a number that could not be compared (retained as `wiki/glm_sweep_anchor_bins10_UNCOMPARABLE_2026-10-20.json`). That artifact also shows the `both`-mode gap is geometry-sensitive — bins 6→10 shrinks it 0.1027 → 0.0612 — so **prefer `kmer` as the primary comparator** and read `both` as the softer one.
- [ ] **Apply `dna_decode/glm/sweep_gates.py` when the points come back, rather than hand-reasoning about which to average.** `verdict_eligibility` keeps the T=1.0 anchor eligible (`eligible:default-sampling`, NOT "unverified"), `null_reproduced` fails any point whose Markov null moved off the anchor's, and `assemble_grid` records a reason for every exclusion.
- [ ] **Run the sweep with `--verify-knob` and with `--conditional`, or it cannot discharge the trigger.** Both are now enforced — `verify_knob_live` exits 5 if the output does not move at two far-apart temperatures on a fixed seed, and `validate_comparison_mode` refuses `promoter` without `--conditional`. A pre-2026-10-20 run could not have varied sampling at all, which is what actually blocked this for months.
- [ ] **Grid is downward-only, on a measured argument — do not "balance" it upward.** The uniform control scores 0.9408 against the GLM's 0.7237, so flattening the distribution moves toward the worst arm on record. `top_k` is deliberately deferred to keep levers attributable.
- [ ] **Carried honest limit, unchanged by this work:** `baselines.py:92` has no conditional Markov variant, so the null is unconditional while the GLM is conditioned. The comparison **handicaps the null**, which means a GLM loss is understated, not overstated.
- [ ] **Do not quote the 2026-10-19 headline (GLM 0.8141 vs null 0.3876) for anything.** Doubly invalid: inert sampling knobs AND `conditional=False` against the aligned promoter set. The valid baseline is `wiki/glm_generator_falsifier_REAL_2026-10-07.json`.

## A red count rail — RESOLVED 2026-11-24, by the schema fix this item proposed (2026-11-01)

- [x] **`tests/test_tile_chain_constraint_registered.py::test_the_eleven_pre_existing_constraints_are_still_present` ends in `assert len(rows) == 12`; the constraint registry now holds **14**.** Measured on a full suite 2026-11-01 (13 failed / 7,238 passed / 180 skipped, 9m48s): this is **the only one of the 13 that is not absent DATA**, so the standing `README.md` / `CLAUDE.md` claim that *all* remaining failures are environment and *none* is a code defect was wrong about this row — and had been for some time. **It is pre-existing**: `git status dna_decode/constraints/` is empty for the 2026-11-01 work, which registers no constraint. **The eleven NAMED constraints are all still present** — the test's `cid in rows` loop passes; only the trailing total has drifted, by two added constraints (`expiry: register the promcalc blocker` is the most recent commit to the rail's own file). **Deliberately NOT re-pinned.** Per the standing rule, a guard that is red because its subject legitimately moved is a record-and-escalate, and a count rail is part of the project's guard structure: bumping `12` → `14` is the single edit that makes it green and is also exactly the "tidying" the rail exists to interrupt. The open question is a schema one — whether a total-count assertion earns its keep next to the named-membership loop that already carries the real invariant, or whether it should be replaced by a *minimum* plus a named roster derived from the registry (the repo's recorded fix for hand-enumerated lists beside the data that defines them).
- [x] **[DONE] Resolved as the schema question rather than as the bump — measured green 2026-11-24** (`pytest tests/test_tile_chain_constraint_registered.py` → **12 passed**, 0.65 s). Commit `d550809b` replaced `assert len(rows) == 12` with `assert len(rows) >= len(NAMED_CONSTRAINTS)` and NAMED the two appended rows (`gd-sweep-weights-absent`, `mvp-bar-parser-blind-to-table-format`) rather than absorbing them into a looser bound, so the file keeps the named-individually property its own docstring argues for and the total is a floor TIED to the named list instead of a literal that drifts on the next append. An earlier draft of a hardcoded `>= 12` was superseded for exactly that reason, and the 12 → 14 bump was never taken. The rail is therefore **out of the failure set**; `README.md` is corrected in place.

## Frame-conditioning / corpus-window residuals (2026-11-01)

Instruments: `scripts/frame_plan_feasibility_probe.py` (committed artifact, cited by two plans) and
`scripts/frame_window_ordering_probe.py` (new, read-only, offline). Measured:
`wiki/frame_plan_window_ordering_2026-11-01.json`, verdict `ORDERING_DIVERGES` — 3,490 windows /
624,812 bases in file order against 3,496 / 625,255 sorted, symmetric difference **26 windows**,
**146 of 43,061 tiles** changing in-window status. **No decoder change, no CLI trait, no
`cell_registry` contract.**

- [x] **[DONE 2026-11-01] `dna_decode/glm/tile_controls.py` was a second reader of a substrate that
  has a registered owner.** It now calls `genomewide.load_peak_tiles` and filters the result instead
  of opening the `.gz` itself, so it inherits `sniff_delimiter` plus the owner's non-ACGT and
  unparseable-value filters. Routing changed **no data** (936 `random` + 470 `neg_control` at
  150 bp, identical), the signature narrowed from file-or-directory to **directory only** (the owner
  resolves the filename), and `tests/test_substrate_loader_ownership.py` went from 1 failed /
  7 passed to 8 passed. The surviving single docstring mention carries an `ALLOWED_MENTIONS` row
  added only after measuring that, with the parser deleted, the guard still failed on it alone.
- [ ] **The ordering divergence is bounded in SHAPE, not in MAGNITUDE, and closing that needs one
  read of a different file.** The upstream extractor reads **GenBank**, not the GFF3 this probe
  parses, so "file order" here is *this file's* order and not the order that built the published
  corpus. Until the GenBank's feature order is read, the measurement says the two programs differ —
  it does not say by how much upstream, and so cannot be quoted as the published corpus's exposure.
- [ ] **Two scripts now carry a duplicated corpus-window replica, and the accepted fix is recorded
  rather than applied.** `frame_window_ordering_probe.corpus_windows` is a named function;
  `frame_plan_feasibility_probe.main` carries the same `last_end` / `MIN_IG` logic **inlined**
  (~lines 132-150), which is why a grep for the function name finds only one copy. Both reproduce
  `extract_promoter_regions` including two upstream quirks
  kept deliberately (a gene skipped by the `start < regulatory_region_length` guard does not update
  the running `last_end`; the reverse-strand branch compares against the previous gene's START).
  Two copies can drift into emitting different window sets under the same name. **If that drift
  becomes real the fix on record is to lift the replica into the package — not to re-merge the
  scripts**, because the existing probe writes a fixed path unconditionally and stamps
  `wall_seconds`, so any run of a modified version rewrites a committed, cited artifact.
- [ ] **`pos_control` stays unavailable at 150 bp and must not be padded.** All 106 rows are 48-75 bp,
  so zero survive; padding was measured on this exact encoder to contaminate the pooled embedding
  (max |delta| 1.232, min cosine 0.282, against a between-tile spread of ~0.17) because attention
  lets all-zero columns reach real positions and masked pooling cannot undo it. `load_control_tiles`
  raises rather than coercing. **This narrows what the exposure experiment can show** — the strongest
  positive control simply does not exist in the native-150 cell.

## Successor arms — the two model-touching arms are barred but NOT run (2026-11-02)

Three successor arms were declared under R6 on the ceiling criterion. One is complete; two are
blocked on compute, and both of those have a decision attached that expires when their run starts.

- **[DONE 2026-11-02] The as-given arm is scored: `ASGIVEN_TIES`, median 0.5086, gain −0.0042,
  95% CI [−0.0068, +0.0004] containing zero, 4/10 seed wins.** It does not beat the mean pool; it
  ties it. Its bar said so in advance at p=0.80 and recorded that the forecast was nearly free
  because the number was already visible as the positional run's ineligible secondary.
- **[OPEN] The expression-heads arm is barred but unrun — a 4.64 h local job.** The bar is frozen
  and amended, the scorer is written and streams (the full-cohort latent would be 3.39 GB, so each
  batch computes its latent once, applies all five heads, reduces to scalars and discards it).
  Route is the FAITHFUL per-window recompute: the cheap full-latent route was rejected because one
  head's rank agreement with it (0.9888) fell below the margin-derived tolerance (0.999), which
  costs 19.3x and was accepted on principle.
- **[OPEN] `scripts/expression_heads_score.py` has NO test file yet.** Written and committed
  unrun. Needed before the scoring run is trusted: every `INDETERMINATE_*` branch driven to
  reachability with stub heads, a constant-output head tripping the validity gate rather than
  scoring near zero, a monotonically-transformed head scoring an identical Spearman, the
  permutation null's two conditions shown BOTH to be required, and an interrupt/resume producing
  bit-identical scalars.
- **[OPEN] FOUR heads or FIVE, and therefore alpha/4 or alpha/5 — a USER scope call that expires.**
  All five heads are geometry-locked to 86 bp and base-byte-identical, so five is defensible; but
  `tslpred-kosuri2013` predicts TRANSLATION, not transcription, and taxing the four endpoint-matched
  heads with a wider interval buys nothing. The alternative that satisfies both — four primaries at
  alpha/4 plus the fifth as a pre-declared INELIGIBLE secondary — is available only until the
  scoring run starts, after which it is a post-hoc bar edit.
- **[OPEN] The fine-tune arm's bar is NOT frozen, and the route is the open question.** The
  convergence probe returned `FEASIBLE_CURVE_TURNED` (best epoch 6 at 0.4309, eight non-improving
  epochs after, frozen budget 7). Under the recorded 6 h ceiling the 23.82 h projection routes to a
  Kaggle T4 by 4.0x; a ceiling derived from an actual unattended window routes it local. The ceiling
  is documented as *operational, not statistical*, so the window changes its premise — **a USER call
  answerable until the bar is frozen and not afterwards.**
- **[OPEN] A long unattended run on this host needs the machine awake, and no code can enforce it.**
  `powercfg` output was unreadable when checked, so the current sleep setting is UNVERIFIED rather
  than assumed. A detached process does not run through standby.
- **[OPEN] Recording all three arms will flip `ceiling_verdict` back to `met` and FIRE the `best`
  pin.** Both are expected, not drift: the as-given arm's 0.5086 displaces 0.5076, so the leader
  changes by 0.0010 on an arm whose own verdict is TIES with a zero-containing interval. Re-pin and
  say so; do not relax the pin, and do not let `best` be read as "the best approach".

## Two further red tests — measured 2026-11-24, neither absent DATA nor from this plan (2026-11-24)

The `README.md` / `CLAUDE.md` classification of the failure set says **one** remaining failure is not
absent data — the count rail above, which has since been REPAIRED and measured green. That
classification is superseded twice over: measured directly on this host 2026-11-24
(`pytest tests/test_freeze_frame_bar.py tests/test_human_natural.py` -> 2 failed / 37 passed, 123 s),
two DIFFERENT failures are neither absent data nor the count rail, and both pre-date this plan's
commits.
**[UPDATED 2026-11-24] The suite totals HAVE since been re-measured, and this classification is now confirmed by NAME rather than left to arithmetic**: a 4-chunk `--junit-xml` run (the one-shot run crashes at teardown with no summary — `LESSONS_LEARNED.md` 2026-11-24 (b)) gives 9,924 collected / 9,738 passed / **14 failed** / 172 skipped, of which 12 are absent DATA (cyp4f2 7, essentiality-ladder 3, pneumo 1, README-quickstart 1) and the other 2 are exactly the two below. **Read from the junit `<failure>` messages, not from file names** — 11 of the 12 name the missing path or the literal `D: data absent`, but `test_essentiality_report_card_ladder::test_the_committed_card_kept_its_two_original_rows_field_identical` asserts a committed-card field (`NOT_EVALUATED` != `TRANSFER_SCORED`), which is consistent with the same absent rung but does not say so itself.
README has been corrected in place; `CLAUDE.md` has ~one word of headroom and was left alone.

- [ ] **`tests/test_freeze_frame_bar.py::test_the_check_order_MATCHES_the_graders_check_order_exactly`
  — a FROZEN artifact and its grader disagree, so neither side can be edited to match without a user
  call.** `dna_decode/glm/frame_verdict.CHECK_ORDER` now carries **9** states against the 8 in
  `wiki/promoteratlas_frame_acceptance_bar.json::verdict_check_order`; the single extra is
  `INDETERMINATE_CONTROL_PREMISE_UNMET`, added to the grader by commit `8b193c2e` ("Settle both
  frame-conditioning calls"). The sibling `test_the_check_order_lists_every_outcome_exactly_once`
  PASSES, because it checks the bar against its own outcomes — so the bar is internally consistent
  and the divergence is strictly bar-versus-grader. **Order is semantic here** (first match wins, and
  the module's own comment records that an earlier draft had two states reversed and its ordering test
  caught it), so this is not a cosmetic set mismatch. Editing the frozen bar to add the state is a
  retro-fit of a pre-registration; deleting the state from the grader removes a gate that the
  commit's message says fired on a completed run. Both are authority calls, which is why it is
  recorded rather than taken.
- [ ] **`tests/test_human_natural.py::test_WTC11_still_refuses_with_the_loaders_own_reason` fails
  `DID NOT RAISE`, and the test itself says what that means.** Its docstring: *"A sudden WTC11 pass
  would mean the join-rate guard had broken, not that data improved."* So the failure is a signal
  that `human_natural_set("WTC11", ...)` no longer raises `HumanNaturalError` where it must — a
  candidate defect and **not absent data** — the test is `@needs_data` and it RAN, so the data it needs
  is present. **Cause unverified, and it could be either side**: the loader may have stopped raising,
  or the data under it may have changed in a way that now satisfies the join-rate guard; this run
  showed the data is THERE, not that it is UNCHANGED. the last commits to `dna_decode/glm/human_natural.py` and the test
  (`f7d23006`, `f421320c`) both pre-date this plan, so nothing here changed it. Diagnose before
  touching the guard — a guard that stopped firing and a precondition that legitimately stopped
  applying print the same red.

## Beyond-k-mer eval sets — the refusal is RETIRED; five residuals are open (2026-11-24)

Plan `plans/Score_The_Checkpoint_On_Both_Eval_Sets_And_Measure_What_The_Orthology_Filter_Costs_Plan/technical-plan.md`.
The committed 2026-11-22 `EVAL_SET_UNINFORMATIVE_BELOW_UNIFORM` verdict was a **48-prediction**
artifact: at the scorer's own defaults (120 windows x 30 positions) all four candidate sets are
ADMISSIBLE, and the order-3 chain beats the generator on 3 of 4. Artifacts
`wiki/glm_eval_set_inventory_2026-11-23.json`, `wiki/glm_two_set_reading_rule_2026-11-24.json`,
`wiki/glm_beyond_kmer_two_sets_2026-11-23.json`; narrative in `LESSONS_LEARNED.md` 2026-11-24. The
committed 2026-11-22 artifact is deliberately **unedited** and keeps its verdict.

- [ ] **The near-ortholog leak contrast is UNRESOLVED, and it must NOT be closed by re-running this
  measurement with more windows.** Observed **-0.015372**, two-sample bootstrap 95% CI
  `[-0.030708,-0.001625]` against the **0.01** nat equivalence margin frozen before the run, so the
  verdict is `UNRESOLVED_CONTRAST_SPANS_THE_MARGIN` — the interval excludes zero but not the margin,
  and only the first of those is supported. The frozen rule names post-hoc enlargement of n as the
  defect it exists to prevent, so closing this needs a **new pre-registration** with geometry, sets
  and margin fixed in advance, not a bigger `--n-windows` on this one. What stays undecided until
  then: the orthology filter discards **81%** of the withheld set (C/A = **0.18931**) to remove a
  leak whose size is not resolvable at this geometry, so whether that price is worth paying is an
  open question rather than a settled yes or no.
- [ ] **Two estimators of the null-side leak disagree by 14x and that is unexplained.** Over ALL
  2,830 and ALL 519 windows at ALL 147 positions it is **0.0007** nats; the same quantity implied by
  the 120-window samples is about **0.0100**. The all-window figure is far better powered, which
  points at sampling variation in which 120 windows were drawn rather than a systematic null-side
  leak — but they are different estimators on different samples. **Do not quote either as settled**,
  and do not use the small one to argue the leak is small for the model: it measures the null's
  share only.
- [ ] **The committed artifact's confidence intervals are not reproducible from it.** Its point
  estimates reproduce exactly, which is what makes the decomposition trustworthy; no `--boot` value
  tried reproduces its CIs, because it recorded neither a seed nor a boot count. Left as
  **unexplained rather than explained away**. The scorer now stamps seed, boot and selection seed
  into `run_args`, so this cannot recur for runs made after 2026-11-24 — it does not repair the
  committed one.
- [ ] **The representative re-pretrain arm is DECLARED and NOT RUN, and retiring it is a USER call.**
  It sits in `soraya_runs/arms-ledger.json` under the `generator-ceiling:` criterion as
  `representative-re-pretrain-excluding-draft-ecoli`, `cost_tier: large`, `status: planned`. Its
  stated rationale — that the eval set is uninformative — is **weakened** by the admissibility
  result, but under R6 an arm dies only on its own executed evidence, and retiring an expensive arm
  because a cheap result undercut its motivation is an authority decision, never a bookkeeping
  consequence.
- [ ] **`dna_decode/glm/eval_admissibility.py`'s module docstring still motivates itself with the
  superseded reading.** It states the 2026-11-22 numbers (model 1.4098, strong null 1.4291, both
  worse than uniform 1.3863) as the case the module exists for, and carries no note that the same
  set reads **ADMISSIBLE** at 3,600 predictions. Nothing it says is false of that run; what is
  missing is the correction, so a reader lands on "the orthology-free set is sub-uniform" as the
  module's worked example. **A code edit, not documentation scope** — flagged here rather than taken.

## ENCODE / Roadmap regulatory goal — PRICED; compute cleared, data open (2026-11-24)

Plan `plans/Price_The_Re_Opened_Epigenomics_Goal_On_Measured_Compute_And_Measured_Substrate_Plan/technical-plan.md`;
memo `wiki/encode_roadmap_cloud_sizing.md`. **The 2026-05-12 compute cut no longer binds.** On a free
T4 the reference architecture's full 196,608 bp context fits at 1,024 channels / 134.63M params in
10.86 of 14.56 GiB (44 of 45 configs fit; the only OOM is fp32 at the largest shape, so half precision
is the *enabling* lever). Nothing was downloaded and nothing was trained, and **the memo deliberately
does not recommend pursuing the goal** — it prices what can be priced.

- [ ] **[OPEN — one browser lookup, and it is the whole remaining blocker] Read Kaggle's three storage
      limits and write them to `wiki/kaggle_storage_limits.md`.** That path *is* the expiry test of
      constraint `regulatory-training-tensor-vs-unverified-cloud-storage`, which reads
      **still-binding** until the file exists. Needed: maximum private dataset size, `/kaggle/working`
      space, and the session / weekly GPU caps. **Why a human:** every Kaggle-owned docs page is
      client-rendered and returned only its HTML title across 7 fetch attempts on 5 URLs, and no
      number was recalled from memory — a plausible-looking limit produces a fully self-consistent
      feasibility verdict that is entirely wrong. The other side is already computed (**301.7 GiB** at
      the reference's sourced 896 bins in float16; 517.1 at the 1,536 bins measured here; 603.3 at 896
      bins in float32; +6.2 GiB input sequence), so the verdict resolves the moment this lands.
- [ ] **[USER AUTHORITY] Is a 1,024-channel variant still "the goal"?** The input context matches the
      reference **exactly**; the width does not (1,024 measured against 1,536 sourced), and the
      reference's total parameter count is **unpublished**, so no sourced parameter comparison exists.
      A scope question, not a technical one. Related: the training-time ratio the plan asked for is
      **not computable** — the reference's wall-clock and step count are both unpublished (a scan over
      all 78,591 readable characters found zero duration-shaped expressions), so it is recorded
      `unsourced` with no number rather than approximated.
- [ ] **[USER AUTHORITY] Whether to add a third `intended_layer` to `rejection_gates.py`.** The gate
      screen **REFUSED** this candidate for want of a layer that fits
      (`wiki/encode_roadmap_gate_screen_2026-11-24.json`). **A REFUSED screen is not a rejection** —
      the gates never ran as a whole screen, so the label question is unresolved, not closed. Declaring
      `L4_forward_continuous` anyway would not merely mislabel it: only G6 takes the layer, but the
      declaration asserts `variation_is_constructed` and **five gates dispatch on that**, changing
      which gates run. Called directly, **G1/G2/G3/G7 pass and none trips**; of the 6
      `insufficient_data` gaps, **3 are UNDEFINED** (G9/G10 presuppose a variant-keyed rule — there is
      no causal-variant catalog; G4's surveillance domination has no chromatin analogue), **2 have a
      number that is the wrong quantity** (G5 wants fetchable assemblies, the census counted files;
      G8 wants effective lineages, it counted biosample ontology terms), and **only G6 is genuinely
      unmeasured and cheap** — it needs the distribution of signal VALUES, i.e. one bigWig read.
- [ ] **[USER AUTHORITY] Does `local-gpu-vram-blocks-dna-lm-finetune`'s `resolved=True` still stand?**
      Left untouched, because that field asserts a *user action*. Its `gpu-vram-gte 8` test returns
      `unknown` on this host, so it is now **measured** rather than argued that the test could never
      have fired for a cloud card. Its sibling `encode-roadmap-regulatory-goal-unsized-on-cloud` reads
      **EXPIRED** — `file-exists` fires on the memo *existing*, not on its verdict, so a pessimistic
      memo expires it exactly as a favourable one would. EXPIRED there means *it was measured*.
- [ ] **[OPEN — outside this repo, so a user call] `ConstraintRegister.register()` silently drops its
      write.** `~/.claude/skills/soraya/scripts/constraint_expiry.py`: `register()` (and `resolve()`,
      and `check()`) mutate `self._data` and return a value without calling `save()`, whose only call
      site in the module is the CLI's `--register` branch. Pairing the library API with a save — or
      making the mutators refuse without one — is the fix; it is a skill file, not project source.
      Until then **every write through that API needs a disk re-read into a fresh object plus
      `git numstat`**. Full account in `LESSONS_LEARNED.md` 2026-11-24 (b).
- [ ] **[OPEN] No bigWig → binned-tensor pipeline exists in this repo.** The substrate was *counted*,
      not acquired: 10,388 experiments / 60,055 bigWigs / 232–892 distinct biosample terms per assay
      (`scripts/encode_substrate_census.py`, read-only, not a console entry point). The census's
      per-file byte figures are themselves median-sampled estimates. Acquisition is a separate
      question from sizing, and neither is started.

## Regulatory scorer — two residuals deferred ON PURPOSE, plus one unrecorded red (2026-11-29)

Three defects in `scripts/regulatory_arm_score.py` were closed scorer-side (commits `074fac41`,
`2e00a10e`, `599926f9`; 13 → 21 tests; proof `wiki/regulatory_scorer_fix_nonvacuity_2026-11-29.json`;
lessons in `LESSONS_LEARNED.md` 2026-11-29). `wiki/regulatory_activity_acceptance_bar.json` is
byte-unchanged at sha256 `5ea5e8ed…a099a58c2`, which is the point: the first two residuals are
deferred *because* closing either would edit a pre-registered bar, and neither edit would be
outcome-neutral the way the 2026-11-28 amendment was.

- [ ] **[OPEN] Should a strongly negative observed statistic REFUSE rather than route to
      `NO_CONDITIONED_SIGNAL`?** It currently routes, which is the conservative choice: refusing
      needs a "how negative is too negative" threshold, the bar freezes none, and inventing one is
      the bar-shopping this arm exists to prevent. The compromise shipped is the non-verdict-bearing
      `diagnostics` list, which flags the inverted-metric bug signature and is PRINTED by the CLI
      rather than only serialized, while `score()` never reads it. **Revisit only if a real run
      produces one** — on the live bar every run still stops at `panel_complete`, so this is latent.
- [ ] **[OPEN] `INDETERMINATE_PANEL_INCOMPLETE` now covers three distinct situations** — member
      absent, member present-but-unscored, member present-but-inert. All three genuinely are "the
      panel is not complete" and the detail string distinguishes them, but a reader who sees only
      the verdict cannot. Splitting them means adding an outcome to a pre-registered bar, which is
      **not** outcome-neutral (a new outcome can admit a reading the bar did not permit), so it is
      deliberately not done. The sibling frame arm shows the cost of that drift the other way round:
      9 grader outcomes against its bar's 8, open under "Two further red tests" (2026-11-24).
- [ ] **[OPEN — a code edit, so flagged not taken] `tests/test_advertised_commands.py::test_every_flag_named_in_the_docs_is_declared_somewhere`
      is RED and is in none of the recorded failure sets.** Measured 2026-11-29: `README.md` names
      `--junit-xml` in backticks, the flag is declared nowhere in this repo, and the guard reads it
      as an advertised promise. **Cause is a documentation pass, not a code change** — commit
      `c7c2028c` ("documentation: six corrections") added the 4-chunk suite-measurement sentence,
      and that same sentence is quoted in this file at the "Two further red tests" section.
      **Remedy:** `--junit-xml` is *pytest's* flag, so it belongs in the `_FOREIGN_FLAGS` pytest
      block beside `--ignore` / `--collect-only` / `--tb`, which exists for exactly this case. Do
      **not** un-backtick it in README, which dodges the guard rather than answering it. Related and
      already open above: that same block still whitelists `--ignore` for prose deleted 2026-10-19.

## CDS dry-run harness + the two Arm-A blockers — residuals (2026-12-12)

Record: `wiki/glm_cds_dryrun_2026-12-12.json`. Harness: `scripts/kaggle/dryrun_kernel.py`.

- [x] **RESOLVED 2026-12-12 — the user delegated the call, both documents are amended, and the
      CONCLUSION SURVIVED while the premise was replaced.** `wiki/plans-index.md` and
      `plans/Conditioning_Matched_CDS_Frame_Capacity_Ladder_Plan/technical-plan.md:22` both rested on a
      "~9 h GPU cap" that `wiki/kaggle_session_limits_2026-11-15.json` records as UNRESOLVED. Both now
      withdraw the cap and rest the same verdict on facts that need no cap.
      **CORRECTION to this entry's own earlier wording, which said 8.87 h overshoots the 8.57 h
      longest-completed session "by 0.30 h": that compares TRAINING-ONLY time against a WHOLE session.**
      `sec_per_step` is measured inside `time_cell`, so the 532.4 min excludes corpus build, model load
      and the scoring grid — and scoring is the larger half: `glm-cds-capacity-v1`'s own log gives at
      most 11.8 min per cell (236.5 residual min completed a 20-cell grid), so a 30-cell grid is ≤355
      min and Arm B is **≤887 min ≈ 14.8 h**, with its training alone (532.4 min) already past the
      kernel's own `TIME_BUDGET_MIN = 430.0`. So the margin is ~6 h, not 0.30 h, and **"ARM B CANNOT BE
      ONE KAGGLE SESSION" stands on the project's own completed-session record alone** — the sizing
      artifact's honest limits already said *"Do NOT plan Arm B as one unattended 3-epoch session on
      this projection."* The chained design is REQUIRED, not merely prudent. The 8.87 h still rests on
      an ~11,000x extrapolation from 8 probe steps and is held loosely; the 9.5 h-ceiling probe named in
      the limits artifact would settle the DURATION but not the verdict, which the scoring half decides.
- [x] **RESOLVED 2026-12-12 — the inferred `CLAUDE.md` rule was KEPT, with its provenance stamped.**
      "NEVER PUSH A CDS KERNEL WITHOUT DRIVING IT LOCALLY FIRST" was written by the agent from the arc,
      not stated by the user. Kept because it is cheap (22-38 s) against the 30-70 min failures it
      prevents, and grounded in a measured four-submission sequence; the bullet now records that it is
      AGENT-INFERRED with the keep/veto delegated, so a future session reads it as revocable rather than
      as a user directive. +18 words, leaving 290 under the 34,000-word ceiling.
- [x] **RESOLVED 2026-12-12 — `CHANGELOG.md`'s dormancy is now NOTED rather than back-filled.** It had
      been silent since 2026-10-27 while five later dates went to `LESSONS_LEARNED.md`. An `[Unreleased]`
      note records that the gap is a change of VENUE, not a quiet period, and points at the files that
      hold the work. Entries were deliberately NOT reconstructed from memory — that would be the
      undated restatement this repo keeps correcting. Reviving per-theme entries stays an open call.
- [x] **RESOLVED 2026-12-12 by `605f5f0a` — the dry-run record contradicted itself about its own
      coverage, and the stale half was the narrower one.** `honest_limits[0]` read "the harness covers
      steps 0-5 ... does NOT cover step6_score or step7_verdict" while the same file recorded
      `covered_steps` as `0-7` with 30 of 30 cells scored at status `COMPLETE`. It was TRUE when
      written at `fca2e6e9` and was not revised when `5dcc3690` extended coverage to the scoring half.
      **The reusable part: a limit is a claim with a timestamp, and widening what something covers is
      exactly the edit that invalidates the limit recording what it does not.** The contradiction
      pointed in the SAFE direction — it under-claimed — which is why nothing broke and also why
      nothing caught it; under-claiming is as much a trust-surface falsehood as over-claiming, the
      same pattern this repo has on record for the `forward` cell and the `--help` over-claim. Found
      by reading the artifact against its own git history, not by any test: nothing checks a JSON
      artifact for internal consistency.
- [ ] **Four of the record's nine honest limits, carried forward because they gate the next push.** (a) The real
      falsifier invocation inside `run_arm` is still replaced by a canned result, so a green dry-run
      says the kernel runs end to end without dying on plumbing and says nothing about whether the
      falsifier scores correctly. (b) `peft` is not a declared dependency and is absent on this host, so
      the LoRA dispatch guard — which exists because a dispatcher failure killed a run in 2026-10 AFTER
      the model download — was NOT exercised. (c) The remote step-count branch has never EXECUTED
      locally: on Kaggle `STEP_CAP` binds at 6792 while locally `MAX_STEPS_DRYRUN` binds at 24 first;
      the ordering was read and the arithmetic checked, not run. (d) Tokenizer version skew is real and
      unresolved — local `transformers` 5.14.1 against 5.20.2 on the Kaggle run — so the measured
      train/inference token agreement bounds LOCAL agreement only.
- [ ] **The scoring-budget projection is an upper bound that one real run will replace.** Derived from
      the comparator's own log rather than measured: a scoring cell costs AT MOST 11.8 min, so a 30-cell
      grid is <= 355 min, and two training arms at ~41.0 min each give a worst case of ~437 min against
      a 430 min self-budget. It RECORDS rather than refuses, because refusing on a worst case would
      block work that very likely fits, and the seed-major grid order makes a real shortfall graceful.
      `step6_score` now records per-cell minutes, so the first real run ends the guessing.
- [ ] **Not backfilled:** the earlier CDS-ladder commits (2026-12-09 / 12-10, `1fcba461` through
      `8e02d055`) produced no `LESSONS_LEARNED.md` entry either. The 2026-12-12 entry covers only the
      dry-run harness and the two Arm-A blockers.

## Pre-existing known limitations (not bugs)

- **Live BV-BRC API integration**: `pilot.fetch_bvbrc_drug_counts` raises `NotImplementedError` when no `--ast-tsv` flag / env var / config entry is provided. Live REST endpoint resolution deferred until first real-data run. Workaround: download an AST TSV/CSV from BV-BRC.
- **`fetch_ncbi_assembly_quality`** in `pilot.py` stays scaffolded intentionally. Phase 2 ships a separate CSV adapter (`dna_decode/data/bvbrc_genome.py`) that bypasses it via `pipeline ingest --assembly-metadata-csv`. Live NCBI Datasets REST integration is Phase 3 work.
- **Annotation source variance**: `parse_gff3` collapses `ID=` / `Name=` / `gene=` into one `gene_id` column. Annotation-source-aware extraction (gene_symbol as separate column) is Phase 2 cleanup work.

- **[DONE 2026-10-26] The latent verdict-vocabulary defect in the never-run arm is CLOSED, pre-result.**
  `scripts/glm_tile_maxtx_gc_arm.py` declared `"WEAK": "gain > 0 but below the margin or the seed
  count"` and branched on `p["median"] > 0` alone, so positive noise and a reproducible gain were one
  verdict — the identical collapse its sibling FIRED on real data. Narrowed `WEAK` to require the
  already-frozen `min_seeds_winning` (**no new threshold**) and added
  `INDETERMINATE_GAIN_NOT_REPRODUCIBLE`. Fixed while **no `wiki/*maxtx_gc*` artifact exists**, which
  is the one moment the retro-fit objection cannot apply; the test file's own docstring already said
  so. 25 tests pass, the narrowing mutation-proven (reintroducing the defect fails exactly 3).
- **[DONE 2026-10-26] The size-lever DISAGREEMENT is recorded rather than resolved.**
  `wiki/mpra_substrate_census_2026-10-12.json` asserted "The size lever here has never been pulled"
  on both fragment rungs; the arm that pulled it resolved **2026-10-18, six days later**. Neither
  side is adoptable: the arm's 20k/150k figures have **no committed artifact** (the only per-run
  artifact is 30,000 rows and agrees with the census; the arm records 2 of 4 replication runs lost to
  a drive disconnect). Both rungs' `size_lever` now state the disagreement, a
  `corrections_2026_10_26` block names both sources, and `largest_n_measured` stays **30,000** (the
  largest N a committed artifact supports). `scripts/project_status.py` now WARNS in the substrate
  block — the surface CLAUDE.md tells every session to run — and the warning is data-driven so it
  **retires itself** when the census stops disputing. 2 tests, one of them that self-retirement.
- **[OPEN — USER AUTHORITY] Two of the three untried ceiling arms are blocked on DATA, not effort.**
  `wiki/ceiling_arm_wall_classification_2026-10-26.md`. `multiresolution-pyramid-4-decades` needs
  ~10,000 bp and the longest cached sequence is **499 bp** (~20x short; `decades` is sequence length
  — `log10(499/3)=2.22` and `log10(150/3)=1.70` both reproduce the census and the sibling arm's name
  exactly). `substrate-change-constructed-eukaryotic-or-human-panel` needs a panel that is not on any
  attached drive — the whole MPRA cache is **one accession, GSE144621, E. coli**. Killing or
  re-scoping either changes what `blocking()` reports, and R6 permits a kill only on the arm's own
  executed evidence, which a substrate fact is not. **The user's call.**
  **ANALYSED 2026-10-27 at the user's request — `wiki/ceiling_arm_decision_2026-10-27.md`. The two
  arms turn out NOT to be one wall, and one of them is not blocked at all.**
  (1) **4-decades is blocked by ASSAY PHYSICS, so no download and no server fixes it.** 10,000 bp of
  sequence carrying an expression label is not something any cached-or-fetchable MPRA holds: published
  reporter libraries run to a few hundred bp (a CapSTARR-seq comparison medians ~464 bp) because
  pooled elements are synthesized or sheared short. A 10 kb reporter is a one-locus experiment, not a
  trainable panel. **Recommended: RE-SCOPE to 2.22 decades on the fragment rung** — `log10(499/3)`,
  +0.52 decades over the measured sibling's 1.70, every branch still a real biological scale, using
  321,123 rows already on local disk. `dna_decode/glm/encoder.py` (PYRAMID_WIDTHS) and
  `dna_decode/glm/genomewide.py::load_fragments` both already exist, so this is code-closable. It also
  merges with the 90.7%-unused size-lever question into ONE run. Open design point: fragments are
  VARIABLE length (48-499, 359 distinct), and `load_fragments`' own docstring warns that k-mer
  features are the length-invariant honest default — a fixed-window pyramid needs a declared
  pad/crop rule, which belongs in the pre-registration.
  (2) **The eukaryotic panel is NOT data-blocked — the data is public and free.** Agarwal et al.
  *Nature* 2025 lentiMPRA measured **>680,000 sequences** across HepG2 / K562 / WTC11 (~60,000 in all
  three), deposited on Zenodo; MPRAbase aggregates 130 MPRA experiments / ~17.7M elements / 4
  organisms. So this is a DOWNLOAD plus a run, not an acquisition decision — and it is the arm that
  tests the north star's step 4. It does NOT help (1): lentiMPRA elements are ~200-230 bp.
  **Still the user's call** — both items change what `blocking()` reports, and (2) spends disk and
  wall-clock. Nothing was killed, re-scoped or downloaded.
  **EXECUTED 2026-10-27 on the user's "ok lets do it": (1) is DONE — the 4-decade arm is RETIRED and
  its reachable successor is DECLARED.** The knot was mechanical: `arms_ledger` has no re-scope op
  (only `declare_arm` / `measure_arm` / `kill_arm`), and R6 permits a kill only on the arm's OWN
  executed evidence, which a substrate fact is not. Resolved by MAKING the wall executed evidence:
  `scripts/pyramid_span_feasibility_probe.py` loads every rung through its canonical loader and
  measures the maximum HONEST span (finest branch IMPORTED from `PYRAMID_WIDTHS[0]`, so a 1 bp floor
  cannot be smuggled in to make an arm look reachable). Measured: fragments_LB/M9 max 499 bp =
  2.2210 decades, peak_tiles 150 bp = 1.6990, against 30,000 bp required — **60.1x short, not the
  20x I first said** (20x uses the 1 bp-floor figure the encoder explicitly rejects).
  `wiki/pyramid_span_feasibility_2026-10-27.json`, verdict `INFEASIBLE_SUBSTRATE_GATED`. The kill
  carries R7 scope + revival + an explicit NON-REFUTATION clause, because `killed` is the only status
  the enum offers for "cannot be instantiated" and a later reader must not read it as tested-and-
  failed. Successor `pyramid-4scale-2.22decades-499bp-fragments` declared, cost `medium`, and it is
  **the first planned arm here to carry a `rationale`** — which partly closes the "planned arms carry
  no reason" item below. Ledger: 12 arms, 8 measured / 3 planned / 1 killed; all 8 measured metrics
  byte-identical. Three rails re-pinned again and two guards ADDED (the non-refutation clause and the
  successor's rationale are now pinned).
  **(2) IS NOW DONE — fetched on the user's "lets start by fetching the human lentiMPRA panel"
  (2026-10-27).** `wiki/lentimpra_acquisition_2026-10-27.md`; fetcher `scripts/fetch_lentimpra.py`;
  loader `dna_decode/glm/lentimpra.py` (22 tests). Zenodo 10558183, CC-BY-4.0, four tables 74 MB
  **all MD5-verified**, on `D:/dna_decode_cache/mpra_human/`. **159,795 usable (sequence, activity,
  fold) pairs** over HepG2 + K562, uniform 230 bp (15 + **200 nt element** + 15), with the authors'
  **published 10-fold assignment** so the split is leakage-safe by publication. Gates: **CLEARS**.
  **Three things a later session needs:** (a) the abstract's ">680,000 sequences" is NOT reproducible
  from these tables — **quote 159,795**, ~4.3x smaller than first reported here; (b) **WTC11 joins at
  0.0000** (Ensembl-gene-id keys vs element names; S7 rescues 699 of 23,064) so its 23,064 measured
  elements are unrecovered — OPEN; (c) Table S6 publishes per-fold incumbents on these exact folds
  (MPRALegNet 0.8333 / 0.8665) but **never states the metric**, so nothing may be compared against it
  until that is resolved. The arm stays `planned`: acquiring a substrate is not running an arm.
- **[OPEN — NEEDS A KAGGLE PUSH] The encoder arm has a ready Kaggle kernel; the drive is no longer
  the blocker.** `scripts/kaggle/fragment_pyramid_kernel.py` clones this repo at a pinned SHA,
  downloads GSE144621 itself (public), asserts the `321123 / 48 / 499` substrate shape, then runs
  SMOKE -> full with a >8 h projection gate. **It needs nothing from D: and nothing from server1.**
  Two routes, both the user's: place `kaggle.json` and
  `uv run python scripts/kaggle_push_poll.py push scripts/kaggle/fragment_pyramid_kernel.py fragment-pyramid --gpu`
  (note: the `kaggle` module is NOT installed here and there is NO credential on this machine —
  `~/.kaggle` is present but EMPTY under all four user profiles, and the transcript record shows no
  evidence this host ever authenticated, contrary to that script's docstring), **or — the route the
  record shows was actually used — paste the kernel into a new Kaggle notebook with Accelerator
  GPU T4 x1 and Internet ON, which needs no credential at all.** Bump `PINNED_SHA` to the newest commit first if the arm
  has moved.
- **[OPEN — BLOCKED ON D: for a LOCAL run only] The fragment-pyramid encoder half is BUILT but has
  never completed a scored run.** `scripts/glm_fragment_pyramid_arm.py --with-encoder` +
  `dna_decode/glm/masked_pyramid.py` (30 tests, all synthetic so they pass without D:). The arm's
  own validity control caught TWO defects in itself (an inner-val label leak, then an invalid
  single-seed bar against a null whose sd is 0.1016) and both are fixed; the CORRECTED multi-seed
  null has not run end-to-end because **D: detached mid-session** and `external_root.probe()` now
  returns `[]`. Re-fetchable: the loader downloads GSE144621 itself. **Do NOT quote the N=4,000
  smoke's +0.1109 delta** — the null's sd at that N is 0.1016, so it is no result at all. Measured
  cost on this CPU is ~3 min per real fit at N=4,000, which extrapolates to **tens of hours** for
  321k x 10 seeds; a GPU is the right home. Dispatched to server1 (smoke first, then full).
- **[OPEN] Recover WTC11's 23,064 measured elements.** Their sequences are not in Zenodo 10558183
  under the Ensembl-gene-id key its activity table uses. Would add 14% to the labelled set, and
  WTC11 is the one cell where MPRALegNet LOSES to Enformer (0.7946 vs 0.8335) — so it is the most
  interesting cell, not a rounding error. Likely in GEO or a table outside this deposit.
- **[DONE 2026-10-27] The suite baseline is 12, not 14, and CLAUDE.md's reason for 2 of them was
  wrong.** Installing `openpyxl` (free, venv-only, `uv.lock` byte-identical) closed
  `test_essentiality_ladder_w0_probe` and `test_essentiality_label_sources`, because those two tests
  exercise the xlsx PARSER against synthetic row shapes rather than the absent workbook. CLAUDE.md
  line 411 says all 14 are "absent DATA, NONE a code defect" and that openpyxl would close nothing;
  both are refuted for those 2. **CLAUDE.md cannot carry the correction** (one word of headroom,
  additions are USER AUTHORITY), so it lives in `CHANGELOG.md` + `LESSONS_LEARNED.md` 2026-10-27 (d).
  **Quote 12 as the baseline**: cyp4f2 7 / essentiality-report-card-ladder 3 / pneumo 1 / README 1.
- **[OPEN] Resolve the published benchmark's METRIC.** Table S6's `Benchmarking results` gives five
  methods x 10 folds x 3 cells and no metric name. Pearson vs Spearman changes whether our numbers
  are comparable at all; `published_incumbents()` returns `UNSPECIFIED_IN_SOURCE` and a test pins
  that so the gap cannot be quietly closed by a guess. One read of the paper's methods settles it.
- **[DONE 2026-11-01] `promoteratlas-base-embeddings-frozen-150bp-padded-to-200` RAN and is now the
  `best` measured arm on the ceiling criterion.** Status `measured`, metric **0.5076** — verify from
  `soraya_runs/arms-ledger.json` rather than this line. The weights-fetch gap closed via an
  MIT-licensed clone; the arm became the incumbent every later arm is measured against. **Read 0.5076
  with its scale attached: it is 54% of the 0.941 replicate-derived ceiling, so becoming the leader
  here is not the same as approaching what is achievable.** The prior recorded above — that a frozen
  embedding arm on this rung has a history of losing to promcalc — was NOT borne out on this rung:
  0.5076 beats the promcalc decomposition arm's 0.3925 and the biophysical arm's 0.3968.
- **[OPEN] The three `planned` arms carry no reason, and the ledger has no field for one.**
  `evidence` is reserved for EXECUTED evidence (pinned for EVERY planned arm since 2026-10-27 by
  `tests/test_arms_ledger_stack_arm.py::test_every_PLANNED_arm_still_has_an_empty_evidence_string`;
  it used to be one assertion on one arm). **[PARTLY RESOLVED 2026-11-02] The `rationale` half is
  answered in practice, not in schema: all three CURRENT `planned` arms carry a populated
  `rationale` key** — verify with `soraya_runs/arms-ledger.json` rather than this line — written at
  declaration time by `scripts/declare_successor_arms.py` via a direct dict write, because
  `arms_ledger.measure_arm` ends in `Arm(**base)` with no field filter and raises `TypeError` on an
  off-schema key *after* mutating the dict. So `blocked:untried-arm` can now say why for these three,
  while `declare_arm` still has no `rationale` parameter and the next declaration could omit it
  silently. **Still open: whether `declare_arm` should take a blocker/`rationale` argument, and
  whether a test should require one** — that remains a schema question and a user call.

## Regulatory arm - contract review findings (2026-11-29 pm)

Full reasoning `wiki/regulatory_arm_contract_review_2026-11-29.md`; evidence re-runnable via
`scripts/regulatory_bar_satisfiability_probe.py` and `scripts/regulatory_scorer_airtightness_probe.py`.
Nothing below was implemented in that pass - it reviewed and recorded.

- [ ] **[USER AUTHORITY] The frozen bar is UNSATISFIABLE as written, and its pins are intact.** Two
      of its five required panel members can never carry a conditioned figure:
      `tissue_label_shuffled` (the metric takes no tissue argument) and `mean_profile` (constant
      within every locus BY CONSTRUCTION - no substrate fixes it). `panel_complete` is the first
      check, so **NEITHER signal outcome (`REGULATORY_SIGNAL`, `NO_CONDITIONED_SIGNAL`) is
      reachable** and the bar cannot answer its own question. (Corrected 2026-11-29 pm: **two** of
      the four outcomes are reachable, both INDETERMINATE — `INDETERMINATE_GROUP_FLOOR` arrives via
      `score()`'s status short-circuit, which returns before `check_order` is walked.) Against
      the bar's own frozen forecast of `p_indeterminate: 0.1`. Three options are costed in the memo;
      the remedy that already exists in-repo is the GLM definability memo's - the panel is
      regime-scoped, not weakened, and the undefinable members are replaced IN KIND. **Editing
      `panel_order` is a decision-bearing-key change to a pre-registered bar, so it is the user's
      call, not an implementation choice.**
- [ ] **[OPEN, scorer-side] `_check_group_floor` ignores the bar.** It validates nothing against
      `primary_measurement.minimum_rows_per_locus` while the sibling null check DOES validate
      `permutation_null_draws`. Measured: `regulatory_association(..., min_n=2)` returns
      `SCORED, min_n=2` and `group_floor` PASSES printing "every locus meets the 2-row floor".
      Also fails open - `int(result.get("n_loci_below_min") or 0)` reads an absent or null field as
      zero. Remedy: refuse (3) on floor disagreement, refuse (4) on an absent count. Outcome-neutral
      (it can only withhold a claim).
- [ ] **[OPEN, scorer-side] The bar's `check_order` is trusted to be complete and correctly
      ordered.** Measured on the LIVE config: `check_order` minus `panel_complete` returns
      `REGULATORY_SIGNAL`; `primary_decision` moved first returns it after one check. **This family
      defeats the live blocker**, because `_check_primary_decision` consults `_member_value` and
      never consults reachability. Remedy: a `_CHECKS` dict replacing the `if/elif` dispatch, so one
      definition refuses an unimplemented check, an omitted check, and `primary_decision` not
      terminal - no hand-listed second copy of the names.
- [ ] **[OPEN, scorer-side] No input contract on the `result`/`panel` record** - 4 measured wrong
      verdicts. **SUPERSEDES the earlier deferral reasoning**: those paths were left open because
      "pinning current behaviour would freeze a defect as a contract", and the available fix is a
      REFUSAL, which is neither a pin nor a change to the arithmetic. Remedy: one
      `_require_real_number` predicate rejecting `bool` (before the `int` check), `str` and
      non-finite, applied to `within_locus` AND inside `_member_value`.
- [ ] **[OPEN, scorer-side] The refusal exit-code contract is incomplete.** A `permutation_null`
      that is a string or dict raises a raw `ValueError`/`TypeError`; `main()` catches only
      `ScoreRefused`, so the CLI exits 1 with a traceback rather than the declared 3 or 4. A scalar
      refuses but MISATTRIBUTES ("carries 1 draws" rather than "not a sequence") - the same
      misattribution class fixed for NaN on 2026-11-29, in the adjacent branch.
- [x] **[SETTLED 2026-11-29, mine] A minimum-locus-COUNT check is a DIAGNOSTIC, not a refusal** (the
      bar names no outcome for a single-locus run, so refusing would invent a fifth outcome for a
      pre-registered bar), and **a substituted `--bar` gets STAMPED (`bar_is_canonical`), not
      refused** (refusing breaks legitimate testing, and the structural guard above is the stronger
      protection because it constrains whatever bar is loaded). Neither is implemented yet.
- [ ] **[TRIPWIRE, not a gap today] The arm has no `cell_registry` contract and no route** - correct,
      because it is an evaluation surface and not a decoder, so the repo's routability and
      evidence-contract guards rightly do not fire. The day it becomes CLI-routable it needs both a
      contract and a regime declaration; that is exactly how HCMV shipped five routable drugs with
      zero contracts.

## Panel member DIRECTION — shipped as a disclosure; two decisions it cannot take (2026-12-05)

Record `wiki/panel_direction_2026-12-05.md`; mechanism `wiki/regulatory_control_direction_2026-12-05.md`;
the measured verdict is stamped in `wiki/regulatory_control_direction_2026-12-05.json` under
`direction_verdict`. Shipped: `dna_decode/eval/panel_direction.py` (panel-neutral, pure, imports from no
panel — an AST test asserts that) + direction declarations on both live panels
(`dna_decode/eval/regulatory_baselines.py::MEMBER_DIRECTIONS`,
`scripts/glm_baseline_panel_ce.py::PANEL_DIRECTIONS`) + a disclosure rendered by
`scripts/regulatory_scorer_airtightness_probe.py`. Tests live in `tests/test_panel_direction.py` (new) plus
additions to `tests/test_regulatory_bar_contract.py`, `tests/test_glm_baseline_panel_ce.py` and
`tests/test_regulatory_control_direction.py` — **36 new test functions as of the plan's own eight commits
(ending `07635660`), and that figure is already superseded**: the post-execution test pass is still growing
these files, so collect them rather than trusting a written count. **It changes no verdict anywhere** —
augment-only proved by diff (31 fields added to the airtightness report, all under the new key; the sibling
satisfiability probe untouched), not by a test asserting the verdicts are unchanged, which was written first
and deleted as vacuous.

- [ ] **[USER AUTHORITY] Should the direction verdict become a fifth GATE, or stay a disclosure?**
      **ANSWERED 2026-12-06 — NO, and a TRIPWIRE shipped instead: `wiki/regulatory_panel_threshold_kind_2026-12-06.md`.** The panel's only randomized member was retired from `panel_order` the same day, so a gate could never fire; the tripwire is red the moment one returns, which re-opens this deliberately. Text below kept as written. **NOW RIPE (2026-12-06), and the objection I raised against it has been measured away.** The
      blocker was that a gate inherits its classifier's false-positive window, and that window was
      unmeasured; on the pre-fix rule it was **420 of 653 decisive verdicts (64%) unearned**, and
      after the fix it is **0 of 233** on the same grid
      (`scripts/panel_direction_decisiveness_sweep.py`, `wiki/panel_direction_decisiveness_sweep_2026-12-06.json`).
      **Drafted recommendation for ratification:** gate it, but not on this evidence alone — the
      sweep removes the CORRECTNESS objection, not the question of whether the verdict is the right
      INSTRUMENT. Two caveats a gate author should see first: the nearness threshold is a CLIFF
      (cells within 0.05 sd of it can flip, and a gate applies to members nobody has examined), and
      **125 of the 233 decisive cells sit >10x the conditioning cost from their nearer reference** —
      the sd arm working as designed, but decisive does not mean close. Cheapest trigger to re-ask:
      when a SECOND randomized member exists anywhere in the repo. Full argument in
      `wiki/panel_direction_hardening_2026-12-06.md`. Original framing follows. It ships
      as a disclosure, and the reason is not caution: the regulatory bar's `check_order` is frozen at four
      checks and its `frozen_before` field reads *"any human regulatory-activity model score"*, so inserting
      a fifth gating check AMENDS a pre-registration. If it became a gate the inverted member's own cell
      would fail — which is the point — but it would also change what a frozen bar promises. **The
      precedent for how such a change is made is the 2026-12-01 amendment** (`amendment_record` in the bar;
      `wiki/regulatory_bar_amendment_2026-12-01.md`), authored and ratified on delegated user authority and
      explicitly NOT outcome-neutral — not the 2026-11-29 pm `panel_order` item, which that amendment and
      the 2026-12-02 tissue retirement have since settled (live `panel_order` is `gc_content` / `kmer_ridge`
      / `locus_label_shuffled`).
- [x] **[RESOLVED 2026-12-06 — ANNOTATED, NOT REWRITTEN] The comment at
      `scripts/regulatory_arm_first_score.py:313-317`.** Both false clauses are LEFT EXACTLY AS
      WRITTEN, because they state the intent of a frozen acceptance bar; what was added is a POINTER
      to the measurement, so a reader arriving at that line stops inheriting the claim. The edit is
      **provably comment-only**: `ast.dump` byte-identical before and after, zero non-comment lines
      changed. This closes the discoverability half; whether to amend the wording itself remains
      part of the gate decision above. Original framing follows. It states two things
      that do not hold, and was deliberately left alone.** It says the member is scored against *"the best
      real predictor"* so that *"beats its own null"* is *"a like-for-like comparison"*. It hardcodes
      `kmer_pred` rather than tracking the best predictor, and the comparison is not like-for-like — it
      puts a CONDITIONED figure against a POOLED one. Not fixed because it states the INTENT of a frozen
      acceptance bar, and rewriting a frozen surface's stated intent is not a cleanup. Options: leave it
      (the measured record now contradicts it in writing), or amend it as part of whatever the decision
      above produces. **A maintainer who acted on the comment and made the member follow a new primary
      would convert a satisfiable threshold into an impossible one.**
- [ ] **[OPEN, not a defect] The measurable arm is ONE member repo-wide.** Only `locus_label_shuffled` is
      seeded; every other member of both panels is a deterministic fit whose direction is a DECLARATION
      about its definition, not a measurement, and the classifier says so explicitly
      (`NOT_RANDOMIZED_DECLARATION_ONLY`) rather than reporting a concentration verdict it has no draws
      for. One substrate, one cell type, one grouping — the mechanism argument is general, the numbers
      are not.
- [ ] **[OPEN] The GLM panel is annotated but unmeasurable today.** Its `shuffled_null` records a variant
      that was not run because it needs torch; THAT variant would be randomized, and the declaration is in
      place for when it runs. (The plan that scheduled this work declared the shipped `shuffled_null`
      randomized by inferring from its name — `fit_composition` counts bases and normalizes. Corrected in
      `LESSONS_LEARNED.md` 2026-12-05.)
- [x] **[DONE 2026-12-06] `wiki/panel_direction_2026-12-05.md` listed one refusal condition twice.**
      The duplicated clause is deleted, leaving the two the function's own docstring names correctly.
      Original framing follows. Its
      "It refuses rather than guesses" sentence reads *"a declaration saying the member is not randomized,
      or a declaration saying the member is not randomized"*. The shipped verdict set is five — `ORIENTED`,
      `INVERTED_CONCENTRATES_ON_FORBIDDEN`, `AMBIGUOUS_BETWEEN_REFERENCES`, `INDETERMINATE_TOO_FEW_DRAWS`,
      `NOT_RANDOMIZED_DECLARATION_ONLY` — but only **two** of those ship no statistic, and they are the two
      early returns in `classify_member_direction`: too few draws, and a not-randomized declaration.
      `AMBIGUOUS_BETWEEN_REFERENCES` falls through and carries the full statistics, and
      `verdict_is_a_problem` lists it as a FINDING, not a refusal. **So the remedy is to DELETE the
      duplicated clause**, leaving the two the function's own docstring already names correctly — not to
      add a third. Left for the memo's author; the CODE is correct and tested.

## Ceiling-namespace collision — fourth reader CLOSED, three still silent on the live ledger (2026-12-14)

`10d29da5` anchored the ceiling-criterion resolver in three scripts, taking the arms-ledger test
surface from 79 failures to 8; a post-epilogue pass anchored the FOURTH reader and took it to **ZERO**
(512 passed / 8 skipped / exit 0 over the 20 files). Of the 79, **75 are assertions now passing and 4
are guards legitimately RETIRED as skips** — their subject, a `planned` arm, is gone — so "79 fixed"
would overstate by 4. Full record:
`wiki/arms_ledger_namespace_fix_2026-12-14.json`; the eukaryotic-arm half is written up in
`project_state/trait-to-edit/big-idea.md`.

- [ ] **The fallback added on 2026-12-14 has a named failure mode: it binds SILENTLY to the wrong
      criterion if the promoter key is ever renamed.** All four anchored resolvers fall back to "exactly
      one bare `ceiling:` criterion" when the promoter anchor matches nothing. That is correct today and
      is what makes the synthetic fixtures work. But if the promoter criterion's text is reworded so the
      anchor stops matching, the fallback finds exactly one remaining `ceiling:` key -- the GENERator
      capacity question -- and every promoter freeze script would then resolve, without raising, against
      a criterion about a different question. The loud failure the anchor replaced becomes a quiet wrong
      answer. Options: have the fallback refuse when the single bare match does NOT look like the
      promoter criterion, or assert the anchor resolves at import time. Surfaced by review of the fix
      itself, not by a test.

- [x] **RESOLVED 2026-12-14 (same day). The 8 were the SAME defect at a fourth reader, not unrelated debt.**
      `tests/test_positional_arm_record.py::_crit` now resolves through the promoter anchor with the
      same bare-prefix fallback as the three scripts; that file and its siblings run **78 passed / 0
      failed**. Kept below because the diagnosis is the reusable part, and because it corrects a claim
      this project published twice — that the residuals were "pre-existing".
- [x] Original entry, retained verbatim:
      `tests/test_positional_arm_record.py:38` carries its own bare `ceiling:` resolver and asserts
      `len(crits) == 1`; all 8 tracebacks name line 39, and the file was **16 passed / 0 failed** in
      `wiki/suite_baseline_2026-12-02.txt` (untracked, local-only; mtime 2026-12-02 23:28), five days
      before the second criterion was declared.
      Measured 2026-12-14: `8 failed, 8 passed in 1.19s`. **They are NOT absent-data failures** and
      should not be counted with the suite's known absent-data set.
      **No fix is prescribed here.** The assert is a rail whose premise — one ceiling criterion —
      ended on 2026-12-07, and the repo's standing rule is that a red rail is a question for the
      user, not a line to edit green. The options are to anchor it like the three scripts, to point
      it at a shared resolver, or to decide the rail should now pin something else.
- [ ] **Three more readers of the LIVE ledger are green by insertion order alone.**
      `tests/test_journal_and_memo_state.py:36` and `tests/test_scoring_frame_artifact.py:156` and
      `:165` take the FIRST `ceiling:` match via `next(...)` over `soraya_runs/arms-ledger.json`,
      with no assertion. They read the intended criterion only because it is first in that file;
      reordering it silently re-points all three — and `:156` would then assert its sixteen-arm count
      against the wrong criterion. Inferred from key order, **not mutation-tested**; a cheap next step
      is to reorder a copy of the ledger and watch them stay green on the wrong arms dict.
      Two sibling helpers, `tests/test_freeze_finetune_arm_bar.py:70` and
      `tests/test_freeze_positional_arm_bar.py:221`, use the same first-match form but run on
      single-key synthetic fixtures, where it is unambiguous — listed so they are not re-flagged.
- [ ] **`scripts/positional_arm_memo.py` can still go silent, and it is the only one of the three
      fixed sites without the bare-prefix fallback.** Its anchored filter feeds `if len(crits) == 1:`
      with no `else`; only an exception prints a note. A ledger whose sole ceiling key is generic —
      the shape of every synthetic fixture in this repo, and the exact case the other two sites added
      a fallback for — yields zero matches, and the memo renders without its DECISIONS verdict having
      printed nothing. Make the zero-match case loud, or give it the same fallback.
- [ ] **The anchor string is a literal in nine files** (`scripts/declare_successor_arms.py`,
      `freeze_eukaryotic_arm_bar.py`, `freeze_positional_arm_bar.py`, `positional_arm_memo.py`,
      `verify_tile_arm_claims.py` and four `tests/test_*`). A single shared resolver would close the
      three items above at once; until then each new reader is a fresh chance to type the bare
      prefix.
- [ ] **Moving the eukaryotic/human arm onto its own lentiMPRA ceiling criterion is now SCOPED work,
      not blocked work.** Built on 2026-12-14, measured at **+30 failures** from roughly thirty
      guards that pin the arm under the bacterial criterion by name
      (`test_the_eukaryotic_arm_is_still_present`, `test_the_human_arms_metric_is_not_read_as_best`,
      others), and reverted. Those guards are located, not wrong. The namespace collision was the
      blocker and is gone; re-pointing the guards needs its own plan. The structural defect stands —
      a human lentiMPRA arm sits under a criterion whose text reads *"bacterial promoter activity"*
      and `best` is a `max()` over arm metrics — but **do not quote `big-idea.md`'s 0.5237-exceeds-
      0.5076 framing**: read live, the ledger gives that arm **0.4853** (as `README.md` does) against
      a bacterial max of **0.6405** (`finetuned-promoteratlas-encoder-150bp`), so the exceedance is
      not currently realised. Re-derive from `soraya_runs/arms-ledger.json` before restating it.
