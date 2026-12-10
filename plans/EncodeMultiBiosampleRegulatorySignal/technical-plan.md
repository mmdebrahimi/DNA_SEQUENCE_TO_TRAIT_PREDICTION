# ENCODE Multi-Biosample Regulatory Signal — Technical Plan

> Run a metadata-only screen to identify whether ENCODE has a plausible, consistent-assembly set of biosamples for measuring the same genomic loci across multiple tissues—without downloading bigWigs or training a model.

## Problem Statement

The HepG2/K562 lentiMPRA probe found 7,321 shared elements but only two observations per element, so none met the existing 30-row locus floor. `NEXT.md` redirects the within-locus arm toward a true multi-biosample assay.

ENCODE is a candidate, not a confirmed solution. Its existing census counts experiments, files, and tissue terms, but does not establish how many usable biosamples share a consistent assay, target, and assembly. The prior gate screen returned `REFUSED`; it did not reject ENCODE or establish that the labels are usable.

This plan produces a **metadata shortlist only**. It will not claim that signal values overlap adequately, change the frozen acceptance bar, add a rejection-gate layer, download signal tracks, or train a model.

## Codebase Context

- `scripts/encode_substrate_census.py` — existing ENCODE REST client and census; its `limit=0` route and assay list are useful starting points, but the census does not inspect individual records.
- `tests/test_encode_substrate_census.py` — offline tests for its API-response and census helpers.
- `wiki/encode_substrate_census_2026-11-24.json` — records aggregate counts for four assay families; it explicitly does not establish substrate sufficiency.
- `wiki/encode_roadmap_gate_screen_2026-11-24.json` — whole-candidate gate result is `REFUSED`, not a pass or rejection.
- `dna_decode/eval/regulatory_metric.py` and `wiki/regulatory_activity_acceptance_bar.json` — current metric and frozen 30-row floor. This screen may report candidate counts relative to that floor, but must not revise it.
- Official ENCODE REST API documentation confirms programmatic JSON access and a limit of 10 GET requests per second. The existing census artifact records a successful live `limit=0` query.

### Reusable-Code Survey

- `scripts/encode_substrate_census.py` — reuse its endpoint, JSON conventions, and fail-closed handling; extend neither its aggregate claims nor its result in place.
- `tests/test_encode_substrate_census.py` — reuse the offline-fixture testing pattern.
- `dna_decode/eval/regulatory_metric.py` — use its 30-row floor as a **necessary metadata prefilter only**, not as proof of biological independence or adequate signal coverage.

## Pre-Change Baseline

- The local inventory reports 73 datasets; it lists `mpra_human` and `mpra_gse108535`, but no ENCODE bigWig collection. This is an inventory finding, not a claim that ENCODE lacks suitable public data.
- The ENCODE census covers 10,388 experiments and 60,055 bigWig files across four assay families, but those totals are not filtered into a same-assay, same-assembly, multi-biosample cohort.
- No ENCODE signal values have been read for this candidate; common-locus value coverage remains unmeasured.
- The lentiMPRA probe’s `WITHIN_LOCUS_SUBSTRATE_UNAVAILABLE` result applies to its two-cell subset, not to ENCODE or all multi-tissue assays.

## Verification Signal

The run emits an auditable shortlist grouped by assay—and by target for histone ChIP—with record-level accessions, assembly, biosample, donor, replicate, source, file size, release status, biosample classification, and organ-slim metadata. Any candidate meeting the **necessary metadata prefilter** (at least 30 distinct biosample accessions and at least two biosample ontology terms on one assay/target and one assembly) is labeled `METADATA_CANDIDATE`, not “substrate available.” Ontology terms can represent cell lines or cell types rather than distinct anatomical tissues, so this is not itself a multi-tissue finding. Otherwise it reports `NO_METADATA_CANDIDATE` or `INCOMPLETE_METADATA`, with the reason. Actual shared-bin signal coverage remains explicitly unmeasured.

## Implementation Steps

### Step 1: Add a fail-closed ENCODE metadata cohort probe
Files: new `scripts/encode_regulatory_cohort_probe.py`, new `tests/test_encode_regulatory_cohort_probe.py`; reuse `scripts/encode_substrate_census.py` without modifying its existing artifact
Depends on: none

**What changes:**
- Query record-level metadata for released human GRCh38 bigWigs in DNase-seq, ATAC-seq, and histone ChIP-seq; keep histone targets separate. Record RNA-seq only as a separately labeled contextual category, not as interchangeable regulatory-region activity.
- Group records by assay/target, assembly, and distinct biosample accession. Keep biological replicates, technical replicates, donors, biosample ontology terms, classifications, and organ slims as separate metadata; never equate a biosample term with an independent sample or anatomical tissue.
- Report exact metadata-backed file sizes and missing-field counts. Do not multiply sampled sizes or cite the aggregate census volume as this cohort’s size.
- Fetch metadata only. Respect ENCODE’s documented request limit. Validate response fields and pagination; refuse to issue a shortlist if the API response is incomplete or its schema does not match expectations.
- Write a dated JSON artifact containing query parameters, retrieval time, record totals, filters, grouped counts, candidate status, and explicit limits.
- Do not change the acceptance bar, `rejection_gates.py`, frozen decoder files, or model code.

**Test strategy:**
- Offline fixtures cover mixed assemblies, unreleased files, multiple technical/biological replicates, repeated donors, missing required metadata, and API pagination.
- Assert candidate counts use distinct biosample accessions—not files, experiments, tissue names, or replicate rows.
- Assert fewer than 30 distinct biosamples cannot satisfy the metadata prefilter; a qualifying cohort is still labeled only `METADATA_CANDIDATE`, and missing ontology classification cannot be presented as complete metadata.
- Assert malformed or incomplete responses refuse rather than produce a success-shaped empty result.

### Step 2: Run the metadata-only screen and review the artifact
Files: dated `wiki/encode_regulatory_cohort_probe_<date>.json`
Depends on: Step 1

**What changes:**
- Run the probe against the live ENCODE API and inspect the resulting shortlist.
- Do not fetch bigWigs. If a candidate emerges, record that a separate, bounded signal-value capability probe is required before declaring the substrate usable.
- If no candidate emerges, record the specific metadata bottleneck; do not conclude that ENCODE as a whole is unsuitable from the metadata filter alone.

**Test strategy:**
- Run the focused tests, then the live probe with an explicit output path.
- Reconcile API-reported totals with records collected across pages; assert no duplicate file accessions and report any exclusions.
- Verify the artifact distinguishes metadata eligibility from measured signal coverage and makes no endogenous-function claim.

## Execution Preview

Wave 0: Step 1.  
Wave 1: Step 2, after the offline tests pass.  
Critical path: Step 1 → Step 2.  
Max parallelism: 1.

## Risk Flags

- **Severity: medium** — ENCODE metadata fields and pagination may differ across object types or change. Validate live response shape and refuse on missing required fields.
- **Severity: medium** — 30 biosamples is only a necessary count relative to the existing metric floor; it does not establish independent donors or adequate measured coverage. Report those separately.
- **Severity: low** — aggregate file counts can exaggerate usable data. This probe filters record-level metadata and reports the actual selected file sizes.

## Open Questions

None for this metadata-only screen. Any signal-file read or download is outside this plan and must respect the project’s storage constraint.

## Verification

- `uv run pytest tests/test_encode_regulatory_cohort_probe.py tests/test_encode_substrate_census.py -q` exits 0.
- The live run writes a complete dated JSON artifact or explicitly refuses; it never silently reports zero candidates after an API/schema failure.
- No bigWig payloads are downloaded, no model is trained, and the frozen acceptance bar and rejection-gate implementation remain unchanged.
