# DNA_SEQUENCE_TO_TRAIT_PREDICTION

<!-- amr engine spans bacteria + M. tuberculosis + fungi + viruses (HIV / SARS-CoV-2 / influenza / HCMV herpesvirus), routed by --drug; each cell carries its own honesty tier. -->
**`dna-decode` — a deterministic, interpretable genome→trait decoder.** Give it a genome (bacterial,
fungal, mycobacterial, or viral); it returns a phenotype call (antibiotic / antiviral / antifungal
resistance R/S, or E. coli pathotype) **plus the exact genes/mutations that drove the call** + its own
blind spots + provenance. Mechanism-feature based, not an embedding black-box. **Not a clinical tool.**

> **2026-06 — the independent-label breakthrough.** The project's binding constraint was a *free,
> independent, measured* phenotype label (everything else risks circularity — scoring a rule against
> another tool's predictions). It is now broken across **bacteria** (EBI AMR Portal measured AST:
> E. coli / Salmonella / Klebsiella / Shigella, acc 0.83–0.995), **M. tuberculosis** (WHO-2023-catalogue
> rule on N≈2,845 measured-AST isolates — see the clonality caveat below), and **HIV-1**
> (Stanford HIVDB PhenoSense wet-lab fold-change). One legible view across every validation surface —
> each surface's distinct independence tier preserved, never averaged into a misleading aggregate:
> [`wiki/cross_kingdom_validation_summary.md`](wiki/cross_kingdom_validation_summary.md).
>
> **Read the TB number as lineage-collapsed, not raw.** *M. tuberculosis* is monomorphic and heavily
> clonal: those 2,845 isolates collapse to roughly **67** barcode lineages, so a per-isolate metric is
> carried by over-sampled clones. Raw rifampicin accuracy is 0.937 and the honest headline is
> **lineage-collapsed sens 0.444 / spec 0.979** (isoniazid 0.321 / 0.972). Sensitivity is genuinely low
> at the lineage level; specificity is high and robust in both the independent and in-distribution arms.

> **Using a coding agent?** See [`AGENTS.md`](AGENTS.md) for setup/test/run commands + the scientific
> guardrails, and run `dna-decode list` for the authoritative supported-trait + validation surface.
> Quickstart: [`docs/quickstart.md`](docs/quickstart.md) · Validation tiers: [`docs/validation.md`](docs/validation.md).

## Start here — point at your file, get told what you can decode

Have a file and don't know which of the **46** decoders apply? Ask the router:

```
dna-decode decode my_genome.fna         # -> the applicable decoders + the exact command for each
dna-decode decode my_protein.fasta      # -> forward (edit->effect) / inverse (effect->edit)
dna-decode decode my_sample.vcf         # -> pgx / clinvar / hla (human)
dna-decode decode my_genome.fna --run   # -> actually RUN the auto-runnable decoders, one report
```

It sniffs the input kind (nucleotide/protein FASTA or VCF), lists every applicable decoder with its
one-line claim + honest evidence tier, and prints the command to run each. Add **`--run`** to execute the
auto-runnable decoders in one report (genome -> the `profile` suite; protein -> `inverse`), reporting the
ones that need a specific parameter (`--mutation` / `--gene`) instead of guessing. `dna-decode list` is the
full per-trait validation surface.

## What it decodes (v0.13.1)

> **Fastest way to see it work — zero setup, no Docker/BLAST/downloads, seconds on a bare `pip install`:**
> `dna-decode amr --drug efavirenz --observed RT:K103N` (HIV R/S) · `dna-decode forward --mutation S2L
> --protein-seq MSIQ...` (edit→effect) · `dna-decode inverse --protein-seq MSIQ... --target-percentile
> 0.05` (effect→edit) · `dna-decode flowering --fri Col --flc Col` (a plant trait). Full on-ramp:
> [`docs/quickstart.md`](docs/quickstart.md).


| Tool | Trait | Validation |
|---|---|---|
| `dna-decode amr` (bacterial) | antibiotic R/S — **cipro / cef / tet / gent / meropenem** across **E. coli, K. pneumoniae, P. aeruginosa, S. aureus** | 6 drugs × 4 organisms, in-cohort + held-out + cross-source (NCBI) + cross-organism; every per-drug rule beats naive AMRFinder. Capstone: `wiki/amr_multiorganism_capstone_2026-06-07.md` |
| `dna-decode amr` (**fungal**, v0.5.0) | azole / echinocandin R/S — **fluconazole / voriconazole / caspofungin / micafungin** for **Candida auris** (BLAST-ERG11/FKS1 target-site engine) | **kingdom-jump** — same determinant-scan method, validated on a de-confounded C. auris WGS+MIC cohort (Gate G1): sens 1.0 across clades (ERG11 Y132F/F126L), label-limited specificity. `wiki/fungal_ep7_g1_closeout_2026-06-08.md` |
| `dna-decode pathotype` | E. coli pathotype (EPEC/EHEC/ETEC/UPEC/EAEC/…) compatibility + abstention | VirulenceFinder-marker resolver; ExPEC recall **0.833 (10/12, an ENFORCED cap)** at precision 1.0, EPEC recall 1.0; a flat-K=1 rule reached 0.917 but over-rescued on a single axis and was deliberately given back (*a clean 0.833 beats an overfit 0.917*); in-sample on N=24 |
| `dna-decode plasmid` (**v0.5.0**) | plasmid Inc-replicon typing (IncF/IncH/IncI/IncX/IncN/…) — *is the resistance plasmid-borne?* | deterministic PlasmidFinder-blastn caller (identity 95 / coverage 60); faithful-to-tool (not an independent baseline); offline-safe degrade |
| `dna-decode serotype` (**new**) | E. coli **O:H serotype** (wzx/wzy/wzm/wzt O-antigen + fliC H-antigen) | deterministic SerotypeFinder-blastn caller (identity 85 / coverage 60); `O?/H?` when a locus is unresolved; offline-safe |
| `dna-decode resfinder` (**new**) | acquired **AMR genes** (ResFinder DB) — an **independent** cross-tool check vs `amr` | deterministic ResFinder-blastn caller (identity 90 / coverage 60); `caller_is_independent_baseline: true` (acquired genes only — no point-mutations/efflux); offline-safe |
| `dna-decode pointfinder` (**new**) | **chromosomal AMR point mutations** (PointFinder; v0 E. coli FQ QRDR gyrA/parC/gyrB/parE) | deterministic blastn + codon-position lookup vs `resistens-overview`; `caller_is_independent_baseline: true` (independent of `amr`'s AMRFinder POINT); offline-safe |
| `dna-decode disinfinder` (**new**) | **biocide/disinfectant resistance** genes (DisinFinder; qac/form quaternary-ammonium + formaldehyde) | deterministic DisinFinder-blastn caller (identity 90 / coverage 60); often plasmid-borne (pair with `coloc`); offline-safe |
| `dna-decode mlst` (**new**) | **MLST sequence type** (PubMLST; v0 E. coli Achtman 7-gene) — exact-allele → profile → ST | deterministic blastn 100/100 + PubMLST profile lookup; **validated: K-12 MG1655 → ST10**; `dna-mlst --fetch-db` installs the scheme; novel/incomplete → ST not guessed; offline-safe |
| `dna-decode ktype` (**new**) | **Klebsiella K-antigen (capsule) type** via the wzi allele scheme (BIGSdb Pasteur, Kleborate-bundled) — the `serotype` sibling | deterministic wzi-blastn caller (identity 90 / coverage 80); **self-consistency 15/15** across the DB; faithful-to-tool (wzi→K ~94%, NOT one-to-one); a **free measured serological label exists** (KlebNET-GSP 731-isolate set) → validatable, full caller-vs-serology run scoped (`wiki/ktype_report_card.md`); offline-safe |

| `dna-identify` (**2026-10-04**) | **which organism is this?** — a closed-set Mash-sketch router over **14** supported organisms, emitting the AMRFinder `-O` routing token every other decoder needs, or **ABSTAIN** | leave-one-out **294/294** in-set; **out-of-set abstention 44/48 = 0.9167**; survives a **lineage-disjoint** hold-out (accuracy 1.000 at 4 clustering thresholds). Honest limits: **68.0%** of the reference has a ~99.5%-ANI twin, and **4 Klebsiella congeners (K. variicola / K. michiganensis) are an UNREJECTABLE mis-call class** — they sit below the in-set distance ceiling, so no threshold excludes them without also excluding real in-set genomes. A closed-set router, **not** open-world taxonomy |
| `dna-tb` (**2026-10-04**) | *M. tuberculosis* drug resistance from a **VCF against H37Rv** — 12 drugs via the sha256-pinned **WHO mutation catalogue v2 (2023)** grade-1/2 determinants | RIF/INH near-independent (see the kingdom table); the other 10 in-distribution only. **Refuses rather than guesses**: an absent or pin-drifted catalogue exits 3 *before any scoring*, and a VCF with data rows that parses to **zero** calls exits 4 — because a parse failure and a clean genome otherwise print the same word |

**Suite: 9,738 passed / 14 failed / 172 skipped** of 9,924 collected (measured 2026-11-24 on this host, in 4 chunks — the method and the named failure set are at the end of this paragraph). **Prior measurement, 2026-11-01: 7,238 passed / 13 failed / 180 skipped** — the narrative that follows was written against that run, so where its per-group classification conflicts with the 2026-11-24 set, the later set governs. **Read the FAILURE SET, not the pass count** — the collected total is data-dependent here, because many test files parametrize over *discovered* artifacts: two runs of the same commit on the same host four hours apart gave 6,974 and 7,000 passed with an **identical** failure set, and the same suite took **40m22s** while a 7-worker sweep held the CPU (~4× contention) against 10m56s idle. **12 of the 13 are an ENVIRONMENT gap** — **absent DATA**: 7 cyp4f2/GeT-RM, 3 `test_essentiality_report_card_ladder` (each asserting against the literal string `D: data absent`), 1 pneumococcal cps DB, and 1 the README quickstart example below, which needs the uncached `data/amrfinder_runs/` tree. (`openpyxl` is left uninstalled deliberately — the workbook it would parse is itself absent, so installing it only converts a misleading import error into the honest data error; it does close the 2 ladder tests that exercise the xlsx *parser* against synthetic rows, which is why that group now counts 3 rather than 5. See `TODOS.md`.) **The 13th is NOT absent data, and the long-standing "none is a code defect" claim was wrong about it**: `tests/test_tile_chain_constraint_registered.py::test_the_eleven_pre_existing_constraints_are_still_present` ends in a hand-maintained `assert len(rows) == 12` while the constraint registry now holds **14** — a count rail whose subject legitimately moved (its eleven *named* constraints are all still present; only the total drifted). It is **pre-existing**, not from the 2026-11-01 work, which touches no constraint, and it is **deliberately not re-pinned**: a count rail is part of the project's guard structure, so moving it is a user call, recorded in `TODOS.md`. A separate 14th failure *was* a real regression today — `glm/tile_controls.py` parsing a substrate that has a registered owner — and is fixed. **CORRECTED 2026-11-24 — the failure SET has CHANGED, not grown, and both halves of the sentence above are now stale.** (1) **The count rail has been REPAIRED and is green**, measured today (`pytest tests/test_tile_chain_constraint_registered.py` → 12 passed): commit `d550809b` replaced the equality with a FLOOR TIED TO THE NAMED ROSTER (`assert len(rows) >= len(NAMED_CONSTRAINTS)`), which is the schema fix `TODOS.md` had recorded as the open question rather than the 12 → 14 bump this paragraph warned against — so it cannot go stale on the next append. (2) **Two DIFFERENT failures, neither absent data, are now open**, measured today (`pytest tests/test_freeze_frame_bar.py tests/test_human_natural.py` → 2 failed / 37 passed): `test_the_check_order_MATCHES_the_graders_check_order_exactly`, where the grader's `CHECK_ORDER` carries **9** states against the frozen bar's **8** (the extra being `INDETERMINATE_CONTROL_PREMISE_UNMET`, added to the grader by `8b193c2e`), so a *frozen* pre-registration and its grader disagree and neither side can be edited to match without a user call; and `test_WTC11_still_refuses_with_the_loaders_own_reason`, failing `DID NOT RAISE` on a test whose own docstring records that a WTC11 pass would mean the join-rate guard had broken rather than that the data improved. Both **pre-date** the 2026-11-24 work and both are open in `TODOS.md`. **RE-MEASURED 2026-11-24 — the totals above are superseded, and the failure set is now named rather than inferred.** A whole-suite run split into **4 chunks, each writing its own junit XML report** (a one-shot `pytest tests/` crashes at teardown — a `pluggy` `AttributeError` in `pytest_unconfigure` then `0xc0000374` — and prints NO summary, so its apparent exit code can be the pipeline's rather than pytest's; see `LESSONS_LEARNED.md` 2026-11-24 (b)) gives **9,924 collected / 9,738 passed / 14 failed / 172 skipped** — 9,924 unique test ids with **zero overlap between chunks** (checked), and 1,758 s of *summed chunk* time rather than wall-clock. **12 of the 14 are absent DATA** — 7 `test_cyp4f2_getrm_concordance`, 3 `test_essentiality_report_card_ladder`, 1 `test_pneumo_selection_probe`, 1 `test_readme_quickstart_output` — and **2 are not**: `test_freeze_frame_bar::test_the_check_order_MATCHES_the_graders_check_order_exactly` and `test_human_natural::test_WTC11_still_refuses_with_the_loaders_own_reason`, both pre-existing and both open in `TODOS.md`. The repaired count rail is green, so that is the whole set. **Classified from the junit `<failure>` messages, not from file names**: 11 of the 12 name the missing path or the literal `D: data absent`; the 12th (`test_essentiality_report_card_ladder::test_the_committed_card_kept_its_two_original_rows_field_identical`) asserts a committed-card field — `NOT_EVALUATED` against `TRANSFER_SCORED` — which is consistent with the same absent D: rung but does not evidence it, so this group's older gloss that all three ladder tests assert `D: data absent` is true of only two. `CLAUDE.md` still carries the stale "14 failed / none a code defect" wording because it has ~one word of headroom — and note that its **count is coincidentally right again** while its classification is not, so a reader who checks only the number will conclude the whole line is current: 2 of the 14 are code-side, and its per-group breakdown still says essentiality-ladder **5** where the measured figure is 3. **This paragraph is the correction of record**; `NEXT.md`'s `CORRECTION 2026-11-01` section (not its top entry, which is the finetune arm) carries the earlier one and its totals are superseded here. **Down from 102 failures on 2026-10-19**: the 61 missing tracked files were restored from `HEAD` (they were in git all along — the vanished `data/` junction had taken the worktree copies with it), and `torch` / `transformers` are now installed, so ~172 previously-unrunnable tests now run. See the D: section of `CLAUDE.md`. **Last all-green measurement: 6,566 passed / 0 failed / 14 skipped on 2026-10-14.** **11 decoders** (shared curated-DB blastn engine `dna_decode/typing/blast_caller.py`
+ codon-mapping `dna_decode/typing/codon_map.py`) **+ 3 cross-decoder analyses** that compose them:

| Analysis | What | |
|---|---|---|
| `dna-decode concordance` | AMR cross-tool check — **AMRFinder (`amr`) vs ResFinder (`resfinder`)** acquired-gene calls, gene-family level + Jaccard agreement | the independent second-opinion `resfinder` was built for |
| `dna-decode profile` | **run-all** — every assembly-FASTA decoder (pathotype+serotype+plasmid+resfinder+pointfinder) **+ AMR R/S calls with inline trust badges** on one genome → one unified honest report. **`--identify-organism`** makes step 1 feed step 2: it routes the AMR organism from `identify` instead of silently defaulting to E. coli | the "tell me everything, honestly" UX; each section degrades independently. AMR R/S needs a cached (`--amrfinder-run`) or Docker (`--run-amrfinder`) AMRFinder source; each call carries its validation tier (e.g. `INDEPENDENT_MEASURED acc 0.95`). The organism's **provenance is always stated** — `explicit` / `identified` / `assumed_default` — and a section that does not fit the detected organism (the E. coli-specific pathotype / serotype / pointfinder) says so rather than reporting a confident call |
| `dna-decode coloc` | **AMR×plasmid co-localization** — is *this* acquired resistance gene on the same contig as a plasmid replicon (likely plasmid-borne)? | turns "both present" into "the gene sits on the plasmid"; same-contig is suggestive, not proof | The deterministic rules live in `dna_decode/eval/amr_rules.py::DRUG_RULE` (per-drug
threshold + AMRFinder-Subclass / QRDR-point / gene-prefix refinement). Engineering principle that held
across every organism: **count the drug's specific resistance determinants, not the broad drug-class bag.**

### Validated resistance cells — by kingdom (each with its own honesty tier)

Beyond the E. coli-family bacterial decoders above, the same determinant-scan method now spans four
kingdoms. Each cell is validated on the strongest *free* label available and carries its **honest
independence tier** — an `in-distribution` knowledge baseline is never relabelled as `independent`, and
each kingdom keeps a **namespace-separate** standing report card so the tiers can't be conflated:

| Kingdom | Cell | Independent validation | Tier |
|---|---|---|---|
| **Bacteria** | cipro / cef / tet / gent / meropenem × E. coli · Klebsiella · Salmonella · Shigella | EBI AMR Portal **measured AST** (free; BioSample/GCA-disjoint), acc **0.83–0.995** | provenance-disjoint, measured — non-circular (`wiki/amr_portal_independent_report_card.md`) |
| **M. tuberculosis** (`dna-tb`, **12 drugs**) | rifampicin (`rpoB`) + isoniazid (`katG`/`inhA`) **scored**; amikacin / bedaquiline / clofazimine / delamanid / ethambutol / ethionamide / kanamycin / levofloxacin / linezolid / moxifloxacin routable but **unscored** — WHO-2023 catalogue rule, sha256-pinned | EBI AMR Portal measured AST, **N≈2,845**, provenance-disjoint from CRyPTIC. **Lineage-collapsed** (the honest headline): RIF sens **0.444** / spec **0.979**, INH **0.321** / **0.972**. Raw per-isolate RIF acc 0.937 is **clonality-inflated** (~67 lineages) | RIF+INH **near-independent, measured**; the other 10 are **in-distribution only** — the catalogue was built partly from CRyPTIC, so no number is quoted for them (`wiki/tb_registry_gap_2026-10-04.md`) |
| **Virus — HIV-1** | NNRTI / NRTI / PI / INSTI / CAI (RT · protease · integrase · capsid) | Stanford HIVDB **PhenoSense** wet-lab fold-change (NNRTI EFV AUC **0.962**) | free, independent, isolate-level wet-lab label (`wiki/hiv_decoder_report_card.md`) |
| **Virus — SARS-CoV-2** | nirmatrelvir / ensitrelvir (Mpro / 3CLpro) | Stanford CoV-RDB fold-change — **in-distribution, underpowered** (37R/5S) | knowledge baseline, honestly labelled (`wiki/sarscov2_mpro_validation_result_2026-06-23.md`) |
| **Virus — HCMV** (herpesvirus, **new**) | ganciclovir / valganciclovir / cidofovir / foscarnet / letermovir (UL97 / UL54 / UL56); wheel-`--observed` **or `--genome-fasta`** (Merlin NC_006273.2, integrity-gated) | Chou recombinant-phenotyping fold-change — **IN_DISTRIBUTION** (catalog curated from it; standing card) | first herpesvirus cell; independent number is a **CLOSED** negative — no free held-out per-isolate phenotype exists (`wiki/hcmv_decoder_report_card.md`) |
| **Fungus — C. auris** | fluconazole / voriconazole / caspofungin / micafungin (ERG11 / FKS1) | de-confounded WGS+MIC cohort, sens 1.0 across clades; spec label-limited | kingdom-jump, G1-validated (`wiki/fungal_ep7_g1_closeout_2026-06-08.md`) |

The bacterial 6-drug deployed surface is under a **reproducibility freeze**
(`wiki/reproducibility_freeze_2026-06-13.md`) — frozen, sha-pinned, one-command reproducible. A
learned-embedding alternative to the deterministic rules was tested to a decisive verdict and is a
**closed 0-for-4 negative** (it learned population structure, not mechanism); the deterministic decoder
suite is the validated, shippable artifact (`wiki/negative_results_map_2026-06-13.md`).

**Every prediction carries its own trust badge inline.** As of the productization pass, each `dna-amr`
call emits a `validation:` line (and a `validation` block in the JSON record) reporting that exact cell's
honest tier + headline metric + the standing report card it came from — e.g. `validation:
INDEPENDENT_MEASURED -- acc 0.919 (N=8778)` for E. coli ceftriaxone, `INDEPENDENT_WETLAB -- AUC 0.962` for
HIV efavirenz, `IN_DISTRIBUTION` for SARS-CoV-2, `NO_FREE_PHENOTYPE_SOURCE` for the fungal cells,
`ABSTAINS_BY_DESIGN` for the carbapenem abstainers. The honesty discipline is now *user-facing* at the
CLI, not buried in the wiki (`dna_decode/data/trust_surface.py`; tiers never averaged, metrics never
fabricated).

### Animal colour / plumage — 19 cells, deliberately FROZEN

**19 of the 46 traits** are curated animal coat-colour / plumage decoders (`dna-decode coatcolor`,
`catcolor`, `horsecolor`, `plumage`, …) — deterministic OMIA/literature epistasis rules that take observed
genotypes at the pigmentation loci and return the predicted colour. All 19 ship as `KNOWLEDGE_BASELINE`,
and the family is **frozen at 19** (`dna_decode/data/colour_cell_freeze.py`; adding a 20th trips
`tests/test_colour_cell_freeze.py`).

The freeze records an honest limit, not a paused roadmap. A screen derived from the committed catalogs
(`dna_decode/pigment/substrate_screen.py`, run via `scripts/colour_cell_substrate_screen.py`) found **two
walls, the curation one in front**:

- **40 of 65 loci (62%) record no causal variant at all** — only allele symbols and dominance order
  (`rabbit C (TYR): C full > chinchilla > Himalayan > c albino`). **7 of the 19 cells** (alpaca, cattle,
  mouse, pig, pigeon, rabbit, sheep) record none for *any* locus, which makes them **unvalidatable as
  written**: a locus whose causal variant is unspecified cannot be scored against any genotype file, so no
  cohort would help. The blocker is curation, not data.
- Of the 25 loci that *do* record one, **14 (56%) are indel/structural** — off-panel for any SNP array or
  imputed biallelic-SNV panel. That is empirically what sank the family's one measured cell: dog coat
  colour on Darwin's Ark scored black **160/161 = 0.994** and left every other base colour unscorable.

Only **donkey** (3/3 loci) and **roe deer** (1/1) are fully SNV-tractable. Each cell's CLI `validation:`
line carries its own screen verdict, so `dna-decode list` reports this per cell rather than burying it.
Memo: `wiki/colour_cell_substrate_screen_2026-08-26.md`. The decoder-side rejection gates this family
needed and did not have — **G9** (causal variant unrecorded) and **G10** (variant class off-panel) — are in
`wiki/negative_results_map_2026-06-13.md`; G1–G8 gate whether a usable *label* exists, G9/G10 gate whether
the decoder's own *rule* is scoreable against a genotype at all. Screen any new curated-catalog cell
against them before building it.

### Organism-aware AMR calling (`dna-amr --organism`)

The per-drug `DRUG_RULE` is E. coli-tuned. Cross-organism validation (6 organisms × cipro/meropenem,
N≈30 each, NCBI AST) found it fails to transfer in three distinct ways — a **boundary taxonomy**:
**CONTENT** (counts intrinsic genes that don't confer R: Acinetobacter OXA-51, Pseudomonas nalC/oprD →
over-call), **TUNING** (threshold wrong where a single mutation suffices: Campylobacter cipro), and
**EXPRESSION** (regulation/derepression-driven R that gene-presence can't see: Enterobacter AmpC). Map +
evidence: `wiki/wider_amr_transferability_synthesis_2026-06-08.md`.

`dna_decode/eval/calibrate_organism.py` auto-selects the per-organism config (determinant **counter** ×
**threshold** + intrinsic gene-family exclusions) from a ≥15R/15S labeled cohort by leave-one-out balanced
accuracy, and **abstains** (`EXPRESSION_FLOOR`) when no presence-based config clears the floor (one-class/
under-powered cohorts → `INSUFFICIENT_EVIDENCE`). Validated configs ship in the committed registry
`dna_decode/data/calibrated_amr_rules.json` (independent-cohort out-of-sample validated:
`wiki/calibrated_registry_independent_validation_2026-06-09.md`). Pass **`dna-amr --organism <name>`** to
use a calibrated config when one exists (Campylobacter / Klebsiella / Salmonella cipro); an
`EXPRESSION_FLOOR` organism (Acinetobacter / Pseudomonas carbapenem) prints **`CALL: ABSTAIN`** rather than
over-calling. The registry is **opt-in** — the default (no `--organism`, or an organism with no entry)
uses the unchanged `DRUG_RULE`; calibrated configs are NCBI-AST in-sample-derived and stay opt-in pending
a different-lab cohort.

## Install

```bash
uv sync          # or: pip install -e .   -- DETERMINISTIC decoder core (no torch/transformers)
uv build && pip install dist/dna_decode-*.whl     # a built WHEEL also works -- it ships the trust cards
uv sync --extra ml   # ONLY for the foundation-model embedding track (a closed research negative)
uv sync --extra lineage   # native-Windows genome distance (sourmash); thresholds not yet crosscheck-validated
# AMR genome mode also needs Docker + an AMRFinderPlus DB (see Gotchas); cached-run + observed-substitution
# modes are pure-Python. The default install no longer pulls the multi-GB torch/transformers/triton stack.
```

The built wheel ships the standing validation **report cards as package data** (`dna_decode/report_cards/`
via the pyproject force-include), so an installed `dna-amr` / `dna-decode` serves correct trust badges from
the artifact — not just an editable checkout. Verify: `uv run python scripts/verify_wheel_ships_cards.py --fresh-env`.

**New here? See [`QUICKSTART.md`](QUICKSTART.md)** — pure-Python commands (no Docker, no `[ml]`, no network)
that run end-to-end, each verified by `scripts/verify_quickstart.py`.

## Quickstart (verified output)

```text
$ uv run dna-decode list          # 102 lines; first 3 of 46 traits shown
dna-decode 0.13.1 - deterministic genotype->phenotype decoders

  identify    WHICH SUPPORTED ORGANISM is this genome? - closed-set Mash-sketch router over the 14 organisms with a local reference (E.coli/Klebsiella pneumoniae+oxytoca/Campylobacter/Salmonella/Acinetobacter baumannii/S.aureus/P.aeruginosa/N.gonorrhoeae/Enterobacter cloacae/M.tuberculosis/S.pneumoniae/E.faecium/C.auris); emits the AMRFinder -O value the other traits need, or ABSTAINS. Step 1 of the pipeline - every other trait requires --organism
              validation: leave-one-out 294/294 on a BALANCED 295-genome/14-organism reference (hold-out excludes the genome's own row); out-of-set abstention 44/48 = 0.9167 on a CONGENER-dominated control. 68.0% of reference genomes have a ~99.5%-ANI twin, but the LINEAGE-DISJOINT hold-out RAN and PASSED (accuracy 1.000 at 4 thresholds), so the result is not twin-carried. THE REMAINING LIMIT, measured and NOT fixable by tuning: K. variicola/michiganensis sit BELOW the in-set ceiling so no threshold rejects them - they mis-call as K. pneumoniae/oxytoca. wiki/identify_validation_2026-10-04.json
  amr         antibiotic resistance R/S - bacterial (cipro/cef/tet/gent/meropenem; E.coli/Klebsiella/Pseudomonas/S.aureus) + M. tuberculosis (rif/inh) + FUNGAL azole/echinocandin (fluconazole/voriconazole/caspofungin/micafungin; C. auris) + VIRAL target-site (HIV NNRTI/NRTI/PI/INSTI/CAI, SARS-CoV-2 Mpro, influenza NA, HCMV herpesvirus ganciclovir/cidofovir/foscarnet/letermovir via --observed) via --drug
              validation: bacterial: cipro 0.925 (held-out 0.862, cross-source 1.0) | cef 0.933 | gent 0.945 | tet 0.833 | mero 0.867; cross-organism (capstone). fungal C. auris fluconazole G1: sens 1.0 across clades, label-limited spec (wiki/fungal_ep7_g1_closeout_2026-06-08)
  pathotype   E. coli pathotype (EPEC/EHEC/ETEC/UPEC/EAEC/...) compatibility call + abstention
              validation: VirulenceFinder-marker resolver; ExPEC recall 0.833 (10/12, an ENFORCED cap) at precision 1.0, EPEC recall 1.0, in-sample on N=24. A flat-K=1 rule reached 0.917 but over-rescued on a single axis and was deliberately given back - a clean 0.833 beats an overfit 0.917. Label-blocked for a higher tier (gates G1+G3): ExPEC comes from isolation SITE, a sampling-defined confound no cohort fixes

$ uv run dna-decode amr --drug ceftriaxone --amrfinder-run data/amrfinder_runs/GCA_008727135.1
sample: GCA_008727135.1  drug: ceftriaxone  organism: Escherichia
CALL: R  [MODERATE | 1 determinant(s)]
  driven by: blaCMY-2  (CEPHALOSPORIN, 100.00% id)
  interpretable deterministic call from AMRFinder's curated database. Per-drug validated op-chars: N=60 acc 0.933/sens 0.962/spec 0.912 (extended-spectrum bla only). ceftriaxone counts only determinants whose AMRFinder Subclass indicates CARBAPENEM/CEPHALOSPORIN activity (broader-class genes that don't confer ceftriaxone resistance are excluded).
  validation: INDEPENDENT_MEASURED -- acc 0.919 (N=8769)  (independent measured-AST cohort (provenance/BioSample-disjoint); non-circular; see wiki/amr_portal_independent_report_card.md)

$ uv run dna-amr --drug fluconazole --observed ERG11:Y132F --sample-id isolate1   # fungal, pure (no BLAST)
sample: isolate1  drug: fluconazole  organism: Candida_auris
CALL: R  [high | 1 determinant(s)]
  driven by: ERG11:Y132F
  deterministic target-site call (AZOLE). Hand-curated catalog (no AMRFinder-equivalent for fungi).
  validation: NO_FREE_PHENOTYPE_SOURCE  (no free isolate-level measured-phenotype source exists; the catalog is curated but NOT validated here; see wiki/decoder_validation_report_card.md)
```

Every call carries its own `validation:` line — including the honest `NO_FREE_PHENOTYPE_SOURCE` on the
fungal cell. The block above is **regenerated from real runs** (2026-08-23); the `list` excerpt is the only
abridgement and is marked as such.

```bash
# STEP 1 of the pipeline — which organism IS this? Emits the AMRFinder -O value every other
# trait needs, so you no longer have to supply --organism by hand. Needs Docker (Mash) + the
# reference sketch; ABSTAINS rather than guessing when the genome is outside the supported 14.
uv run dna-decode identify --genome-fasta path/to/assembly.fna
uv run dna-decode identify --list-organisms      # which 14 are IDENTIFIABLE vs merely declared

# M. tuberculosis resistance from a VCF called against H37Rv (NOT a genome FASTA — TB is VCF-shaped):
uv run dna-decode tb --vcf isolate.vcf --drug rifampicin
uv run dna-decode tb --list-drugs                # 12 drugs, and WHICH have an independent number
# Refuses rather than guessing: a missing or pin-drifted WHO catalogue exits 3 before any scoring,
# and a VCF with data rows that parses to zero calls exits 4 instead of reporting a confident S.

# Plasmid replicon typing on a genome assembly (blastn + PlasmidFinder DB; composes with amr):
uv run dna-decode plasmid path/to/assembly.fna --sample-id MY_STRAIN
# (downloads the DB once: curl -sSL https://bitbucket.org/genomicepidemiology/plasmidfinder_db/raw/HEAD/enterobacteriales.fsa -o data/plasmidfinder_db/enterobacteriales.fsa)

# Pathotype on a genome assembly (pure-stdlib, no Docker):
uv run dna-decode pathotype path/to/assembly.fna --sample-id MY_STRAIN

# AMR on a novel genome (genome mode — runs AMRFinder via Docker; --organism selects the AMRFinder -O):
uv run dna-decode amr --drug ciprofloxacin --genome-fasta X.fna --organism Klebsiella_pneumoniae
```

### Visual decoder (offline HTML views)

A legibility layer that renders the decoder's outputs + findings as self-contained HTML (no server, no
CDN, opens offline). Read-only over committed artifacts; the frozen decoder surface is untouched. The
honesty rails carry into the pixels — the network is associational-not-causal (the leave-one-clade-out
de-confound is drawn as solid vs. dashed edges), the protein heatmap is a zero-shot molecular rank (not a
resistance call; catalog markers sit on a separate axis), and a phenotype claim renders only behind the
determinant coordinate-join wall. Four views, unified by a semantic-zoom hub (genome → network → protein):

```bash
# V1 — AMR-determinant co-occurrence network (force-directed; de-confound = node border / edge dash)
uv run python scripts/network_browser.py --cooc wiki/determinant_cooccurrence_result_2026-07-11.json \
  --organism escherichia_coli_shigella --crossaxis wiki/crossaxis_lineage_deconfound_determinant_2026-07-12.json \
  --out wiki/network_ecoli.html

# V2 — circular genome ring (Circos/Proksee-style) from a genome-map JSON
uv run python scripts/circular_genome_map.py wiki/genome_map_spike_2026-06-19/genome_map_GCA_002180195.1.json \
  --out wiki/circular_ecoli.html

# V3 — protein damage heatmap (dms-viz-style; ESM molecular rank, catalog DRMs on a separate axis)
uv run python scripts/protein_heatmap.py --cache data/processed/hiv_rt_esm650m_masked_marginals.json \
  --seq-file rt.fasta --title "HIV-1 RT" --markers K103N,Y181C,M184V --out wiki/heatmap_rt.html

# V4 — unified hub: auto-discovers the generated view HTMLs and links them by scale
uv run python scripts/build_viz_hub.py --dir wiki --out wiki/index_visual_decoder.html
```

Modules: `dna_decode/viz/{network_adapter,network_browser,protein_heatmap,hub}.py` +
`dna_decode/genome_map/{browser,circular_browser}.py` (linear + circular share the tier styles + honesty
banner). Open `wiki/index_visual_decoder.html` in a browser as the entry point.

Full capability table + validation provenance: **[Shipped decoders](#shipped-decoders-v040--two-interpretable-e-coli-genometrait-tools)** below. The rest of this README is project history (how the tool was arrived at).

---

## Project history — Phase 1 → v0.4.0 (how we got here)

> **Everything below is HISTORICAL and none of it is current status.** It is the chronological research
> record: the embedding-thesis exploration, the Evidence Packets, and the deterministic pivot that came
> out of them. The shipped tool is **v0.13.1** and the sections *above* describe it. The `Phase 1/2/3`
> labels are retrospective-only — they are kept because the negative results they record are load-bearing
> (they are why the decoder is deterministic rather than learned), not because any phase is in flight.

### Phase 1 (historical) — CLOSED 2026-05-17: infrastructure + the cross-drug architectural finding

Phase 1 evidence collection closed 2026-05-17. Cross-drug architectural finding synthesis at `wiki/ep1_ep2_cross_drug_architectural_finding_2026-05-17.md`:

> At 12-strain smoke fidelity, frozen-NT-whole-genome-pooling PASSES on concentrated-signal AMR mechanisms (cipro QRDR point mutations: AUROC 0.750; cef plasmid acquired-gene β-lactamases: AUROC 0.833) AND FAILS on distributed mobile-element mechanisms (tet tet-family efflux + ribosomal protection: AUROC 0.400, anti-predictive). The architecture's failure mode appears mechanism-class-bounded, largely independent of drug identity at smoke fidelity.

EP1 cipro closed internally (`wiki/cipro_ep1_closeout_2026-05-17.md`) with a 4-tier adversarial audit infrastructure (mechanism × MIC × opacity merge with structurally-enforced SUSPEND gate). EP2 cef + tet smoke fired (cef PASS, tet FAIL, H17 falsified). No Databricks burst spent. External publication deferred per PC1=`internal_closeout`.

Phase 1 code: all 18 implementation steps shipped Wave 0-7 (2026-05-11 → 2026-05-12) + 3 hardening waves; cross-drug Evidence Packet evidence collection completed 2026-05-17 per the Evidence Packets framing reset 2026-05-15. **Phase 2 entry fired 2026-05-18**: BV-BRC strict-MIC 4-drug feasibility census ran (`scripts/bvbrc_strict_mic_4drug_census.py` + `wiki/bvbrc_strict_mic_4drug_census_2026-05-18.{md,json}`) — NO drug clears N=150 per-class at either strict-MIC or relaxed-MIC bars; structural bottleneck is `assembly_accession`. North star clarified: AI DNA decoder tool, not papers. v0 UX + success criteria LOCKED at `wiki/decoder_v0_ux_and_success_criterion.md` (CLI via `pipeline.py predict`, LOSO AUROC ≥ 0.70, cipro v0 / cef v0.1, JSON + markdown sidecar). 3 of 5 v0 criteria green via 24 new tests; 2 gated on Databricks N=147 cipro cache landing.

**Phase 2 in-flight (2026-05-22 → 2026-05-24)**: cipro interpretability audit completed on Precision 7780 (RTX 3500 Ada) by parallel Codex CLI session. Bounded-falsifier coordination plan + post-falsifier ship-path technical plan covered all 4 verdict branches × 3 gate states pre-committed. Codex on Precision 7780 ran the falsifier 2026-05-23 — **verdict = FAIL** (ranking-only rescue did not improve the ELX-family failure case on 12-strain Bucket B). Per the FAIL branch + north star, **v0 shipped 2026-05-24** as a cached-strain cipro predictor (`scripts/pipeline.py predict --strain-id ...`) with a documented scope-limit. v0 spec RELOCKED at `wiki/decoder_v0_ux_and_success_criterion.md` to match the implemented cached-strain surface (not the original genome-input decoder concept). Leakage-safe retrain on `leave_one_accession_out` CV yielded **AUROC 0.8697**. v0 closeout handoff: `wiki/dna_decoder_v0_closeout_handoff_2026-05-24.md`.

**v0.1 cipro genome-input slice 1 LANDED (2026-05-25)**: Codex shipped `pipeline.py predict --genome-fasta X.fna --annotations Y.gff3` end-to-end. Cross-path concordance validated on 4-strain mixed panel + same-strain parity (max prob delta 0.011599). Live embedding in batched chunks (OOM fix). Audit fallback to cohort-level framing when sample missing from per_strain.

**v0.1 cef cached-strain LANDED + validated (2026-05-25 → 2026-05-26)**: Codex shipped a dedicated 67-strain NT cache + trained cef classifier (CV AUROC 0.895 / AUPRC 0.838 on N=49 usable, 25R/24S). Duplicate-accession audit PASS (no LOSO leakage). Full-panel cached-vs-genome-input validation: **49/49 prediction concordance, 47/49 label alignment, max prob delta 0.063**. 2 shared model misses (562.28389 FP, 562.7695 FN) at decision-boundary probabilities. Currently debug-mode (no audit sidecar yet).

**v0.1 cef audit-aware packet (IN FLIGHT 2026-05-26)**: closeout slice per `plans/Cef_Audit_Aware_Packet_Design.md` — 5 artifacts (AMRFinder mechanism audit + cef MIC tier audit + new `scripts/drug_mechanism_phenotype_merge.py` + 4 canonical predict examples in canonical_audit_aware mode + release packet update with pre-committed verdict-branch wording). ~3.5-4 hr Precision 7780 compute. Closes the last debug-mode gap.

**Long-horizon roadmap drafted (2026-05-26)**: `plans/Trait_Decoding_Roadmap.md` maps Phase 0 (v0 cipro) → Phase 6 (eukaryotic organisms) with per-phase terminal claims + dataset prerequisites + falsifier triggers. EP-4 first non-AMR phenotype scoping: pathotype prediction (EnteroBase substrate; multiclass EPEC/EHEC/ETEC/UPEC/EAEC/commensal) per `plans/EP_4_Non_AMR_Phenotype_Candidates.md`.

**Test count at the time (historical):** 847 green as of v0.4.0, 2026-06-07. The current figure is at the
top of this file and is ~8x larger — this line is a snapshot of that era, not a statement about the suite
today. (Flagged 2026-10-05: a bare "Test count:" inside a history section reads as current to a skimmer,
and the two numbers sat in one document 7x apart.)

See `plans/EP1_EP2_Cross_Drug_Synthesis_Plan.md` for the synthesis plan; `plans/Cipro_Decision_Bundle_Plan.md` + `plans/Cipro_Decision_Bundle_Technical_Plan.md` for the EP1 closeout planning chain; `plans/EP2_Cef_Tet_Smoke_Design_Plan.md` for the EP2 design. See `plans/Ecoli_G2P_Phase1_Ship_Path_Plan.md` for the original Phase 1 contracted ship-path. See `plans/Ecoli_G2P_Platform_Technical_Plan.md` for the full Phase 1 plan with Tier 1-5 attribution-success framework. See `docs/ARCHITECTURE.md` for the module map.

What runs end-to-end today:

| Surface | Entry point | Notes |
|---|---|---|
| **Pilot gate (HARD)** | `python -m scripts.pilot_gate --ast-tsv <path>` | Validates per-drug strain counts before ingestion fires. Exit 0=GO, 1=NO-GO, 2=PilotGateError, 3=no source. |
| **Full pipeline** | `python -m scripts.pipeline {ingest, train, predict, attribute}` | Single CLI with 4 subcommands; shared config-driven path resolution. |
| **Smoke regression** | `python scripts/smoke_pipeline.py` | <60s synthetic-fixture end-to-end via MockFoundationModel; asserts AUROC ≥0.85 + top-1 attribution = seeded gene. |
| **Leaderboard fan-out** | `python scripts/leaderboard.py --drugs ... --models evo,dnabert2` | Loops pipeline.py train per (model × drug); writes `data/processed/leaderboard.md`. |
| **Quant-fidelity check** | `python scripts/quantize_fidelity_check.py --full-precision-attributions <manifest.json> --quantized-attributions <manifest.json>` | One-time 4-bit vs full-precision ISM concordance check; gates whether Phase 1 attribution numbers are quantization-conditional. |
| **Viz** | `dna_decode.viz.browser.render_attribution_plot` + `export_attribution_tsv` | matplotlib PNG + TSV export; pygenometracks deferred to Phase 2. |
| **BV-BRC strict-MIC 4-drug feasibility census** | `python -m scripts.bvbrc_strict_mic_4drug_census` | Phase 2 entry (2026-05-18). Per-drug feasibility at strict + relaxed bars for cipro/cef/tet/gent. Writes `wiki/bvbrc_strict_mic_4drug_census_<date>.{md,json}`. Imports from `dna_decode/data/mic_tiers.py` (shared per-drug catalogs). |
| **v0 decoder predict** | `python -m scripts.pipeline predict --strain-id X --model-path M.pkl --cache C.h5 --annotations G.gff3 --audit-merge-json A.json --output Y.json` | v0 schema per `wiki/decoder_v0_ux_and_success_criterion.md` (2026-05-18 LOCKED). Emits JSON + markdown sidecar with prediction + calibrated_probability + confidence_tier + top_k_attribution + audit_verdict (SUSPEND propagation) + provenance. |
| **Provenance-disjoint validation** | `python scripts/provenance_disjoint_validate.py --drug X --organism Y ...` | Scores a deployed decoder on a submitter/lab-disjoint NCBI-PD cohort. Leakage exclusion via the data-driven `dna_decode/eval/cohort_manifest.py` (EXACT-self identity over all raw+parquet cohorts); FAILS CLOSED on an incomplete manifest (`INCOMPLETE_MANIFEST`, exit 2) unless `--allow-incomplete-manifest`. Powering census `scripts/ncbi_pd_provenance_census.py` self-persists to `wiki/provdisjoint_census_results.json`. |
| **Decoder-suite validation report card** | `python scripts/build_validation_report_card.py` | Read-only roll-up (exit 0 always — a report, not a gate). Rows = deployed-claim surface (`dna_decode/data/shipped_decoder_surface.py`) ∪ observed cells; honest per-cell tier, no aggregate headline. Renders the **namespace-separate disclosure tables** whose sidecars are present — Lineage (clonality-corrected), Source-concentration, Species-composition, Catalog-completeness (L2 doubt), Clinical error rates (VME/ME), Prospective-lock — each of which AUGMENTS a cell and never rewrites a published metric or changes its state. Writes `wiki/decoder_validation_report_card.{md,json}`. |
| **Lineage-disclosure metrics** | `python scripts/compute_lineage_metrics.py` | Recomputes per-cohort clonality-corrected sens/spec — the report card's raw sens/spec counts one vote per *isolate*, so an over-sampled clone inflates it. Greedy-representative Mash clustering (`dna_decode/eval/clonality.py`; chaining-resistant, NOT single-linkage), cluster-weighted confusion + Wilson CI + effective-lineage-N, graded lineage bucket. M4 reconciles raw sens/spec vs the committed artifact before trusting any weighted number. Needs Docker (Mash). Writes `wiki/provdisjoint_lineage_metrics.json` (schema `provdisjoint-lineage-metrics-v1`). |
| **Species-composition audit** | `uv run python scripts/provdisjoint_species_audit.py [--cohort NAME]` | Read-only + offline (exit 0 always — a report, not a gate). Asks a question prior to the other cohort layers: is each provenance-disjoint cohort even the SPECIES it was scored as? Species come from each assembly's own GenBank `ORGANISM` line (`dna_decode/data/genbank_organism.py` — the SUBMITTER's assertion, not a wet-lab identification); composition logic is pure in `dna_decode/eval/cohort_species.py`, and a cohort that cannot resolve enough species reports `INSUFFICIENT_RESOLUTION` with NO numbers. Reconcile-before-attribute: outcomes are cross-tabbed only after `compute_lineage_metrics.reconcile_raw_metrics` reproduces the cohort's committed confusion matrix exactly, else the cross-tab is withheld with a stated reason. Measured 2026-10-05: all 5 Klebsiella cohorts are `MIXED_SPECIES` — `Klebsiella × meropenem` is 38% *K. aerogenes* scored with `-O Klebsiella_pneumoniae`, and all 16 of its false negatives are those off-species isolates (on *K. pneumoniae* sens 12/12), so its published sens 0.467 is substantially a measurement of cohort composition. DISCLOSED, never re-scored — no `provenance_disjoint_validation_*.json` is touched. Writes `wiki/provdisjoint_species_audit_<date>.{md,json}`. |
| **External re-validation — Gate-0 preflight** | `python scripts/external_cohort_preflight.py --project PRJNA604975 --cohort-name oxford [--mic-open\|--mic-gated]` | Wave-0 go/no-go for re-validating the FROZEN decoder on an INDEPENDENT measured-MIC cohort. Bidirectional Entrez-primary/ENA-fallback BioSample resolver (`dna_decode/eval/biosample_resolver.py`) closes the accession-string leakage blind spot; emits assembly-availability (FREE vs ASSEMBLY-REQUIRED) + a BioSample-level leakage verdict (FAIL-CLOSED if any tuning overlap, >5% unresolved, or Entrez/ENA disagreement) + MIC-openness. Writes `wiki/external_preflight_<cohort>_<date>.json`. |
| **External re-validation — scorer** | `python scripts/external_cohort_revalidate.py --cohort oxford --drug ciprofloxacin --labels-dir D --preflight-json P.json` | Mirrors `provenance_disjoint_validate` (ensure_run → `call_resistance` → `_conf`) on the external cohort, into a SEPARATE `external-validation-v1` namespace (`evidence_tier=external_clinical`). Organism triple pinned VERBATIM from the frozen E. coli cells (AMRFinder `-O Escherichia`, registry `Escherichia_coli_Shigella`). MIC→R/S via `dna_decode/data/external_mic_labels.py` (`classify_tier` strict=HIGH_R/HIGH_S primary, relaxed=+DECISIVE secondary, bucket counts — NOT naive thresholding). Fail-closed unless preflight PASS. Writes `wiki/external_validation_<cohort>_<drug>_<date>.json`. |
| **External re-validation — roll-up** | `python scripts/build_external_validation_report.py --run-id R [--allow-degraded]` | Run-scoped (refuses glob-all without `--run-id`/`--artifacts`/`--allow-unscoped-glob`); globs the separate `external_validation_*` namespace → `wiki/external_validation_report_card.{md,json}`; per cell raw strict/relaxed + cluster-weighted STRICT sens/spec + Wilson CI + effective-lineage-N (reuses `clonality.py` math inline; Docker Mash, degrades to raw on non-Docker hosts). Skips `powering.hard_fail` cells; degraded only with `--allow-degraded`. FROZEN decoder report card + `compute_lineage_metrics` NOT touched (Fix C). |
| **Oxford ingestion — W0 probe** | `python scripts/oxford_w0_probe.py --project PRJNA604975 --mic-table T --key-col K --drug-col COL=alias` | Pins the MIC-table schema + crosswalk feasibility BEFORE the ingester codes against it: ENA candidate-field cardinality, row/key/dup summary, operator/censoring distribution, MIC-key→BioSample resolution rate → `wiki/oxford_w0_probe_<date>.json`. |
| **Oxford ingestion — labels + manifest** | `python scripts/build_oxford_labels.py --project PRJNA604975 --mic-table T --key-col K --drug-col COL=alias --run-id R` | Ingest → alias→BioSample crosswalk (ABORTS on hard conflict) → per-drug `selected_{strict,relaxed}.tsv` + `buckets` + the single `cohort_manifest_external_<run_id>.json` (the exact scored-cohort definition). |
| **Oxford ingestion — one-command driver** | `python scripts/run_oxford_revalidation.py --project PRJNA604975 --mic-table T --key-col K --drug-col COL=alias --drugs ciprofloxacin` | Chains W0 probe → labels → exact-set preflight (abort != PASS) → per-drug scorer → roll-up ONLY IF every drug run is acceptable (driver gating). Exit = worst child (3 hard-fail > 1 degraded > 2 gate > 0). |
| **Regime map (which split produced each number)** | `python scripts/regime_map.py` | Prints the g→p regime boundary from `dna_decode/eval/regime.py` and REFUSES to certify a regime whose cited artifact is missing. Each row now records `split_unit` (an **unordered** set over position/study/protein/organism/clade/condition/none — a cross-protein and a leave-one-study split are different questions, not weaker/stronger rungs) plus `organism_transfer`, the only **ordered** field (`unmeasured` < `held_out_organism` < `held_out_clade`). Headline: **8 of 9 regimes carry no held-out-ORGANISM transfer evidence** — the single exception arrived 2026-10-06 (`constructed × organism × deterministic_catalog`, the essentiality transfer ladder below), and the printed count is DERIVED from the live table rather than restated in prose. Screen BEFORE proposing a learned decoder. Since 2026-10-09 a `REQUIRES_DECONFOUNDING` screen also prints the de-confounding **instrument's own** calibration status from `regime.DECONFOUNDER_CALIBRATION` (currently `CALIBRATED_ON_ONE_PANEL_PAIR`) — otherwise "de-confound this" silently implies a validated tool where only a tested code path exists. |
| **Substrate rungs — symmetry, utilization, per-rung ceiling** | `uv run python scripts/project_status.py` (read-only, offline, exit 0 always) | Prints a **SUBSTRATE RUNGS** table from `wiki/mpra_substrate_census_2026-10-12.json` — rows, largest-N actually used, utilization band, and **each rung's OWN ceiling** — plus a symmetry verdict and ceiling warnings. Logic is pure in `dna_decode/eval/substrate_symmetry.py` (`check_symmetry` / `utilization` / `ceiling_guard` / `audit`), deliberately with **no standalone CLI**: it rides the one script `CLAUDE.md` already instructs running before ANY scope claim. Built 2026-10-13 because `size_lever` sat on **1 of 4** rungs — the one reading `EXHAUSTED` — so a rung-scoped fact was quoted as a project-level wall while 321,123 unused fragment rows sat in the same cache directory; **an absent field is not a neutral absence**. A census whose required fields are present on some rungs and absent from others returns `asymmetric:<field>`, and `indeterminate` is never silently a pass. **A declared `null` is PRESENT and therefore symmetric** — `sigma70_designed` carries `ceiling_for_a_sequence_model: null` beside a `ceiling_reason` (its two published tables correlate at exactly 1.0, so one is a monotone transform of the other and no ceiling is computable), which renders as `ceiling n/a`; the detectable defect is the **missing key**, not the unknown value. **Advisory, not enforcement** — code owns the verdict, the author owns what the rungs say, nothing blocks a write; the utilization bands are ASSERTED, not derived. Baseline refusal on the un-amended census: `wiki/substrate_symmetry_2026-10-13.json`. |
| **Transfer-benchmark falsifier** | `python scripts/transfer_benchmark_falsifier.py` | Three arms against a bar frozen before any arm ran: A1 scoring-core control, B synthetic-structure negative, C verdict-replay regression. Harness `dna_decode/eval/transfer.py` (held-out-group folds disjoint *by construction*, `fold_report` largest-group/singleton **fractions**, `skipped_groups` naming what `cv_r2` silently drops, derived k grid, `power_check`, fail-closed leakage audit) + `dna_decode/eval/transfer_gauntlet.py` (five continuous controls, four-cell verdict matrix, **no statistics of its own** — an AST guard forbids sklearn/scipy imports and any `.fit(` call). Exit 0 = both directions discriminated, 1 = bar not met, 3 = refused. Last run `DISCRIMINATED_BOTH_DIRECTIONS` with `transfer_positive=TRANSFER_POSITIVE_UNMEASURED` — every genotype-phenotype panel on disk is a single constructed population, so a held-out-organism fold has nothing to hold out (a measured absence, not an omission). Writes `wiki/transfer_benchmark_falsifier_<date>.{md,json}`. |
| **Cross-organism essentiality transfer ladder** | `uv run python scripts/essentiality_transfer_ladder.py [--self-check \| --emit-memo]` | Applies the conserved-core essentiality decoder **UNCHANGED** at increasing phylogenetic distance from *E. coli*, to separate continuous decay with distance from a cliff at the eukaryote boundary. **Primary metric is `coverage_lift` = coverage(essential) − coverage(non-essential), not AUROC** — 83.1% of human essentials score exactly 0, so AUROC is largely tie-mass, and its components move in OPPOSITE directions across rungs (coverage 0.3789→0.1689 while precision-where-it-fires 0.3684→0.9583); `coverage_lift` is class-conditioned, hence base-rate robust and genuinely cross-rung comparable (*E. coli* 0.3125 / human 0.1633). AUROC and sens/spec are **refused** across rungs (different sampling frames). Rung order is DERIVED from fetched + name-verified NCBI Taxonomy lineages, which corrected two intuitions: *S. cerevisiae* and *H. sapiens* are EQUIDISTANT from *E. coli* (so there are **four** distance classes, not five) and *P. aeruginosa* is NEARER than *S. aureus*. A W0 schema probe (`scripts/essentiality_ladder_w0_probe.py`) gates every parser, and a reconcile gate recomputes the committed per-rung numbers before anything is scored (exit 2 = nothing downstream is trustworthy). Last run `INDETERMINATE_INSUFFICIENT_RUNGS` (2 of 5 rungs scored, 3 `WALL_SCHEMA_UNVERIFIED`) — the pre-committed outcome for this case, not a failure. Writes `wiki/essentiality_transfer_ladder_<date>.{md,json}`. |
| **Phylogeny de-confounder — substrate census + calibration** | `uv run python scripts/f3_substrate_census.py` (read-only, exit 0 always) then `uv run python scripts/f3_deconfound_calibration.py` | **CALIBRATED ON ONE PANEL PAIR — verdict `VALID_DIFFERENTIAL_RESPONSE` (2026-10-10), superseding the 2026-10-09 `blocked:positive_control_not_fold_compatible`.** The instrument responds DIFFERENTIALLY to real population structure: median paired drop **+0.0441** on a natural population (1001 Genomes, 1,135 natural *Arabidopsis* accessions + AraPheno; 7 of 8 traits) against **0.0000** on a constructed bi-parental cross (Bloom yeast segregants; 4 of 8), both arms at matched granularity, every arm still beating its own grouped null. **It bounds the INSTRUMENT only — ONE positive and ONE negative panel, validating no downstream organism-level prediction — and the positive arm's sign test is two-sided p=0.0703, so the DIFFERENTIAL criterion is what is met, not significance.** A grouped number is interpretable as de-confounded only on a panel whose DESIGN resembles the calibrated ones; cite `wiki/f3_deconfound_calibration_1001g_2026-10-10.md` rather than generalising. **`dna_decode/eval/regime.py::DECONFOUNDER_CALIBRATION` is the live status — read it rather than this cell.** What exists: a grouped-CV path (`eval/genomic_prediction.cv_ridge_gp`/`cv_model_gp`, keyword-only `groups=`; `groups=None` is a **bit-for-bit no-op** proven against the pre-change module from `git HEAD`) whose permutation null consumes the **same `folds` object** as the measured run, so a grouped run has a grouped null *by construction* (asserted via `id(folds)`), plus genotype-derived grouping in `eval/panel_structure.py` (IBS distance, a threshold swept over the panel's own distance percentiles and selected **by the guards** — over-split guard first — and `pc1_variance_fraction`). What does **NOT** exist: evidence that the calibration TRANSFERS to another substrate. The 10-09 blocker was that the only cached natural-population panel then (`dgrp`) had **no rung both fold-compatible (largest cluster ≤ 1/k) and not mostly singletons**; 10-10 resolved it with 1001 Genomes, and killed two plan premises on measurement — there is **no cached natural-population *Arabidopsis* genotype matrix** (phenotypes only; the only cached *Arabidopsis* genotypes are the CONSTRUCTED `arabmagic` panel), and **`pc1` cannot select a structured panel** because it measures LD **+** structure and therefore ranks the bi-parental cross that must be the NEGATIVE control above the one natural population. Controls are therefore selected **by construction** from each panel's `design` field, fixed before any number was read. Writes `wiki/f3_substrate_census_<date>.json` + `wiki/f3_deconfound_calibration_<date>.{md,json}`. |

Module map: `dna_decode/data/` (ingestion) + `dna_decode/models/` (foundation wrappers + cache + classifiers + classical baselines; `cache.verify_complete` integrity gate added 2026-05-15) + `dna_decode/interp/` (ISM + Tier 1-5 attribution) + `dna_decode/eval/` (CV + metrics + batched-call phylogeny + clade-only baseline + the g→p regime boundary with split provenance, the held-out-group transfer harness `transfer.py` / `transfer_gauntlet.py`, and the genotype-derived population-structure module `panel_structure.py` feeding the `groups=` grouped-CV seam in `genomic_prediction.py` — an instrument CALIBRATED ON ONE PANEL PAIR, which bounds the instrument and validates no downstream prediction; see the table above) + `dna_decode/viz/` (browser) + `dna_decode/constraints/` (NON-FROZEN constraint layer — `axiomatic` universal laws + clade-aware genetic code; the single source of the NCBI translation tables, and a `sourced` clade fact is refused without `source_url` + `verbatim_quote`) + `tools/` (Stage 2 bioinformatics-tool runner via Docker Desktop — Mash + AMRFinderPlus + Bakta).

## Phase 1 scope

| Aspect | Value |
|---|---|
| Organism | E. coli |
| Phenotypes | Ciprofloxacin, ceftriaxone, tetracycline binary resistance |
| Foundation models | Evo (primary), DNABERT-2, Nucleotide Transformer, GENA-LM (leaderboard) |
| Classical baselines | AMRFinder gene calls, k-mer logreg + XGBoost, gene-presence XGBoost (Step 18) |
| Baseline ML | Frozen foundation-model embeddings + XGBoost per drug |
| Attribution | In-silico mutagenesis (gene-level + nucleotide-level saturation) |
| CV | Leave-one-Mash-clade-out + clade-only baseline + per-clade reporting |
| Target | AUROC ≥0.80 SLO / ≥0.85 stretch; clade-baseline-gap ≥0.10 on ≥75% of held-out clades; ≥3pp gap vs best classical baseline on ≥2 of 3 drugs |
| Horizon | 3 months Phase 1; 12 months Phase 1+2+3 |
| Compute | Local GTX 860M (4 GiB Maxwell, NT v2 only — verified 2026-05-13) + Databricks burst for larger cohorts. 4-bit Evo unavailable (bitsandbytes requires CC ≥ 7.0). Original target was RTX 4090 + 4-bit Evo; never materialized. |

## Long-term vision — the goal is GENERATIVE

**Name a trait, get the genome edits.** Everything shipped so far is the *reading* half of that; the
destination is the writing half. Four steps:

1. **Identify the organism** from raw sequence — *shipped* as `dna-identify` (closed-set, 14 organisms).
2. **Read the genotype and work out which sections jointly produce a phenotype** — this is where the
   decoder suite lives today, and where it is strongest when a curated catalogue exists.
3. **Act in bacteria** — make a minor edit so an organism produces a protein we want. `dna-decode
   inverse` is the first real step (effect → edit), and it **ranks, it does not dose**: it proposes
   candidate edits, it cannot tell you the magnitude.
4. **Climb to higher organisms** — eventually animal traits. *First measured step taken 2026-11-01 on human regulatory DNA; see below.*

**AMR was substrate #1, not the subject.** It was chosen because it is the one place a free, independent,
measured phenotype label exists at scale; the method generalises, the labels are the bottleneck.

**What the project has actually learned about step 4, and it is not what you'd guess:** organism
complexity is *not* the barrier. The discriminating variable is **population design**. Zero-shot
embeddings on *natural* populations have failed 0-for-5 under de-confounding (they learn population
structure, not mechanism), while *constructed* variation works — a yeast segregant cross decoded 12/12
traits at r 0.46–0.80. So the route to animal traits runs through designed crosses and constructed
variation, not through pointing a bigger model at wild-type diversity. See
[`wiki/organism_gp_regime_correction_2026-08-29.md`](wiki/organism_gp_regime_correction_2026-08-29.md),
and `dna_decode/eval/regime.py` encodes the boundary as code that **refuses** to certify a regime with a
recorded negative.

**The first measured step up landed 2026-11-01, and it argues for climbing sooner rather than later.**
Agarwal 2025 human lentiMPRA — 159,795 `(sequence, activity, fold)` triples across two human cell
lines, using the authors' own published 10-fold assignment, so the split is leakage-safe *by
publication* rather than by our own construction. Same convolutional encoder and same GC baseline as on
the bacterial tiles:

| Substrate | Learned (median) | GC (median) | Gain over GC (paired bootstrap) |
|---|---|---|---|
| Human liver, HepG2 — n=61,463 | 0.4853 | 0.2362 | **+0.2471** `[+0.2399, +0.2536]` |
| Human blood, K562 — n=98,332 | 0.5237 | 0.2200 | **+0.3016** `[+0.2916, +0.3100]` |
| Bacterial promoter tiles | 0.3234 | 0.3112 | +0.0122 |

Learning from sequence buys roughly **20–25x more on human regulatory DNA than on bacterial
promoters** — all ten folds agree within ±0.02, and both paired-bootstrap CIs lie entirely above the
bacterial gain. Both cell lines returned the verdict `SUBSTRATE_LIMITED` against a bar frozen before
the run: the *bacterial substrate* was holding the method back, not the method. **Do not quote that
ratio without the frame caveat below** — the bacterial side is scored on a frame whose own
reproducibility is *not* uniform across its range, and the 0.941 ceiling it is measured against turns
out to be a pooled average over deciles whose individual ceilings run 0.50 to 0.98. That is the opposite of
what this project assumed for months, and it is the single strongest argument for moving up the tree.

**Do not compare 0.4853 against the bacterial 0.5086.** Different substrate, different noise floor,
different ceiling; the comparable quantity is each one's gain over its *own* GC baseline, which is what
that arm's frozen bar used. Conflating them is explicitly forbidden by the bar and is now annotated in
`soraya_runs/arms-ledger.json` so the mistake is machine-visible. See
[`wiki/eukaryotic_arm_result_HepG2_2026-11-01.json`](wiki/eukaryotic_arm_result_HepG2_2026-11-01.json)
and its K562 sibling.

**CAVEAT ADDED 2026-11-16, and it is load-bearing: the bacterial side of that contrast is
measured on a DETECTION-dominated frame, so the 20-25x ratio is suspect.** The bacterial pooled
label is split by a pure threshold on the measurement itself -- 29,193 of 44,106 tiles (66%) sit
below it. GC content is a good detector and
a non-predictor of strength (pooled +0.3112, **within actives -0.046**), while a learned
representation is the mirror image. Restricted to the 14,913 active tiles the comparison **flips
sign unanimously**: a 4-mer ridge loses to GC on 0 of 10 seeds pooled and beats it on 10 of 10
within actives, margin +0.1820. So the bacterial +0.0122 is two opposite effects cancelling, not
an absence of learnable signal. A third line of support for this -- a single-threshold statistic -- was RETRACTED the same day as
vacuous (it is a closed form in the split proportion alone); the sign flip and GC's within-active
collapse are direct measurements and stand. **The decisive check has since been RUN, and neither blocker this paragraph used to name was
real** — it claimed "detached volume + an uninstalled dependency" when `openpyxl` 3.1.5 was
installed all along and `scripts/fetch_lentimpra.py` takes `--dest`; the check was simply unrun.
Measured 2026-11-16 on the fetched deposit: **the human label is NOT similarly concentrated.** On
the scale the models actually fit, bacterial `log1p` has a modal-bin share of **0.5704** against
HepG2 **0.2203** and K562 **0.2319** — though the scale-invariant measure runs the *other* way
(distinct-value share 0.9057 bacterial vs 0.1170 / 0.0559 human), so the two labels are
*differently* pathological rather than one being a milder version of the other. **No human ceiling
exists:** the deposit carries zero per-replicate columns across 6 files, so none is derivable and
none was borrowed from the bacterial 0.941.

What the bacterial frame *does* show, on a selection-independent design: binning on one replicate
group and scoring agreement inside the other gives per-decile agreement climbing **0.1437 → 0.9323**
(trend **+0.9879** against an attenuation-null maximum of **+0.4303**, replicated in the mirror
direction at +0.9515 vs +0.4499). **The decisive conv-versus-GC gate on the active frame returned
`INDETERMINATE_NULL_NOT_CLEAN` and is NOT graded** — its 0.05 null ceiling was inherited from a
pooled bar sized for ~11,200 test rows and applied to 3,822, which is a bar-specification error, so
no margin from it is quoted. Detail, limits and the decisions still open:
[`wiki/glm_scoring_frame_resolution.md`](wiki/glm_scoring_frame_resolution.md) ·
[`wiki/glm_bacterial_scoring_frame_2026-11-16.md`](wiki/glm_bacterial_scoring_frame_2026-11-16.md).

Note what this does and does not support. It is a **molecular** readout — regulatory activity of a DNA
fragment in a cell line — on **constructed** variation, which is exactly the regime the paragraph above
says works. It is *not* evidence about predicting an organism-level trait of an animal from its natural
genetic variation, which remains 0-for-5.

This is a long shot and is held as one. Nothing above is a promise about step 4.

## The generative arm — where it actually stands

The sections above describe the **reading** half, which ships. This section describes the **writing**
half, which does not yet work well enough to ship, and says exactly how badly.

To write DNA that produces a wanted outcome you must first be able to predict what a piece of DNA
does. The narrowest useful version of that is: **given a 150 bp bacterial promoter, how strongly does
it transcribe?** That question has a free, large, measured answer set, so it is where the generative
arm is being tested.

**Substrate.** GEO `GSE144621` bacterial peak tiles — 44,106 tiles of 150 bp, scored by Spearman rank
correlation under a leave-peak-out split.

**The ceiling is 0.941, and it is derived from the data, not assumed.** Every tile was measured twice.
Two independent measurements of the *same* sequence agree at **0.7945**. The standard reliability
correction for a two-measurement average gives `sqrt(2 x 0.7945 / 1.7945) = 0.9410` — the most any
predictor could score against this label before it is only fighting measurement noise. **Read every
number below against 0.941, never against 1.0.**

**Sixteen approaches declared, fourteen measured, one killed on its own feasibility check, one in
flight.** The best captures **54.0% of the ceiling**:

| Approach | Spearman |
|---|---|
| Position-resolved PromoterAtlas embeddings, as given | **0.5086** |
| PromoterAtlas base embeddings, frozen | 0.5076 |
| Positional, non-mean-pooled PromoterAtlas | 0.4893 |
| Orthogonal-modality stack (biophysical + N channels) | 0.4404 |
| Biophysical + conv, rank-average hybrid | 0.4254 |
| Promoter Calculator — 346-parameter biophysical model | 0.3968 |
| Promoter Calculator, full decomposition into ridge | 0.3925 |
| Convolutional encoder, 3-width, 13k params | 0.3234 |
| Multi-resolution pyramid, 4 scales / 1.70 decades | 0.3167 |
| **GC content — a single number** | **0.3112** |
| Shipped expression heads, zero-shot | 0.1178 |
| Pyramid, 4 scales / 2.22 decades, 499 bp fragments | 0.1001 |

**The honest reading, and it is uncomfortable.** The whole field above is bunched between *count the Gs
and Cs* (0.3112) and *barely better than that* (0.5086). A 346-parameter mechanistic model of how RNA
polymerase binds DNA beats GC content by 0.086. A frozen DNA language model beats it by 0.196. Nothing
reaches 60% of what the assay allows.

**This is a model finding, not a data finding, and the replicate structure is what proves it.** A
tempting explanation is that a promoter is only one part of a gene, so sequence alone cannot predict
the outcome. That explanation does not survive the assay design: every tile sits in front of the
*same* reporter gene, in the *same* cells, in the *same* condition, so everything downstream of the
promoter is held constant and cannot explain why one tile reads high and another low. And if the
answer did require information outside those 150 bases, two measurements of the *same* tile would
disagree as badly as the models do. They agree at 0.7945. **The signal is inside the sequence; we
cannot read it.**

**What does break these models is context, measured directly.** On a fully-crossed *designed* grid —
known promoter elements at fixed offsets — a positional one-hot model scores 0.5914. Moved to real
genomic promoter tiles it falls to **0.2691**, and GC content beats every learned feature. Real
promoters sit at arbitrary offsets inside arbitrary flanking sequence, so position-specific weights
have nothing stable to attach to. See
[`wiki/glm_genomewide_oracle_result_2026-10-07.md`](wiki/glm_genomewide_oracle_result_2026-10-07.md).

**Two metrics in the ledger are NOT comparable with the table above** and are annotated as such in
`soraya_runs/arms-ledger.json` rather than only in prose: the 321k-row fragment rung (0.185), and the
human lentiMPRA arm (0.4853) — a different substrate with a different noise floor and its own ceiling.
Comparing across substrates is exactly what that arm's own frozen acceptance bar forbids.

Arm-by-arm provenance lives in `soraya_runs/arms-ledger.json`; every metric there names the artifact it
was read from.


## Setup

```bash
# 1. Install uv (if not already on PATH)
#    Windows PowerShell:  irm https://astral.sh/uv/install.ps1 | iex
#    Linux/macOS:         curl -LsSf https://astral.sh/uv/install.sh | sh

# 2. Sync deps. pytest is in default deps (Wave 1.5 hardening fix):
uv sync

# 3. Run the test suite
uv run pytest tests/ -v

# 4. Optional: install dev tooling (ruff + pytest-cov)
uv sync --extra dev

# 5. (Advanced, gated on hardware) install bitsandbytes for 4-bit Evo quantization
#    Requires CC ≥ 7.0 GPU (Ampere / Ada / Hopper). NOT compatible with the project's
#    actual GTX 860M (CC=5.0). Skip unless running on A100+ or similar.
uv sync --extra quantize
```

## Phase 1 quickstart

End-to-end Phase 1 run (assumes `uv sync` + BV-BRC AST TSV downloaded + Mash CLI installed):

```bash
# 1. HARD gate: confirm you have enough labeled strains per drug
uv run python -m scripts.pilot_gate \
  --drugs ciprofloxacin,ceftriaxone,tetracycline \
  --target-per-drug 150 \
  --ast-tsv path/to/bvbrc_ast.tsv

# 2. Smoke test: <60s end-to-end on synthetic fixtures (sanity check before real run)
uv run python scripts/smoke_pipeline.py

# 3. Ingest: build cohort + download cohort genomes
#    For real-data runs, pass --assembly-metadata-csv pointing at the BV-BRC
#    Genomes-tab export (CSV). The adapter at dna_decode/data/bvbrc_genome.py
#    feeds contig_count + N50 + MLST + assembly_accession into
#    candidates_from_bvbrc_ast. Both --assembly-metadata (legacy YAML) and
#    --assembly-metadata-csv are mutually exclusive.
uv run python -m scripts.pipeline ingest \
  --drugs ciprofloxacin,ceftriaxone,tetracycline \
  --ast-tsv path/to/BVBRC_genome_amr.csv \
  --assembly-metadata-csv path/to/BVBRC_genome.csv \
  --download-genomes

# 4. Populate the embedding cache (deferred — see ARCHITECTURE.md for the wiring;
#    embedding cache populate is invoked from a Phase 2 helper script that hasn't
#    shipped yet; Phase 1 callers populate the cache externally via cache.populate()).

# 5. Train per-drug classifier + run CV + emit clade-only baseline + validation gate
uv run python -m scripts.pipeline train \
  --drug ciprofloxacin --model evo --include-clade-baseline

# 6. Run ISM attribution + Tier 1-5 classification for one strain
uv run python -m scripts.pipeline attribute \
  --strain-id <bvbrc-strain-id> \
  --drug ciprofloxacin \
  --card-path path/to/card.json \
  --amrfinder-path path/to/amrfinder.tsv \
  --output data/processed/attribution_report.json

# 7. Build leaderboard across foundation models + classical baselines
uv run python scripts/leaderboard.py \
  --drugs ciprofloxacin,ceftriaxone,tetracycline \
  --models evo,dnabert2

# 8. (Optional, gated on CC ≥ 7.0 GPU) Validate that 4-bit Evo attribution matches full-precision
uv run python scripts/quantize_fidelity_check.py \
  --full-precision-attributions full_manifest.json \
  --quantized-attributions quantized_manifest.json \
  --drug ciprofloxacin
```

## Decoder v0 quickstart (historical — Phase 2 era)

The v0 AI DNA decoder operates on **cached strains** — a strain whose NT embeddings already live in the HDF5 cache (built by `pipeline ingest` + the Databricks N=147 cipro populate). UX + success criteria locked in `wiki/decoder_v0_ux_and_success_criterion.md`.

```bash
# Predict cipro R/S for a cached strain, with top-K attribution + audit-verdict propagation.
uv run python -m scripts.pipeline predict \
  --model-path data/processed/models/ciprofloxacin_nucleotide_transformer.pkl \
  --strain-id 562.12345 \
  --cache D:/dna_decode_cache/embeddings/nt_n147_cipro.h5 \
  --annotations D:/dna_decode_cache/refseq/GCF_xxx.x/annotations.gff3 \
  --audit-merge-json wiki/cipro_mechanism_phenotype_merge_2026-05-17.json \
  --output result.json
```

Writes `result.json` + `result.md` (markdown sidecar) per the v0 schema:

- `prediction` (R/S) + `calibrated_probability` + `confidence_tier` (HIGH/MEDIUM/LOW)
- `top_k_attribution` — gene-level ISM hits with resistance-catalog tier labels (Tier 1–5)
- `audit_verdict` — propagated from the merge gate; explicit `suspend_gate_fired` flag + verdict explanation when training cohort had `SUSPEND_CONDITION_4`
- `provenance` — model, training cohort, LOSO AUROC, trained-on date

**Not a clinical decision support tool.** Audit verdict + provenance must accompany any downstream interpretation. See `wiki/decoder_v0_ux_and_success_criterion.md` for full v0 schema + success criteria.

## Shipped decoders — the first two interpretable E. coli genome→trait tools (historical, as of v0.4.0)

The project's delivered value is **two deterministic, interpretable decoders** (installable console
commands after `uv sync` / `pip install -e .`). Both take a genome assembly and emit a call + the exact
genes/mutations that drove it + provenance — biologically interpretable, not embedding black-boxes.

| Command | Trait | What it reports | Validation |
|---|---|---|---|
| `dna-pathotype` | E. coli pathotype (EPEC/EHEC/ETEC/UPEC/EAEC/…) | virulence-cluster compatibility call + abstention + canonical-VirulenceFinder diff | compatibility resolver; ExPEC/EPEC/ETEC supported, rest documented scope-limit |
| `dna-clinvar` (**new**) | **human germline pathogenicity** — curated ClinVar (P/LP + B/LB) over the ACMG SF v3.2 + carrier 86-gene panel, from a VCF | per-carried-variant classification + gene / disease / gold-star review level; not-in-panel → INDETERMINATE (absence ≠ benign) | deterministic curated-catalog decoder (faithful-to-ClinVar); **deployment-demonstrated on real open-consent PGP-UK individuals** (N=5, 0 reportable pathogenic = expected ACMG-SF base rate; `wiki/clinvar_pgp_uk_cohort_card_2026-07-06.md`). Sibling of the `dna-pgx` human PGx cells (CYP2C19/2C9/2C8/3A5/TPMT/CYP2B6/**CYP2D6** + VKORC1/SLCO1B1). Research-use, **NOT a clinical tool** |
| `dna-pgx` | **human pharmacogenomics** — star-allele diplotype + CPIC metabolizer phenotype, from a phased VCF (GRCh38); 9 genes: CYP2C19/2C9/2C8/3A5/**CYP2D6**/TPMT/CYP2B6 + VKORC1/SLCO1B1 | diplotype + PM/IM/NM phenotype (or function readout) + per-variant genotypes + provenance; non-core → withheld/mis-called (documented) | GeT-RM consensus core-diplotype concordance on real 1000G, independent of the consensus tools: CYP2C19 72/72 · CYP2C9 73/73 · CYP2C8 82/82 · TPMT 85/85 (compound *3A) · CYP2B6 62/62 · CYP3A5 8/8 (underpowered) · **CYP2D6 46/47 SNP surface** (`wiki/pgx_getrm_concordance_cyp2d6_2026-07-06.md`). **CYP2D6 STRUCTURAL surface** (read-depth copy-number off a real BAM/CRAM, `dna_decode.pgx.cyp2d6_structural`): *5 deletion + *xN duplication **26/26** on real 1000G CRAMs (`wiki/cyp2d6_structural_2026-07-06.md`; hybrid identity = Cyrius-class v0.3). Trio-Mendelian QC across all 7 star genes. **NOT a clinical tool** |
| `dna-decode inverse` (**new**) | **effect → EDIT** — inverse design: propose the edits at a target **percentile of predicted molecular damage** (Regime B: enzyme fitness/stability), from a protein sequence (+ optional CDS → single-nt-reachable edits only). Uses the DMS-validated forward oracle as **label-free ground truth** — no phenotype label is consulted | k proposed edits + codon changes + each one's score-percentile, plus an explicit `does_not_support` list and a tie-group warning when the scorer is coarsely quantized | **It RANKS, it does NOT dose.** Graded **non-circularly** against MEASURED wet-lab ProteinGym DMS (calibrate/select on disjoint POSITION splits; grade on the proposed variant's measured value, never the model's own re-score). **Floor vs ceiling, both measured at scale** (`wiki/esm_at_scale_2026-07-17.md`): the **SHIPPED wheel-only default (`blosum62`) does NOT generalize** — across N=200 ProteinGym it beats a random pick materially on only **13.5%**, often worse than guessing — while the **LEARNED method (ESM2-650M, GPU/precomputed table) beats the null on 72.9%** (N=188). So the real capability is real and general but lives in the learned method; the default is a cheap first pass, and **utility does not track forward rank** (PTEN 0.5185 earns its keep, RL40A 0.5190 does not) → run the falsifier on *your* protein first. The magnitude version PASSES on blaTEM (+53.0%) but is **not deployable** (needs the target protein's own DMS; calibrators cannot transfer). Regime B only — **never** clinical resistance (use `dna-decode amr`). Research use only |
| `dna-hla` (**new**) | **human HLA drug-hypersensitivity** — HLA-B\*57:01 carriage → **abacavir** hypersensitivity risk, via the tag SNP rs2395029, from a VCF (GRCh38) | HLA-allele carriage + CPIC drug action (avoid abacavir) + tag genotype + provenance; LD-proxy (not sequence-based typing) | **VALIDATED vs the free 1000G HLA truth** (`20140702_hla_diversity`, n=1103): **sens 0.979 / spec 0.992 / PPV 0.855** — the deployed clinical abacavir screen, independently measured (`wiki/hla_validation_2026-07-06.md`). The provisional B\*58:01 (rs9263726, sens 0.61 weak) + A\*31:01 (rs1061235, not-paneled) FAILED validation → demoted to a documented negative, NOT shipped. Research-use, **NOT a clinical tool** |
| `dna-amr` | antibiotic resistance (R/S) — cipro / cef / tet / gent / **meropenem**; **E. coli + Klebsiella + Pseudomonas** (`--organism`) | R/S call + the curated AMRFinder resistance determinants driving it (e.g. `gyrA_S83L`, `blaCTX-M-15`, `aac(3)-IIa`) + `undetectable_mechanisms` blind-spots on S calls | **cipro** E. coli N=147 acc 0.925 (cross-organism QRDR-POINT rule); **cef** N=60 0.933; **gent** N=128 0.945; **tet** N=12 0.833. **Cross-source (NCBI, zero BV-BRC overlap): cipro 1.0 / cef 0.864 / gent 1.0 / tet 0.909**, beating naive AMRFinder. **Cross-ORGANISM: full Klebsiella 5-drug matrix** — cipro 1.0 / cef 0.80 / gent 0.867 / meropenem 0.867 (all ✅); tet 0.80 (sens-limited by efflux). **3rd organism Pseudomonas cipro N=30 acc 0.867; 1st Gram-positive S. aureus oxacillin/mecA sens 1.0** (genotype transfers; oxacillin-label-confounded spec — `wiki/staphylococcus_aureus_oxacillin_validate_2026-06-07.md`). Per-drug rules in `amr_rules.py::DRUG_RULE`; genome mode takes `--organism` |

```bash
# Unified entry (dispatches to the trait decoders):
uv run dna-decode list                                  # what it decodes + per-trait validation status
uv run dna-decode pathotype path/to/assembly.fna --sample-id MY_STRAIN
uv run dna-decode amr --drug ciprofloxacin --amrfinder-run data/amrfinder_runs/GCA_xxx.x
uv run dna-decode forward --mutation M69L --protein-seq MSIQHFRVALIPFFAAFCLPVFA...   # edit -> effect
# ...or give it real DNA instead of a protein mutation (v0.13.0):
uv run dna-decode forward --mutation c.205G>A --cds-fasta cds.fna                     # a CDS + HGVS
uv run dna-decode forward --mutation c.248C>T --genome-fasta g.fna --annotations a.gff3 --gene gyrA
uv run dna-decode forward --genomic-pos 2339173 --ref G --alt A --genome-fasta g.fna --annotations a.gff3
#   ^ a VCF-style coordinate: finds the covering CDS itself, and on a minus-strand gene flips BOTH the
#     coordinate and the bases. Verified on real MG1655: that call decodes gyrA S83L, the cipro QRDR
#     mutation. Fails closed -- REF must match the CDS, and an ambiguous gene is refused, never guessed.
uv run dna-decode inverse --protein-fasta tem1.faa --target-percentile 0.05 --top-k 5 # effect -> edit
uv run dna-decode inverse --protein-fasta tem1.faa --cds-fasta blatem.fna       --target-percentile 0.05                          # ...restricted to single-nt-reachable edits

# The per-decoder entries remain independently usable:
uv run dna-pathotype path/to/assembly.fna --sample-id MY_STRAIN
uv run dna-amr --drug ceftriaxone --genome-fasta X.fna   # genome mode needs Docker + AMRFinder DB
```

**Why deterministic, not embeddings:** the frozen-genome-embedding (NT-mean-pool) thesis was tested to a
decisive verdict and found to have **no E. coli AMR niche** — on the cleanest substrate (cipro) it lost
to the QRDR-POINT knowledge baseline and within-lineage scored at chance (it learned lineage, not
mechanism). See `plans/AMR_embedding_niche_decision_2026-06-05.md`. For AMR, mechanism features win and
are interpretable; the embedding architecture's remaining open frontier is non-AMR phenotypes lacking a
curated knowledge baseline (gated on a de-confounded labeled substrate; `wiki/HANDOFF_session_2026-06-05.md`).

## Pathotype resolver (E. coli) — v0 tool (SHIPPED 2026-06-04, tag `pathotype-v0`)

A self-contained, **pure-stdlib** CLI that takes an E. coli genome assembly (FASTA) and emits an
auditable **pathotype-compatibility** call with virulence-cluster provenance + a side-by-side diff
against canonical VirulenceFinder. Honest framing: it is a marker-based **compatibility resolver with
abstention, NOT a clinical predictor**. Supported (externally-valid) classes = ExPEC / EPEC / ETEC;
EAEC / commensal / clean-EHEC are a documented scope-limit (the resolver reports their modules but
flags low external validity).

```bash
# After `uv sync` (or `pip install -e .`), the `dna-pathotype` command is available:
uv run dna-pathotype path/to/assembly.fna --sample-id MY_STRAIN --out result.json
# or equivalently:  uv run python -m dna_decode.pathotype path/to/assembly.fna ...
```

Emits provenance JSON + a human summary:
- `derived_call` — 11-class honest surface (EHEC/STEC/tEPEC/aEPEC/ETEC/EAEC/UPEC/HYBRID/AMBIGUOUS/
  UNCLASSIFIED/COMMENSAL) with `confidence_tier` + `external_validity` + abstention rules. (An earlier
  draft of this README advertised a legacy 6-class flag; it was never implemented and the 11-class
  decision table is ledger-locked, so the promise is removed rather than invented after the fact.)
- `cluster_profile` + `marker_hits` — which virulence clusters drove the call (k=15 k-mer-seed coverage
  over the VirulenceFinder E. coli allele DB; ≥0.80 = confident).
- `vf_diff` — **canonical VirulenceFinder side-by-side** via real `blastn` over the SAME VF DB: per-gene +
  per-cluster concordance. **HONESTY:** both callers use the same DB, so `caller_is_independent_baseline:
  false` + a same-DB caveat ship in every diff — it is an AUDIT of the fast caller, not independent
  validation. Degrades to `status: unavailable` (never dropped) when `blastn` is absent. Use `--no-vf-diff`
  to skip.

**BLAST+ for the diff:** install NCBI BLAST+ (`blastn` + `makeblastdb`) and either put it on PATH or set
`$BLASTN_BIN`. Without it, the resolver still runs fully; only the canonical diff degrades to `unavailable`.

**Marker DB:** `data/virulencefinder_db/virulence_ecoli.fsa` (fetch from the VirulenceFinder Bitbucket DB;
the CLI prints the exact `curl` command if it's missing). DB checksum is pinned in every provenance record.

## Phase 1 success criteria

Phase 1 ships when:

- Smoke pipeline passes (`scripts/smoke_pipeline.py` returns exit 0)
- LOMO-clade-out CV AUROC ≥0.80 SLO / ≥0.85 target per drug
- Embedding model AUROC ≥0.10 above clade-only baseline on ≥75% of held-out clades
- Top-K=20 attribution-tier distribution: cipro ≥40% Tier 1-3 hits; ceftriaxone ≥25%; tet ≥30%; all ≤20% Fail
- Best foundation model beats best classical baseline by ≥3pp AUROC on ≥2 of 3 drugs
- Quantization-fidelity check returns GO (mean Spearman ≥0.7, intersection ≥0.6)

Phase 2 redesign trigger: classical baselines win on ≥2 drugs. The Step 18 classical-baselines control wires this empirically — see `plans/Ecoli_G2P_Platform_Technical_Plan.md` validation-gate section.

## Pilot gate alternate inputs

- `BVBRC_AST_TSV=path/to/ast.tsv` env var
- `bvbrc_ast.local_tsv_path: path/to/ast.tsv` in `config/datasources.yaml`

## Optional: route caches to a USB drive

Phase 1 runtime needs ~25GB (foundation models + strain genomes + embeddings). If your C: drive is tight, route caches to external storage:

```bash
# Replace E: with your drive letter (Windows) or /mnt/usb (Linux)
export HF_HOME=E:/hf_cache               # HuggingFace tokenizer + model cache
```

`HF_HOME` is a HuggingFace variable the library itself honors, so exporting it is
sufficient. **There is no `DNA_DECODE_CACHE_ROOT`** — this README advertised one until
2026-10-18 and no code has ever read it, so exporting it did nothing. The cache root is
not indirected; three mechanisms actually work:

1. **Per-invocation flags** — `--refseq-cache <path>`, `--cache <path>`, `--out-dir <path>`.
   These are real and are what the `## Common commands` examples in `CLAUDE.md` pass.
2. **`config/datasources.yaml`** — point the `cache_dir` fields at the USB-backed path.
   This covers the config-driven ingestion layer only.
3. **A drive-letter alias (Windows)** — map the letter the code expects onto wherever the
   drive actually mounted, e.g. `subst D: X:\` when the drive came up as `X:`. This is the
   only mechanism that reaches the Python files which hardcode a literal `D:/` path:
   **157 under `scripts/` plus 10 under `dna_decode/`** (measured 2026-10-18, excluding the
   `scripts/kaggle/` fixtures, which only embed documentation text containing `D:/`;
   `config/` contains none). That is why a drive re-enumerating under a different letter
   breaks the tree even though the data is intact. Check what owns the letter first —
   `subst` with no arguments lists existing aliases, and a stale alias squatting `D:` keeps
   the mount manager from assigning that letter to the drive.

**Do not confuse this with `DNA_DECODE_CACHE`, which is real but narrow**: it is read in
exactly one place (`dna_decode/fba/model.py:67`) and only relocates the FBA iML1515 model
download, defaulting to `~/.cache/dna_decode/fba`. It is not a general cache root, and
setting it will not move genomes, embeddings or portal data.

A real `DNA_DECODE_CACHE_ROOT` indirection is still the clean fix (`config/datasources.yaml`
calls it "Phase 3 work"), but it is a 257-file change, not an env-var read, so it needs its
own plan rather than a one-line patch.

## Project workflow

Built using a personal Claude Code skill ladder for project planning:
- `/idea-anchor` → `/project-init` → `/brainstorm` ×3 → `/technical-plan` → `/probe` → `/execute-plan`
- Project ledger maintained via `/project-state` skill
- Execution state tracked in `.claude/execute-plan-state/Ecoli_G2P_Platform_Technical_Plan.json`
- All planning artifacts captured as audit trail

See `project_state/dna-decode-2026-05-11.md` for full decision history (17 hypotheses, 12+ decisions made, 54+ action-log entries as of 2026-05-17; "Phase 1 / 2 / 3" labels retrospective-only — new work tracked as Evidence Packets per the 2026-05-15 framing reset; Phase 1 evidence collection CLOSED 2026-05-17 with the cross-drug architectural finding synthesis).
