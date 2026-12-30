# Both acquisitions landed; the domain avenue is CLOSED at ~2%, and I withdrew a verdict of my own

<!-- doc-status: active -->
<!-- recheck-after: 2027-02-10 -->
record: regulatory-grouping-acquisition-2026-12-01
artifacts: `wiki/regulatory_grouping_substrates_2026-12-01.json` (manifest, md5/size-verified) ·
`wiki/regulatory_domain_grouping_2026-12-01.json` (the measurement) ·
`wiki/satmut_gse126550_schema_2026-12-01.json` (the variant-series schema) ·
`wiki/regulatory_domain_count_matched_2026-12-01.json` (**SUPERSEDED — do not quote**)
rebuild: `uv run python scripts/fetch_regulatory_grouping_substrates.py --select all` then
`uv run python scripts/regulatory_domain_grouping_probe.py --out wiki/regulatory_domain_grouping_2026-12-01.json`
(~12 min; every script has `--self-check`)

## RECHECK DISCHARGED 2026-12-30 -- ALL 55 MANIFEST ENTRIES VERIFY ON DISK

Due 2026-12-15, run 15 days late (bare front-matter the detector could not read; fixed 556c4389).

**The acquisition claim is verified at the bytes.** `wiki/regulatory_grouping_substrates_2026-12-01.json`
carries **55 md5-bearing entries**; re-hashing every one against the file on disk today gives
**55 verified, 0 mismatched, 0 missing.** "Both acquisitions landed" is therefore not a recollection,
it is a checksum result.

**The ~2% closure it reports is corroborated by a SECOND, unrelated assay** rather than being this
memo's own number repeated: `wiki/encode_tiled_confound_2026-12-01.json` records
`lentimpra_excess_at_100kb` 0.0208 against `encode_region_excess` 0.021432, a **ratio of 1.03**. Two
different substrates landing within 3% of each other is why the domain avenue is closed rather than
merely unpromising.

**Next interval ~6 weeks:** every file this memo depends on is md5-pinned in its own manifest, so the
data cannot drift undetected. The date survives only to catch a manifest entry whose file is later
removed.

Original text below, unedited.

## DECISION YOU STILL OWN — SETTLED 2026-12-01 under option C; the text below predates that

**The fork is settled: the arm HOLDS at `INDETERMINATE_PANEL_INCOMPLETE` and the amendment is
DEFERRED with its re-open trigger written down — `wiki/regulatory_arm_c_decision_2026-12-01.md`. The paragraph below was
written before that and is kept as the record of the question it answered.**

The parked question is untouched: whether to **amend the frozen bar** (its `settleability.statement`
makes the two uncomputable panel members the entire decision criterion) or to **let the arm
terminate at `INDETERMINATE_PANEL_INCOMPLETE`** and publish the bar-design finding. **No predictor
was scored on either new substrate**, so the pre-registration position is exactly where you left it.

One genuinely new constraint, which belongs to you and not to me. The saturation-mutagenesis data is
released under the **Fort Lauderdale principle**: the producers reserve first presentation and the
first global-analysis publication, and specifically reserve first analysis of the TERT knock-down and
alternative-cell-type experiments. Non-overlapping work may be published any time but must cite the
data source. That bears on *publishing* from this substrate, not on using it.

## CORRECTIONS

**1. I shipped a verdict this session that was an artifact, and I withdraw it.** The first run of the
domain probe reported `DOMAIN_BOUNDARIES_INFORMATIVE_ON_SOME_FILES` — real boundaries beating a
shifted-domain null on 2 of 9 files — and a follow-up test reported
`AGGREGATE_SEPARATES_AT_MATCHED_COUNT`. **Both are wrong and both are now withdrawn.**

η²'s null expectation is `(occupied_groups − 1) / (assigned_rows − 1)`. My shifted null preserved the
domain *count* but not how many domains end up *occupied* nor how many elements land in one at all —
and translated domains capture fewer elements, which raises their floor. So "excess over shifted"
was measuring **real-floor minus shifted-floor**, i.e. occupancy. The 2-of-9 split was the seven
single-experiment files having low floors (0.091–0.107) against shifted means of 0.129–0.134, and
the two aggregate files having high floors (0.1355, 0.1609) that sat at or above theirs.

**This is the same defect I had retracted from the bin comparator twenty minutes earlier** — the
size-matched fixed bins occupied 1.33–1.82× more groups than the domains, so "fixed bins beat real
domains" was also count-inflated and is also withdrawn. That makes it **three instances of η²
rising mechanically with group count in this project, two of them inside one session**. The lesson
the curve already recorded ("96% of the headline number is design inflation") did not transfer to a
*comparator* until it bit twice more.

The correction is pinned, not asserted: the membership-shuffle null lands on the analytic floor to
within 0.0006 on all nine real files, and `--self-check` now fails if η² on pure noise does not.

**2. "Single-base variants" was wrong about the satMut library.** Measured ref>alt shapes include
(2,1), (3,2), (4,3), (5,4), (6,5), (2,3) and (3,4) — indels of several lengths — which is why
BCL11A shows 8.9 distinct variants per position where four is the single-base ceiling.

**3. The GEO `cell line` field on those 24 samples is a trap.** It reads
`cell line: Saturation mutagenesis MPRA library` / `cell type: 10-beta Electrocompetent E. coli`.
That is the plasmid **cloning host**. The assay cell line lives on the count GSMs; three checked
(BCL11A, HBB, GP1BB) are all **HEL 92.1.7**, and 21 are unchecked.

**4. "Third INDEPENDENT route" was an over-claim of my own, and it propagated.** Fixed bins and
contact domains are two groupings of ONE cohort — the same 98,332 K562 lentiMPRA elements — so the
three figures are two views of one assay plus one genuinely separate assay (ENCODE tiled H3K27ac),
never three independent routes. Corrected in place below. The same sentence reached the main ledger
as Action Log row 692 and is corrected there by row 693; `wiki/regulatory_locus_confound_curve_2026-12-01.md`
never made the claim and needs no correction.

## THE RESULT: a real domain definition behaves like any contiguous window

ENCODE Arrowhead `contact domains` for K562 GRCh38 — the same cell type as the lentiMPRA substrate —
scored against the 98,332-element cohort, elements assigned to the **smallest containing** domain
(these nest; they do not tile), elements in no domain excluded and counted.

| file | source | domains | occupied | assigned | η² | floor | **excess** |
|---|---|---|---|---|---|---|---|
| ENCFF967NTN | experiment | 4,904 | 4,815 | 44,917 | 0.1278 | 0.1072 | **+0.0206** |
| ENCFF126GED | experiment | 4,348 | 4,274 | 40,949 | 0.1256 | 0.1044 | **+0.0213** |
| ENCFF138SPA | aggregate | 10,750 | 9,933 | 73,284 | 0.1592 | 0.1355 | **+0.0236** |
| ENCFF549OBE | aggregate | 16,363 | 13,911 | 86,478 | 0.1851 | 0.1609 | **+0.0242** |
| ENCFF303JSE | experiment | 6,080 | 5,988 | 64,760 | 0.1171 | 0.0925 | **+0.0247** |
| ENCFF669JRU | experiment | 9,097 | 8,041 | 80,572 | 0.1248 | 0.0998 | **+0.0250** |
| ENCFF173VDJ | experiment | 5,934 | 5,865 | 62,728 | 0.1188 | 0.0935 | **+0.0253** |
| ENCFF271SAF | experiment | 5,703 | 5,645 | 62,243 | 0.1161 | 0.0907 | **+0.0254** |
| ENCFF523ADY | experiment | 6,441 | 6,346 | 66,467 | 0.1214 | 0.0955 | **+0.0259** |

**All nine files land in +0.0206 to +0.0259, and 0 of 9 beat their own floor-corrected shifted
null.** Every value sits inside the band the fixed-width curve measured across a 500-fold range of
locus sizes (1.3%–2.9%). Verdict `DOMAIN_BOUNDARIES_BEHAVE_AS_ANY_CONTIGUOUS_WINDOW`.

So **the one open avenue both 2026-12-01 memos named is now closed, and it closed negative.** Both
recorded the same caveat — *"a real domain definition (TADs, insulator boundaries) could carry
structure that an arbitrary bin boundary splits"* — and it does not. This is the **third
measurement landing at ~2%, and the three are NOT independent**: fixed bins (+0.0208) and contact
domains (+0.021 to +0.026) are two GROUPINGS OF THE SAME 98,332-element K562 lentiMPRA cohort, and
only ENCODE tiled H3K27ac (+0.0214) is a separate assay. All three are η² while the bar's statistic
is Spearman, and all three measure the locus confound AVAILABLE TO CANCEL — not whether any
predictor explains within-locus variation, which remains the arm's actual question.

All nine released files were scored rather than one chosen: `preferred_default` is True on three and
two of those sit in one experiment, so it is not a selection rule.

**Scope, and it is binding.** lentiMPRA measures a 200 bp element on an **episome**, outside its
native chromatin, while a contact domain is a property of the endogenous genome. A null here says
the 3D domain a sequence *came from* does not predict how it behaves on a plasmid. That is a
statement about this assay, **not** evidence that endogenous domains lack structure — and a positive
would have been the surprising direction.

## THE VARIANT SERIES: design acquired, activity not

GSE126550 (Kircher 2019), 24 elements, 46 files, 66.3 MB, every file size-verified and gunzipped to
EOF. **The 12.5 GB trap is named in the fetcher so nobody re-finds it:** the series-level `suppl/`
directory lists *only* `GSE126550_RAW.tar` at 12,457,369,600 bytes, so the obvious route downloads
12.5 GB to reach 66 MB. The per-sample directories expose each file individually.

**What is on disk is the library design, not the measurements.** `*.variants.txt.gz` is a
barcode-to-variant map — a 15 bp barcode plus optional `ELEMENT:POS:REF>ALT` specs — with **no
activity column anywhere**. Per element it carries 1,238–5,364 distinct variants over 188–602
positions against a 227–641 bp reference, so **the bar's 30-row floor is cleared on every locus**,
which no prior substrate managed at a fine grouping (lentiMPRA kept 0.2% of its substrate at 100 kb).

**Three routes to the activity table were tried and all failed:** the `satMutMPRA` app at
kircherlab.bihealth.org is **Shiny**, so downloads are session-bound over a websocket with no static
URL; the Nature supplementary is two PDFs and no data table; MaveDB returns `[]` for the experiment
search and unrelated protein assays for "Kircher". Three routes failing is evidence about three
routes, not proof no static URL exists. The remaining GEO route is 174 per-barcode DNA/RNA count
tables (the tar's contents) plus a reimplementation of the authors' linear model.

**And the decisive design fact, from the authors' own column documentation:** `Value` is the *"log2
variant expression effect derived from the fit of the linear model (coefficient)"* — **already
relative to the reference allele**. Element-level η² on `Value` is therefore **≈0 by construction**,
because each element's effects are centred on its own reference, which removes exactly the
between-element main effect η² measures. **This substrate cannot produce a fourth row for the ~2%
table**, and quoting one would measure the column's definition rather than any biology.

Why reconstruction is not small: **a barcode commonly carries more than one variant** — 99.3% of
BCL11A rows, 13.9% of HBB's, 13.9%–99.3% across the set. Per-variant effects must be deconvolved
across barcodes with overlapping mutation sets, which is what the linear model is for.

Library depth varies ~100×: median tags per variant runs 2 (BCL11A, with 2,508 of 5,364 variants on
a single tag) to 197 (ZRS). BCL11A is a quality outlier, not a typical element.

## Also found, unopened until now

`data/mpra_gse108535/GSE108535_sigma70_variant_data.txt.gz` has been on disk since 2026-11-17 and
nothing referenced it: 10,898 rows of a bacterial σ70 promoter library with a `Background` column,
i.e. a within-background variant series with activity (`RNA_exp_average`) already present. Bacterial
rather than human regulatory, so off-target for this arm — recorded so it is not re-discovered a
third time.

## Honest limits

* **Nothing was scored.** Both acquisitions stop at structure and schema.
* Arrowhead domains are one caller on one cell type. A **CTCF/insulator-anchored** partition is a
  different definition and is **not** tested here.
* 12.1%–58.4% of elements fall in no domain depending on the file, and are excluded — pooling them
  would have manufactured one enormous locus.
* The shift null wraps modulo the per-chromosome *domain extent*, not true chromosome length.
* η² is variance-explained; the bar's statistic is Spearman-based. Same direction, not one scale.
* satMut variant counts are **map keys**, not usable measured rows — they establish the floor is
  cleared and should not be quoted as a multiple of it.
* Replicate grouping (`LDLR`/`LDLR.2`, `SORT1`/`SORT1.2`/`SORT1-flip`) is inferred from **name
  stems only** and is unconfirmed; `SORT1-flip` suggests a reversed-orientation construct, which
  would be a different condition rather than a replicate.
* `n_unparsed_specs` is non-trivial on four elements (83,715 spec occurrences on BCL11A, 68,616 on
  MYCrs11986220) because the parser admits only ACGT/`-` alleles. Counted and excluded, never coerced.

Frozen five byte-unchanged; the acceptance bar was read for its 30-row floor and nothing else.
