# The locus confound is ~2% on BOTH substrates — so this is a finding about the bar

<!-- doc-status: active -->
<!-- recheck-after: 2027-01-13 -->
record: encode-tiled-confound-2026-12-01
artifact: `wiki/encode_tiled_confound_2026-12-01.json`
rebuild: `uv run python scripts/encode_tiled_confound_probe.py --regions-per-chrom 30 --out wiki/encode_tiled_confound_2026-12-01.json` (resumes from `wiki/.encode_tiled_checkpoint.jsonl`; ~2 h from cold)

## RECHECK 2026-12-30 -- ARTIFACT AND PROSE AGREE; THE PROBE WAS DELIBERATELY *NOT* RE-RUN

Due 2026-12-15, run 15 days late (bare front-matter the detector could not read; fixed 556c4389).

**What was checked.** `wiki/encode_tiled_confound_2026-12-01.json` is present (3,064 B) and its stored
numbers match this memo's prose: verdict `REGION_CONFOUND_COMPARABLE_TO_LENTIMPRA`,
`lentimpra_excess_at_100kb` **0.0208**, `encode_region_excess` **0.021432**, `ratio_to_lentimpra`
**1.03**. So "~2% on BOTH substrates" is exactly what the artifact says, and the two figures come from
two unrelated assays rather than one number quoted twice.

**What was NOT checked, stated plainly.** This memo's own rebuild line says the probe takes **~2 h from
cold**, which is heavy work that does not belong on this laptop under the standing compute rule. It was
not re-run, so this discharge rests on ARTIFACT PRESENCE plus INTERNAL CONSISTENCY -- strictly weaker
than the sibling `regulatory_locus_confound_curve_2026-12-01`, whose one-minute probe was genuinely
re-executed today and reproduced bit-for-bit.

**That is why this interval is a fortnight and its siblings' are six weeks.** The interval tracks how
strongly the claim was verified, not how much anyone trusts it. A full re-measurement belongs on a
server or a Kaggle session, not here.

One limit of the artifact worth keeping in view, in its own words: the bands measure **materiality, not
detectability** -- "detectability is near-automatic at this n".

Original text below, unedited.

## THE RESULT: two unrelated assays, the same ~2% confound

| substrate | geometry | rows | genuine locus-confound excess |
|---|---|---|---|
| lentiMPRA K562, 100 kb regions | locus = region, row = element | 98,332 | **+0.0208** |
| ENCODE H3K27ac, 100 kb regions | locus = region, row = (200 bp bin × tissue) | **1,350,000** | **+0.0214** |

**Ratio 1.03.** Verdict `REGION_CONFOUND_COMPARABLE_TO_LENTIMPRA`.

These are not two views of one dataset. One is an **episomal reporter activity** readout of 200 nt
constructs; the other is an **endogenous chromatin mark** measured in 30 donor tissues. Different
assay, different biology, different row geometry, 14× the rows — and the fraction of variance the
locus mean explains lands within 3% of the same value.

**So the bar's conditioning premise fails on both substrates available to this project.** It is no
longer a lentiMPRA property, a grouping artifact, or a consequence of the 30-row floor. Conditioning
on locus removes about 2% of variance, and that is what the arm's central methodological protection
is protecting against.

## THE METHOD VALIDATED ITSELF, and this is worth as much as the number

The two measurements had **wildly different design inflation**, and the excess statistic absorbed it:

| | groups | rows | raw η² | size-matched null | excess |
|---|---|---|---|---|---|
| lentiMPRA @ 100 kb | 19,874 | 98,332 | 0.2231 | **0.2023** | +0.0208 |
| ENCODE tiled @ 100 kb | 90 | 1,350,000 | 0.0215 | **0.0001** | +0.0214 |

The null differs by a factor of roughly **2,000** — 91% of the lentiMPRA raw value was design
inflation (19,874 groups for 98,332 rows, a median of four rows per group), against essentially none
for ENCODE (90 groups for 1.35M rows). **Two measurements whose inflation differs 2,000-fold agree
on the excess to within 3%.** That is the size-matched null doing exactly the job it was built for,
demonstrated rather than argued.

Had either been reported raw, the comparison would have read as *"lentiMPRA has 10× the locus
confound of ENCODE"* (0.2231 vs 0.0215) — a conclusion that is purely an artifact of how many groups
each grouping produced.

## The tissue axis is not the hidden confound either

Track (tissue) grouping: excess **+0.0023**, an order of magnitude *below* the region effect, and
`track_effect_dominates_region_effect` is **False**. So global tissue level explains almost nothing
in these windows. That closes a worry worth having had — if tissue had been the larger confound, a
region-conditioned statistic would have been cancelling the smaller of two — and it also says the
tissue axis is not where signal lives at 200 bp resolution.

Substrate quality was clean: **45,000 bins × 30 tracks, zero bins dropped** below the 25-track
minimum, so every bin carried the full tissue panel.

## THE INVERSION THIS FORCES — the statistic the bar forbids is barely worse than the one it requires

The bar labels pooled Spearman *"reported as inflated"* and forbids it as a headline. Measured, on
the 2026-11-30 score, de-confounding moved the best baseline from pooled **0.2958** to within-locus
**0.2884** — an inflation of **0.0074**, consistent with a ~2% locus confound.

So the quantity the bar refuses to report differs from the quantity it mandates by under a hundredth
of a Spearman. **The de-confounding is close to a no-op on any substrate here.** That does not make
the bar wrong — it was a sound precaution against a confound that turns out to be small — but it
does mean the arm's conditioned statistic cannot be meaningfully *better* than the pooled one, and
the honest framing of any future result is "pooled, with inflation measured at under 0.01" rather
than "conditioned, therefore trustworthy".

## What geometry WOULD have a large locus effect — and it is not on disk

The conditioning has real work to do where a locus is **one element and the rows are its own
variants**: there the locus main effect is that element's baseline activity, which is large, and
within-locus variation is sequence variation by construction. That is the constructed-variation
regime this project has already validated elsewhere (the forward cell, ρ 0.35–0.76).

**Checked, not assumed:** `data/mpra_human/Table S7 - joint lib design.xlsx` ("joint library") is
one row per element, the same shape as S3 — `WTC11_seq1000_F` style names, one 200 bp interval each,
no variant series. So that geometry is **not available on this host**, and reaching it is a data
acquisition question, not a regrouping or a code question.

## Honest limits

* **NO SEQUENCE, so no predictor was scored.** There is no hg38 FASTA on this host; no GC or k-mer
  feature was computed on these bins. This measures substrate STRUCTURE only.
* **~2% is not zero.** Both substrates exceed their nulls, so a real locus-scale signal exists. The
  claim is that it is *small*, not absent.
* **η² is variance-explained; the bar uses Spearman.** They corroborate in direction and are not on
  one scale, which is why the pooled-vs-within Spearman gap (0.0074) is quoted separately rather
  than converted.
* **Regions are evenly spaced interior windows** derived from each file's own chromosome sizes — a
  coverage sample, not regulatory elements, and three chromosomes only.
* **Most bins in a 100 kb window are inactive background**, so within-region variation here is
  substantially "is this bin in a peak", an easier question than ranking elements.
* **A domain-aware grouping is still untested.** TADs or insulator boundaries could carry structure
  that an arbitrary 100 kb boundary splits. That remains the one open avenue and it needs data.

Frozen five and the acceptance bar byte-unchanged; the bar was not read by this probe at all.
