# The regulatory arm's substrate, and the row definition that made it unscorable

<!-- doc-status: active -->
<!-- recheck-after: 2027-02-10 -->
record: regulatory-substrate-measurement-2026-11-29
amended: 2026-11-30

## CORRECTION 2026-11-30 — READ THIS BEFORE ANYTHING BELOW IT

**This memo's original headline was "the regulatory arm has a gradable substrate" and its opening
line was "the frozen bar was never the problem." Both are now known to be misleading, and the
specific way they mislead is the most important thing in this file.**

The substrate does clear the floor. That is measured and it stands. But clearing the floor does not
make the arm gradable, for two reasons measured on 2026-11-30:

**1. The floor is not a discriminating gate on this substrate.** All 60 MATCHED RANDOM windows in
`wiki/encode_rows_per_locus_on_elements_2026-11-29.json` also return 30 rows. On genome-wide
continuous signal tracks the row-count floor is satisfied by any interval at all, so it measures
COVERAGE, not whether a locus is an element or whether anything there needs explaining.
`FLOOR_REACHABLE` is a weaker claim than it reads.

**2. A SEQUENCE-ONLY PREDICTOR IS STRUCTURALLY UNSCORABLE ON THIS DESIGN, and that — not the
substrate — is what was blocking the arm.** A locus here was one genomic interval and its 30 rows
were 30 TISSUES of that interval, so the DNA is byte-identical in every row of a locus. Any
predictor that is a function of sequence alone therefore emits one number per locus, repeated 30
times; residualizing by the locus mean makes its within-locus residual identically zero, and
`regulatory_association` refuses it as `UNSCORABLE_ZERO_VARIANCE_PREDICTOR`. This is the same
mechanism that already makes `mean_profile` vacuous — it was never a quirk of one panel member, it
disqualifies the entire predictor class on this row definition.

Measured rather than argued, on the real per-locus values from the 60-element run (1,800 rows / 60
loci / 30 rows each): a **sequence-only** predictor returns `UNSCORABLE_ZERO_VARIANCE_PREDICTOR`
with no number; a **tissue-aware** predictor on the same signal and the same loci returns `SCORED`,
within-locus −0.035. Only whether the prediction varies inside a locus differs.

**3. So the 2026-11-26 remedy could never have worked, and this memo helped carry it.** That note
said *"acquire or find a true multi-tissue/multi-biosample assay."* More tissues raise rows-per-locus
from 2 to 30 and leave within-locus **sequence** variation at exactly zero. The ENCODE acquisition
satisfied the rule being measured and not the thing that was blocking.

**4. The substrate that makes the arm scorable was already on disk and had been since 2026-11-16.**
Measured 2026-11-30: HepG2 carries **61,463** elements with activity, K562 **98,332**, and only
**7,321** are measured in BOTH. The 2026-11-26 probe used the *shared* set because it needed two
tissues per element, which is exactly where "2 rows per locus" came from. Define a locus as a
genomic REGION and let the rows be the many DISTINCT ELEMENTS inside it, and with K562 alone
(all 98,332 joined to hg38 coordinates, 100%, none unjoined): at **500 kb, 1,251 loci hold ≥30
elements covering 52.5%** of the substrate; at 1 Mb, 1,422 loci covering 83.5%; at 100 kb only 5
loci, 0.2%. Nothing needed acquiring.

**What this does NOT retract.** The ENCODE measurement is correct and re-usable the day a
tissue-aware model exists. The bigWig reader, the grade-time floor enforcement and the declaration
of both inert panel members all stand. The bar's pins held and the frozen five were never touched.

**What it does retract:** the claim that the substrate was the blocker, and with it the framing that
one more acquisition would unblock the arm. The blocker was the ROW DEFINITION, which is ours and
costs nothing to change. Everything below this block is the 2026-11-29 text, kept as written.


## RECHECK DISCHARGED 2026-12-30 -- both claims HOLD, and the interval is deliberately LENGTHENED

Due 2026-12-13 and run 17 days late, because this document declared its header as BARE front-matter
and `doc_validity`'s patterns require the `<!-- ... -->` wrapper, so the overdue detector could not
see it at all (fixed 2026-12-29, commit 556c4389; it was one of EIGHT, SEVEN of them overdue).

**Both load-bearing claims re-verified, each against a different kind of evidence:**

1. **The structural claim reproduces LIVE.** On this memo's own 60-loci x 30-rows shape,
   `regulatory_metric.regulatory_association(signal, predicted, loci)` returns
   `UNSCORABLE_ZERO_VARIANCE_PREDICTOR` with NO number for a sequence-only predictor (one value per
   locus, repeated) and `SCORED` with a within-locus figure for a tissue-aware one. Only whether the
   prediction varies inside a locus differs, exactly as written.
2. **The data claim is confirmed by a downstream artifact AND by the bytes.**
   `wiki/regulatory_arm_first_score_2026-11-30.json` independently records
   `n_elements_with_activity_joined: 98332` and `n_loci: 1251` at `selected_bin_bp: 500000`, matching
   this memo's 98,332 and its "at 500 kb, 1,251 loci hold >=30 elements". Its `workbook_sha256`
   `cc5164f6...` still matches `data/mpra_human/Table S3 - large-scale lib design.xlsx` byte-for-byte
   (56,198,290 B), so the substrate under both has not moved.

**Why the next interval is ~6 weeks and not the 14 days its siblings use.** A recheck exists to catch
claim decay, and here both decay routes are already closed by machinery rather than by a human date:
the data cannot drift (it is sha256-pinned to an immutable workbook) and the mechanism cannot drift
silently (it is pinned by a PASSING test -- `tests/test_regulatory_arm_first_score.py:172`, with two
sibling files also asserting the status; 56 passed, 1 xfailed on 2026-12-30). A fortnightly human
re-read of a hash-pinned fact is theatre, and theatre in this channel is what trains a reader to
ignore it. **The residual it still covers is the one thing neither pin catches: the TEST itself being
removed or weakened.** That is a real risk and is why the date is lengthened rather than dropped.

**Nothing in the text below is edited.** The 2026-11-30 CORRECTION block stands as written, including
its retraction of the "substrate was the blocker" framing -- re-verifying a claim is not licence to
restate it, and that correction is the most valuable thing in the file.
---

The one unmeasured fact that gated every other decision in this arm is now measured. The frozen bar
was never the problem.

## THE DECISION THAT IS NOW OPEN — and it is one question, not three

Three options were costed yesterday for amending `panel_order`. **Two of the three are now moot and
the third is narrower than it was**, because the gating measurement came back positive.

`tissue_label_shuffled` was declared unreachable on 2026-11-28 with this recorded reason, verbatim
from `dna_decode/eval/regulatory_baselines.py`:

> no scored multi-tissue substrate exists to add one against

**That constraint is now measured FALSE.** The ENCODE substrate carries **23 distinct tissue terms
across 30 distinct donors**, with signal present and varying at every locus probed. So the member is
not permanently inert — it is inert because the metric takes no tissue argument, and the reason that
argument was declined has expired. Adding it is a **code change to a non-frozen module**, not an
amendment to a pre-registered bar.

`mean_profile` is unaffected and stays dead. It is constant within every locus by construction, so
its within-locus residual is identically zero and Spearman against it is undefined. No substrate
changes that, and the primary measurement already residualizes both variables by locus mean — which
is the quantity this baseline was meant to test. It is not a dead baseline awaiting a replacement;
it is a baseline the primary measurement makes vacuous.

**So the remaining authority call is exactly one question:** `panel_complete` requires all five
declared members to carry a figure, and one of the five can never carry one for a reason internal to
the statistic's own definition. Either that member is dropped from the required set, or the bar
reports `INDETERMINATE_PANEL_INCOMPLETE` forever on an otherwise gradable substrate. Nothing
measured here settles that; it is a decision-bearing key of a pre-registered bar.

Two facts bound the decision, and both are now measured rather than argued:

- **No model score exists against this bar.** Zero non-test callers of `regulatory_association`,
  no verdict artifact anywhere in the repo, and `--out` is required before the scorer writes
  anything. The bar's `frozen_before: any human regulatory-activity model score` is therefore still
  literally true, so an amendment now is pre-registration repair, not bar-shopping.
- **The bar is not in any prospective lock.** Both manifests (`prospective_lock_manifest_2026-06-22`,
  `..._2026-08-31`) pin the five AMR frozen-surface files under `surface_sha256`; grepping either for
  "regulatory" returns nothing. Editing this bar has **zero** effect on the prospective validation
  lock.

## CORRECTIONS

**I said the floor semantics "decide the verdict on that substrate". On this sample they do not.**
Yesterday's brainstorm filed C-1 as the critical issue on the grounds that global-refusal and filter
semantics would disagree on ENCODE. Measured: **they agree — both return `SCORED`** — because the
substrate turned out homogeneous across the sampled loci. Every one of the 9 loci received all 30
tracks, so no locus is thin, so there is nothing for the two rules to disagree about.

The issue is not withdrawn: a thin locus still splits them, and a genome-wide regulatory-element
locus set will contain hard-to-map regions that produce one. But **it is demoted from "decides the
verdict" to "live in principle, not demonstrated to bite"**, and the claim that it was
decision-determinative here was wrong. The probe reports both semantics permanently so the
divergence is visible the first time it occurs.

**The margin above the floor is exactly zero, which I had not stated as a finding.** The curated
manifest holds 30 tracks and the bar's floor is 30, so a locus clears only if **all 30** tracks carry
a usable value. One unusable track fails a locus. The substrate ceiling is not 30 — the metadata
census found 4,087 distinct DNase-seq biosamples — but 30 is what is curated, so the current
configuration has no tolerance at all. Reported as `margin_above_floor: +0`.

## WHAT WAS ALREADY ON RECORD — this measurement DISCHARGES a redirect, it does not discover a problem

`NEXT.md` has carried a section headed **"HUMAN LOCUS-CAPABILITY RESULT 2026-11-26 — redirect the
regulatory arm"** since 2026-11-26. It already records *"Loci meeting the `min_n=30` locus floor:
**0**"*, already concludes *"The HepG2/K562 panel cannot answer within-locus across-tissue
conditioning"*, and already names the remedy verbatim:

> acquire or find a true multi-tissue/multi-biosample assay before revisiting the within-locus
> across-tissue metric

So the lentiMPRA blocker and the correct next step were **both on record, in the file this project
designates for in-flight work, three days before** the 2026-11-29 review and brainstorm framed the
substrate problem as a new finding. Those two passes reached the same conclusion by a different
route (the panel-completeness check rather than the locus floor) and presented it as novel. **It was
novel to the reader, not to the record** — the same pattern as ledger row 44, where
`preregistration.validate_bar`'s inapplicability was re-derived after already being recorded.

**What was genuinely missing is narrower and is what this measurement supplies:** the 11-26 redirect
said *acquire or find* such an assay; the ENCODE lane was the candidate; and nobody ever measured
whether it delivers. Its own probe said so in its own status field (`signal_coverage_status:
"UNMEASURED"`). The contribution here is the measurement that discharges that redirect — plus the
two fixes below and the C-1 correction — not the observation that lentiMPRA was inadequate.

Stated plainly because the alternative is a tidier story than the record supports.

## What was measured

`scripts/encode_rows_per_locus_probe.py` → `wiki/encode_rows_per_locus_2026-11-29.json`.

| substrate | rows per locus | loci clearing the 30-row floor | verdict |
|---|---|---|---|
| lentiMPRA, 2 cell types (`human_locus_capability_probe_2026-11-26.json`) | 2 | **0 of 7,321** | `WITHIN_LOCUS_SUBSTRATE_UNAVAILABLE` |
| ENCODE H3K27ac, 30 donor-distinct tissue tracks | **30** | **9 of 9** | `FLOOR_REACHABLE` |

30 of 30 tracks returned usable values. Across-track spread is positive at **every** locus
(sd 0.1794 – 4.0320), so **zero degenerate loci**: the within-locus statistic has real variation
among its rows, which is the second half of gradability and the half lentiMPRA could never have
supplied with 2 observations per locus.

| locus | rows | mean of means | sd across tracks |
|---|---|---|---|
| chr1:62239105-62240105 | 30 | 0.2002 | 0.1794 |
| chr1:124478211-124479211 | 30 | 0.1487 | 0.2022 |
| chr1:186717316-186718316 | 30 | 0.3178 | 0.4158 |
| chr2:60548382-60549382 | 30 | 3.7689 | 4.0320 |
| chr2:121096764-121097764 | 30 | 0.2098 | 0.1970 |
| chr2:181645146-181646146 | 30 | 0.1804 | 0.1935 |
| chr7:39836493-39837493 | 30 | 0.2337 | 0.2110 |
| chr7:79672986-79673986 | 30 | 0.2776 | 0.3117 |
| chr7:119509479-119510479 | 30 | 0.1840 | 0.1811 |

Cost: **1,060 HTTP range requests, 5.8 MB read, nothing downloaded** against a manifest totalling
25.2 GB.

### How it was measured, since the obvious route was closed

`pyBigWig` cannot be built on this host — its `setup.py` shells out for link flags, receives `None`,
and dies on `'NoneType' object has no attribute 'split'`. Downloading tracks instead was not an
option either (25.2 GB against 59 GB free on C:). So `dna_decode/eval/bigwig_reader.py` parses the
bigWig container with nothing but the standard library, reading through an injectable
`read(offset, size)` seam. That seam is what makes it testable: `tests/test_bigwig_reader.py`
assembles a complete valid bigWig in memory — header, chromosome B+ tree, R-tree index, zlib'd
fixedStep section — so **26 tests validate the parser end to end with no network and no fixture
file**, and it was validated offline before being pointed at ENCODE.

**A defect the offline fixture caught, in the fixture rather than the reader:** three tests failed
because the test builder packed the R-tree index header as 52 bytes (`reserved` as u64) when the
spec's is 48 (`itemsPerSlot` u32 + `reserved` u32 = 4+4+8+4+4+4+4+8+4+4). The reader was right per
spec and the fixture was wrong. Worth recording because the failure direction matters: had the
fixture been built to match a buggy reader, the suite would have been green while the reader failed
against real ENCODE bytes.

**No hardcoded coordinates.** Loci are evenly spaced interior windows derived from each file's own
chromosome sizes, read out of its own B+ tree, so nothing asserts an hg38 coordinate from memory.

## The two cheap fixes landed

Both in non-frozen files, both with tests **shown to fire** — the existing 54-test regulatory suite
stayed green across both changes, which is precisely why separate non-vacuity tests exist.
`tests/test_regulatory_floor_and_reachability_fixes.py`, 15 tests.

**C-2 — the locus floor is enforced at grade time.** `_check_group_floor(bar, result)` did not read
`bar` at all. `regulatory_association` takes `min_n` as an ordinary keyword argument, so a record
produced with `min_n=2` was graded as a **pass** whose own detail string read *"every locus meets the
2-row floor"* — a sentence that states the defect and reads as a pass. It now compares
`result["min_n"]` against the bar's `minimum_rows_per_locus` and **raises** `ScoreRefused` (exit 3,
following `_check_permutation_null`'s precedent) when the value is absent, non-integral, boolean, or
different.

It raises rather than returning `False` for a reason worth keeping: `INDETERMINATE_GROUP_FLOOR` means
*"this substrate's loci are too thin"*, a claim about the **data**. A record produced under a floor
the bar never pre-registered is a claim about **provenance**. Filing the second as the first would
publish a substrate finding the substrate never supported. A correct floor with thin loci still
routes to the pre-registered outcome, pinned by test.

The fix is at the grading seam and **not** in a test, because a test that calls the metric itself can
only pin the kwarg the test passed. The pre-existing guard
(`test_the_group_floor_the_bar_names_matches_the_metrics_own_floor`) ties the bar's number to the
module **default** `MIN_LOCUS_N`, and a default is not the value a run used.

**M-2 — `mean_profile` is declared unreachable.** `UNREACHABLE_MEMBERS` named one blocker while the
panel had two; `mean_profile` was unscorable only as a runtime consequence of the metric's refusal, so
it was invisible to any reader who had not actually run it — which is why the composition went
unnoticed. The two entries now carry distinct `kind` values
(`perturbation-not-consumed` vs `metric-refuses-predictor`), because collapsing two mechanisms behind
one undifferentiated flag is the same contradiction `_member_value` was fixed for, and because a
reader who cannot tell them apart will think acquiring data fixes both. It does not: one awaits a
substrate, the other is undefined by construction.

This also closes one of the previously probed wrongly-positive paths: a panel presenting a **number**
for `mean_profile` — impossible from the real producer, so a hand-written or mis-wired input — now
fails `panel_complete` instead of being compared against.

`panel_reachability`'s `reachable` and `reason` keys keep the exact shape both consumers read; `kind`
is purely additive.

## Verified

- 101 passed, 1 xfailed across the seven regulatory test files plus the reader's 26.
- Frozen five **and** the acceptance bar byte-unchanged (`git diff` empty); bar sha256 still
  `5ea5e8edc40edfec492ac156cc85c1c9c183983e895e0d5d36c6fc1a099a58c2`.
- `wiki/data_inventory.{json,md}` and the 38.7 MB `encode_regulatory_cohort_probe_2026-11-27.json`
  deliberately **not** staged — they are the user's files.

## Honest limits

- This measures **row availability**, not that the arm would produce a signal verdict. A locus can
  carry 30 usable rows and still yield no conditioned association.
- **9 loci, 3 chromosomes, one assay** (H3K27ac signal p-value). The loci are evenly spaced interior
  windows, **not regulatory elements**, so a per-locus mean here is not an activity measurement and
  the across-track spread is not an effect size. "Floor reachable" is demonstrated; "floor reliably
  met across a genome-wide regulatory-element set" is not.
- Interior windows deliberately avoid telomeres, where mappability collapses. A real element set
  includes hard-to-map regions, which is where thin loci — and the C-1 divergence — would first
  appear.
- Nothing here generalises to DNase-seq or ATAC-seq, whose file shapes and coverage differ.
- Rows are biosamples, so this is the **across-tissue** reading of "within-locus variation". The
  MPRA reading (rows are elements within a region) is a different design and is untested.
- The margin is zero by construction. Widening the manifest beyond 30 tracks is curation work this
  measurement does not do.
