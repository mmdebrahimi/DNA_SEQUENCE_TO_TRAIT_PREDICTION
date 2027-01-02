# The regulatory acceptance bar is AMENDED and RATIFIED — it can now return a graded verdict

<!-- doc-status: active -->
<!-- recheck-after: 2027-01-13 -->
record: regulatory-bar-amendment-2026-12-01
authority: delegated user authority, 2026-12-01 (verbatim: "Author and ratify the three-item
amendment. but use your best judgement.")
artifacts: `wiki/regulatory_activity_acceptance_bar.json` (amended; pre `5ea5e8ed`, post `325dafca`) ·
`wiki/regulatory_bar_satisfiability_2026-12-01.json` (the independent reachability re-probe) ·
`scripts/amend_regulatory_activity_bar_2026-12-01.py` (the writer, which refuses to run twice)
supersedes: the hold recorded in `wiki/regulatory_arm_c_decision_2026-12-01.md` — its trigger was
an authorisation event, and the authorisation came the same day

## RECHECK 2026-12-30 -- THE CHAIN BELOW STOPS ONE AMENDMENT SHORT, AND THE HEADLINE IS NOW WRONG

Due 2026-12-15, run 15 days late because this header was BARE front-matter the overdue detector
could not read (fixed 2026-12-29, commit 556c4389).

**This memo already corrects itself once, for the 2026-12-02 reversal. There was a THIRD amendment on
2026-12-06 and this memo records it zero times.** Measured today:

| state | bar sha256 | `panel_order` |
|---|---|---|
| pre-amendment | `5ea5e8ed` | (as recorded below) |
| this memo's post-state (12-01) | `325dafca` | 5 members |
| the 12-02 reversal it corrects to | `a62c1af9` | 5 members |
| **LIVE, measured 2026-12-30** | **`6e60e1de`** | **`['gc_content', 'kmer_ridge']`** |

The live file carries `amended: 2026-12-06`. So the chain below is **two states stale**, not one.

**THE TITLE IS THE PART THAT IS WRONG.** It reads "it can now return a graded verdict". The 12-06
amendment (`scripts/amend_regulatory_activity_bar_2026-12-06.py`) retired `locus_label_shuffled` from
`panel_order` and says in its own docstring: *"IT DOES NOT MAKE THE ARM GRADE. `kmer_ridge` stays in
`panel_order` and is still the hardcoded"* primary. Confirmed by running the grader on 2026-12-29:
`scripts/regulatory_arm_grade_from_cache.py` returns `REFUSED_PRIMARY_IS_ITS_OWN_BASELINE`. **The arm
has never graded anything and still cannot**; the blocker is a PRODUCER defect (supply a learned
primary), not a bar defect, and needs no further threshold edit.

**The threshold moved, and it moved DOWN.** Retiring `locus_label_shuffled` drops the binding threshold
from 0.2976 to 0.2884 -- the 12-06 script names this a LOWERING outright, and the reason is that the
retired member was the wrong KIND of quantity: it permutes the GROUPING rather than the predictor, so
its conditioned figure converges on the pooled statistic. Every `0.2976` below describes a threshold
that is no longer binding.

**Its cited reachability artifact is superseded too, and the probe PROVED it is not inert.** Comparing
all five satisfiability artifacts with the date field excluded: 12-01 and 12-02 are byte-identical in
content (`ada21b4f`), 12-14 and 12-29 are byte-identical to each other (`ad7916f8`), and the two groups
DIFFER. So the probe did not notice the 12-02 reversal (correctly -- it changed no reachable outcome)
and DID register the 12-06 amendment. `wiki/regulatory_bar_satisfiability_2026-12-01.json`, named at the
top of this memo, therefore describes a PRE-12-06 bar.

**WHAT STANDS.** The amendment this memo authored and ratified did happen, under the delegated authority
quoted in its header, and the 12-06 change is a CORRECTIVE amendment on top of it rather than a
repudiation of it. The reachability conclusion still holds on the live bar -- re-probed 2026-12-29, all
16 fields identical to 2026-12-14. What does not survive is the title and every `0.2976`.

Everything below is the original text plus its 2026-12-02 correction, unedited.

## HALF OF ITEM (b) WAS REVERSED THE NEXT DAY — read this first

**`tissue_label_shuffled` was RETIRED on 2026-12-02, not left conditional:**
`wiki/tissue_null_infeasible_2026-12-02.md`, bar sha256 `325dafca` -> `a62c1af9`. The
conditional judgement recorded below assumed the control was AVAILABLE in the design this
amendment pinned. It is not: the contracted control requires rows inside a locus to be
distinguished by tissue, which is the reading this amendment REJECTED, and under the reading it
pinned every locus group holds exactly one cell type so there is nothing to shuffle. **This
memo also named the wrong blocker** — it says the metric lacking a tissue argument is what
stops the member, and that was wrong when written: a null reaches the statistic by perturbing
something the metric already consumes. Item (a) and item (c), and everything else below, stand.
**Consequence: the bar now has NO tissue control at all, so no verdict it returns carries a
tissue-specificity claim.**

## WHAT A READER MUST NOT TAKE FROM THIS

**No model has been scored. This is not a result.** The amendment makes the bar *gradable*; it
grades nothing by itself. There is still no candidate human regulatory-activity predictor scored
against this bar, and the next person to score one is the first.

**The amendment is NOT outcome-neutral, and the bar says so in its own record.** It makes
`REGULATORY_SIGNAL` reachable for the first time. The 2026-11-28 amendment could honestly claim its
additions "can only constrain"; this one cannot, and reusing that wording would have been false.
The record states the narrower things that *are* true, and names the part a sceptical reader should
attack first (item (a) pins the reading under which the primary is estimable at all).

## THE THREE ITEMS, AND THE JUDGEMENT IN EACH

**(a) `locus` is now DEFINED.** The bar never said what a locus is, and the hole was
outcome-determinative: under one reading the primary is estimable, under the other every
sequence-only predictor is constant within its locus and the primary is *undefined*.
`primary_measurement.locus_definition` pins the ladder rule the 2026-11-30 run had already declared
and used — the finest bin in (50 kb, 100 kb, 500 kb, 1 Mb) whose share of the substrate in
floor-clearing loci exceeds 0.50 — a function of coordinates and row counts only. It returns
**500 kb** on the K562 lentiMPRA coverage table, which is re-derived by test from the committed
figures, so the already-measured 0.2976 threshold stands without a re-score. The rejected reading is
recorded beside it rather than left to a later reader.

**(b) The two inert members are settled, and NOT the same way.** `mean_profile` is **retired**: it
is constant within every locus by construction, so its within-locus residual is identically zero and
no substrate revives it — and the constraint it existed to impose is *subsumed*, because the primary
already residualizes both variables by locus mean. Retiring it removes a duplicate of the primary's
own definition, not a control. `tissue_label_shuffled` is **made conditional**, not deleted:
required on a substrate carrying 2 or more cell types, waived on one cell type where there are no
labels to permute. Deleting it would have discarded a real control permanently to fix a
substrate-specific blockage.

**(c) The pooling contradiction is resolved by KEEPING the limit.** `honest_limits[3]` ("Cell types
are reported separately and are never pooled") stands, and its consequence is now written down:
the ENCODE tiled H3K27ac design is **not** a permissible panel route, because its 30 tracks are 30
distinct tissues each from a distinct donor, so a 100 kb region group pools cell types and tissue is
one-to-one confounded with donor. Relaxing the limit would have admitted a previously-forbidden
design; keeping it forecloses one.

## WHY THE OBVIOUS PROOF OF OUTCOME-NEUTRALITY WAS VACUOUS, AND WHAT REPLACED IT

The plan was to score the committed 2026-11-30 panel under the amended bar and show the verdict is
`NO_CONDITIONED_SIGNAL`. **That proves nothing.** On that run the primary *was* `kmer_ridge`, which
is also a panel member, and the comparison is a strict `>` — so a member fails against itself
whatever the amendment did. The negative would have arrived for a reason unrelated to the change.

What replaced it is checkable against the committed record:

* **The comparison set is unchanged.** The members the amendment kept are *exactly* those that
  carried a usable figure on 2026-11-30 — `gc_content` 0.1771, `kmer_ridge` 0.2884,
  `locus_label_shuffled` 0.2976. The two it removed are *exactly* those whose `within_locus` was
  null (`UNSCORABLE_ZERO_VARIANCE_PREDICTOR` and `ABSENT_NO_SUBSTRATE`). Both directions are
  asserted, so the check cannot pass by both sides being wrong together. No threshold was dropped
  and none was added.
* **The bar now decides, and on the right number.** With the three measured values as the panel, a
  synthetic observed statistic 0.001 *below* 0.2976 returns `NO_CONDITIONED_SIGNAL` and 0.001
  *above* returns `REGULATORY_SIGNAL`, both at `primary_decision`. Fixtures only — no predictor was
  scored and no verdict artifact was written.
* **An independent tool agrees.** `scripts/regulatory_bar_satisfiability_probe.py`, written
  2026-11-29 *before* this amendment, now reports **3 of 3 members scorable, 0 unreachable
  outcomes, `satisfiable_as_written: true`** against its prior 3-of-5 and INDETERMINATE-only
  verdict.

## THE NEW GATE CANNOT BE WAIVED SILENTLY

The conditional member is enforced inside the bar's **first** check, so `check_order` and `outcomes`
are byte-identical — a separate check row would have changed a key every other guard pins, to
express a condition that routes to the same pre-registered outcome.

**The cell-type count is a required input and is never defaulted.** A default of 1 would waive a
mandatory control on every run, and in the output that is indistinguishable from the control having
passed. An absent count is a refusal (exit 4). A non-integral count is also refused rather than
truncated — `int(1.5)` is 1, which is precisely the value that buys the waiver, and **that defect
was live until a test caught it**, the same class as the non-integral group floor this scorer
already refused.

A single-cell-type verdict therefore carries a waiver that is *visible in the detail string* and a
new honest limit saying such a verdict makes **no tissue-specificity claim**. On a multi-cell-type
substrate the member is required and currently **unsatisfiable**, because the metric takes no tissue
argument — so a multi-cell claim remains ungradable, and a code gap is not treated as a reason to
waive a control.

## THE AMENDMENT MADE FIVE LATENT WRONG-VERDICT PATHS LIVE, AND THEY ARE CLOSED IN THE SAME CHANGE

This was not foreseen when the amendment was written; it was found by running
`scripts/regulatory_scorer_airtightness_probe.py` afterwards, and it is the most important
side effect of the change.

That probe was written 2026-11-29 and its own header records why its findings were tolerable then:
*"on the LIVE configuration `panel_complete` fails first on `tissue_label_shuffled`, so most of the
INPUT family is LATENT rather than live."* **The amendment removed exactly that shield.** By making
the panel satisfiable it also made every unvalidated-input path reachable — on a bar that can now
return `REGULATORY_SIGNAL`. Measured: **five** input-family cases returned a wrong positive before the
hardening and all five now refuse.

**The probe's own headline fell from 8 to 2, and that figure needs care rather than quoting.**
Its `wrong` flag is DECLARED per case, not derived from the verdict — deliberately, so the
tally is not inflated by cases whose verdict is right for a loose reason. That made it stale in
the other direction: the 8 included `min_n = 2`, which had been refusing since 2026-11-29, and
two BAR-family cases that were never latent at all. So the honest statement is **five paths
made live and closed**, with **two still open** — the `--bar <substituted file>` family, which
needs an operator to grade against a pre-registration that is not the canonical one, whose
bytes are pinned by test. The six stale declarations were updated with the fixes.

Closed, each because it manufactured a false positive rather than merely a loose type:

* **The observed statistic is validated once, before any check reads it.** `json.loads` accepts the
  bare literals `Infinity` and `NaN`, and `float(True)` is 1.0 — so `within_locus: Infinity` or
  `true` cleared the null and exceeded every panel member. It must now be a finite real in
  **[-1, 1]**, which is the bar's own bound: the primary measurement is a Spearman correlation, so
  a magnitude above 1 is a malformed record, not a strong result.
* **A panel of booleans reads as UNSCORED, not as scored at zero.** `bool` subclasses `int`, so a
  panel of JSON `false` presented as five members sitting at 0.0 — which any positive observed
  beats.
* **An absent thin-locus count is refused, not read as zero.** A missing `n_loci_below_min` was the
  single value that makes any substrate look clean.
* **A record that contradicts itself about thin loci is refused.** `n_loci_below_min: 0` while
  `below_min` enumerated two loci: two fields of one record disagreeing, with only the summary
  read.

The probe's own `wrong` declarations were updated with the fixes, because they are declared per
case rather than derived from the verdict — leaving them would have overstated the live exposure by
six and made its headline false in the reassuring direction. Its single-cell-type record also
needed the new count field: without it every case refused at the conditional gate and the probe's
controls went uniformly `REFUSED(4)`, which is a diagnostic wearing the costume of a finding.

## DISCIPLINE

Every decision-bearing key is asserted byte-identical by the writer as it writes: `question`,
`outcomes`, `check_order`, `secondary_measurements`, `refused_comparisons`, the no-numeric-tolerance
rule, the draw count, `frozen`/`frozen_before`, the primary's definition/function/group/floor, and
the 2026-11-28 amendment record, which is **kept beside** the new one rather than replaced.
`honest_limits_fixed_in_advance` is **append-only**, so index 3 still means what every other
artifact cites it by. `forecast` is deliberately untouched: it is the audit record of a prediction
that put 0.9 of its mass on outcomes that were then unreachable, and rewriting it would destroy the
finding. The writer refuses to run against a bar whose hash is not the one it was written against.

**137 regulatory tests pass** (plus one pre-existing xfail), including 36 written for this
amendment — 22 on the three items, 12 on the input paths it made reachable, and 2 on the
command-line seam that supplies the cell-type count.

**Eleven pre-existing tests across four files** pinned the pre-amendment state and were changed
deliberately rather than relaxed, and two shared fixture factories gained the new required
field. Two are worth naming. The inert-member path now *injects* inertness onto a live member,
so the guard still demonstrably fires even though no current member is inert. And a five-name
panel literal that survived the amendment GREEN while naming two retired members — a superset
still satisfies an `all()` — is now derived from `PANEL_MEMBERS`. One test written for this
amendment was itself vacuous (`declared != declared | {x}`, true for any set) and was replaced
with a predicate run against three simulated disagreements. The frozen five are byte-unchanged and the active
prospective lock still verifies; the acceptance bar is in no lock manifest.

## HONEST LIMITS

* **Authored after the baselines were scored.** The panel figures 0.2884 and 0.2976 were known on
  2026-11-30, before this was written. No *candidate model* has been scored, which is the sense in
  which `frozen_before` is still literally true — and it is a narrower claim than the bar's original
  freeze implied.
* **The locus rule is pinned, not validated.** That 500 kb is what the rule returns is checked; that
  500 kb is a *good* locus scale is not. At that grouping the conditioned statistic sits within
  0.0074 Spearman of the pooled one, which is now an honest limit in the bar: clearing this bar on
  that substrate is not evidence the conditioning did substantial work.
* **The tissue axis is still unreachable in code, and for TWO reasons rather than one.** The
  metric takes no tissue argument; and `tissue_label_shuffled_null` permutes labels WITHIN a
  locus, while this amendment requires the null to permute cell-type labels ACROSS separately
  reported per-cell-type scores — because `honest_limits[3]` forbids pooling cell types inside
  a locus group. So that member needs a new null as well as a new metric signature. The first
  draft of this record named only the first blocker; both are now in `UNREACHABLE_MEMBERS`.
* **The cell-type count has no producer, and that was nearly a silent wall.** The count is a
  property of the substrate, but the canonical producer of the record the scorer grades is
  `regulatory_association(signal, predicted, loci)`, which has no tissue argument and cannot
  emit it. Requiring it in the record alone would have left the amended bar gradable only from
  hand-built JSON — "gradable" in principle and refused on every real run. The operator now
  states it as `--n-cell-types N`, which is stamped onto the record, and a flag contradicting a
  count already in the record is refused rather than reconciled. Found by grepping for
  producers after the fact, not by design.
* **No outcome was added for a degenerate predictor.** The metric refuses that case itself, so the
  bar never receives a NaN to grade.
