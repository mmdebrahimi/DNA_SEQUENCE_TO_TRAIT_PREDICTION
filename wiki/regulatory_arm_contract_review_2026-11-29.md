<!-- doc-status: active -->
<!-- measured-on: 2026-12-14 -->
<!-- recheck-after: 2027-01-12 -->

# The regulatory arm's contracts, reviewed — the bar's pins are intact, and its "unsatisfiable" half is DISCHARGED

> **RECHECK DISCHARGED 2026-12-14 — THE TITLE'S SECOND HALF WAS FALSIFIED THIRTEEN DAYS AGO AND THIS
> DOCUMENT STAYED `active` THROUGHOUT.** The `recheck-after: 2026-12-13` marker lapsed by one day and
> `advance_ranker` surfaced it; discharging it found the central claim already dead. Re-run of this
> document's OWN re-runnable probe (`scripts/regulatory_bar_satisfiability_probe.py`, written to
> `wiki/regulatory_bar_satisfiability_2026-12-14.json`): **`satisfiable_as_written: True`, 2 of 2 panel
> members scorable, `unreachable_outcomes` EMPTY, and `REGULATORY_SIGNAL` REACHABLE.**
>
> **The exact date it died, from the dated probe artifacts — not from reasoning:**
>
> | probe date | `satisfiable_as_written` | panel |
> |---|---|---|
> | 2026-11-29 | **False** | gc_content, kmer_ridge, mean_profile, locus_label_shuffled, tissue_label_shuffled |
> | 2026-12-01 | **True** | gc_content, kmer_ridge, locus_label_shuffled |
> | 2026-12-02 | True | gc_content, kmer_ridge, locus_label_shuffled |
> | 2026-12-14 | True | gc_content, kmer_ridge |
>
> So **THE ONE DECISION FOR THE USER below was TAKEN on 2026-12-01**, two days after this was written:
> `mean_profile` and `tissue_label_shuffled` — the two members this document measured as never able to
> carry a figure — were retired from `panel_order`, and `locus_label_shuffled` followed on 2026-12-06 for
> a different reason (wrong KIND of quantity). The decision section is kept VERBATIM below because it was
> correct when measured and it is the record of why those members went; it is **no longer a decision, and
> no longer a blocker**.
>
> **What this does NOT say.** It does not say the arm now returns a verdict. The live blocker moved
> downstream and is a PRODUCER defect: `kmer_ridge` is still the hardcoded stand-in primary, so
> `REFUSED_PRIMARY_IS_ITS_OWN_BASELINE` fires and the arm returns no verdict. Satisfiable-in-principle is
> not satisfied-in-fact. Supplying a learned primary is the open move; no bar edit is needed.
>
> **Why the title was edited rather than the doc marked `superseded`:** everything else here — the
> contract inventory, the corrections, the settled decisions — still stands and was re-verified as
> standing. Marking the whole document superseded would have discarded live content to retire one claim.

> **RECHECK DISCHARGED 2026-12-29 -- NOTHING CHANGED, and that is the result.** `advance_ranker` surfaced
> `recheck-after: 2026-12-28` as one day overdue, exactly as it did on 2026-12-14. This time the re-run
> found the claims INTACT rather than dead. Re-ran this document's own probe
> (`scripts/regulatory_bar_satisfiability_probe.py --out wiki/regulatory_bar_satisfiability_2026-12-29.json`):
> **every one of its 16 fields is identical to the 2026-12-14 artifact** -- `bar_panel_order`
> `['gc_content','kmer_ridge']`, 2 of 2 scorable, `unreachable_outcomes` EMPTY, `satisfiable_as_written: True`.
> The downstream claim was checked too and ALSO stands: `scripts/regulatory_arm_grade_from_cache.py` still
> REFUSES, naming `kmer_ridge` as both the designated primary and a member of the panel it is compared
> against, so the arm still returns no verdict and supplying a learned primary is still the open move.
> **A defect the re-run exposed, in the probe rather than the bar:** the artifact's `date` field was
> HARDCODED at the authoring date, so all five artifacts -- 2026-11-29 / 12-01 / 12-02 / 12-14 / 12-29 --
> claimed `date: 2026-11-29`, four of them wrong by up to 30 days. The two artifacts 15 days apart were
> BYTE-IDENTICAL (sha256 `0b7a088eb49aee3a`, 3,205 bytes), which is how it surfaced. Fixed to derive the run
> date; the four historical artifacts are left untouched because rewriting them would falsify what was
> written -- read their FILENAME, not their `date` field. Scoped before fixing: 95 scripts here hardcode a
> record date, but 3 are one-shot scripts named for that same date and only this one is PROVEN re-run with
> artifacts on multiple distinct dates, so exactly one was changed.

A review pass over everything built in the regulatory-metric arm between 2026-11-26 and 2026-11-29:
the frozen acceptance bar, the scorer built to grade it, the three scorer defects closed, and the
seven contract surfaces that tie them together. **Nothing in this pass edited the bar, the scorer or
any test.** Two re-runnable probes carry the evidence:
`scripts/regulatory_bar_satisfiability_probe.py` → `wiki/regulatory_bar_satisfiability_2026-11-29.json`
and `scripts/regulatory_scorer_airtightness_probe.py` →
`wiki/regulatory_scorer_airtightness_2026-11-29.json`.

---

## THE ONE DECISION FOR THE USER

**The bar requires all five panel members to carry a conditioned figure, and two of the five can
never carry one.** Measured, not argued:

| member | scorable | why |
|---|---|---|
| `gc_content` | yes | |
| `kmer_ridge` | yes | |
| `mean_profile` | **no** | `mean_profile_predictor` predicts every row by its own locus mean, so it is constant within each locus by construction; the within-locus residual is identically zero and `regulatory_association` refuses it as `UNSCORABLE_ZERO_VARIANCE_PREDICTOR`, returning `within_locus: None` |
| `locus_label_shuffled` | yes | |
| `tissue_label_shuffled` | **no** | the metric takes no tissue argument, so shuffling tissue labels cannot change its result (`regulatory_baselines.UNREACHABLE_MEMBERS`) |

`panel_complete` is the bar's FIRST check and fails whenever any declared member carries no figure.
So **neither of the bar's two SIGNAL outcomes is reachable** —
`REGULATORY_SIGNAL` and `NO_CONDITIONED_SIGNAL` cannot be reached by any input, so the bar
cannot answer its own question. **The bar's own frozen forecast assigns `p_indeterminate: 0.1`** —
ten percent to the only KIND of outcome it can produce, ninety to the two it cannot.

**CORRECTED 2026-11-29 (pm), after this memo was first pushed: two of the four outcomes are
reachable, not one, and the first version of the probe got it wrong in the flattering direction.**
`INDETERMINATE_GROUP_FLOOR` IS reachable — `score()` resolves a non-`SCORED` metric status through
`_STATUS_TO_OUTCOME` and RETURNS before it walks `check_order` at all, so `panel_complete` never
runs for such a record. Verified by one call: a record with `status: UNSCORABLE_GROUP_FLOOR` returns
`INDETERMINATE_GROUP_FLOOR` at `decided_at_check: metric_status`. The probe's `reachable_outcomes`
read only `check_order` and so could not see the route above it. **The finding that matters is
unchanged** — both reachable outcomes are INDETERMINATE and neither is a verdict about regulatory
signal — and the forecast line survives, because `p_indeterminate` covers both. **A side finding
this surfaced:** the scorer answers group-floor BEFORE `panel_complete`, which is not the order the
bar declares; harmless here (the status route is the metric's own refusal, not a check) but it means
`check_order` is not the whole of the scorer's decision structure, which is exactly the assumption
that produced the wrong count.

The two members fail for different reasons and only one could ever be fixed by data:
`tissue_label_shuffled` needs a tissue axis and a scored multi-tissue substrate (deliberately
declined 2026-11-28 for want of one); `mean_profile` is a mathematical impossibility and **no
substrate changes it**.

**The remedy already exists in this repo, written one day earlier, for a different panel.**
`wiki/glm_baseline_panel_definability_ratified_2026-11-28.md` faced the same shape on the GLM
cross-entropy readout — `mutation_count` and `blosum62` undefinable there because the readout has no
variant and no residue — and resolved it by holding that the panel is **regime-scoped, not
weakened**, then *replacing the two undefinable members in kind* with two nulls that are right for
that readout. That memo's reasoning transfers to this panel almost verbatim. It was not transferred,
and these are two genuinely separate five-member panels that happen to share the pattern — not the
same decision seen twice.

**Why this is the user's call and not mine:** `panel_order` is a decision-bearing key of a
pre-registered bar, asserted byte-identical by
`tests/test_regulatory_arm_score.py::test_the_amendment_left_every_decision_bearing_key_intact`.
Editing it changes what the bar asks. The options, with the case for each:

1. **Replace the two in kind** (the GLM memo's own remedy) — the bar becomes gradable and keeps a
   five-member panel. Cost: a second amendment to a bar frozen before any model score, and the
   replacements must be argued as asking the same question, not as a weaker panel.
2. **Leave the bar exactly as frozen** and record that the arm's honest terminal is
   `INDETERMINATE_PANEL_INCOMPLETE` until a multi-tissue substrate exists. Cost: the arm cannot
   produce a signal verdict, and the forecast stays 90% on unreachable outcomes.
3. **Amend `panel_complete`'s semantics** to require only the *definable* members, disclosing the
   coverage fraction. Cost: this weakens a completeness check, which is the direction the arm exists
   to prevent.

Bundled with it, a smaller one: **the bar freezes `minimum_rows_per_locus: 30` and freezes no minimum
number of LOCI.** A single-locus run returns a verdict today. I am adding a scorer-side diagnostic
for it (my call, below); whether the bar should also name a floor is yours.

---

## CORRECTIONS TO THINGS I TOLD YOU EARLIER

**I filed the bar as "solid" in the brainstorm an hour ago. That was wrong** — I reviewed the
scorer's contracts with the bar and never asked whether the bar's own first check was satisfiable.
The pins are intact and the amendment's outcome-neutrality proof stands; what is new is that the
thing those pins protect cannot reach three of its four outcomes.

**Both halves were already written down, and the sharpest instance is a SINGLE Action Log row.**
`project_state/glm-umbrella-2026-10-07.md` row 45 (2026-11-28) opens by recording *"RATIFY the
acceptance bar"* and, later in the same cell, that `mean_profile` *"now returns
UNSCORABLE_ZERO_VARIANCE_PREDICTOR carrying NO number"*. One row, one author, one day — and nothing
multiplied them together. The bar's own `amendment_record` is one step short in the same way: it says
*"regulatory_association now refuses that case itself … so the bar never receives a NaN to grade"*,
which reasons about the **grading** consequence and misses the **completeness** one (a refused member
carries no number, so `panel_complete` fails forever). **So the failure is composition, not
observation** — the worse of the two, because "write it down" was already done.

**Two of my own eight brainstorm proposals were mis-ranked**, and measurement killed both: the
degenerate-null guard is not reachable from the real producer (constant-within-locus signal yields
all-NaN draws, already refused), and the input-contract layer I scoped to the `result` record misses
the `panel` side, which is where the cleanest vacuous pass lives.

**One brainstorm claim was an over-count and is corrected here:** I reported five wrong-verdict
paths from malformed input. It is **four** — `inf`, JSON `true`, a panel of five JSON `false`, and
the unchecked `min_n`. A `NaN` observed reaches the *right* verdict by accident of NaN comparison
semantics (with a `permutation_null` detail string that is a false statement), and a `"0.80"` string
reaches the right verdict with loose typing. The probe now declares the flag per case rather than
deriving it from the verdict, because deriving it was what produced the over-count.

---

## Contract inventory and verdict

Seven surfaces. Each judged against what was measured today.

### Needs modifying

**1. `scripts/regulatory_arm_score.py` ↔ the bar's frozen design parameters — the tie guards the
declaration, not the run.** `tests/test_regulatory_activity_bar_schema.py::test_the_group_floor_the_bar_names_matches_the_metrics_own_floor`
asserts `bar["primary_measurement"]["minimum_rows_per_locus"] == MIN_LOCUS_N`. `MIN_LOCUS_N = 30` is
a module **default** and `min_n: int = MIN_LOCUS_N` is an overridable keyword argument. Measured:
`regulatory_association(y, x, g, min_n=2)` returns `status=SCORED, min_n=2`, and the scorer's
`group_floor` **passes**, printing *"every locus meets the 2-row floor"*, while the contract test
stays green because `MIN_LOCUS_N` is untouched. The test does the job it states; the gap is that
nothing compares the bar's floor against the floor **the record being scored actually used**. The
scorer validates the bar's `permutation_null_draws` and ignores its `minimum_rows_per_locus`. This is
the only finding reachable from the real producer with no hand-written file. Remedy: `_check_group_floor`
reads the bar and refuses on disagreement; refuse rather than default when `n_loci_below_min` is
absent or null (today `int(None or 0)` fails open).

**2. The bar's `check_order` is trusted to be complete and correctly ordered.** `score()` refuses a
check the bar names that the scorer cannot implement; nothing detects the reverse. Measured on the
**live** configuration: a `check_order` with `panel_complete` removed returns `REGULATORY_SIGNAL`,
and a `check_order` with `primary_decision` moved first returns `REGULATORY_SIGNAL` after one check.
The second shows membership is insufficient — `primary_decision` returns on success, so position is
load-bearing. **This is the one family that defeats the live blocker**, because
`_check_primary_decision` consults `_member_value` and never consults reachability. It requires a
substituted `--bar`, since the canonical bar's keys are byte-pinned. Remedy: a `_CHECKS` dict
replacing the `if/elif` dispatch, so one definition serves both directions — unimplemented check,
omitted check, and `primary_decision` not terminal.

**3. There is no input contract on the `result` or `panel` record.** Four confirmed wrong verdicts
(above). `json.loads` accepts bare `Infinity`/`NaN`, and Python `bool` subclasses `int`, so
`float(False)` is `0.0` and a panel of five JSON `false` values reports *"all 5 declared members
present, scored"*. Remedy: one `_require_real_number` predicate — rejecting `bool` before the `int`
check, rejecting `str`, rejecting non-finite — applied to `within_locus` **and** inside
`_member_value`. The three non-finite paths currently recorded in `TODOS.md` as deliberately open
were left so because *"pinning current behaviour would freeze a defect as a contract"*; that reason
does not apply to a **refusal**, which is neither a pin nor a change to the arithmetic.

**4. The refusal exit-code contract is incomplete.** Declared: 3 = the input disagrees with the bar,
4 = the data cannot be scored. A `permutation_null` that is a string or a dict raises a raw
`ValueError`/`TypeError`; `main()` catches only `ScoreRefused`, so the CLI exits 1 with a traceback.
Fail-loud, so a quality defect rather than a hole. Sharper: a **scalar** `0.5` refuses with *"the null
carries 1 draws but the bar pre-registers 200"* — the same misattribution class fixed for NaN on
2026-11-29, in the adjacent branch. Check "is a sequence" before counting it.

### Stands

**5. `wiki/regulatory_activity_acceptance_bar.json` — pins intact.** Every decision-bearing key is
byte-asserted; the one amendment added only a `refused_comparisons` entry and a `settleability` block,
both of which can only remove a permissible claim; `frozen_before: any human regulatory-activity
model score` is still true because no score exists. The satisfiability problem above is not a defect
in the pinning — it is a property of what the bar asks.

**6. `tests/test_regulatory_bar_contract.py` — the bar-to-code panel tie is well built.** It loops
over the live `panel_order`, pins no member count, and restates no member names, so a legitimate
joint change stays green while one-sided drift turns red. It is also the guard that a tidier
reachability refactor would have silently voided, which is recorded in
`regulatory_baselines.panel_is_complete`'s docstring.

**7. `tests/test_regulatory_baselines_contract.py` — honest about the inert control.** It pins the
tissue-shuffled null as **inert through the metric** and names that as the defect rather than
asserting a passing baseline. That is why today's satisfiability finding was measurable at all.

### Not gaps, after checking

- **`preregistration.validate_bar` is NOT APPLICABLE to this bar — and this pass CONFIRMED a known
  fact rather than finding one.** Its signature takes `Bar(value: float, derived_from: str)` and
  derives a numeric threshold by simulation to compare against; this bar freezes **no** numeric
  effect-size tolerance by design. I was about to file "never run against the regulatory bar" as a
  conformance gap — but ledger row 44 (2026-11-28) already records it, verbatim: *"it validates a
  DECLARED numeric value against a design-derived one, while the bar states `No numeric effect-size
  tolerance is frozen here`"*. Re-derived here from the signature; **claimed as no new finding.** The
  scorer's two-sided-ceiling comment cites that module's *warning*, which a human read and honored —
  real, and not a substitute for a run that cannot happen.
- **No `cell_registry` contract and no route — correct today.** The arm is an evaluation surface, not
  a decoder: no console entry, nothing in `cli.py::TRAITS`. The repo's guards
  (`test_every_trait_has_an_evidence_contract`, `test_every_console_script_is_routable_from_the_unified_cli`)
  fire on decoders and correctly do not fire here. Worth holding as a tripwire: the day this becomes
  routable it needs both a contract and a regime declaration, which is exactly how HCMV shipped five
  routable drugs with zero contracts.
- **The arm has been regime-screened.** Ledger row 34 records the corrected cell as
  `natural_molecular_supervised_blindspot`, after a first pass wrongly assigned an organism endpoint
  to a molecular readout.

## Decisions I settled myself

Both are technical and reversible, so they are mine; recorded here rather than asked.

- **The minimum-locus-count check is a DIAGNOSTIC, not a refusal.** The bar names no outcome for a
  single-locus run, so refusing would invent a fifth outcome for a pre-registered bar — not
  outcome-neutral. `_diagnostics` already carries exactly this kind of note (it flags a negative
  statistic without touching the verdict), and `score()` never reads that list.
- **A substituted `--bar` gets stamped, not refused.** The artifact will carry
  `bar_is_canonical: bool` compared against the sha256 of the repo's own bar path. Refusing
  outright would break legitimate testing, and the structural guard in item 2 is the stronger
  protection anyway because it constrains *whatever* bar is loaded.

Neither is implemented in this pass — this pass reviewed and recorded; no scorer, test or bar file
was edited.

## Honest limits

1. **Both probes CLEAR `regulatory_baselines.UNREACHABLE_MEMBERS`** for the input family, so those
   later checks are reachable at all. On the live configuration `panel_complete` fails first, so the
   input family is **latent**. The bar family is not: it reaches a signal verdict on the live config.
2. **Latency is not safety here, and the reason is specific.** Every latent path is latent behind a
   blocker whose removal is the arm's own goal, so they would all go live simultaneously at the
   moment the arm first produces a real verdict.
3. The third scorable member set is asserted from declarations, not re-measured end to end in the
   satisfiability probe; `tests/test_regulatory_baselines_contract.py` already scores those three
   through the metric.
4. This review reads contracts and measures reachability. It does not establish that the metric is
   *correct*, and it makes no claim about whether a regulatory signal exists.
