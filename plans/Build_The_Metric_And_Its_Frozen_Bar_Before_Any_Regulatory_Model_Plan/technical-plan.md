## Lens status
Repo-index: absent — source-only reading, no Layer 2 degradation claimed.
Optional context present: `wiki/` only. No `DESIGN.md`, no `project-rules.md`, no `AUDIT_REPORT.md` — so `## Project Rules Check` is omitted by contract and no UI risk flag applies.
Tools: `sentrux` present, `gh` present, `codex` ABSENT (so the review that produced this plan was single-source).
Reuse signals: no `graphify-out/GRAPH_REPORT.md`, no conventional util dirs — reuse was found by grepping the owners of each resource instead.

## Problem Statement

A goal abandoned on 2026-05-12 has had both of its stated blockers measured away: compute fits (the
reference's full 196,608 bp context trains at 1,024 channels / 134.63M params in 10.86 of 14.56 GiB on a
free T4) and storage does not bind (8.0 TiB scratch with 2.5 TiB free; attached datasets stream via
gcsfuse at no local-disk cost). A review of the implied build path then found that **the first thing to
build is not the model.**

Two findings drive this plan. First, **one 9-hour session is 0.926 epochs** and the weekly GPU allowance
yields **3.09 epochs/week**, so any bar phrased as "does it match the reference" is unreachable — and
unreadable anyway, because the reference's main-run step count is unpublished. Second, and more
seriously, **a pooled correlation over 128 bp bins is carried by the locus main effect**, so a
regulatory-activity model can post a flattering number while learning no tissue specificity at all.
This project has already measured that exact failure twice: pooled AUROC ~0.59 was reachable with *zero*
conditional signal in the FBA line because the gene main effect carried it, and the Arabidopsis
flowering-time embedding had **within-group r² of −0.13** while its pooled Spearman looked respectable
at 0.22.

So the deliverable here is **the measuring instrument and its frozen bar, built before any model** — plus
the one empirical probe whose answer could still change the shape of the work, and an honest scoping of
the ingestion pipeline that does not yet exist.

**Non-goals, stated so scope cannot drift:** no model is trained; the bigWig→tensor ingestion pipeline is
*scoped*, not built; no third `intended_layer` is added to `rejection_gates.py` (it has no consumer while
nothing is being built); the five frozen files are not touched; nothing spends money.

## Codebase Context


See: ./codebase-context.md

## Pre-Change Baseline

- **No regulatory-activity metric exists.** `grep` for a within-locus across-tissue statistic finds only
  the generic `deconfound` primitives; nothing maps them onto this target.
- **No baseline panel for a continuous track target exists.** The shipped panel is variant-effect shaped.
- **Random-access read throughput is UNMEASURED.** The requirement is computed at **9.01 MiB/s** (9.27 MiB
  per example at 1,028.3 ms/step, batch 1) and sequential gcsfuse plainly exceeds it; random access over a
  ~302 GiB store is the untested axis.
- **Ingestion:** `pyBigWig` declared 0 times; no bigWig reader in the tree.
- **Test suite:** 9,924 collected / 9,738 passed / **14 failed** / 0 errors / 172 skipped, captured via a
  4-chunk split with per-chunk junit XML (archived at `wiki/baseline_junit_2026-11-24/`). A single
  whole-suite run crashes this host at teardown. Of the 14, **12 are absent-data and 2 are not**
  (`test_freeze_frame_bar`, `test_human_natural`) — the count has been mistaken for the set before.
- **Trust surface:** `contract_number_audit.py` reports `NOTHING_TO_ADJUDICATE`, 0 of 215 numbers across
  25 cells.

## Verification Signal

- **The decisive test is a non-vacuity test, not a pass.** A synthetic fixture with a strong locus main
  effect and **zero** tissue-specific signal must yield a HIGH pooled rho and a ~0 within-locus rho. If
  the metric were implemented as pooled, that test fails — which is the point. Reproducing the
  FBA/Arabidopsis failure mode on demand is the acceptance criterion for the instrument.
- The mean-profile baseline must score near-perfectly POOLED and ~0 WITHIN-LOCUS on the same fixture.
- Every new test file passes; `uv run pytest` over the new files exits 0.
- **Full-suite failure SET** (not count) unchanged from the 14 named above, compared via the 4-chunk split
  with `--junit-xml` per chunk, because a single run crashes this host and a piped exit code reports the
  pipeline's status rather than pytest's.
- `contract_number_audit.py` still reports `NOTHING_TO_ADJUDICATE` — no uncited figure enters the trust
  surface.
- The five frozen files are byte-unchanged and the active prospective lock still verifies.

## Implementation Steps

### Step 1: Bind the primary statistic to its existing owner
Files: dna_decode/eval/regulatory_metric.py, tests/test_regulatory_metric.py
Depends on: none

**What changes:**
- A thin, pure module mapping the regulatory-activity target onto the existing de-confounding primitives
  with `groups = locus id`, so the between-locus offset cancels and the residual is tissue specificity.
- `regulatory_association(signal, predicted, loci)` delegates to
  `deconfound.group_centered_association` and returns BOTH numbers plus `n_used`, with the pooled figure
  explicitly labelled as the inflated one. No new correlation math is written.
- `mean_profile_predictor(signal, loci)` — predicts each locus's across-tissue mean, i.e. the predictor
  that captures the entire locus main effect and nothing else. This is the instrument's calibration
  weight, not a competitor.
- A `REFUSES` path: when any locus group has fewer than `min_n=30` members the conditioned statistic is
  not computed and the function returns an explicit unscorable verdict rather than a number, mirroring
  `within_group_r2`'s own floor.
- Both figures carry a `primary` / `inflated` tag in the returned record so a downstream reader cannot
  quote the pooled number as the headline by accident.

**Test strategy:**
- The non-vacuity fixture: strong locus main effect, zero tissue-specific signal → pooled rho high,
  within-locus rho ≈ 0. Asserted as a RELATIONSHIP (pooled minus conditioned exceeds a wide margin), not
  as pinned values, so it survives a legitimate change of correlation estimator.
- `mean_profile_predictor` on that fixture: pooled ≈ 1, conditioned ≈ 0.
- A fixture with genuine tissue-specific signal → conditioned rho clearly positive, proving the metric is
  not simply always-zero (the failure mode a conditioned statistic invites).
- The `min_n` refusal fires on a fixture with 29-member groups and does not fire at 30.
- A permutation null via `deconfound.permutation_null` bounds the conditioned statistic's false-positive
  rate on the zero-signal fixture.

### Step 2: Define the baseline panel analogues for a continuous track target
Files: dna_decode/eval/regulatory_baselines.py, tests/test_regulatory_baselines.py
Depends on: Step 1

**What changes:**
- The sequence→signal analogues of the five mandatory variant-effect baselines, each cheap and each
  scored through Step 1's metric so pooled-vs-conditioned is visible for every one: GC-content
  predictor, k-mer ridge, the mean-profile predictor (imported from Step 1, not duplicated), a
  locus-label-shuffled null, and a **tissue-label-shuffled null**.
- The tissue-label-shuffled null is the load-bearing addition and has no analogue in the shipped panel:
  it destroys tissue specificity while leaving the locus main effect intact, so it is the control that
  isolates exactly what the conditioned statistic claims to measure.
- A `panel_is_complete(record)` predicate that refuses to certify any result whose record omits a panel
  member, so "no GLM number ships without the panel beside it" becomes checkable rather than aspirational.

**Test strategy:**
- Each baseline runs on the Step 1 fixtures and returns both figures.
- The tissue-label-shuffled null must drive the CONDITIONED statistic to ≈0 while leaving the POOLED
  figure substantially intact — the control's defining behaviour, and a test that fails if the shuffle is
  applied to the wrong axis.
- `panel_is_complete` returns False on a record missing any member, and the test enumerates the panel
  from the module's own declared list rather than a hand-copied one, so adding a member cannot leave the
  guard stale.

### Step 3: Freeze the pre-registered bar
Files: wiki/regulatory_activity_acceptance_bar.json
Depends on: Step 1, Step 2

**What changes:**
- A frozen bar matching the existing `*_acceptance_bar.json` schema, whose `primary_measurement` is
  Step 1's CONDITIONED statistic and whose `secondary_measurements` are Step 2's panel.
- **The criterion is sub-epoch-settleable by construction**, because 0.926 epochs per session and 3.09
  epochs per week make any convergence-shaped bar unreachable here: it asks whether the conditioned
  statistic clears the tissue-label-shuffled null and the mean-profile baseline within one session, not
  whether the model approaches reference performance.
- `refused_comparisons` names, with its reason, the comparison to reference performance — the reference's
  main-run step count and wall-clock are both unpublished, so that ratio has no numerator.
- `outcomes` enumerates every reachable verdict in check order, and
  `reachable_outcomes_equal_check_order` asserts the enumeration is exhaustive, so a result cannot land
  in an unnamed branch.
- `honest_limits_fixed_in_advance` records, before any number exists: one assay family, batch 1 forced
  (batch 2 is ~21.7 GiB against 14.56), the ~2/3 width against the sourced 1,536 channels, and that a
  negative is a scoped negative rather than a refutation of the architecture class.
- A `forecast` block with the author's own calibration record, following the existing schema's practice
  of stating it so the prior is not deferred to.

**Test strategy:**
- Schema test: every key the sibling bars carry is present and non-empty.
- The load-bearing assertion: `primary_measurement` references the CONDITIONED statistic and NOT the
  pooled one — the single substitution that would silently restore the failure mode this plan exists to
  prevent.
- `refused_comparisons` is non-empty and mentions the unpublished reference budget.
- A test that the bar names a criterion settleable in under one epoch, keyed off the measured
  0.926-epochs-per-session figure rather than a restated constant.

### Step 4: Redesign the bandwidth probe around the axis that can actually fail
Files: scripts/kaggle/gcsfuse_random_read_probe.py, tests/test_gcsfuse_random_read_probe.py
Depends on: none

**What changes:**
- A CPU-only Kaggle probe measuring **random**-access sustained read throughput from an attached gcsfuse
  dataset at the realistic per-example size of 9.27 MiB, because the sequential figure was computed at
  **9.01 MiB/s** and is trivially met — so a sequential probe would pass and teach nothing.
- Pure helpers, unit-testable offline: `required_mibs(ms_per_step, bytes_per_example)` and a verdict
  function comparing measured throughput against both the 9.01 MiB/s single-example requirement and the
  **131.3 MB/s** figure implied by a TF-ChIP-inclusive substrate.
- It reports a three-way verdict — comfortable / marginal / binding — rather than a pass, and declares
  that a reported mount capacity is not a throughput claim.
- Follows `scripts/kaggle/kaggle_limits_probe.py`'s shape, including enumerating the nested per-dataset
  mount rather than reading the parent directory's device, which previously produced a false 19.52 GiB cap.

**Test strategy:**
- `required_mibs` arithmetic pinned against the committed sizing figures (9.27 MiB at 1,028.3 ms → 9.01).
- The verdict function returns `binding` below the single-example requirement, `marginal` between it and
  the TF-ChIP-inclusive figure, and `comfortable` above — asserted at each boundary.
- The probe refuses, rather than reporting zero, when no nested dataset mount is found — the same
  false-cap trap, pinned so it cannot recur.
- The live kernel run is MANUAL and its artifact is the deliverable; no test performs I/O.

### Step 5: Scope the ingestion pipeline without building it
Files: wiki/regulatory_ingestion_scope_2026-11-25.md
Depends on: Step 4

**What changes:**
- An honest written scope of the bigWig→binned-tensor path: it does not exist, `pyBigWig` is undeclared,
  and it is the largest cost in any build that follows. Recording that before anyone commits is the point.
- Carries the measured substrate figures and the **assay-exclusion lever**: a TF-ChIP-inclusive substrate
  is ~14,180 GB against ~505 GB without it, so excluding that one signal class moves the sustained
  requirement from ~131.3 MB/s to ~4.7 MB/s. **Scope stated explicitly:** that measurement is scoped to
  three cell lines (HepG2, K562, WTC11), GRCh38, released files only, and is a LOWER bound with three of
  thirty-six queries errored — and the dominance it reports is a property of THAT cohort, not of ENCODE,
  since the global census has histone ChIP larger than TF ChIP by estimated bytes.
- Names what the pipeline must do that nothing in the tree does: strand- and bin-aware aggregation to
  128 bp, a tissue axis, and a holdout that splits by tissue.
- States that the retracted 64,046.7 GiB figure is NOT the basis of any number here.

**Test strategy:**
- Manual read-back: every figure must resolve to a committed artifact or to stated arithmetic.
- A test asserting each cited numeric appears in one of the named committed artifacts, so the memo cannot
  drift from its sources — the mechanised form of the read-back that caught a unit-conversion error on
  the sizing memo.

### Step 6: Record the decision state and re-check the register
Files: project_state/glm-umbrella-2026-10-07.md, soraya_runs/constraint-expiry.json
Depends on: Step 3, Step 5

**What changes:**
- One AC9 Action-Log row via the sanctioned cheap path, with a class from the seven-value enum, recording
  what was built, what the probe measured, and what remains open. **No bare `|` characters** — absolute
  value is written `abs(x)`, because bare pipes split the row into extra table columns.
- Records that settling G6 is OFF the critical path: the gate screen refuses at the `intended_layer`
  check before any gate is constructed, so no gate evidence can lift that refusal.
- If the Step 4 probe shows random-access throughput binding, register it as a constraint with a firing
  expiry test; if it does not bind, record that explicitly so a later session does not re-probe it.
- Leaves the `local-gpu-vram-blocks-dna-lm-finetune` record's `resolved` flag untouched.

**Test strategy:**
- Field-count read-back on the new Action-Log row: exactly 7 pipe-delimited fields, class in the enum.
- Register read-back showing the recorded verdict, re-read from a FRESH register rather than trusted from
  a return value, because `register()` persists only since the 2026-11-25 fix and `check_all` does not.
- `uv run pytest` over the new test files, plus the 4-chunk full-suite comparison against the 14-failure
  baseline SET.

## Execution Preview

| Wave | Steps | Notes |
|---|---|---|
| 0 | Step 1, Step 4 | Independent: the metric binds to `deconfound`, the probe is a standalone kernel. No shared files. |
| 1 | Step 2, Step 5 | Step 2 imports Step 1's metric; Step 5 consumes Step 4's verdict. No shared files. |
| 2 | Step 3 | Needs both the metric and the panel before the bar can reference them. |
| 3 | Step 6 | Needs the frozen bar and the scope memo. |

Total waves 4; max parallelism 2; critical path Step 1 → Step 2 → Step 3 → Step 6.

## Risk Flags

- **The review behind this plan was single-source.** `codex` is not installed on this host and the local
  probe path is absent, so the critique that produced these steps had no independent second reader. Treat
  the design decisions as one careful pass, not a consensus.
- **`min_n=30` may bind in practice.** The conditioned statistic needs ≥30 members per locus group. DNase
  has 505 distinct biosample terms, so a locus can clear it, but a reduced slice might not — which is why
  Step 1 returns an explicit unscorable verdict instead of a number.
- **A conditioned statistic invites the opposite failure.** Always-near-zero is as uninformative as
  always-high, which is why Step 1 tests a genuine-signal fixture as well as a null one.
- **Step 5 is a memo, and memos drift.** Its test pins every numeric to a committed artifact; without
  that, it is the kind of prose that goes stale silently.
- **The peer-supplied assay-exclusion figures are scoped and partly a lower bound** (three cell lines,
  three of thirty-six queries errored) and are recorded as such rather than as an ENCODE-wide property.
- **`[unverified]` — gcsfuse random-read throughput.** No figure for it exists yet anywhere in this
  project; Step 4 exists to produce one, and until it runs every statement about the data path's
  adequacy rests on the sequential arithmetic alone.

## Open Questions

- **Which assay family for the first slice?** DNase-seq is the cheapest and has the richest tissue axis
  (505 terms), but a single-assay slice may quietly redefine a goal stated in multi-tissue, multi-assay
  terms. This plan builds the instrument, which is assay-agnostic, so the question can be deferred — but
  it must be answered before any build.
- **Does the bar belong to one assay or to the goal?** Step 3 freezes a bar; whether a later multi-assay
  build inherits it or needs its own is unresolved.
- **Is `min_n=30` the right floor here?** It was chosen for lineage groups, not tissue-per-locus groups.
  Step 1 adopts it rather than inventing a new one, and flags that the choice is inherited.

## Verification

1. `uv run pytest tests/test_regulatory_metric.py tests/test_regulatory_baselines.py tests/test_gcsfuse_random_read_probe.py -q` exits 0.
2. The non-vacuity fixture is demonstrated to FAIL when the metric is swapped to the pooled statistic —
   run once deliberately, to prove the test discriminates.
3. 4-chunk full-suite run with per-chunk `--junit-xml`; the failure SET equals the 14 named in the
   baseline, compared as a set and not as a count.
4. `uv run python scripts/contract_number_audit.py` still reports `NOTHING_TO_ADJUDICATE`.
5. The five frozen files are byte-unchanged (`git diff --quiet` against each path) and the active
   prospective lock re-verifies.
6. Register read-back from a fresh `ConstraintRegister`, plus a 7-field check on the new Action-Log row.

<!-- toolkit: check=clean waves=clean gate=fired:open-questions,unverified -->
