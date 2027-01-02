<!-- doc-status: active -->
<!-- measured-on: 2026-11-28 -->
<!-- recheck-after: 2027-01-07 -->

# The regulatory-metric arm is 5/6 built, correct where built, and was entirely uncommitted

> **SUPERSEDED ON THE COMMIT QUESTION, 2026-11-28 (later the same day). The arm is now COMMITTED
> AND PUSHED; everything below describing it as untracked was true when written and is no longer.**
> `ac8cd7ce` preserved this lane (the plan folder, Steps 1-5 by the plan's own `Files:` lines, and
> the human-locus trio), `66459ce1` preserved the separate `EncodeMultiBiosampleRegulatorySignal`
> lane, and `b5500b23` added a bar-to-code pin. **That pin addresses a defect this memo never
> found and does not describe anywhere:** no code or test read
> `wiki/regulatory_activity_acceptance_bar.json` at all, and the baseline-panel membership list sat
> in three places agreeing only by coincidence, so a sixth baseline added to the bar alone would
> leave the bar's own first check silently under-firing. *The one consequential exposure* below is a
> different point — that an untracked bar has no history — and committing the lane answered that one.
>
> **Two things did NOT change.** The freeze evidence is still only the mtimes recorded below (bar
> 16:58:01, the probe that undercut its forecast 17:18:03) — a commit dated 11-28 cannot witness a
> freeze dated 11-26, so this memo remains the only record of that ordering. And the arm is
> **preserved, NOT ratified**: `preregistration.py` was still never run against the bar, Step 4 is
> **CORRECTED LATER THE SAME DAY -- see the Step 4 block below: Step 4 was not built-but-never-run,
> its MEASUREMENT HALF WAS NEVER BUILT, and it has now been built and RUN (verdict `marginal`, random
> median 27.4907 MiB/s). Step 6 has now also run.** As originally written, that clause read: Step 4 is
> still built-but-never-run, Step 6 still never ran, the execute-plan step statuses are still
> deliberately `pending`, and accepting the bar and the 2-of-5 definability split are still the
> user's calls. The framing this memo argued from — that making another session's acceptance bar
> durable is an acceptance-bar act — was **wrong on one point**: a commit preserves content without
> approving it, losing the work was irreversible while committing it is revertible, and `86c72176`
> had already put history in place citing two of these files. Preservation was the correct act;
> ratification remains untaken.
>
> **One file was deliberately left out:** `wiki/encode_regulatory_cohort_probe_2026-11-27.json`,
> 38.7 MB, about sixteen times the largest tracked file here. A blob that size survives any revert
> on a public remote, so committing it is not the reversible act preserving the rest of this work
> was. It is untracked and visible in `git status` rather than gitignored, and is a user decision.

> **RECHECK DONE 2026-12-07 (the `recheck-after: 2026-12-05` promise, kept 2 days late).**
> Read-only: 63 contract tests (`tests/test_regulatory_bar_contract.py` +
> `tests/test_regulatory_arm_score.py`) green in 7.12s, rule-gate tier 0 clean 5/5, plus a live
> read of the bar and of `dna_decode/eval/regulatory_baselines.py`. Nothing was modified in the
> arm. **All three of this memo's live claims are now discharged; it is retained for the
> freeze-ordering record below, which no later commit can witness.**
>
> 1. **The panel-membership exposure is NOT live.** This memo named the risk that the
>    baseline-panel list 'sat in three places agreeing only by coincidence'. The `b5500b23` pin it
>    describes has since survived TWO amendments that both changed membership -- 2026-12-01
>    (`mean_profile` retired, `tissue_label_shuffled` made conditional then retired 12-02) and
>    2026-12-06 (`locus_label_shuffled` retired) -- and the live bar's
>    `panel_order = ['gc_content', 'kmer_ridge']` is set-equal to the code tuple in BOTH
>    directions, tied by a green contract test. The exposure was real when written and the pin
>    closed it.
>
> 2. **'The arm is preserved, NOT ratified' is STALE and is corrected here.** The bar was
>    **ratified 2026-11-28** in `e089465a` ('Settle all four pending decisions: no tissue axis,
>    ratify the bar, amend it, ratify the split') and has been amended four times since, each with
>    its own record and pre-amendment sha256 in the bar itself
>    (`amendment_record_2026_12_01` / `_02` / `_06`, plus `amended: 2026-12-06`). The clause
>    'ratification remains untaken' was true when written and is now false.
>
> 3. **The 38.7 MB blob is unchanged and is still the user's call.**
>    `wiki/encode_regulatory_cohort_probe_2026-11-27.json` measures 37 MB, is still UNTRACKED and
>    still visible in `git status` rather than gitignored. Nothing about it has moved.
>
> **What this recheck did NOT do.** It did not re-verify the freeze mtimes (a historical ordering,
> unchanged by construction), and it did NOT grade the arm:
> `REFUSED_PRIMARY_IS_ITS_OWN_BASELINE` still fires because `kmer_ridge` is still both a
> `panel_order` member and the hardcoded stand-in primary at
> `scripts/regulatory_arm_score.py`. That is a **producer** defect -- the arm has no primary yet --
> and no bar edit addresses it.

A READ-ONLY verification of the working-tree arm produced by
`plans/Build_The_Metric_And_Its_Frozen_Bar_Before_Any_Regulatory_Model_Plan/`. Nothing in that arm
was modified, committed, or staged by this pass. **One part of this lane is nonetheless already in
history, and it bears on whether discarding is clean:** commit `86c72176`, written by THIS session
earlier on 2026-11-28, added an 80-line `NEXT.md` section reporting that lane's locus-capability
result, and that committed prose cites `wiki/human_locus_capability_probe_2026-11-26.json` and
`scripts/human_locus_capability_probe.py` — both of which are UNTRACKED. So the record already
depends on files that a discard would delete. It is checked here because a downstream plan
(`plans/EncodeMultiBiosampleRegulatorySignal/`) already treats its acceptance bar as frozen, and a
frozen bar that exists only as an untracked file cannot be shown to have been frozen.

## Ownership — not this session's work

No transcript under `~/.claude/projects/` authored these files. The only transcript naming them is
this session's, and it names them solely as read-back `git status` output: **zero** `Write` calls
match `regulatory_*` — and that pattern is **demonstrably non-vacuous**, since the identical pattern
fires twice on `glm_baseline_panel_ce.py`, a file this session did write, against 797 `Write` calls
in total. This session also has **no entries between 2026-11-26T03:00Z and 2026-11-28**
while the files were written 2026-11-26 16:54–17:02 local (21:54–22:02 UTC). `ListAgents` shows no
live peer in this working directory. So the arm is a sibling session's, left mid-flight two days ago.

## What IS done, and verified rather than assumed

- **Step 1 binds to the existing owner instead of reimplementing it.**
  `dna_decode/eval/regulatory_metric.py` imports `group_centered_association`,
  `group_centered_spearman` and `permutation_null` from `dna_decode/deconfound/deconfound.py`.
- **The subtle argument contract is RIGHT.** `regulatory_association` passes a RAW `y` with a
  RESIDUALIZED `x_resid` to `permutation_null`. That looks like a double-centering bug and is not:
  the owner's own docstring specifies exactly that pairing — it shuffles `y` within each group and
  re-centers internally, against a fixed pre-residualized feature.
- **The fixtures are two-sided, so the metric cannot pass by always returning zero.** One fixture
  builds a pure locus main effect (pooled `abs(rho) > 0.8`, within-locus `< 0.15`); a second builds
  genuine within-locus signal (within-locus `abs(rho) > 0.5`). A conditioned statistic that is
  always near zero is as uninformative as one that is always high, and these two fixtures move in
  opposite directions.
- **The floor refuses rather than scores:** one locus at 29 rows returns
  `UNSCORABLE_GROUP_FLOOR` with `within_locus: None`.
- **38 tests pass** across the arm's six untracked test files (7.26 s, this host, this session).
- **The bar's outcome NAMES reconcile with its `check_order`, which is the specific defect that is
  open authority call 1.** `frame_verdict.CHECK_ORDER` has nine outcomes against a frozen bar naming
  eight; this bar's four `outcomes` are all reachable from its four `check_order` rows, because the
  final row maps to a PAIR rather than to a single verdict. **That is a name-reconciliation check,
  NOT a validation of the bar**: `dna_decode/eval/preregistration.py` was not run against it (that
  module derives and checks `Bar` objects, not a hand-written JSON of this schema), and the bar
  freezes NO rule for how its final `primary_decision` row chooses between its two outcomes — it
  says so itself (`"No numeric effect-size tolerance is frozen here."`) and defends it, on the
  grounds that the baseline and null settle the scale and a numeric frozen before the first assay
  slice would be guessing its range. Deliberate and argued, but a weaker freeze than a bar whose
  last branch is mechanically decidable.
- **The bar was frozen BEFORE the measurement, which is the correct order and is checkable by
  mtime:** bar 16:58:01, locus-capability probe 17:18:03, ENCODE cohort probe 20:01:09, all
  2026-11-26. Its `forecast` puts `p_indeterminate` at 0.1 and the probe then found 0 loci clearing
  the 30-row floor — a forecast being wrong after the fact is what a pre-registered forecast is
  FOR, and is not evidence the bar was written to fit a result.

## What is NOT done

- **RETRACTED AND REPLACED, 2026-11-28 (evening). Step 4 was NOT "built but unrun" -- its measurement
  half was NEVER BUILT, and it has since been built and run.** The file was 60 lines of pure helpers
  whose own docstring promised "plus a manual Kaggle random-read-throughput probe": there was no
  runner, no file read and no timing code anywhere in it, and `probe_record()` took the measured
  throughput as an *argument*. This memo asserted presence from a docstring, which is the same error
  class the rest of it exists to catch. "Unrun" also mis-frames the fix as scheduling when the real
  state was that there was nothing to run. **Now measured** (commit `3e2afa9d`, artifact
  `wiki/gcsfuse_random_read_probe_2026-11-28.json`): CPU-only Kaggle kernel, 44.44 GiB `fuse.gcsfuse`
  mount, 40 spans of 9.27 MiB each read exactly once so nothing came from the page cache -- random
  median **27.4907 MiB/s**, p10 20.273, slowest span 12.4806, sequential control 36.5759, verdict
  **`marginal`**. **A SECOND RUN (r2, `wiki/gcsfuse_read_probe_r2_2026-11-28.json`, 900 spans across
  1/4/8 threads plus a true whole-file sequential pass) WITHDREW TWO OF THAT RUN'S THREE READINGS, so
  the figures in this bullet are superseded except the first.** What stands: the single-example
  requirement is cleared **3.66x** (r2, 300 spans). **Withdrawn:** "reaches only 21.9% of the
  TF-ChIP-inclusive figure" -- that was a SINGLE-STREAM rate answering an AGGREGATE question (one pass
  per weekly 30 h allowance); at 8 threads the mount delivers **221.09 MB/s = 1.68x** the 131.30 MB/s
  needed, so the TF-ChIP-inclusive substrate is **NOT bandwidth-bound** and the assay-exclusion lever
  is not load-bearing on bandwidth grounds. **Withdrawn:** "costs 0.75x sequential" -- r1's
  "sequential control" read 9.27 MiB at *offset 0* of eight files, the same operation as its random
  pass, so it compared start offsets at n=8; the like-for-like figure is **0.323x**, about two thirds
  rather than a quarter. A unit defect was fixed before any
  number existed: the TF-ChIP figure is the plan's *decimal* 131.3 MB/s while the constant was named
  `TF_CHIP_MIB_PER_S`, putting the marginal/comfortable boundary 4.9% too high. The paragraph below is
  the original text, kept so the retraction has something to point at.
- **Step 4 is built but UNRUN.** `scripts/kaggle/gcsfuse_random_read_probe.py` is a manual Kaggle
  probe and no result artifact exists anywhere in `wiki/`. Its `SINGLE_EXAMPLE_MIB_PER_S = 9.01` is
  the DERIVED requirement (9.27 MiB at 1028.3 ms), never a measured throughput. Every statement
  about the data path's adequacy still rests on the sequential arithmetic alone, exactly as the
  plan's own `[unverified]` risk flag says.
- **Step 5's memo was therefore written before the verdict it consumes**, and its filename is
  `wiki/regulatory_ingestion_scope_2026-11-26.md` where the plan contracts
  `wiki/regulatory_ingestion_scope_2026-11-25.md`. **CORRECTION to the first version of this
  memo, which claimed no numerics-pinning test exists: one does.**
  `tests/test_gcsfuse_random_read_probe.py` pins `9.01`, `9.27` and `required_mibs`, so the plan's
  risk flag on that point is DISCHARGED. The first claim was an absence asserted from filenames
  without grepping `tests/`, which is the same error class as the rest of this memo exists to
  catch.
- **Step 6 never ran.** Both of its contracted files — `project_state/glm-umbrella-2026-10-07.md`
  and `soraya_runs/constraint-expiry.json` — are tracked and unmodified, so neither the decision
  state nor the constraint register records this arm. `.claude/execute-plan-state/` still reads all
  six steps `pending` with a null test baseline.

## The one consequential exposure

The bar declares its own provenance (`frozen: 2026-11-26`,
`frozen_before: any human regulatory-activity model score`) while living in an untracked file. An
untracked file has no history: the freeze is unverifiable to anyone who did not measure the mtimes
above, and it can be edited to fit a later result with no trace. The mtime ordering recorded here is
precisely the evidence a commit would make durable and a `git clean` would destroy — and
`git clean -fd` is already forbidden in this repo, which is currently the only thing protecting
two days of work.

**Committing it was NOT done here and is deliberately left as an authority call**, because making
another session's acceptance bar durable is an acceptance-bar act, not housekeeping.

## Scope of this verification

Read-only, one host, one pass. It checks the arm against its OWN plan contract and against the
owner module's semantics; it does not re-derive the statistic's correctness, does not run the Kaggle
probe, and says nothing about whether the metric is the right instrument. It also does not re-open
the substrate question: `wiki/human_locus_capability_probe_2026-11-26.json` already measured
`WITHIN_LOCUS_SUBSTRATE_UNAVAILABLE` (7,321 shared elements, exactly 2 observations each, **0** loci
clearing `min_n=30`), so on the only human substrate on disk this bar can currently return only
`INDETERMINATE_GROUP_FLOOR`. That is a substrate fact already recorded in `NEXT.md`, not a defect of
the bar.
