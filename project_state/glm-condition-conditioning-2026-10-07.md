# GLM G-C — Condition-conditioned expression oracle
<!-- project-schema: 0.1 -->

> Initialized 2026-10-07. Project ID: glm-condition-conditioning-2026-10-07. Originating goal (verbatim user input): "Build the bacterial analogue of AlphaGenome's cell-state conditioning: one oracle conditioned on growth medium, tested against two separate per-medium oracles."

## Project Context
- **Project ID:** glm-condition-conditioning-2026-10-07
- **Project root:** C:\Users\Laptop Portable\pythonprojects\dna_decode
- **Captured:** 2026-10-07
- **Originating goal:** One expression oracle conditioned on growth medium, versus two separate per-medium oracles.
- **Refined goal (3c):** Determine whether a single model taking (sequence, medium) beats two independent per-medium models on held-out position-blocked data, by >=0.02 Spearman, with each arm scored against its own replicate-derived ceiling.
- **Horizon (months):** 12 (nominal; real expected duration ~1 week)
- **Schema:** project-schema 0.1
- **Portfolio:** GLM umbrella, family **G-C**. Independent of G-A by construction — G-A changes the REPRESENTATION, G-C changes the CONDITIONING. See `plans/GLM_Portfolio_Decompose_2026-10-07.md`.

## Empirical Concerns
- **Verdict:** PASS
- **Check status:** attempted
- **Provisional:** NO
- **Findings:** Verified against `wiki/glm_genomewide_oracle_2026-10-07.json`: within-condition single-replicate agreement LB **0.4578** / M9 **0.4774** (mean 0.4676); cross-condition single-vs-single mean **0.4062** over the four pairings; noise-matched gap **-0.0614**; n_shared **297,599**; unmatched average-vs-average **0.5025**; ceiling-if-condition-were-irrelevant **0.6371**; disattenuated true cross-condition **0.7887**; verdict `CONDITION_CARRIES_SIGNAL` — ALL CONFIRMED. The derived claim "~38% of real variance is condition-specific" is 1 - 0.7887^2 = 0.378, arithmetic on a confirmed figure, and is labelled derived rather than measured. No WebSearch performed: every claim is an internal measurement with a committed artifact, which a web search cannot adjudicate.

## Project vs Research-Program
- **Verdict:** PASS
- **Provisional:** NO
- **Classification:** project
- **Rationale:** Two media, one already-downloaded substrate (297,599 shared fragments), a named comparator (two separate models), a named margin (>=0.02), and a named split (`position_blocked_split`, already implemented). The motivating effect is already measured positive, which makes this the portfolio's lowest-risk family rather than an open-ended inquiry.

## Refinement Candidates
- **Verdict:** PASS
- **Provisional:** NO
- **Refined-from:** originating-goal
- **Candidates:**
  1. **(ADOPTED)** One (sequence, medium) model vs two per-medium models, >=0.02 on held-out position-blocked data, each arm against its own ceiling.
  2. Cheaper first cut: a shared ridge with a medium indicator feature. Answers "does sharing help at all" before any architecture is involved, and is hours not days.
  3. Harder: predict the DELTA between media directly (sequence -> LB minus M9), which targets the condition-specific variance rather than the shared component. Higher value, much lower signal-to-noise.
  4. Rejected: pool both media into one training set with no medium input. Named only to exclude it — that discards the condition signal entirely and would look like a fair baseline while answering nothing.

## Goal Hierarchy
### Long-term (12+ months tier)
An oracle that answers "how strongly does this sequence express" conditioned on the environment, which is the prerequisite for a trait that depends on environment.

### Mid-term (3-12 months)
| # | Milestone | Success Criterion | Horizon |
|---|---|---|---|
| 1 | Shared-ridge + medium indicator | Beats two separate ridges, or does not, on held-out data | 3 days |
| 2 | Per-arm ceilings computed | LB and M9 ceilings derived separately; no shared normaliser | 1 day |
| 3 | Verdict + artifact | Committed artifact stating whether conditioning helps, either way | 1 week |
| 4 | Optional merge with G-A | If G-A produces an encoder, re-test conditioning on top of it | 1 month |

### Short-term (<=1 month)
| # | Action | Class | Owner | Horizon |
|---|---|---|---|---|
| 1 | Compute LB and M9 ceilings separately and pin them | run-tests | Soraya | 2 hr |
| 2 | Implement the two-vs-one comparison with a shared position-blocked split | edit-local-code | Soraya | 1 day |
| 3 | Add a medium-shuffled null (shuffle the medium label) so a spurious gain is detectable | edit-local-code | Soraya | 3 hr |
| 4 | Run, commit artifact, record verdict | run-tests | Soraya | 1 day |

## MVP Criteria

Attempt budget: 3 per criterion. **MVP = an answered question**, not a won bet.

| # | Criterion | Kind | Predicate |
|---|---|---|---|
| 1 | The comparison script exists | file-exists | `scripts/glm_condition_conditioning.py` |
| 2 | Its tests pass | test-exit-0 | `uv run pytest tests/test_glm_condition_conditioning.py -q` |
| 3 | A verdict artifact exists | file-exists | `wiki/glm_condition_conditioning_2026-10-08.json` |
| 4 | The verdict is recorded here | project-state-row | Action Log row whose outcome names the verdict |
| 5 | The pre-registered control arm came out FLAT (validity) | project-state-row | Action Log row recording `null_clean=true` from the gate artifact |
| 6 | The frozen seed list + training protocol were used (validity) | project-state-row | Action Log row recording `registered_protocol_used=true` from the gate artifact |

**D1 (2026-10-07) — the two validity predicates above are LOAD-BEARING, not ceremony.** The original four
(module exists / tests exit 0 / artifact exists / ledger row) are ALL satisfied by a BROKEN RUN that writes a
null-result artifact. So the bar as first written made a *fake* negative reachable, which is worse than either
"require a win" (which would make a genuine recorded negative unreachable) or "accept any artifact". The
adopted rule is: **require the experiment to be provably VALID, then accept either outcome.** Both predicates
read a machine-readable field the gate script stamps into its own artifact — not a human claim.

**Path correction (2026-10-08).** Criterion 2 named `tests/test_glm_condition.py`; the test file written for
this family is `tests/test_glm_condition_conditioning.py` (the project's `test_<script>` convention, as with
`test_glm_tile_headroom.py`). As written the predicate was permanently unsatisfiable — **the second such
mis-specified path in this family's bar**, after criterion 3's `_2026-10-07.json`. It did fail CLOSED
(pytest exits 4 on a missing file, verified, so it would have blocked the MVP rather than passing vacuously),
which is the safe direction but still a bar that could never be met. Corrected to the real path; the
criterion itself ("its tests pass") is unchanged and the bar is not relaxed.

## State Snapshot
### Assumptions
- Two conditions is enough to show sharing helps, if it helps — **medium**. Two is the minimum; a null result at n=2 conditions is weak evidence against conditioning in general.
- The shared component dominates, so a shared trunk should win — **medium**; disattenuated cross-condition 0.789 says most variance IS shared.
- Position-blocked splitting is as necessary here as elsewhere — **high** (91.5% of consecutive fragments overlap, measured).
- The fragment substrate is usable despite its low ceiling (0.793) — **medium**; it is the only two-condition substrate available.

### Evidence
| # | Claim | Source | Confidence | Captured |
|---|---|---|---|---|
| 1 | Condition carries signal beyond noise: cross 0.4062 below within 0.4676, gap -0.0614, n=297,599 | wiki/glm_genomewide_oracle_2026-10-07.json | high | 2026-10-07 |
| 2 | Disattenuated true cross-condition correlation 0.7887, so most variance is SHARED and ~38% is condition-specific (derived) | same artifact | high | 2026-10-07 |
| 3 | The unmatched average-vs-average comparison reads 0.5025 and INVERTS the answer | same artifact | high | 2026-10-07 |
| 4 | Fragment ceilings differ by medium: LB 0.7928, M9 0.8014 — so each arm needs its own | same artifact | high | 2026-10-07 |
<!-- project-state:end:evidence -->

### Unknowns
- Whether a medium indicator is enough, or whether conditioning needs to modulate the representation.
- Whether the ~38% condition-specific variance is concentrated in a subset of fragments (e.g. catabolic promoters) rather than spread.
- Whether two conditions can distinguish "sharing helps" from "more training data helps" — the shared model sees 2x the rows.
- Whether the peak-tile subset also has two media (it does not appear to), which would otherwise give a cleaner substrate.

### Hypotheses (Active)
| ID | Statement | Status (open/under-investigation/falsified/confirmed) | Last-tested |
|---|---|---|---|
| GC-H1 | A (sequence, medium) model beats two separate per-medium models by >=0.02 | open | never |
| GC-H2 | The gain, if any, survives a medium-shuffled null | open | never |
| GC-H3 | Any gain is explained by doubled training data rather than by conditioning | open | never |
| GC-H4 | Condition-specific variance is concentrated in catabolic/regulated promoters | open | never |
<!-- project-state:end:hypotheses -->

### Decisions Made
| Decision | Date | Notes |
|---|---|---|
| Each arm is scored against its OWN replicate-derived ceiling | 2026-10-07 | LB 0.7928 and M9 0.8014 differ; a shared normaliser rescales one arm |
| A medium-SHUFFLED null is mandatory, not optional | 2026-10-07 | GC-H3 is the live confound: the shared model sees 2x the data, so a gain is ambiguous without it |
| All comparisons are noise-matched | 2026-10-07 | The unmatched form inverted this family's own founding measurement |
| D1: MVP = an answered question, but ONLY behind validity predicates (`null_clean`, `registered_protocol_used`) | 2026-10-07 | The original four predicates are all satisfied by a broken run writing a null-result artifact; see wiki/glm_authority_decisions_2026-10-07.md |
<!-- project-state:end:decisions-made -->

### Pending Decisions
| Decision | Proposer | Blocker | Notes |
|---|---|---|---|
| Ratify the drafted idea-anchor | Soraya | user | `features/glm-condition-conditioning/idea-anchor.md` |
| Whether a 2-condition null result closes the family or defers it pending more conditions | Soraya | GC-H1 result | Two conditions is the minimum; a null is weak evidence against conditioning generally |
<!-- project-state:end:pending-decisions -->

## Bellman-Inspired Decision Frame

### Current state (one-line summary)
TERMINAL, verdict NO_GAIN. Condition carries real signal (noise-matched gap -0.0614 on 297,599 shared fragments; disattenuated true cross-condition 0.7887), AND a conditioned model HAS been built and scored -- the previous text saying none had been is contradicted by row 2. partial_pooling reached +0.2033 against two_model's +0.2032 on 297,868 coordinate-keyed LB/M9 fragments under position-blocked splits: a gain of +0.0001 against a bar of 0.02. Scoped to PROKARYOTIC media conditioning; the eukaryotic machinery that makes cell-state conditioning pay is absent from this substrate.

### Target state / terminal condition
A committed artifact stating whether one (sequence, medium) model beats two separate per-medium models on held-out position-blocked data, with a medium-shuffled null ruling out the doubled-data explanation.

### Progress proxy
- **v0.1 metric:** `unknowns-retired` + `gates-passed`. 4 unknowns, 4 hypotheses at init; 0 retired.

### Candidate next actions

**REFRESHED 2026-10-18 — family is TERMINAL; all four rows delivered 2026-10-08.**
(The refresh note lives BELOW the heading on purpose: `advance_ranker._section_slice`
anchors on `^### Candidate next actions[ 	]*$`, so any suffix on the heading line makes
the whole family read `degraded-input` and vanish from the gate. Measured here by doing it.)

> **Why terminal:** all 6 MVP criteria were confirmed satisfied on disk in Action Log row 3
> (2026-10-11), which also journaled the four `[done:…]` markers. The acceptance decision is
> therefore already recorded — this refresh is bookkeeping, not a new judgement. What was never
> done is the table below, because `/project-state` v0.4 has **no op for the candidate table**
> (documented v0.5 API gap; direct-Edit + Action-Log mirror is the sanctioned workaround).
>
> Leaving the delivered rows live had a measured cost: `advance_ranker` ranked this family
> **top-eligible at `bucket=high`** with `NO PENDING CANDIDATE`, so a `--advance` that trusted
> `table[0]` would have re-run finished work. Same shape as the note in
> `doubt-layer-2026-08-31.md` — *"leaving completed work here made a finished family rank first
> on the portfolio frontier."*

| # | Action | Class | Expected progress | Expected info gain | Uncertainty | Cost |
|---|---|---|---|---|---|---|
| 1 | ~~Pin LB and M9 ceilings separately~~ **DELIVERED 2026-10-08** — per-medium ceilings in `wiki/glm_condition_conditioning_2026-10-08.json` (`per_medium_ceilings`; LB 2-rep reliability 0.6281, sequence-model ceiling 0.7925). `[done:17580492]` | stop | none — delivered | none | none | none |
| 2 | ~~Shared-ridge + medium indicator vs two ridges~~ **DELIVERED 2026-10-08** — this was the PRIMARY arm. `partial_pooling` +0.2033 vs `two_model` +0.2032 = **gain +0.0001 against a 0.02 bar**, two orders of magnitude short. `verdict: NO_GAIN`. `[done:59825d35]` | stop | none — delivered | none | none | none |
| 3 | ~~Medium-shuffled null~~ **DELIVERED 2026-10-08** — `null_clean=true` (shuffled gain −0.0006), stamped into the artifact as a machine-readable field per D1 rather than asserted. `[done:27967dce]` | stop | none — delivered | none | none | none |
| 4 | ~~Run, commit, record verdict~~ **DELIVERED 2026-10-08** — 10-seed sweep over 297,868 coordinate-keyed LB/M9 fragments, position-blocked; memo `wiki/glm_condition_conditioning_result_2026-10-08.md`. `[done:74238f74]` | stop | none — delivered | none | none | none |

**No follow-on belongs in THIS family.** The live follow-up named in `NEXT.md` — re-run the
selection measurement with the hybrid as primary scorer — is tile/selection work and needs its
own pre-registered run; adding it here would smuggle a new question into a bar that is closed.
Do not re-open G-C to host it.
<!-- project-state:end:candidate-actions -->

### Re-evaluation trigger
- **Default:** re-run `/project-state` after any action class fires.
- Immediate if action 3 shows the gain survives shuffling by less than the gain itself — that confirms GC-H3 and the headline must be withdrawn.

## Allowed Action Classes (v0.2 placeholder — not enforced in v0.1)
- `propose` / `research` / `write-plan` / `run-tests` / `ask-user` / `stop` — auto; `edit-local-code` — REQUIRES per-action human approval

## Action Log
| # | Date | Action class | Description | Outcome |
|---|---|---|---|---|
| 1 | 2026-10-07 | propose | project-init protocol executed by hand for GLM family G-C | ledger created; 3a PASS (all figures verified against the committed artifact), 3b PASS project, 3c PASS |
| 2 | 2026-10-08 | run-tests | G-C 10-seed sweep executed: partial_pooling (PRIMARY) vs two_model on 297,868 coordinate-keyed LB/M9 fragments, position-blocked splits, pooling strength selected on an inner TRAIN-only split | **VERDICT NO_GAIN** — partial_pooling +0.2033 vs two_model +0.2032, gain **+0.0001 against a bar of 0.02** (two orders of magnitude short, not marginal). `null_clean=true` (shuffled gain −0.0006) and `registered_protocol_used=true`, both stamped by the script into `wiki/glm_condition_conditioning_2026-10-08.json`, so D1's two validity predicates hold on a machine-readable field rather than a human claim. Memo: `wiki/glm_condition_conditioning_result_2026-10-08.md`. THREE defects found en route, two of them mine: (a) the full-interaction arm is DEGENERATE with the comparator by construction (corr 0.9999998 on synthetic truth with medium-specific coefficients; equal to 4dp on real data at the median); (b) the pooling scale was a silent NO-OP — applied BEFORE StandardScaler, which divides out a constant column factor, so all three conditioned arms were secretly ONE model (r=0.9999970, same to 7dp); fixed by moving the penalty AFTER standardisation (block penalised by alpha/c²) and pinned by a test that asserts a pre-scaler scale is inert and a post-scaler one is not; (c) MVP criterion 2 named a test file that could never exist — failed closed (pytest exit 4), the second mis-specified path in this bar. The pooling curve is FLAT (0.0001 spread; argmax wanders 0.03/0.1/1.0 across seeds) so the selected scale is NOISE — pooling strength is not a lever here. Partial mechanistic account: CENTERING the unit-sum 3-mer block makes the design exactly rank 63 of 64 (cond 9.3e14), so ridge alpha is already load-bearing. Also measured: the pooled metric's excess over per-medium-mean IS the medium offset (shuffling collapses pooled 0.3085 → 0.2027 ≈ its own pmm 0.2026), upgrading an asserted caveat to a demonstrated one. Engineering: features were 97% of cost (181s vs 4s ridge); caching one pass per medium cut the sweep ~3.5h → ~35min, bit-faithful (two_model +0.2013/+0.1916 on seeds 0/1, reproduced on 3 separate runs) |
| 3 | 2026-10-11 | stop | G-C terminal confirmed during --advance: all 6 MVP criteria satisfied on disk | Criteria 1/2/3 (script, tests, artifact) and 4/5/6 (verdict row naming NO_GAIN with null_clean=true + registered_protocol_used=true) all hold; wiki/glm_condition_conditioning_2026-10-08.json carries stage=step5-all-arms, verdict=NO_GAIN, gain +0.0001 against a 0.02 bar. No work re-run. Journaling the four completed candidates so a later --advance cannot redo them: [done:17580492] [done:59825d35] [done:27967dce] [done:74238f74]. NOTE: the ranker's advisory already flagged these as looks-already-done; marking makes it exact. |
| 4 | 2026-10-18 | edit-local-code | Refreshed the stale `### Candidate next actions` table to reflect the terminal recorded in row 3: all four rows struck through as DELIVERED 2026-10-08 with their `[done:...]` markers inline, plus a note that no follow-on belongs in this family. Direct-Edit + this mirror, per the documented v0.4 API gap (no `/project-state` op owns the candidate table). | **Measured effect on the gate:** before, `advance_ranker` ranked G-C **top-eligible at `bucket=high`** while reporting `NO PENDING CANDIDATE - all 4 row(s) already done`, so a `--advance` trusting `table[0]` would have re-run finished work; after, G-C ranks **last at `bucket=unknown`** and the four already-done warnings are gone. **A defect found by committing it:** writing the refresh note as a heading SUFFIX (`### Candidate next actions - REFRESHED ...`) made the whole family read `degraded-input - no marker-anchored slice`, because `advance_ranker._section_slice` anchors on `^### Candidate next actions[ 	]*$`. Note moved below the heading and the reason recorded inline. The same suffix pattern is present in `dna-decode-2026-05-11.md`, `...-scratch.md` and `ecoli-pathotype-prediction-cli-2026-05-26.md`; blast radius measured as ZERO live ranked families (the first is read as the umbrella, the second is untracked scratch, the third is at a recorded terminal and in no umbrella's family list), so they were REPORTED and deliberately not edited. |
| 5 | 2026-10-19 | edit-local-code | **The four `[done:]` markers this family journaled on 2026-10-11 CANNOT fire, and the cause is circular: the marker was embedded IN the candidate row it marks.** `candidate_replay.done_marker` hashes the ACTION TEXT, so appending `` `[done:17580492]` `` to row 1 changed that text and the id recomputed from it is now **12b521ff**, not 17580492. The journaled id can therefore never match the live row again -- **a done-marker embedded in its own row invalidates itself.** Measured, not inferred: `advance_ranker` reports this family `eligible` with `next_action = '~~Pin LB and M9 ceilings separately~~ **DELIVERED 2026-10-08** ...'` and only ADVISORY term-match warnings (81%/92%/100%) for rows 2-4 -- no deterministic skip on any row, despite all four being genuinely delivered and the family having correctly declared itself TERMINAL. Journaling the ids computed from the CURRENT row text so the skip can fire: row 1 [done:12b521ff], row 2 [done:659e51b1], row 3 [done:4ef65943], row 4 [done:91160e9c]. **The rows are deliberately NOT edited** -- editing them would change the text again and orphan these ids too, which is the whole defect. The 2026-10-18 refresh note's reasoning stands and nothing it decided is reversed here; what it could not know is that its own marker placement was self-defeating. **Reusable rule: put the done-marker in the Action-Log OUTCOME only, never in the candidate row.** `glm-learned-representation` rows 8-9 work for exactly that reason. | Verified against the live ranker before and after. No candidate row, artifact, number or measured value touched -- Action-Log append only, fully reversible. This closes the stale `next_action` that the family's own refresh note had measured as making a finished family rank on the frontier; the note's fix (annotate the rows) addressed the human reader, and this addresses the deterministic detector, which are two different consumers. |
| 6 | 2026-10-29 | research | **The MVP-bar parser is blind to this ledger's bar, and for one of the two families the misread is the DANGEROUS one.** `mvp_criteria._LIST_ITEM` is `^\s*[-*]\s+(.*\S)\s*$` -- markdown LIST items only -- while this family writes its six criteria as a markdown TABLE, so `parse_mvp_criteria` returns **0 of 6**. Measured on both G-A and G-C: 6 table rows naming a real predicate kind, 0 parsed. | `parse_diagnosis` -> **`empty-section`** on this ledger, and that is the hazardous half: the R18 rail classes `no-section` / `empty-section` as honest nothings that LICENSE proposing a bar. So `/soraya --until-mvp glm-condition-conditioning` would have proposed and written a NEW acceptance bar over the FROZEN six-row one that carries the D1 authority decision and the 2026-10-08 path correction -- silently redefining frozen acceptance criteria, the exact harm R18 exists to prevent. The bar itself is fine and already satisfied: row 3 recorded all 6 criteria met on disk 2026-10-11. **Do not run `--until-mvp` against this family until constraint `mvp-bar-parser-blind-to-table-format` expires.** No criterion, candidate row, artifact or number touched -- Action-Log append only. |
| 7 | 2026-10-30 | research | **The BOUNDARY of this family's NO_GAIN verdict, which the ledger did not state.** The one-sequence-to-many-outputs expansion that makes cell-state conditioning pay in EUKARYOTES is implemented by machinery ABSENT from this substrate: spliceosome composition, cell-type-specific snRNA expression, and chromatin accessibility. A eukaryotic cell gets ~75,000-500,000 distinct proteins from ~20,000 protein-coding genes by splicing one pre-mRNA differently per cell type (the canonical case, alpha-tropomyosin, yields five tissue-specific proteins from one gene). Bacteria have no splicing layer at all, so on LB/M9 MPRA fragments conditioning on medium SHOULD buy very little -- the mechanism cannot operate here. | **So NO_GAIN is evidence from a system where the effect is structurally unavailable, NOT evidence against condition-conditioning generally.** NOTHING IS REVISED: the verdict NO_GAIN stands, the gain +0.0001 against the 0.02 bar stands, null_clean=true and registered_protocol_used=true stand, and the terminal status recorded in row 3 (all 6 MVP criteria satisfied on disk) stands. This row adds a scope boundary, not a correction. HONEST ABOUT ITS OWN MARGINAL VALUE: this ledger's originating goal already reads "Build the bacterial analogue of AlphaGenome's cell-state conditioning", so the substrate cue was already present -- what was missing is the CONSEQUENCE, which is the part a later reader needs in order not to carry the negative across the clade boundary. Per the standing rule, say what was TESTED (partial_pooling vs two_model on 297,868 coordinate-keyed prokaryotic MPRA fragments) rather than what is impossible. Source of the mechanism account: an external explainer on eukaryotic transcription and splicing, transcribed and analysed 2026-10-30; it is a LEAD to a citation, not a citable source -- the provenance-gated `constraints/` layer requires source_url + verbatim_quote and a video does not satisfy that. No criterion, candidate row, hypothesis row, artifact or number touched -- Action-Log append only. |
| 8 | 2026-12-07 | edit-local-code | Closed the constraint THIS LEDGER registered. Row 6 (2026-10-29) diagnosed the MVP-bar parser blindness in full -- the regex, the empty-section misread, the exact harm -- and registered `mvp-bar-parser-blind-to-table-format` rather than fixing it. The fix is now applied in my_skills commit 2c35c7b: parse_mvp_criteria and parse_diagnosis read TABLE ROWS as well as list items, and a row that cannot be joined into a predicate is still counted as an item so a misspelled Kind column reports unparseable-items rather than reverting to empty. | EXPIRED AND RESOLVED. This constraint's OWN expiry test -- parse_mvp_criteria on this ledger == 6 -- now exits 0; it is recorded resolved via ConstraintRegister.resolve (22 constraints remain). ConstraintRegister.check still reports needs-runner because that module never shells out by design, so the test was run through the gate by hand (read-only python -c). CREDIT WHERE IT IS DUE: row 6 got this right six weeks ago, INCLUDING the counter-intuitive part -- that glm-learned-representation is protected only because four unrelated prose bullets trip the unparseable branch, while a TIDY section is the exposed one, so a cleaner ledger is the more dangerous one. I re-derived that asymmetry independently and it was already on the record; this is a rediscovery, not a discovery. WHAT THE RE-MEASUREMENT ADDED: row 6 named 2 affected ledgers; measured 2026-12-07 it is 11 of 11 ledgers carrying a bar parsing ZERO, with 4 in the hazardous empty-section state. AND A LIMIT ROW 6 DID NOT STATE: parsing is not evaluating. Of the 24 criteria that now parse, only 15 are evaluable -- the other 9 are `project-state-row` predicates written as PROSE, and evaluate() partitions that arg on ':' and returns False on an empty pattern, so they are permanently unmet. Every one of the 5 parsing ledgers has at least one, so none can read mvp-reached. That fails closed, which is the safe direction, but row 3's claim that this family's six criteria were 'met on disk' is an on-disk reading and not an evaluate() result. I ALSO OVERRODE A DELIBERATE DEFERRAL: row 6 declined the fix on the R20 ladder as user:acceptance-bar, surfaced for ratification. The authority I acted on is this session's explicit directive -- that technical and scoping calls are mine on best judgement, plus a verbatim instruction to rewrite acceptance criteria. Recording the override rather than letting the deferral look satisfied. |
| 9 | 2026-12-24 | edit-local-code | /project-state --update-last-evaluation | NOT init-only: this family reached its TERMINAL on 2026-10-08 and all 8 rows are logged. VERDICT NO_GAIN -- partial_pooling (PRIMARY) +0.2033 vs two_model +0.2032 on 297,868 coordinate-keyed LB/M9 fragments under position-blocked splits, with pooling strength selected on an inner TRAIN-only split: a gain of +0.0001 against a bar of 0.02, two orders of magnitude short. Row 3 confirmed all 6 MVP criteria satisfied on disk. Row 7 added the BOUNDARY the ledger did not state: the one-sequence-to-many-outputs expansion that makes cell-state conditioning pay in EUKARYOTES is implemented by machinery ABSENT from this substrate (spliceosome composition, cell-type-specific snRNA expression, chromatin accessibility), so the null is scoped to PROKARYOTIC MEDIA conditioning and is NOT evidence against conditioning generally. Rows 5, 6 and 8 are instrument defects found and closed: the four [done:] markers could not fire because the marker was embedded IN the action text that is hashed to produce it, and the MVP-bar parser was blind to this ledger's TABLE-formatted bar (0 of 6 parsed), registered as a constraint in row 6 and FIXED in row 8. CAVEAT: the frame still reads 'no conditioned model has been built', which row 2 contradicts. Signal covers all 8 rows. |
| 10 | 2026-12-24 | edit-local-code | Corrected a frame line that its own row 2 contradicts: it said no conditioned model had been built, when the 10-seed partial-pooling sweep was built and run to NO_GAIN | AC9 direct-Edit plus this mirror. Old text preserved inline as a visible correction rather than deleted. |
<!-- project-state:end:action-log -->

## Open Questions for User
- **Ratify or redirect the drafted idea-anchor** at `features/glm-condition-conditioning/idea-anchor.md`.
- **Is two conditions enough to count?** If conditioning fails at n=2 media, that is weak evidence against conditioning in general. Whether that closes the family or defers it is an acceptance-bar call and therefore yours.

## Last Evaluation (v0.2 placeholder — not enforced in v0.1)
- **Date:** 2026-12-24
- **Progress signal:** NOT init-only: this family reached its TERMINAL on 2026-10-08 and all 8 rows are logged. VERDICT NO_GAIN -- partial_pooling (PRIMARY) +0.2033 vs two_model +0.2032 on 297,868 coordinate-keyed LB/M9 fragments under position-blocked splits, with pooling strength selected on an inner TRAIN-only split: a gain of +0.0001 against a bar of 0.02, two orders of magnitude short. Row 3 confirmed all 6 MVP criteria satisfied on disk. Row 7 added the BOUNDARY the ledger did not state: the one-sequence-to-many-outputs expansion that makes cell-state conditioning pay in EUKARYOTES is implemented by machinery ABSENT from this substrate (spliceosome composition, cell-type-specific snRNA expression, chromatin accessibility), so the null is scoped to PROKARYOTIC MEDIA conditioning and is NOT evidence against conditioning generally. Rows 5, 6 and 8 are instrument defects found and closed: the four [done:] markers could not fire because the marker was embedded IN the action text that is hashed to produce it, and the MVP-bar parser was blind to this ledger's TABLE-formatted bar (0 of 6 parsed), registered as a constraint in row 6 and FIXED in row 8. CAVEAT: the frame still reads 'no conditioned model has been built', which row 2 contradicts. Signal covers all 8 rows.