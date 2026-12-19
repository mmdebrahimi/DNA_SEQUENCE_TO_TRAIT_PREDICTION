## Lens status
Dispatch: conversation-driven (the recommended next step from this session's review).
Repo-index: absent — no `.repo-index/`, no `repo-index-status.sh`; source-only reading, no degradation.
Tools: sentrux present · gh present · codex ABSENT (not on PATH, no `~/.codex`) · graphify absent.
Host note: `python3` resolves only to the Microsoft Store stub and fails; the toolkit and every script
in this plan must be invoked as `python` or `uv run python`.
Wiki replay: `wiki/decisions-log.md` + `wiki/plans-index.md` scanned. Two HIGH-salience lessons bear
directly on this plan and are honoured in it — "grep the target before committing a replace step"
(2026-05-?? stale-content lesson) and "when a /brainstorm catches issues in a saved plan, edit the plan
in place rather than carrying a delta, because worktree agents read only the plan file".
Project rules: `project-rules.md` absent — Project Rules Check omitted.

## Problem Statement

A sizing probe took FOUR Kaggle submissions to produce one measurement. Each cycle costs 30–70 minutes
of wall clock. All three failures were detectable locally in seconds with no GPU:

1. `ModuleNotFoundError` at 33 s — a rewritten `main()` dropped `unpack()`, the call that extracts the
   payload onto `sys.path`.
2. REFUSED at 37 s — the frame-sanity rail read ATG at index 0 of a conditioned pair whose CDS starts
   at index 300, reporting 1.4% (the 1/64 chance rate) against the comparator's 80.7%.
3. REFUSED at 45 s — the identical reading, because the fix for (2) was applied to the sibling template
   and not to the probe, and the test written to hold it named the one file just edited.

The root cause is fork-by-copy with no shared core: three templates at 553 / 684 / 543 lines, 95%
identical-line overlap between two of them and 64–68% for the third pair, and ELEVEN functions defined
in all three under the same names. One defect class has produced three instances in three days. A
fourth class is live right now at six occurrences across four files (a comment and an `honest_limits`
string asserting that the `kmer` and `both` feature modes are "FRAME-BLIND by construction", which is
false — a measured base codon control of +0.0454 with spread 0.0475 is on record).

The amplifier is that no local execution path exists for these kernels. The remedy is a dry-run that
drives the EMITTED kernel locally in seconds, plus a narrow extraction so the code that CREATES the
corpus layout is the code that REPORTS it. Two Arm-A blockers must then be cleared through that harness
before the next submission: a train/inference BOS mismatch, and a confounded contrast that needs a
bare-CDS pad-masked control arm.

Non-goals: no Kaggle submission in this plan · no change to what the experiment measures · no weakening
of any integrity rail (two of four runs were correctly stopped by rails) · no edit to the five sha256-
pinned frozen files · no extraction of all eleven shared functions.

## Codebase Context


See: ./codebase-context.md

### Reusable-Code Survey

See: ./codebase-context.md#reusable-code-survey — carved to the sidecar by save-time auto-extract.
It is complete there: six reuse candidates (primary being the `BAKED_*`/env override pattern at
`scripts/kaggle/build_promoteratlas_finetune_kernel.py:258-290`) plus the explicit
searched-and-found-nothing line for graphify, `.repo-index/` and `scripts/kaggle/dryrun*`.

## Pre-Change Baseline

- **Four submissions, one measurement.** `glm-cds-sizing-probe-v1` ERROR (33 s), `v2` REFUSED (37 s),
  `v3` REFUSED (45 s), `v4` COMPLETE. Three of four were avoidable locally.
- **One defect class, three instances; a second class live at six occurrences across four files.**
- **No local execution path.** `scripts/kaggle/dryrun*` does not exist; no test imports or executes an
  emitted kernel.
- **Existing kernel test coverage is static or stubbed.** `tests/test_glm_cds_cond_masking.py` holds 14
  tests; every one is an AST/source check or runs `encode_conditioned` against a hand-written `FakeTok`
  that emits one token per 3 bases and has no special tokens. None would catch the BOS mismatch.
- **Duplication, measured.** 553 / 684 / 543 lines; 456 shared non-blank lines between capacity and
  cond (95% of the smaller), 293 and 314 for the probe pairs; 11 shared function names.
- **Corpus geometry is misreported in a committed artifact.** `corpus_bp` 17,657,400 against a
  35,373,658-byte corpus file.
- Full suite at last measurement: 14 failed / 6759 passed / 186 skipped, all 14 absent data.
- Frozen five byte-unchanged; prospective lock verifies at 2026-08-31.

## Verification Signal

- **The harness fails on each of the three historical defects when reintroduced, and passes when they
  are restored.** Proven both ways per defect, not asserted — this is the plan's primary signal, and a
  harness that cannot reproduce a past failure has not been shown to prevent the next one.
- **`manifest["corpus_bp"]` equals the corpus file's content byte count** (bytes minus one newline per
  sequence). This single assertion is what would have caught instance 3.
- **Training and inference agree on special tokens.** The token count the training path produces for a
  600 bp pair equals the count `generate_conditional`'s own tokenization convention produces for the
  same string, measured with the real cached tokenizer rather than a stub.
- **A bare-CDS pad-masked control arm is present and distinguishable** in the kernel's output record
  from both the base arm and Arm A.
- **Zero Kaggle submissions.** `git log` and the absence of any new slug in `scripts/kaggle_push_poll.py`
  history both confirm it; the whole point of the plan is that the next push is the first one it makes.
- The dry-run completes in the SECONDS range on 3 genomes with a stubbed model forward — if it reaches
  minutes it has become heavy work and belongs off this laptop.
- Frozen five byte-unchanged; prospective lock still verifies; tier-0 rule gate clean.

## Implementation Steps

### Step 1: Lift manifest geometry and the frame-sanity check into the corpus package
Files: dna_decode/glm/corpus.py, tests/test_glm_cds_cond_corpus.py
Depends on: none

**What changes:**
- Add `corpus_geometry(*, context_bp, length_bp)` returning the manifest `geometry` block, including
  the layout string and `cds_offset` — DERIVED from the arguments, never passed in by a caller.
- Add `frame_sanity(seqs, *, cds_offset)` returning `n_starting_with_ATG`, the fraction, and
  `measured_at_index`. The offset is a required keyword so no caller can default it to 0 silently.
- Have `build_conditioned_cds_pairs` carry `cds_offset=context` in its returned stats, so the code
  that creates the layout is the code that reports it.
- Add `assert_manifest_matches_corpus(manifest, corpus_path)` raising on a `corpus_bp` that disagrees
  with the file's content bytes.
- `dna_decode/glm/corpus.py` is NOT one of the five frozen files; confirm before editing.

**Test strategy:**
- `cds_offset` is 0 for a bare-CDS geometry and `context_bp` for a conditioned one, asserted from the
  helper's own output rather than from a literal.
- `frame_sanity` on synthetic pairs whose CDS begins with ATG by construction returns 1.0 at the
  context offset and approximately 1/64 at index 0 — the historical instance-2 signature.
- `assert_manifest_matches_corpus` raises on the real committed mismatch (17,657,400 vs the
  35,373,658-byte file) and passes on the corrected value.

### Step 2: Build the dry-run driver with a stubbed model forward and the real tokenizer
Files: scripts/kaggle/dryrun_kernel.py, tests/test_dryrun_kernel.py
Depends on: none

**What changes:**
- New `scripts/kaggle/dryrun_kernel.py <emitted_kernel.py>` that executes the EMITTED file — not the
  template — with `runpy`-style module globals patched, so the artifact under test is the artifact
  that ships.
- It sets the Step-3 env overrides to a scratch directory, a 3-genome corpus bound, and a stub-model
  flag; it does NOT edit the kernel.
- The stub replaces only the model FORWARD and the PEFT wrap. The tokenizer is the REAL cached
  `DNAKmerTokenizer` loaded from `D:/hf_cache`, because a stub tokenizer is the same defect shape as
  everything this plan is fixing — `FakeTok` has no special tokens and could never surface the BOS
  mismatch.
- Exit codes: 0 clean, 3 a kernel refusal (a rail fired — reported as a RESULT, not a harness error),
  4 a harness fault. A refusal must stay distinguishable from a crash.

**Test strategy:**
- The driver runs a minimal synthetic emitted kernel to completion and reports exit 0.
- A kernel that raises `SystemExit` returns exit 3, not 4 — a fired rail is a result.
- `python3` is unusable on this host; the test invokes the driver via `sys.executable`.
- The real tokenizer is loaded once and asserted to be `DNAKmerTokenizer` with `add_bos_token` true;
  if the cached snapshot is absent the test SKIPS with the path in the reason rather than silently
  falling back to a stub tokenizer.

### Step 3: Deduplicate the three CDS templates and make them locally drivable
Files: scripts/kaggle/cds_capacity_kernel_template.py, scripts/kaggle/cds_cond_kernel_template.py, scripts/kaggle/cds_sizing_probe_template.py
Depends on: Step 1

**What changes:**
- Replace each template's inline `in_frame_atg` computation and manifest `geometry` block with calls to
  the Step 1 helpers, so the duplicated code is deleted rather than kept in sync. The probe's wrong
  record name, builder credit, `"index 0 IS codon position 0"` string and `corpus_bp = len(seqs) *
  LENGTH` all disappear as a consequence rather than needing three separate fixes.
- Add the `os.environ.get` overrides beneath the Kaggle defaults, mirroring
  `build_promoteratlas_finetune_kernel.py:266-287` and citing its inertness argument in a comment:
  `CDS_OUT`, `CDS_INPUT_ROOT`, `CDS_MAX_GENOMES`, `CDS_STUB_MODEL`.
- Correct the fourth duplication instance in the same pass: the `PRIMARY_MODE` comment at
  `cds_capacity_kernel_template.py:70`, `cds_cond_kernel_template.py:88`,
  `cds_sizing_probe_template.py:104`, and the `honest_limits` string at capacity:516 / cond:647, all of
  which assert `kmer`/`both` are frame-blind by construction. The measured base codon control is
  +0.0454 with spread 0.0475 and `separates=False`; state that instead.
- Per the standing stale-content lesson, grep each literal before replacing it — the emitted kernels
  `glm_cds_capacity_kernel.py` and `glm_cds_sizing_probe_kernel.py` also carry these strings and are
  regenerated, not hand-edited.

**Test strategy:**
- A DERIVED test: every template that calls `build_conditioned_cds_pairs` must obtain its frame check
  and geometry from the package helpers and must contain no local `== "ATG"` comparison. Assert a
  minimum subject count so it cannot scope to zero — the exact failure of the test that let instance 3
  through.
- Each env override returns its Kaggle default when the variable is unset, so the remote path is
  unchanged.
- No template contains the frame-blind claim, pinned by a string-absence test proven non-vacuous
  against the current text.

### Step 4: Fix the BOS mismatch and add the bare-CDS pad-masked control arm
Files: scripts/kaggle/cds_cond_kernel_template.py
Depends on: Step 3

**What changes:**
- `encode_conditioned` stops passing `add_special_tokens=False` to both halves. Tokenize the context
  WITH the tokenizer's default convention (which prepends BOS, matching `generate.py:229`) and the CDS
  half WITHOUT, so exactly one BOS leads the pair and the boundary stays exact. Mask BOS along with the
  context, since inference supplies it rather than predicting it.
- Add a third arm: bare 300 bp CDS, pad-masked, at the same 6,792 steps. This restores the
  one-variable contrast against the comparator — Arm A currently moves conditioning and pad-masking
  together, so a difference cannot be attributed — and it is the only direct test of the pad-loss
  hypothesis, which these measurements price at well under an hour.
- Record in the output which arms are comparable to which, so the confound cannot be re-introduced by
  a later reader.

**Test strategy:**
- The training path's token count for a 600 bp pair equals `len(tok(ctx)) + len(tok(cds, no specials))`
  and equals the measured 101, using the real tokenizer.
- Exactly one BOS id appears per example, at position 0.
- BOS is masked (`-100`) and the scored token count still equals the CDS half's token count.
- The bare-CDS arm's scored tokens equal its full token count minus BOS, and its step count equals
  Arm A's — the matched-duration contract.

### Step 5: Drive the emitted kernels through the harness and record the result
Files: wiki/glm_cds_dryrun_2026-12-10.json, scripts/kaggle/glm_cds_cond_kernel.py, scripts/kaggle/glm_cds_sizing_probe_kernel.py
Depends on: Step 2, Step 4

**What changes:**
- Re-emit both kernels from the corrected templates via `build_glm_cds_capacity_kernel.py --template`.
- Run `dryrun_kernel.py` against each and record: which steps executed, the manifest-versus-corpus-bytes
  check, the token geometry from the real tokenizer, the BOS count, the scored-token count per arm.
- Reintroduce each of the three historical defects one at a time, confirm the harness catches each, and
  record the three before/after pairs in the artifact. A harness that has not reproduced a past failure
  is not evidence against the next one.
- Record explicitly that no Kaggle submission was made.

**Test strategy:**
- The artifact is re-parsed as JSON before it is cited (the standing guard against a hand-edited
  unparseable artifact).
- Manual: the dry-run's own wall time is recorded and must sit in the seconds range.

### Step 6: Correct the session-cap claim and pin the corpus-bytes invariant
Files: wiki/glm_cds_sizing_probe_2026-12-10.json, tests/test_glm_cds_cond_masking.py
Depends on: Step 1

**What changes:**
- Correct the committed sizing artifact's `honest_limits`, which asserts "8.87 h sits against a ~9 h
  session cap with ~1.5% margin, and that cap is MY constant, not a verified Kaggle limit". The cap is
  documented at 12.0 h in `build_promoteratlas_finetune_kernel.py:283`, the weekly quota is 30.0 h from
  `kaggle quota`, and two sessions have each consumed 8.57 h successfully. State the margin as about
  3.1 h against the documented cap while keeping the honest half — the empirical ceiling actually
  observed is 8.57 h, so 8.87 h is marginally above anything yet demonstrated.
- Keep the 8-step-to-88,287-step extrapolation caveat unchanged; the cap correction does not touch it.
- Add the derived manifest-fields test alongside the existing derived ATG test, so the invariant that
  caught instance 2 and the invariant that missed instance 3 are both enforced by subject derivation.

**Test strategy:**
- The artifact re-parses as JSON and its corrected cap figures reconcile arithmetically (8.87 against
  12.0 leaves 3.13).
- The new derived test fails when a template's manifest fields are reverted to the comparator's and
  passes when restored — proven both ways.

## Execution Preview

- **Wave 0:** Step 1 (corpus package) · Step 2 (dry-run driver) — disjoint files, parallel.
- **Wave 1:** Step 3 (three templates) · Step 6 (artifact + tests) — disjoint files, parallel.
- **Wave 2:** Step 4 (cond template training path).
- **Wave 3:** Step 5 (emit, drive, record).
- Total 4 waves · max parallelism 2 · critical path Step 1 → 3 → 4 → 5.
- No intra-wave file overlap: Wave 0 touches `dna_decode/glm/` plus one new script; Wave 1 splits
  templates from wiki-and-tests; Waves 2 and 3 are single-step.

## Risk Flags

- **A stub that accepts anything proves nothing.** The dry-run's value rests entirely on the stub being
  narrow: model forward and PEFT wrap only, with the REAL tokenizer. Mitigated in Step 2 and pinned by
  a test that refuses a stub tokenizer, but it is the plan's central fragility.
- **Tokenizer version skew is real and unresolved [unverified].** Local `transformers` is 5.14.1; the
  Kaggle run reported 5.20.2. The dry-run therefore bounds LOCAL agreement between training and
  inference, not remote agreement. Step 5 records both version strings so a future divergence is
  attributable rather than mysterious.
- **Editing three templates is itself the duplicated work this plan exists to reduce.** Step 3 is where
  that bites. Step 1 is what bounds it: the duplicated code is DELETED, not synchronised. If Step 3
  finds itself making the same edit three times without deleting anything, the extraction in Step 1 was
  too narrow and should be widened before proceeding.
- **`python3` is the Microsoft Store stub on this host and fails outright.** Every invocation must be
  `python` or `uv run python`; the review toolkit itself only ran under `python`.
- **Compute placement.** The dry-run must stay in the seconds range (3 genomes, stubbed forward). If it
  grows into real training it becomes heavy work and must move to Kaggle or a server under the standing
  rule, not run here beside a peer session.
- **A fired rail is a result, not an error.** Step 2's exit-code split exists so the harness cannot
  train a reader to treat refusals as noise — two of four runs were correctly stopped by rails and that
  behaviour is being protected, not reduced.
- **Pre-existing and out of scope:** the full suite carries 14 failures, all absent data (cyp4f2/GeT-RM
  7, essentiality-ladder 5, pneumo cps DB 1, README quickstart 1). None is touched here; they must not
  be counted as regressions by Step 5.

## Open Questions

None — both candidates were technical and are decided in-plan rather than referred upward. Arm B is
plannable as a single session: the cap is documented at 12.0 h, not the 9 h I asserted, leaving about
3.1 h of margin at the measured 8.87 h, so neither a 2-epoch cut nor checkpoint-chaining is needed
(Step 6 records the correction, including that 8.57 h is the highest figure yet demonstrated). The
extraction is scoped narrow — geometry and the frame check, not all eleven shared functions — with
Step 3 carrying an explicit trigger to widen it if the same edit has to be made three times without
deleting anything. No authority call remains outstanding.

## Verification

1. `uv run python -m pytest tests/test_glm_cds_cond_corpus.py tests/test_dryrun_kernel.py tests/test_glm_cds_cond_masking.py -q` — all pass, count recorded against the 14-test baseline.
2. `uv run python scripts/kaggle/dryrun_kernel.py scripts/kaggle/glm_cds_cond_kernel.py` — exit 0, seconds.
3. Same for `glm_cds_sizing_probe_kernel.py` — exit 0.
4. Each of the three historical defects reintroduced in turn makes the harness fail, and restoring makes it pass — three recorded before/after pairs.
5. `uv run python scripts/check_rules.py` — tier 0 clean, no VACUOUS.
6. Frozen five byte-unchanged (`git diff --stat` names none of them) and `prospective_lock.verify_lock` returns ok at 2026-08-31.
7. Every touched `wiki/*.json` re-parses.
8. No new Kaggle slug pushed.

## Save-time amendments

Captured at: 2026-12-12
Source: `/save-plan` arguments

**Audit-notes-only contract.** This block is provenance for human readers. `/execute-plan` reads ONLY
`## Implementation Steps` for executable work; nothing here is an executable instruction. If an
amendment ever changes a Step's contract (file list, dependencies, structure), re-run
`/technical-plan` before `/execute-plan` rather than relying on this section being read.

- cap corrected to the documented 12.0 h (not my asserted 9 h)
- loss-masking decided as context-masked for comparator parity
- extraction scoped narrow with a widen-trigger in Step 3

<!-- toolkit: check=clean waves=clean gate=fired:open-questions,unverified -->
