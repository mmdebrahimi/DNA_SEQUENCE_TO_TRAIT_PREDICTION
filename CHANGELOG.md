# Changelog

All notable changes to `dna_decode`. Format loosely follows [Keep a Changelog](https://keepachangelog.com/);
this is a solo research-tool repo so the granularity is per-release-theme, not per-PR.

## [Unreleased]

> **DORMANT SINCE 2026-10-27, DELIBERATELY — read `LESSONS_LEARNED.md` for the gap.** Work after that
> date (2026-11 / 2026-12: the regulatory/MPRA substrate, the panel-direction hardening, the GLM CDS
> sizing probe and the local dry-run harness) was recorded in `LESSONS_LEARNED.md`, `wiki/` artifacts and
> `wiki/decisions-log.md` instead. The six-week gap below is a change of venue, NOT a quiet period, and
> it is noted here rather than back-filled: entries reconstructed from memory would be exactly the kind
> of undated restatement this repo keeps correcting. Reviving per-theme entries here is an open call.

### 2026-10-27 (j) — the first REAL Kaggle run, and the two guards it earned

- **THE RUN HAPPENED, on a misconfigured session, and it is informative rather than wasted.** First
  execution of `scripts/kaggle/fragment_pyramid_kernel.py` on Kaggle. Two independent problems, and
  **both are defects in the kernel, not in how it was invoked.**
- **The substrate half WORKED end to end.** The repo cloned, the project loader downloaded both GEO
  files (45.8 MB + 45.2 MB) and `LB parse: n=321123 len 48..499 distinct_lengths=359` cleared the
  kernel's own assertion — `substrate verified`. The whole premise of routing this arm to Kaggle
  (the data is public, nothing depends on the detached D: volume) is now **demonstrated**, not argued.
- **CROSS-PLATFORM REPRODUCTION, worth more than it looks.** The comparator on Kaggle at N=4,000 over
  3 seeds: `median 0.0244  min 0.0138  max 0.0424`. The host measured **0.0244** at the same N. An
  identical median across a Windows/CPU stack and a Linux/CPU stack says the kmer4 path, the
  block splitter and the Spearman reduction are not carrying a platform artifact — the same class of
  evidence as the ESM2 5e-05 agreement recorded for the PEAR replication.
- **PROBLEM 1 — `cuda_available=False`: the accelerator was never attached, and the kernel
  CONTINUED ANYWAY.** `device_report()` printed *"Continuing on CPU would take tens of hours and is
  not worth a session"* and then did exactly that. **A warning the code immediately overrides is not
  a warning**, and the measured cost of the contradiction was a clone, a 91 MB download and 5.1
  minutes of fits on a configuration that could never have finished the real run. **FIXED:** no CUDA
  device now returns **3 BEFORE the clone**, with `--allow-cpu` to exercise the plumbing deliberately.
- **PROBLEM 2 — the notebook held an OLDER COPY of the kernel than the repo, so it ran the OLD
  PIN.** The log says `HEAD pinned at 74d8af7b`, the pre-bump commit, and that pin cost exactly what
  2026-10-27 (i) predicted it would: the arm at that commit reads `res["headline"]` unconditionally,
  which **KeyErrors on the `PARTIAL_SEED_RANGE` result a 3-of-10-seed smoke returns BY DESIGN**, and
  it wrote its artifact **after** the summary print — so the crash **DISCARDED 5.1 minutes of
  completed fits** (`[smoke] NO ARTIFACT written`). The second run lost to that ordering in one day.
- **FIXED by `verify_pinned_tree()`**, which reads the arm source in the tree just checked out and
  **refuses with exit 3 in ~10 ms, BEFORE the 91 MB download**, naming each missing fix: the
  `learned_contribution` diagnostic, the write-before-format ordering, and the partial-aware printer.
  A stale pin now fails in seconds with a cause instead of in minutes with a `KeyError`.
- **BOTH GUARDS PROVEN NON-VACUOUS, not merely present.** Guard 2 was run against the CURRENT tree
  (passes) **and against a real `git archive` export of 74d8af7b** (refuses, naming all three
  defects) — a guard that cannot reject the thing it exists to reject is theatre. Guard 1 was driven
  through `main()` with `clone` and `fetch_data` stubbed to RAISE, proving the refusal lands
  **before** any network work rather than somewhere after it, plus an override case proving
  `--allow-cpu` still reaches the CPU path.
- **HONEST LIMIT on guard 2, printed in its own message:** it matches SOURCE STRINGS, so it proves
  the fixes are PRESENT, not that they are CORRECT. It is a staleness guard, not a test. String
  matching was chosen over importing and introspecting because it must run before the download and
  because the failure it catches is textual — an older file.
- **Still unmeasured:** no scored run exists yet. The arm has never completed a verdict anywhere.

### 2026-10-27 (i) — bump the Kaggle pin so the run exercises the diagnostic

- **The pin decides which code runs, not merely which commit is named.** The kernel clones the repo
  at `PINNED_SHA` and runs the arm FROM THAT TREE, so a stale pin silently ships a stale arm.
  Measured: at `74d8af7b` the arm has **0** occurrences of `learned_contribution`; at `74b7a28d` it
  has **4**. A Kaggle run at the old pin would have spent hours and come back unable to say how much
  of the margin over kmer4 the LABELS bought — the question the run exists to answer — and would
  additionally have been one summary bug away from discarding itself, since the artifact write still
  sat AFTER the print at that commit.
- **Bumped `74d8af7b` → `74b7a28d`**, to an exact commit and not to "latest"; the comment records
  what the old pin was missing so the next bump is a decision rather than a reflex. The off-platform
  refusal was re-run after the edit and still exits **2**.
- **Consequence for the user's copy:** a `kernel.py` fetched from the raw URL before this commit
  carries the old pin. Re-fetch before pasting into a notebook.

### 2026-10-27 (h) — a learned-contribution DIAGNOSTIC, and a correction to my own over-read

- **CORRECTION, mine.** I reported the smoke as showing "most of the pyramid's advantage is not
  learned" (kmer4 delta +0.1077 vs a real-minus-null contribution of +0.0346). **That over-read a
  smoke.** N=4,000 is **3,200 training rows for a conv net — 1.2% of the rung**, and kmer4 itself
  goes **0.0244 -> 0.1120** between that N and full N, a 4.6x gain from data alone. Both arms are
  under-trained there and neither number transfers. The honest claim is that the smoke CANNOT answer
  whether the gap is learning or architecture, which makes the full run the only informative regime
  rather than a formality. Re-run at N=900 drives it home: kmer4 median **-0.0280**, null sd
  **0.1856**.
- **`learned_contribution` added — a DIAGNOSTIC, and the primary bar is BYTE-UNCHANGED.** Per seed,
  same init and same split: `pyramid_spearman - null_spearman`. That isolates what the labels bought,
  because the random-init composition effect cancels WITHIN a seed. The patch asserts the frozen
  values survive (`margin 0.02`, `min_seeds_winning 8`, `n_seeds 10`, `comparator kmer4`), so this is
  additive information and not a fourth amendment — a quantity that cannot change a verdict is not a
  bar. It is computed before the partial-range return, so even a partial run reports it, and it
  carries its own size-sensitivity caveat in the field.
- **The null gate now records that it is UNDER-POWERED at the pre-registered seed count.** The null's
  spread is an INITIALISATION property, not a sampling one — a random composition functional's
  correlation with expression does not shrink with N — so at sd ~0.10 the sem of the median over 10
  seeds is ~0.032, larger than the 0.02 bar it is compared against; ~50 seeds would be needed. The
  caveat ships in `null.power_caveat` rather than as a silent weakness.
- **It also reaches the printed summary, not only the JSON** — this project's own rule that a block
  carried only in JSON is not a disclosure.

### 2026-10-27 (g) — the Kaggle route needs NO credential, and a docstring claim is unsupported

- **Correction to this session's own framing.** I reported that pushing the kernel needs the user to
  place `kaggle.json`. That is true only of the **CLI/API** route. Searched on the user's prompt that
  Kaggle work had been done before, and the evidence says the route actually used on this machine was
  the **notebook UI**, which needs no local credential from anyone. So the step I described as a
  blocker was partly self-inflicted framing.
- **What was measured.** `~/.kaggle` exists under FOUR user profiles (`Farshad`,
  `Laptop Portable`, `Officina-de-mamma`, `b0652085`) and **every one is empty** — 0 entries. No
  `kaggle.json` anywhere under `/c/Users` to depth 5, none on any other drive letter (D through H do
  not resolve at all), `KAGGLE_USERNAME` / `KAGGLE_KEY` / `KAGGLE_CONFIG_DIR` all unset, no
  `KAGGLE_*` in any project `.env` or config, and the `kaggle` module is installed in no python on
  PATH and no venv under `pythonprojects`. The empty-but-present `.kaggle` directory is the
  signature: something created the directory and the file is not there.
- **Transcript forensics.** Across 114 recorded projects, `kaggle_push_poll` / `kernels push`
  appears in exactly **one** older artifact (a subagent transcript) plus this session. Within
  `dna_decode`, only one older session mentions Kaggle at all (`75ad650b`, 33 mentions): it is heavy
  on `T4` (74), `upload` (50), `notebook` (25) and `machine_shape`/`enable_gpu` (3 each), and has
  **zero** `kaggle.json`, `KAGGLE_CONFIG_DIR`, `api.authenticate`, `kaggle_push_poll` or
  `pip install kaggle`. Its nine `credential` hits are all boilerplate — system-prompt text, memory
  index lines, harness attachment metadata — and none is a Kaggle credential.
- **So `scripts/kaggle_push_poll.py`'s *"auth already works on this host as emanueleebrahimi"* is
  UNSUPPORTED on this machine**, and this is the stronger version of the correction recorded in
  2026-10-27 (f): not merely "no credential today", but no evidence in the transcript record that
  this host ever authenticated. The pushes behind the committed Kaggle artifacts were plausibly done
  from another machine (CLAUDE.md references a Precision 7780 for Codex work) or through the UI.
  **Stated as bounded:** absence of evidence here is not proof it never happened elsewhere.
- **Operational consequence, and it is good:** `scripts/kaggle/fragment_pyramid_kernel.py` can be run
  with **no credential at all** — new notebook, paste, Accelerator GPU T4 x1, Internet ON, Save &
  Run All. The API route stays available for whoever has the token, and no credential was requested,
  displayed or handled in either direction. The transcript search masked any 20+ character token
  before printing, so a key could not surface even accidentally.

### 2026-10-27 (f) — Kaggle is the route the detached drive leaves open, and R9 fires again

- **`scripts/kaggle/fragment_pyramid_kernel.py`** runs the fragment-pyramid arm on a Kaggle T4:
  device report (incl. the P100-trap warning), `git clone` at a PINNED SHA, GEO download through the
  project's own loader with a `321123 / 48 / 499` assertion, then SMOKE, then the full run.
  **The decisive reason is DATA, not speed:** the substrate is public GEO, so the kernel needs
  nothing uploaded and is wholly independent of the D: volume whose detachment blocks the local run
  — and of any other machine replying.
- **This is R9 firing a second time.** The project's compute pivot was recorded against LOCAL GPU
  limits (GTX 860M, CC 5.0, 4 GiB) and R9's own write-up says the compute that actually arrived was
  CLOUD. The local drive failing is a different constraint from the one that was recorded, and the
  cloud route was again not the first thing reached for. A T4 is CC 7.5 / 16 GiB.
- **TWO STALE CLAIMS CORRECTED, both measured.**
  (1) `scripts/kaggle/build_glm_sampling_sweep_kernel.py` justifies its base64-payload design with
  *"the repo is private, so the kernel cannot `git clone`"*. The GitHub API reports
  **`private: False`** (22.7 MB, default branch `main`). That premise is dead. Its SECOND reason —
  version-exactness against a tree newer than the published wheel — is real, and a clone at a
  **pinned COMMIT** satisfies it with far less machinery, which is what the new kernel does.
  (2) `scripts/kaggle_push_poll.py` says *"auth already works on this host as emanueleebrahimi"*.
  **It does not:** no `kaggle.json` anywhere under the user profile, `KAGGLE_USERNAME` /
  `KAGGLE_KEY` / `KAGGLE_CONFIG_DIR` all unset, and the `kaggle` module is not installed. So the
  kernel can be BUILT here but not PUSHED; pushing is a user step (place `kaggle.json`, or paste the
  kernel into the Kaggle UI). No credential was requested or handled.
- **`--seed-start` added to the arm, so a long run SPLITS across sessions without weakening the
  bar.** A Kaggle GPU session caps near 9 h. The tempting fix is fewer seeds — but the
  pre-registration says **>= 8 of 10 seeds winning**, so dropping seeds would silently redefine the
  acceptance criterion. Each seed is independent (`split_by_block(seed=s)` is a pure function of the
  seed), so seeds 0-4 and 5-9 in separate sessions give bit-identical rows. **A partial range emits
  ROWS and NO VERDICT** (`PARTIAL_SEED_RANGE`): scoring 3 of 10 against an 8-of-10 bar is a category
  error, not a weaker measurement. The null loop was changed to the SAME `seed_range` as the paired
  arm — a null over different seeds is not that arm's null.
- **A bug in my own kernel, caught by the change above.** Its gate demanded
  `status == "SCORED"`, but the smoke runs 3 seeds and therefore now correctly returns
  `PARTIAL_SEED_RANGE` — so the gate would have stopped after **every** smoke by construction. The
  success criterion is now "reached paired stats and a null", which is what actually exercises the
  code paths.
- **The kernel's run-length projection is an UPPER BOUND and says so.** It scales per-fit time
  linearly in N from the smoke, but at N=4,000 a fit is only ~13 batches/epoch and is dominated by
  fixed overhead, not compute, so GPU batching amortises far better at full N. The >8 h gate stops
  and reports the projection rather than guessing; the remedy it names is splitting the seed range,
  not cutting seeds.

### 2026-10-27 (e) — the encoder half is built, and its own validity control was the defect

- **`dna_decode/glm/masked_pyramid.py` gains a batched codec.** One-hot for the whole rung is
  321,123 x 4 x 499 x 4 B = **2.56 GB**, which does not fit a 4 GiB card. Sequences are stored as
  uint8 codes (160 MB) and expanded per batch. Equivalence to the whole-array `one_hot_padded` is the
  codec's entire contract, so it is asserted directly on ragged input, and pad-invariance is
  re-checked THROUGH the codec rather than inherited. 23 -> 30 tests.
- **`scripts/glm_fragment_pyramid_arm.py` gains `fit_masked_pyramid`** under the frozen
  `REGISTERED_PROTOCOL`, with a block-blocked inner split for early stopping and ONE split per seed
  handed to both arms — the pairing is constructed at the call site, not a coincidence of the seed.
  The length-matched control is a RESTRICTION of the same test predictions to rows >= 300 bp, not a
  retrain: retraining on a subset would change the model as well as the evaluation.
- **TWO DEFECTS IN MY OWN NULL, both found by running it, and the second one mattered more.**
  (1) The null permuted only the inner-TRAIN labels, leaving the inner VALIDATION labels real — so
  early stopping selected whichever epoch best predicted TRUE labels and real signal leaked into
  model selection. The inner val set is carved OUT OF train, so "train labels only" has to include
  it. Fixed: the whole train side is permuted BEFORE the inner split.
  (2) **The bar itself was invalid.** It was one seed and |rho| < 0.05. Measured over 5 seeds at
  N=4,000 the null is median **-0.0008**, mean +0.0130, **sd 0.1016**, range -0.1236..+0.1301 — so a
  single-seed 0.05 bar **fails 3 of 5 times on a pipeline that is demonstrably centred on zero**, and
  the first smoke duly returned a FALSE `INVALID_NULL_SCORED`. The pipeline was fine; the bar was
  not. Amended pre-result: the null runs on ALL seeds, the bar is on the MEDIAN, and the per-seed
  values plus the sd are reported so a reader can see the power.
- **WHY the null's spread is that wide, measured — and it reframes the arm.**
  `spearman(GC, expression) = -0.1169` on this rung, which is **the same magnitude as the whole kmer4
  comparator (0.1120)**. Early stopping trips almost immediately once the train side is permuted, so
  the model sits near initialisation and is close to a RANDOM linear functional of base composition;
  a random composition-like feature therefore lands anywhere in +/-0.13 by chance. Corollary worth
  carrying: the comparator is approximately a COMPOSITION detector, so the arm's real question is
  whether multi-scale structure beats composition. **Length is NOT a confound** —
  `spearman(length, expression) = +0.0117`, checked because variable length was the obvious suspect.
- **The primary noise control was already pre-registered and is the SEED-COUNT bar.** Under a null
  centred on zero each seed wins with p = 0.5, so >= 8 of 10 has p = 0.0547. The single-seed null bar
  was both redundant and miscalibrated.
- **The N=4,000 smoke is UNDER-POWERED BY CONSTRUCTION and its delta must not be quoted.** The null's
  sd (0.1016) is the same size as the observed delta (+0.1109) at that N. At full N the test set goes
  from ~800 to ~65,000 rows, so the null's spread should shrink roughly 9x — which is what makes the
  full run, and only the full run, informative.
- **D: DETACHED MID-SESSION**, after the whole lentiMPRA fetch had succeeded on it.
  `external_root.probe()` returns `[]` and no letter but C: resolves. So no real-data run is possible
  locally and **the corrected multi-seed null has never completed a scored run**; status is recorded
  as such rather than implied. The 18 lentiMPRA data-dependent tests SKIP cleanly rather than fail —
  the `needs_data` guard paying off at the moment it matters — and 71 tests still pass. Everything is
  committed and the data is re-fetchable with one verified command.
- **Two process defects of my own, both the same shape.** A bare `.replace()` with no assertion
  silently no-opped when `parse_args()` turned out to be `parse_args(argv)`, leaving the CLI flag
  missing while the file still parsed; and a new key landed inside `validity_controls` while three
  code sites read it top-level — **the second time in this one file** (after
  `length_matched_threshold_bp`). Assert every anchored replacement, and resolve a config key by
  reading it back rather than by where you meant to put it.

### 2026-10-27 (d) — the suite baseline drops 14 -> 12, and 2 of those were never data

- **CORRECTION to `CLAUDE.md` line 411, measured.** It records the suite baseline as *"All 14
  remaining are absent DATA, NONE a code defect"* and says `openpyxl` is deliberately not installed
  because *"the workbook it would parse is itself absent, so it would convert a misleading import
  error into the honest data error without closing anything."* Installing it (free, venv-only,
  `uv.lock` byte-identical) **closed 2 of the 14**:
  `tests/test_essentiality_ladder_w0_probe.py` (now 22 passed) and
  `tests/test_essentiality_label_sources.py` (now 25 passed).
  **Mechanism:** the two failing tests exercise the PARSER against synthetic `iter_rows` shapes, not
  the real workbook, so they never needed the absent data — only the library. The reasoning had
  conflated real-data tests with parser-shape tests. So "all 14 are absent DATA" is wrong for 2 of
  14, and "without closing anything" is refuted. **The new baseline is 12.** CLAUDE.md itself cannot
  carry this (one word of headroom; additions are USER AUTHORITY), which is why it is here — and its
  own lesson in that paragraph, *"a permanently-red suite trains readers to discount red"*, is
  exactly the harm of having left 2 free-to-fix failures red.
- **`tests/test_substrate_loader_ownership.py`: one visible exemption added.** The R21 resource
  detector fired on `glm/lentimpra.py` for naming `GSE144621`. **Verified by reading the hits**, per
  that file's own standard: exactly ONE occurrence, inside a `#:` comment; no `GSE\d+_<filename>`
  pattern; no import of `genomewide`; no `.txt.gz`; it opens only the two `.xlsx` files from
  `mpra_human/`. So it names the accession and reads none of it — the case `ALLOWED_MENTIONS` exists
  for. **The comment that tripped the detector is the comment explaining why the two substrates
  cannot be confused**, which is the documented shape where a guard fires on the prose that prevents
  the thing it guards. **Proven NARROW, not a blanket disable:** a third module (`masked_pyramid.py`)
  given the same string still trips and is named, then reverted byte-identically. Residual recorded
  in the row: the exemption is per-MODULE, so it buys legibility, not immunity.

### 2026-10-27 (c) — the human lentiMPRA panel is acquired, verified and screened

- **`scripts/fetch_lentimpra.py`** fetches Zenodo 10558183 (Agarwal 2025, **CC-BY-4.0**, licence read
  from the API and REFUSED if it ever differs) and verifies **every byte against the publisher's
  MD5**. Four tables, 74.19 MB, 4/4 verified, on `D:/dna_decode_cache/mpra_human/` — namespace-
  separate from the *E. coli* `mpra/` so a human table cannot be mistaken for a GSE144621 one.
- **The verification was not hygiene — it fired on the first real run.** A hand-rolled `curl` had
  already written **a 20,899-byte Zenodo "application-unavailable" page and a 150-byte nginx 502
  page under genuine `.xlsx` filenames** (Zenodo was returning 502/503/504), which is the GPS-cohort
  corruption pattern this repo has already paid for. Both deleted. On the verified run Table S3's
  first attempt returned the 504 page, was caught, deleted, retried and verified on attempt 2. A
  HEAD or opening-bytes check would be the WRONG guard: a truncated gzip decompresses its opening
  blocks perfectly and raises only at the END.
- **7.5 GB deliberately NOT downloaded, on measured grounds.** Both big zips' central directories
  were read over HTTP **range requests**: `final_dump.zip` and `final_joint_dump.zip` are **270
  model checkpoints each (3.83 / 4.33 GB)**, and their ~10 MB of TSVs are the authors' own model
  PREDICTIONS. The dumps are LegNet weights, not the measurement library.
- **`dna_decode/glm/lentimpra.py`** joins design (Table S3) to activity (Table S6): **159,795 usable
  (sequence, activity, fold) pairs**, uniform **230 bp = 15nt adaptor + 200nt element + 15nt
  adaptor** (verbatim from the column name, and NOT trimmed silently). 22 tests.
- **CORRECTION: the usable set is 159,795, not the ">680,000 sequences" taken from the abstract** —
  ~4.3x smaller. Measured: 483,627 designed, 182,859 with activity, 159,795 joinable. 680,000 is not
  reproducible from these tables and is left unexplained rather than reinterpreted.
- **WTC11 REFUSES at join rate 0.0000** — an EMPTY intersection, not a small one: its activity rows
  are keyed by Ensembl gene id and its design rows by element name. Table S7 rescues **699 of
  23,064 (3.03%)**; a prefix join gives 0. The loader refuses rather than returning a 3%-complete
  cohort that has the same shape as a complete one, and relaxing the bar is TESTED not to
  manufacture rows. HepG2 and K562 both join at **1.0000**.
- **A published incumbent benchmark exists on the IDENTICAL folds** — Table S6 ships the authors'
  10-fold assignment plus per-fold scores for five methods (MPRALegNet 0.8333 HepG2 / 0.8665 K562,
  Enformer 0.8306 / 0.8497, Sei, MPRAnn, Biochemical). So the split is leakage-safe by publication
  and results are directly comparable — **except the sheet never states the METRIC**, so
  `published_incumbents()` returns `UNSPECIFIED_IN_SOURCE` and a test pins it. Noted: MPRALegNet
  beats Enformer on HepG2 and K562 but LOSES on WTC11, the one cell we cannot load.
- **Ten rejection gates: `CLEARS`** (5 pass / 5 n-a / 0 trip,
  `wiki/lentimpra_gate_screen_2026-10-27.json`). G6 decisively — mode share **0.0008** over
  5,494–7,192 distinct levels with exactly one value at each extreme, against the CcdB failure mode
  of 79.3% at a ceiling. All four previously-committed hand verdicts still re-derive.
- **Two substrate facts:** sequences are **uniformly 230 bp**, so this panel needs none of the masked
  pooling the fragment rung required; and **`sd` is exactly 1.0000** in both cells, so the activity
  is standardized rather than a raw ratio — which decides what an absolute margin would mean.
- **Not a span lever** (`log10(200/3) = 1.82` decades, between the tile rung's 1.70 and the fragment
  rung's 1.91 median). Its value is the SUBSTRATE CHANGE — human, constructed, with published
  incumbents — i.e. the north star's step 4.
- **A 170x loader speedup, from a defect found by running the tests.** The first `tests/test_lentimpra.py`
  exceeded a 600 s timeout purely by re-parsing the 56 MB workbook ~25 times. Fixed in the MODULE
  (a tuple-backed cache, so a cached payload cannot be mutated and observed changed) rather than
  worked around in the tests: **41.54 s -> 0.24 s**, suite file now 2m12s.
- **`openpyxl` installed venv-only**, leaving the frozen `uv.lock` byte-identical (md5
  `892c08339f82bd1a23f898821adb9735` before and after). This expires CLAUDE.md's recorded reason for
  declining it — *"the workbook it would parse is itself absent"* — now that the workbook is on disk.
- **The arm stays `planned`.** Acquiring a substrate is not running an arm; it gained a `rationale`
  recording the discharge, and `evidence` stays empty per R6/R7.

### 2026-10-27 (b) — the 4-decade arm retired on its own evidence; the reachable successor declared

- **`scripts/pyramid_span_feasibility_probe.py` + `wiki/pyramid_span_feasibility_2026-10-27.json`.**
  The 4-decade arm could not be retired by argument: R6 permits a kill only on the arm's own executed
  evidence. So the wall was MADE executed evidence. The probe loads every rung through its canonical
  loader and measures the maximum HONEST span, with the finest branch IMPORTED from
  `PYRAMID_WIDTHS[0]` rather than restated, so a 1 bp floor cannot be introduced locally to make an
  arm look reachable. Measured: fragments 499 bp = **2.2210** decades, tiles 150 bp = 1.6990, against
  **30,000 bp** required — **60.1x short**. 15 tests, including the non-vacuity proof that a long
  enough rung DOES return FEASIBLE, and that zero measurable rungs returns INDETERMINATE rather than
  INFEASIBLE (the "did not look" case the prose version collapsed).
- **A corrected figure: the shortfall is 60.1x, not the 20x stated earlier.** 20x comes from the
  10,000 bp number, which assumes a 1 bp finest branch — the degenerate option `encoder.py` rejects
  as inflating the span metric without testing the hypothesis it stands for. At the honest 3 bp floor
  four decades needs 30,000 bp.
- **Ledger re-scoped: 12 arms, 8 measured / 3 planned / 1 killed**, all eight measured metrics
  byte-identical. The kill carries R7 scope + revival AND an explicit non-refutation clause, since
  `killed` is the only status available for "cannot be instantiated" and must not read as
  tested-and-failed. The successor is the first planned arm here to carry a `rationale`.
- **`dna_decode/glm/masked_pyramid.py` — a pyramid that pools over REAL positions only.** A separate
  module on purpose: `encoder.py` REFUSES ragged input because pad and truncate "both invent sequence
  that was never measured", and adding a `lengths=` flag would have put a silent pad path inside the
  module whose job is to refuse one. Under masked pooling no padded position can influence any
  output, which is an arithmetic identity (`t - w + 1` valid outputs), so it is TESTED in both
  directions: padding cannot change a score, AND an unmasked pool demonstrably WOULD be changed by
  padding — without that second test a silently disabled mask would leave the first one green.
  23 tests.
- **`scripts/glm_fragment_pyramid_arm.py` — the bar frozen BEFORE the arm runs**, with
  `predicted_outcome` (NO_GAIN or WEAK_PYRAMID) and `negative_scope` written pre-run, because on this
  rung a negative is the honest prediction. Three substrate-forced design forks are settled in the
  bar rather than silently: the ragged-input fork, the leakage unit (contiguous genomic block,
  `start // 50_000`, 100x the longest fragment), and the comparator.
- **The comparator decision was validated by measurement.** The census records kmer4 at 0.1313 on
  this rung, but a cited number from a different split cannot be paired, so the bar requires an
  in-run recomputation. Measured on all 321,123 fragments over 10 block-split seeds: **kmer4 median
  0.1120** (sd 0.0071, 93 blocks, 256k train / 65k test). A smoke at N=5,000 scored 0.0422 — 3x off
  the cited figure — so pairing against the citation would have been badly wrong.
- **SELF-CORRECTION, measured and against our own interest: the span gain is +0.21 decades, not
  +0.52.** `log10(499/3) = 2.2210` is the MAXIMUM and is realised on **49 of 321,123 fragments
  (0.015%)**. Measured distribution: median **244 bp = 1.9103 decades**, p99 308 bp, only **4.0%** of
  rows reach 300 bp. So against the tile sibling's 1.70 the honest figure is **1.70 -> 1.91, +0.21
  decades (1.63x more length at the median)**, not +0.52 / 3.33x. The forgotten-substrate error in
  another costume: a claim about a distribution taken from its extreme. Corrected on all three
  surfaces that carried it — the frozen bar, the ledger rationale and the memo.
- **One pre-registration AMENDED, with the outcome-neutrality argument stated.** The length-matched
  padding control was frozen at >= 400 bp before the distribution was measured; that selects 49 rows
  and cannot falsify anything, which is worse than no control because it looks like one. Moved to
  >= 300 bp (12,896 rows, 4.0%). Legitimate because NO number exists for this arm — its artifact is
  `BASELINE_ONLY_ENCODER_NOT_RUN` — and both edits move against the arm's interest: the span claim
  shrinks and the control becomes powered. Margin, seed count, comparator and verdict vocabulary
  untouched.
- **Honest status: the encoder half has NOT run.** The artifact emits no verdict and says so
  (`BASELINE_ONLY_ENCODER_NOT_RUN`) — a verdict from a one-sided run would be a figure, not a
  measurement.

### 2026-10-27 — six R6 rails re-pinned; the encoder's substrate bound scope-corrected

- **The six red R6 rails are green, re-pinned rather than rewritten away.**
  `tests/test_arms_ledger_stack_arm.py` + `tests/test_tile_chain_next_md_record.py` pinned the stack
  arm as `planned` with `metric is None`, seven measured and four planned. The arm RAN on 2026-10-26
  and is `measured` at 0.4404 with 2,673 chars of its own evidence, so the guards were red because
  their SUBJECT legitimately moved — by the only route R6 permits. Re-pinned to 8 measured / 3
  planned (11 total, unchanged: the arm moved buckets, nothing was added). User-authorised.
- **Two invariants came out STRONGER, not merely preserved.** `evidence == ""` was one assertion on
  the stack arm; it is now asserted over EVERY planned arm, with a non-vacuity guard — which is what
  keeps a wall classification out of a field reserved for EXECUTED evidence. And the NEXT.md rail now
  requires BOTH halves of the record (held `planned` through a sibling's `NO_GAIN` per R6, AND later
  measured 0.4404), so a discharged blocker cannot be confused with a tidied-away arm.
- **Mutation-proven against the LIVE ledger, restored byte-identically after each mutation:** the
  metric restated 0.4404 -> 0.9999 caught by 3 tests; `measured` demoted to `planned` caught by 7; a
  wall classification parked in a planned arm's `evidence` caught by 1. Tests 17 -> 18.
- **Regression gate run, not cited: 14 failed / 7074 passed / 183 skipped.** Against the documented
  20/7067 baseline that is exactly the 6 rails going green plus the 1 added test, and the surviving
  14-failure SET is the documented data-absent set with zero new entries.
- **`dna_decode/glm/encoder.py`: the SUBSTRATE BOUND comment was scoped to the wrong thing.** It
  asserted "every category in GSE144621 is <= 150 bp ... the absolute ceiling is log10(150/1) = 2.18
  decades", flagged `(measured, not estimated)`. True of the PEAK-TILE FILE; false of the accession,
  which also ships the fragment rung at 48-499 bp — `grep -n '499\|fragment' encoder.py` returned
  nothing, so this module never knew. The honest fragment span is `log10(499/3) = 2.22` decades, which
  EXCEEDS the figure the comment called absolute. Comment corrected in place; **`PYRAMID_WIDTHS`
  untouched** and no behaviour changed. The four-decade claim survives: ~10,000 bp needed, 499 cached.
- **The two "data-blocked" ceiling arms were analysed at the user's request and are NOT one wall**
  (`wiki/ceiling_arm_decision_2026-10-27.md`). 4-decades is blocked by ASSAY PHYSICS — no pooled
  reporter library carries 10 kb elements — so neither a dataset nor a second machine closes it; the
  reachable move is a re-scope to 2.22 decades on 321,123 rows already on disk. The eukaryotic panel
  is NOT data-blocked: Agarwal 2025 lentiMPRA is public (>680,000 sequences, Zenodo). Nothing was
  killed, re-scoped or downloaded — both remain the user's call.

### Fixed — the same verdict collapse in the one arm where fixing it is not a retro-fit (2026-10-26)

- `scripts/glm_tile_maxtx_gc_arm.py` carried the stacking defect **verbatim**: `"WEAK": "gain > 0 but
  below the margin or the seed count"` with a `p["median"] > 0` branch and no seed condition, so a
  reproducible-but-small gain and unreproduced positive noise returned one string. Narrowed `WEAK` to
  require the already-frozen `min_seeds_winning` and added `INDETERMINATE_GAIN_NOT_REPRODUCIBLE`.
- **No new threshold** (proven behaviourally: mutate `min_seeds_winning` in a copy of the bar and the
  boundary moves with it) and **no outcome to be neutral about** — the arm has never run and no
  `wiki/*maxtx_gc*` artifact exists. The existing test asserting the conflation
  (`test_each_half_of_the_bar_bites_on_its_own`, which expected `WEAK` for BOTH halves) was changed
  in place to carry the now-different expected verdicts; none was deleted. 4 tests added, 25 pass.
- **The defect class is closed and its denominator corrected.** Not 11 scripts: exactly **3** carry a
  `min_seeds_winning` bar, with **4** call sites matching the signature. Two are published and
  **latent-not-firing** — the hybrid parent returned `HYBRID_ADDS` (0.0339 at 10/10) and
  `promcalc_decomposition_arm` returned `NO_GAIN` (−0.004 at 2/10), so neither ever reached the
  defective branch, and both are post-result and left untouched.

### Fixed — a registry contradiction that had already caused one wrong recommendation (2026-10-26)

- `wiki/mpra_substrate_census_2026-10-12.json` asserted *"The size lever here has never been pulled"*
  on both fragment rungs while the arm that pulled it resolved **2026-10-18**. Recorded as a
  DISAGREEMENT rather than resolved either way: the arm's 20k/150k figures have no committed
  artifact, and the one that exists (30,000 rows) agrees with the census.
- `largest_n_measured` deliberately unchanged at **30,000** — the largest N a committed artifact
  supports, and what `scripts/project_status.py` prints.
- `scripts/project_status.py` now warns in the SUBSTRATE block, because the utilization cell alone
  (`under-used:9.3%`) reads as an invitation to pull an untried lever and a session acted on exactly
  that. **Data-driven, so it retires itself** when the census stops disputing — pinned by a test.

### Added — a wall classification for the three untried ceiling arms (2026-10-26)

- `wiki/ceiling_arm_wall_classification_2026-10-26.md`. `blocked:untried-arm` named three arms as one
  undifferentiated wall; they are **one runnable today** (promoteratlas — substrate present, needs a
  public weights fetch) and **two blocked on data acquisition** (4-decades needs ~10,000 bp against a
  cached max of 499 bp; the eukaryotic panel is absent — the entire MPRA cache is one *E. coli*
  accession). Includes a correction of this memo's own first classification of the 4-decade arm.


### Fixed — the stacking verdict could not tell a reproducible gain from positive noise (2026-10-26)

**Research-arm only** — no decoder change, no CLI trait, no console entry point, no `cell_registry`
contract; the five sha256-pinned frozen files and `uv.lock` are byte-unchanged.

A post-ship review of the stacking measurement found that `stacking_verdict_for` returned
`WEAK_STACK` for **any** statistic with `median > 0` — no seed condition, no CI condition. Verified by
direct call: positive noise on 4 of 10 seeds with a CI spanning zero and the measured gain on 10 of 10
with a CI excluding zero received the **same machine-readable verdict**. That is the identical collapse
`INDETERMINATE_STACKING_NOT_MEASURED` exists to prevent one key away — two materially different
findings sharing one string — guarded there and not here, in the same function.

**The defect was in the PRE-REGISTRATION, not the code.**
`PREREGISTERED["stacking"]["verdicts"]["WEAK_STACK"]` read *"gain > 0 but below the margin or the seed
count"*, so the implementation was faithful. Fixing it therefore meant editing a frozen bar **after**
the result was known, which is the retro-fit this arm exists to prevent. Two mechanical bounds make it
legitimate rather than argued:

- **No new threshold.** The narrowed condition reuses the already-frozen `min_seeds_winning` (8),
  which the `STACKS` branch has always used. A behavioural test proves the condition reads the key
  rather than a literal, by moving the boundary with a mutated bar.
- **Outcome-neutral, proven by diff.** The regenerated artifact was compared field-by-field against a
  pre-change copy: every measured verdict unchanged (`decomposition` `WEAK_STACK`, `gc` `NO_STACK`,
  `gc`+`decomposition` `WEAK_STACK`), the whole `arms` block byte-identical, and all nine published
  2-channel values byte-identical to `git show HEAD:` with the top-level verdict still `HYBRID_ADDS`.
  Had one moved, the edit was to be reverted rather than defended.

A fourth verdict key `INDETERMINATE_GAIN_NOT_REPRODUCIBLE` now carries the positive-but-unreproducible
case, and it was added to the aggregate precedence tuple — without that, an arm whose every combo is
positive-but-unreproducible would fall through to `NO_STACK`, reporting a measured **negative** for a
set of positive gains and re-creating the defect one level up.

**Also fixed — the aggregate named only the winners.** `stacking_verdict_detail` listed just the combos
that cleared, so `hybrid_conv_maxtx_gc -> NO_STACK` sat in `stacking_per_combo` and appeared nowhere in
the field a programmatic reader consumes — while `honest_limits` instructed that reader to consult the
per-combo block. `render_md`'s table already listed losers; the JSON path now does what the markdown
path did, through one helper so the two cannot drift apart again.

**Also scoped — a published claim was over-general.** The finding *"the orthogonality argument got the
direction backwards"* is narrowed: `scripts/glm_tile_predictions.py` hands the **same** decomposition
dict to `tile_features()` and `max_tx_scalar()`, so `max_tx` is a lossy scalar reduction of what the
`decomposition` channel sees in full. Their `+0.7812` redundancy is mechanically expected and the
counterexample is a **reduction/superset pair**, not two modalities — so prediction-vector Spearman is
refuted *across that pair*, not between genuinely different modality families, none of which were
tested. Read it as *"finer-grained access to a channel already present pays"*. The fact was already in
the memo, attached to the **negative's** scope rather than the positive headline.

**Recorded, deliberately NOT fixed.** `promcalc_decomposition_arm.paired` builds a normal-approximation
CI on the **mean** with `z=1.96` while every headline figure is the **median**, and at n=10 the correct
critical value is `t(9)=2.262` — published intervals are ~15% narrower than nominal. Re-derived under
`t` the conclusion **survives** on all three combos (`[0.0103, 0.0177]`, `[0.0030, 0.0165]`, `gc` still
including zero), with sign tests corroborating independently (p=0.00098 / 0.0107 / 0.828). Untouched
because `paired()` is shared with the published parent arm, so a fix moves parent numbers.

`honest_limits` 6 → 8 items (items 1-6 byte-identical). `tests/test_glm_tile_hybrid_arm.py` 63 → 70,
with exactly **one** existing assertion changed — the boundary case that *is* the change — and none
deleted.

### Measured — the STACKING question is ANSWERED and the pre-registered prediction was FALSIFIED: `WEAK_STACK` (2026-10-26)

**Research-arm only** — no decoder change, no CLI trait, no console entry point, no `cell_registry`
contract; the five sha256-pinned frozen files are byte-unchanged.

**A question the arm previously could not express.** `scripts/glm_tile_hybrid_arm.py` grew `COMBOS`
from 2 to 4 (`hybrid_conv_maxtx_decomp` = conv+max_tx+decomposition, `hybrid_conv_maxtx_gc_decomp` =
+gc) and gained `_paired_<combo>_vs_hybrid2` statistics, so *"does a THIRD channel add over the
MEASURED 2-channel hybrid?"* is now a statistic rather than an argument. The pre-existing
`_paired_hybrid3_vs_comparator` (+0.0302) compares the 3-channel against **the scalar** and never
against the hybrid — both numbers are correct and only the second is about stacking. A
`PREREGISTERED["stacking"]` bar (comparator `hybrid_conv_maxtx`, margin 0.02, 8/10 seeds) was frozen
**before** the run with its `predicted_outcome` and `negative_scope` recorded first. Two new
refusals: `INDETERMINATE_SHORT_ARM` and `INDETERMINATE_STACKING_NOT_MEASURED` (an absent statistic is
a MISSING measurement, never a negative one).

**Verdict `WEAK_STACK`** (`wiki/glm_tile_hybrid_arm_2026-10-26.json`; memo
`wiki/glm_tile_stack_arm_2026-10-26.md`) on GEO GSE144621 peak tiles, leave_peak_out, ceiling 0.941,
10 registered seeds (the `substrate` field, verbatim) — every combo at n=10:

| third channel added | median gain over the 2-channel hybrid | seeds winning | CI95 | zero |
|---|---|---|---|---|
| `decomposition` | **+0.0145** | **10/10** | [0.0108, 0.0172] | **excludes** |
| `gc` + `decomposition` | +0.0103 | 9/10 | [0.0039, 0.0156] | **excludes** |
| `gc` alone | -0.0039 | 4/10 | [-0.0095, 0.0026] | includes |

**It reads `WEAK_STACK` on the MARGIN ALONE — do not compress it to "no third channel adds".** A
third channel adds **+0.0145 on 10 of 10 seeds with a CI excluding zero**: it clears the seed bar
outright and misses only the margin. **The margin is deliberately NOT revisited** — 0.02 was
inherited verbatim from the parent bar and recorded AS an inheritance, so lowering it after a real
signal just missed it is exactly the retro-fit the plan was written to avoid. Acting on +0.0145 needs
a NEW bar for a NEW question (how large a gain is worth a channel's cost), not a relaxed old one.

**THE ORTHOGONALITY ARGUMENT IS BACKWARDS, not merely insufficient.** New `orthogonality_matrix` key,
all 6 channel pairs, 10-seed medians of pairwise Spearman between prediction vectors:
`max_tx`<->`decomposition` **+0.7812** - `gc`<->`decomposition` +0.6041 - `gc`<->`max_tx` +0.5508 -
`conv`<->`gc` +0.4593 - `conv`<->`decomposition` +0.4213 - `conv`<->`max_tx` +0.3862. **The channel
MOST redundant with the comparator is the one that ADDS, and the markedly LESS redundant one
SUBTRACTS** — so pairwise Spearman between prediction vectors is **not a valid screen for whether a
channel stacks** on this rung. Four channels is also worse than three (+0.0103 against +0.0145).

**Regression clean, which is what makes the new numbers readable.** Every published 2-channel value is
byte-identical to `git show HEAD`'s artifact: `_paired_hybrid_vs_comparator` **+0.0339**, 10/10 seeds,
CI95 [0.0238, 0.0409]; top-level verdict still `HYBRID_ADDS`; `orthogonality.median` 0.3862; every arm
median and the shuffled-conv control unchanged. The generalisation added questions without perturbing
the answered one.

**New: `wiki/tile_reproduction_scope_correction_2026-10-26.md` — THREE corrections to the published
record,** additive because commit `e96b5591` is pushed and cannot be amended (it and
`project_state/glm-umbrella-2026-10-07.md` Action Log rows 17-18 are named in the memo). (1) *"a
genuine independent reproduction"* over-claims: the conv is **deterministic given the substrate**
(`dna_decode/glm/encoder.py:354` `torch.manual_seed`, `:361` a seeded `torch.Generator`, `:334` seeded
`peak_blocked_val_split`, `scripts/glm_tile_predictions.py:390` threading the loop seed), so a
4-decimal match was guaranteed the moment the substrates matched — it is a **substrate-integrity
check**, which licenses every number computed off the rebuilt table and not the word *reproduction*.
(2) *"max_tx and decomposition are redundant by construction"* is false as stated: measured +0.7812,
not ~1.0. (3) The conclusion it was offered for — *"no viable third channel exists in these four
scorers"* — is false too.

**Ledger:** `soraya_runs/arms-ledger.json` moves `orthogonal-modality-stack-promcalc-plus-N-channels`
`planned` -> `measured`, metric **0.4404**, evidence naming the Step-5 artifact. The ceiling criterion
stays **`blocked:untried-arm`** via three remaining `planned` siblings
(`multiresolution-pyramid-4-decades-UNRUN`,
`substrate-change-constructed-eukaryotic-or-human-panel-UNRUN`,
`promoteratlas-base-embeddings-frozen-150bp-padded-to-200`) — **verified by calling `blocking()`**,
not assumed.

**Tests:** `tests/test_glm_tile_hybrid_arm.py` 36 -> 63 module-level tests;
`tests/test_tile_chain_substrate_wall_amendment5.py` 13 -> 14 (one rewritten against the now-`measured`
arm).

**Honest limits, from the artifact rather than restated:** `WEAK_STACK` is an aggregate over three
superset combos against ONE bar — a multiple-comparison exposure, so read the per-combo block, not the
aggregate; one rung, one substrate, one parameter-free combine rule (a fitted or weighted stack is a
different question); the four channels span only TWO modality families (conv+gc composition,
max_tx+decomposition two readings of one Promoter Calculator output), so a channel from a NEW family
remains untested; +0.0145 is a RANK improvement and licenses no magnitude claim; `max_tx` and `conv`
are both ridge-fitted on the same split, so their errors may correlate through the split rather than
the biology.

### Measured — the promcalc decomposition arm's pre-registered question is ANSWERED: `NO_GAIN` (2026-10-23)

The frozen comparison ran unattended overnight and discharged its verdict at 03:48 without
supervision. **Research-arm only** — no decoder change, no CLI trait, no console entry point, no
`cell_registry` contract; the five sha256-pinned frozen files are byte-unchanged and the prospective
lock still verifies at 2026-08-31.

**Verdict `NO_GAIN`** (`wiki/promcalc_decomposition_arm_2026-10-23.json`), on 44,106 × 150 bp
GSE144621 peak tiles, leave-peak-out, 10 registered seeds, ~11,000 test tiles/seed, replicate ceiling
0.941: the 55-feature decomposition built from promoter_calculator's **9 dG components** scores
Spearman **0.3925** median against **0.3968** for the single `max_tx` scalar reduced from the very same
table — paired **−0.0043**, winning **2 of 10** seeds against a registered bar of margin 0.02 and ≥8
seeds.

**It is a VALID negative, not `INDETERMINATE_RECONCILE_FAILED`,** and that distinction is the arm's own
validity anchor rather than a reading of it: both reconcile anchors passed — `gc_seed0` 0.3000 within
0.01 and `max_tx_median` at **exactly** 0.3968 within 0.02 — and the feature-permuted control came back
clean at **0.0342** against a 0.05 ceiling.

**READ IT NARROWLY — the loose reading is wrong in the direction this repo has already paid three
months for.** Decomposition beats the GC baseline by **+0.0802** and `max_tx` beats it by **+0.0865**,
both 10/10 seeds with a paired CI excluding zero, so **promoter thermodynamics IS informative over
composition**. What carries nothing is the nine-part breakdown *over one number*: roughly **730 numbers
per tile** (73 sites × the 9 `DG_FIELDS` + `Tx_rate`) are discardable without loss. **Do not compress this to
"thermodynamics doesn't help"** — that is orientation error #0's shape pointed at a different arm, and
it would foreclose a mechanism the same artifact shows to be live.

**The install authority fork is DISCHARGED, and the probe's prediction held.** `promoter_calculator`
lives in an isolated interpreter at `C:/Users/Laptop Portable/tools/promcalc_env` carrying **sklearn
1.9.1** while the project env resolves **1.8.0** (both verified by import) — exactly the
`isolation_required: true` that `scripts/promcalc_toolchain_probe.py` attached to its
`ENV_ABSENT_DEPS_SATISFIABLE_HERE` verdict on 2026-10-21. The documented target
`D:/tools/promcalc_env` was never the path; the env is on `C:`. Stage B took **770 minutes** across 7
workers to full coverage (44,106 / 44,106 tiles, 0 errors).

**New: `scripts/promcalc_chain_stage_c.py` + `run_promcalc_chain_detached.bat` — the gate ORDER is the
feature.** Stage B finishes in the middle of the night, so without a chain the morning state is a
finished TABLE; with it, the morning state is a VERDICT. The chain waits for stage B's sentinel or full
coverage, waits for no live worker, **validates, and only then scores** — `promcalc_validate_output.py`
with no `--expect-partial`, exit 0 or the chain stops and stage C is never invoked. Validate-then-score
is not interchangeable: `_site_field` defaults on `KeyError`/`AttributeError`/`TypeError`, so a future
field rename yields a full-coverage **all-nan** table with 0 errors and `sites_per_tile_mean`
still 73.0 — every count reporting success. Scoring that unattended produces
`INDETERMINATE_RECONCILE_FAILED`, which is indistinguishable from genuine model drift, and the morning
reader gets a plausible wrong diagnosis instead of a defect report. The chain never kills anything,
never retries stage B (the watchdog owns that), never edits the frozen bar and never scores a partial
table; it is stdlib-only so it runs under either interpreter, invoking stage C through `uv run`.

**New guard: `tests/test_sota_scan_scope_guard.py` (8 tests) — it guards a prose RELATIONSHIP, not a
number.** A ZERO-SHOT log-likelihood result must never be presented as replicating this project's
SUPERVISED encoder-gate negative. A value-only check cannot catch that class, because every figure
involved is correctly transcribed and only the verb connecting them is wrong — the same shape as
`tests/test_essentiality_overclaim.py`. Motivated by a measured case where the two readouts give
OPPOSITE verdicts on the same data (supervised 0.8142 vs zero-shot 0.4750).

**Five claims corrected in `wiki/ai_genomics_sota_scan_2026-10-22.{md,json}`, all marked `[AMENDED]` in
place** rather than rewritten, including a **withdrawn decision** that had named
`GENERator-prokaryote-1.2b-base` when the code pins `GenerTeam/GENERator-v2-prokaryote-1.2b-base` at
five sites (local snapshot `8b2f768b…` equals upstream HEAD). `CLAUDE.md` carried a **third** spelling
of the same model — `GENERator-1.2B-prokaryote` — and is corrected to the pinned id; the edit is
deliberately **word-neutral**, because that file sits at one word of headroom against
`tests/test_claude_md_growth_ceiling.py`. A ~50-word pointer recording this verdict in `CLAUDE.md` was
therefore **declined for the fourth consecutive `/documentation` pass** and the refusal is recorded in
that guard's comment block and in `TODOS.md`; the content lives here, in `LESSONS_LEARNED.md` and in
the artifact.

**Host measurements worth keeping, both about reading numbers rather than about the result.** The full
suite takes **10:07 with the CPU free** against **40:22 while the sweep held 7 of 8 cores** — a ~4×
contention cost, the same trap as the chain's own "do not decompress the table during a live run" gate
(which once turned a ~1 h job into a 5.0 h projection that was then quoted as the job's rate). And the
suite's **collected count is DATA-DEPENDENT** here, since many files parametrize over *discovered*
artifacts. That is now measured, not argued: **two runs of this commit on this host four hours apart
gave 6,974 and 7,000 passed with an IDENTICAL 14-failure set.** (The recorded progression is 6,759 →
6,814 → 6,834 → 6,905 → 6,920, and a plan's verification bar cited a baseline of **6,943 that no
artifact records** — which is how an exact-delta bar became uncheckable at the moment it was checked.)
**The regression check that actually holds is the failure SET**, which buckets exactly as documented —
7 cyp4f2/GeT-RM, 5 essentiality-ladder, 1 pneumo cps DB, 1 README quickstart, all absent-data or
host-dependent, none a code defect.

### Fixed/Added — the tile chain's substrate wall, split into one code defect and one install decision (2026-10-21)

Plan `plans/Make_The_Tile_Chain_S_Substrate_Legible_And_Classify_Its_Wall_Plan/technical-plan.md`, all
5 steps landed. **Research-arm only** — no decoder change, no CLI trait, no console entry point, no
`cell_registry` contract; the five sha256-pinned frozen files are byte-unchanged and the prospective
lock still verifies at 2026-08-31.

**No arm ran.** The frozen pre-registration `wiki/glm_tile_hybrid_primary_acceptance_bar.json`
(2026-10-17) is still UNEXECUTED and none of its figures are claimed here. What changed is that it
had sat unexecuted on a single opaque "substrate was never located" state, and measurement split that
into **two dependencies with different wall classes** — which is the transferable part, because only
one of them ever needed a decision.

**1. MPRA peak-tile table — code-closable, now CLOSED.** `scripts/glm_tile_predictions.py:282` called
`load_peak_tiles()` with **no arguments**, so it took the hardcoded `genomewide.DEFAULT_CACHE`
(`D:/dna_decode_cache/mpra`) unconditionally. `D:` is a card-reader slot with no media, so
`ensure_cached` reached `mkdir` and raised an unhandled `PermissionError: [WinError 21] The device is
not ready`. The loader had **always** accepted `cache_dir` and stage A (`promcalc_export_tiles.py`)
already exposed `--cache-dir` — this was the one un-parameterised call in the chain. It now takes
`--mpra-cache`, and with `--mpra-cache E:/PythonProjects/dna_decode_cache/mpra` the chain prints
`tiles 44106 | ceiling 0.9410`: **both** published anchors (`EXPECTED_TILES`, `EXPECTED_CEILING`)
reproduced exactly, which is what establishes that the `E:` copy IS the published substrate rather
than a same-named lookalike.

**2. promcalc per-tile decomposition — data-absent, and the remaining half is an INSTALL decision.**
No `promcalc` output on any resolving volume. New read-only probe
`scripts/promcalc_toolchain_probe.py` (`installs_performed: 0`) returns
`ENV_ABSENT_DEPS_SATISFIABLE_HERE`: an isolated interpreter *could* be created here, but
`promoter_calculator` pulls **sklearn 1.9.1** against this project's resolved **1.8.0**, so it must be
a **separate** environment. The satisfiable verdict therefore always carries
`isolation_required: true` — "satisfiable" never licenses installing into the project venv, which
would move sklearn under the whole test suite. The verdict vocabulary is frozen in the module above
any measurement, so the probe cannot pick a verdict that flatters the easy path.

**`ensure_cached` checks reachability BEFORE `mkdir`.** A path on an absent volume is a *diagnosable*
condition, so it now raises the typed `GenomeWideDataError` carrying the
`external_root.describe()` report — configured path, ABSENT status, and every discovered candidate
**with its contents**. The root is still never substituted automatically (a right NAME is not
evidence of the right CONTENTS). **The reachable path is deliberately bit-identical**: `load_fragments`
and `load_peak_tiles` both come through here and the fragment-rung arms depend on them. Layering is
deliberate as well — the library RAISES, the script PRESENTS (`SystemExit`), because a traceback reads
as a broken tool rather than an unattached volume.

12th expiry constraint registered, `glm-tile-chain-promcalc-substrate-absent` (`file-exists`), with
its limitation **stated not hidden**: the test names the configured `D:` path, so decomposition data
arriving on another volume would not trip it, which degrades it to a scheduled human check. The
drive-independent form is re-running the probe and re-opening at `ENV_PRESENT`.

Artifacts `wiki/tile_chain_substrate_wall_2026-10-21.{md,json}` +
`wiki/promcalc_toolchain_probe_2026-10-21.json`. **71 new tests**; suite 14 failed / 6,905 passed /
186 skipped against a 14 / 6,834 / 186 baseline — identical failure set, zero regressions.

### Fixed/Added — the sweep's harness: one geometry, three-state grid gates, one GLM job at a time (2026-10-21)

Five commits hardening the sampling-sweep runner after a *completed* run was voided by a variable
nobody had held fixed. **Research-arm only** — no decoder change, no CLI trait, no console entry
point, no `cell_registry` contract; the five sha256-pinned frozen files are untouched.

**`scripts/glm_generator_falsifier.py` — one description of a run's frozen geometry, not two.** The
`--compare-to` guard's projection and the artifact dict were both hand-written, and they had already
diverged on one field: the artifact recorded `positional_bins` as `a.bins` unconditionally while the
projection recorded `None` unless the mode was positional/`both`. Measured consequence — a
`--modes kmer` run was refused against its OWN kmer-only baseline on
`{'positional_bins': (10, None)}`. Both now read one `geometry_from_args(a)`. Removing the duplication
also exposed a quieter trap: `conditional` / `context_bp` were restated AFTER the spread, and **a
later duplicate key silently WINS over a spread**, so an agreeing duplicate would have re-created the
second expression invisibly — a divergence that cannot be seen in a diff of either value.

**New `dna_decode/glm/sweep_gates.py` — POST-run grid gates, kept separate from `knob_contract.py`
(which holds PRE-run refusals); mixing the two would make neither name true.**

| gate | what it decides |
|---|---|
| `verdict_eligibility` | whether a point's sampling may enter the verdict, as one of **four reason strings** — `eligible:default-sampling` / `eligible:verified` / `excluded:knob-dead` / `excluded:requested-but-unverified` |
| `null_reproduced` | the cross-point invariant: temperature touches only the GLM candidate, so a point whose Markov null moved is not a single-variable comparison and its GLM number is uninterpretable |
| `assemble_grid` | partitions points into eligible/excluded, **never dropping one without a recorded reason** — an unexplained absence reads as "not run" |

Reason strings rather than a bool, because **a bool is what collapsed "nothing-to-verify" into
"unverified"**: a default-sampling point (T=1.0) has all three knob fields false, so the plan's
unscoped exclusion rule would have excluded the **ANCHOR** — the comparator the sharpened points are
measured against. The real in-flight anchor artifact shows it exactly
(`requested_non_default: false`, `knob_wired: false`, `knob_verified_end_to_end: false`). This is the
same three-state distinction the doubt layer already makes (not-applicable / not-assessable /
assessed), and one this repo has lost before. `null_reproduced` adds what the plan's prose did not
have: a *coded* gate, and the **anchor-vs-grid-point** comparison that detects drift WITHIN one sweep
(the plan specified only the check against the recorded 0.5990 / 0.6679). `tol=0.0` by default, since
the null reproduced to four decimals across two independent runs on different devices.

**New `scripts/glm_run_lock.py` + `run_glm_anchor_detached.bat` — one GLM job at a time**, because two
concurrent torch processes is this host's documented access-violation hazard and the detached runner
had nothing preventing a second launch. Liveness is by **PID existence, not the sentinel** — the
sentinel is written only at EXIT, so it says nothing at all while a job runs. A stale lock whose PID
is gone is **RECLAIMED**, deliberately: a killed job must not wedge the next launch, and the crash
hazard is already covered by the PID check. Two measured findings:

- **A launcher must use `run`, not `acquire` + `release`.** `acquire` records the pid of the process
  that CALLS it, and a launcher's short-lived `acquire` process is already dead when the next launch
  looks — so the lock is correctly reclaimed as stale and the second job **starts** (measured: exit 0,
  job ran). With `run` — which acquires, spawns, waits, releases in a `finally` and propagates the
  child's exit code — the second launch exits **9** and never starts. The in-process unit tests
  structurally could not see this: there the caller's pid really does stay alive for the duration.
- **`echo EXIT=%RC%>> file` never wrote anything.** It expands to `echo EXIT=0>> file`, and cmd reads
  a digit immediately before `>>` as a **file-handle number**, so it redirected stdin and left the
  sentinel EMPTY — which is why a completed detached run's completion had to be noticed from
  `git status` rather than from its own completion marker.

**The knob probe now runs on the path the sweep actually uses.** `--verify-knob` called the
unconditional `generate`, while every sweep point is `generate_conditional`; a knob proven live on one
path is not evidence about the other. Prompts are now built once above the verification and reused
(the genome loads once), and `verify_knob_live` is wrapped in `try/finally` restoring
`gen.temperature`, so a failed probe cannot leave the generator mutated for the run that follows.

**Plan amendment (in place, not a new file):** Step 4 of
`plans/Discharge_The_Queued_Sampling_Sweep_G_D_Unblock_Trigger_Plan/technical-plan.md` now scopes
exclusion to points that **requested** a non-default knob, citing `sweep_gates.verdict_eligibility` as
the single definition — the rule previously lived in three places and disagreed with itself.

**Status — Step 3's reproduction ANCHOR completed and reproduced the recorded 2026-10-07 baseline
EXACTLY.** All six rows bit-identical at `positional_bins=6`: `kmer` GLM **0.7237** / null **0.5990** /
uniform **0.9408**; `both` GLM **0.7706** / null **0.6679** / uniform **0.9641**; verdict
`WORSE_THAN_MARKOV_NULL` in both modes (`wiki/glm_sweep_anchor_2026-10-20.json`). An earlier attempt at
the same anchor ran at the runner's **default `--bins 10`** against a baseline recorded at 6 and is
retained as `wiki/glm_sweep_anchor_bins10_UNCOMPARABLE_2026-10-20.json` for two reasons: its `kmer`
rows (which do not use bins) are the only evidence that the generation path reproduces across a
GPU→CPU device change, and it measures the `both`-mode geometry sensitivity — **bins 6→10 shrank the
GLM-vs-null gap 0.1027 → 0.0612**, which makes `both` a less robust comparator than `kmer`. G-D's
unblock trigger is still **UNDISCHARGED**: the anchor is the T=1.0 comparator, not a swept point.

### Fixed — the GLM's sampling knobs were shipped DEAD, and the sweep that used them is void (2026-10-20)

`HFGenerator(temperature=T)` had no effect at all. The remote `_BPLogitsProcessor` marginalises k-mer
logits to per-base probabilities and returns a **one-hot**, and `transformers` appends
`TemperatureLogitsWarper` AFTER the merged user processors (`generation/utils.py`, merge at 1257,
temperature at 1276) — dividing a one-hot by any temperature is identity. Measured on the real model:
T=0.7 vs T=1.5 at the same seed gave **6/6 byte-identical sequences**, GC identical to six decimals.
Sampling itself was never broken; only the knobs were. Fixed by passing the warpers through
`logits_processor`, which the remote code appends its own processor *after*
(`dna_decode/glm/generate.py::_sampling_processors`); the inert `temperature=`/`top_k=` kwargs are no
longer passed, and nothing in the remote code or the model cache is touched. After the fix: 0/6
identical, GC 0.547 at T=0.7 vs 0.497 at T=1.5 — the direction is right, not merely different.

**New contract module `dna_decode/glm/knob_contract.py` — four guards, ordered cheapest-first, so a
mis-specified run costs milliseconds instead of ~30 minutes of generation plus an unusable number.**

| guard | refuses |
|---|---|
| `validate_sampling` | non-positive / NaN temperature, and `top_k` in the measured-broken region (`<22` drives per-base marginals to exactly zero, making a base unreachable; at and above 22 it is a legitimate graded knob, so it is **not** disabled) |
| `assert_knob_wired` | a run whose requested knob installed no warper — exactly the state that let three artifacts stamp a sampling value over runs that all used default sampling |
| `verify_knob_live` | generate at two far-apart temperatures on a fixed seed and diff the raw output; the falsifier runs it under `--verify-knob` and exits 5 if the output does not move, then stamps the verdict so an unverified run reads as unverified rather than clean |
| `validate_comparison_mode` | every `(natural_set, conditional)` pairing but `("promoter", True)` — see below |

**The comparison-mode gate closes a precondition that was documented twice and enforced nowhere.**
`corpus.py:168-175` ("an unconditional sample cannot be scored against an aligned set fairly") and the
`--conditional` help ("**required** for a meaningful comparison against the ALIGNED promoter set") both
said so before the 2026-10-19 run, which still passed `--natural-set promoter` with no `--conditional`.
That scores an unconditional sample — drawn from the whole-genome prior, mostly coding — against
aligned promoter windows while the Markov null is fitted on the promoter FIT half, so the null holds the
target distribution and the model does not. `natural_set='both'` is refused too: the runner builds
conditional prompts from `naturals[kinds[0]]['eval_windows']` only, so the second reference's candidates
would be prompted from the first's windows. `natural_set='genomic'` is refused on measured grounds —
against unaligned random windows an order-3 Markov null scores 0.5086 against a 0.5255 ceiling, below
its own noise floor, so that reference has no discriminating power at all.

**Consequence for the record: the 2026-10-19 sweep is doubly invalid and its headline must not be
quoted** (GLM 0.8141 vs null 0.3876 — inert knobs AND the wrong comparison mode). The valid baseline is
the committed `wiki/glm_generator_falsifier_REAL_2026-10-07.json` (conditional, n=120): GLM **0.7237**
vs null **0.5990** (`kmer`), **0.7706** vs **0.6679** (`both`), both `WORSE_THAN_MARKOV_NULL`. That
direction is the project's **recorded premise, not a new finding** — `features/glm-generator-finetune/feature.md:13`
already states family G-D exists to test whether fine-tuning gets below a 3-mer Markov chain "which it
currently loses to at default sampling". Conditioning closes most of the gap (+0.4265 unconditional →
+0.1247 conditional, `kmer`) and does not close it.

**No valid sweep artifact exists, so GLM family G-D's unblock trigger remains UNDISCHARGED.** Verified
by `git ls-files` — the only committed falsifier artifacts are the two 2026-10-07 runs, both at default
sampling. Worth separating because it was never named before: the 8 GB GPU blocker gates *fine-tuning*,
not the sweep; the sweep is CPU inference and was runnable all along. What actually blocked it was the
inert knob. Memos `wiki/glm_temperature_knob_2026-10-20.md` + `wiki/glm_sweep_invalidation_2026-10-20.md`.

**Research-arm only — no decoder change, no CLI trait, no console entry point, no `cell_registry`
contract.** The five sha256-pinned frozen files are untouched and the prospective lock verifies.

### Added — a native-Windows genome-distance route, with its thresholds explicitly NOT yet valid (2026-10-19)

`dna_decode/eval/sourmash_distance.py` produces an `eval.phylogeny.DistanceMatrix` from sourmash
FracMinHash sketches, so it drops straight into
`clonality.greedy_representative_clusters_from_matrix` wherever `compute_mash_distances` was the only
producer. Evaluation-layer only — no decoder change, no CLI surface, no new console entry point. Behind
the optional `lineage` extra (`uv sync --extra lineage`).

**It exists because Mash is unreachable natively on this host, not because it is better.** The Mash v2.3
release ships only `mash-Linux64` / `mash-OSX64` and bioconda publishes no `win-64`, so Mash has exactly
two routes here — Docker or WSL2 — and both need the same BIOS-gated virtualization layer. `sourmash`
ships a `win_amd64` wheel.

**FracMinHash is NOT Mash's bottom-sketch MinHash, so the repo's fixed `(0.001, 0.005)` clonality
thresholds were calibrated against a DIFFERENT estimator and are ASSUMED, not measured.** Do not read a
sourmash partition as interchangeable with a Mash partition until
`scripts/sourmash_vs_mash_crosscheck.py` clears its bar at
`wiki/sourmash_vs_mash_crosscheck_bar.json` (frozen by `scripts/freeze_crosscheck_bar.py` **before any
agreement number existed**; three clauses — verdict identity on all 20 (cell, threshold) pairs, exact
minority-count agreement within ±2 of the bar, and reproduction of every Mash TRIP).

**The crosscheck RAN and returned exit 2 `INSUFFICIENT_DATA`** — all 10 cohorts blocked, 0 of 20 pairs
observed, because `data/raw/` carries no cohort `selected.tsv` on this host. That is the working-tree data
gap recorded in `CLAUDE.md`'s D: section, not a property of the method; re-run once `data/raw/` is
restored. Artifacts: `wiki/sourmash_vs_mash_crosscheck_2026-10-19.{md,json}`.

Measured surface notes that cost a plan assumption (in the module docstring): `MinHash(n, ...)` takes `n`
positionally and `n=0` + `scaled=N` selects FracMinHash; `add_sequence(..., force=True)` is required for
real assemblies (N runs / IUPAC codes); and `jaccardANIResult.ani` is **`None`** whenever
`size_is_inaccurate` — which is why `SketchTooSmall` exists, since a `None`/NaN distance silently clusters
as "far from everything".

Also added: `scripts/live_vs_sg8_delta.py` (live-tree vs sg8 divergence diagnostic) and
`scripts/freeze_crosscheck_bar.py`. Tests: `tests/test_sourmash_distance.py`,
`tests/test_sourmash_vs_mash_crosscheck.py`, `tests/test_live_vs_sg8_delta.py`.

### Added — a phylogeny de-confounding instrument, BUILT and explicitly NOT CALIBRATED (2026-10-09)

F3. `REQUIRES_DECONFOUNDING` has told callers to de-confound since the regime map shipped, without recording
whether the instrument that would do it has ever been shown to work. This builds that instrument and
**registers that it is uncalibrated**, rather than letting a tested code path pass for a validated tool.
Evaluation-layer only — no decoder change, no CLI surface, no new console entry point. Frozen AMR surface
byte-unchanged and the 2026-08-31 prospective lock re-verifies. Suite 6238 → 6343 passed, 0 failed.

**Verdict `blocked:positive_control_not_fold_compatible`, a pre-registered outcome of the plan rather than a
partial result. No calibration metrics were emitted and none should be quoted from this run.** What exists is
a grouped-CV path that is tested; what does **not** exist is evidence that it responds differentially to real
population structure, so **a grouped number from it is not yet evidence of de-confounding.**

- **`eval/genomic_prediction.py` — a grouped-fold seam.** `cv_ridge_gp` / `cv_model_gp` take keyword-only
  `groups=`, and `groups=None` is a **bit-for-bit no-op**, proven against the pre-change module extracted
  from `git HEAD` rather than against hardcoded goldens (ridge over 3 seeds, gbm, and the NaN-filter path all
  identical; anchor `predictive_r = 0.4723343055050292`). The seam is `folds`, which both entry points
  already hand to the permutation null, so **a grouped run has a grouped null by construction** — asserted by
  capturing `id(folds)` across the measured run and every null draw, for both paths, not inferred. Also fixes
  a latent alpha-selection leak: the inner split was a positional slice and now splits by whole group.
- **`eval/panel_structure.py` (new)** — IBS distance over a dense genotype matrix (Mash deliberately not
  used: IBS is the direct measurement where a sketch would be a proxy), a clustering threshold **swept over
  the panel's own distance percentiles and selected by the guards**, and `pc1_variance_fraction`.
- **Two plan premises died on measurement.** (1) **There is no cached natural-population Arabidopsis genotype
  matrix** — `data/arabidopsis/` holds phenotypes only; the sole cached Arabidopsis genotypes are
  `arabmagic`, a *constructed* multi-parent panel. The premise came from reading a directory listing, which
  is the failure the plan's own Step 1 exists to prevent. (2) **`pc1` cannot select a structured panel.** The
  plan pre-registered "highest measured `pc1_variance_fraction`"; measured, that rule is self-contradictory
  here — under raw pc1 the one natural population ranks third and under excess-over-its-own-null it ranks
  **last** (2.00) while the top panel is **`bloom` (7.91), the bi-parental cross that must be the NEGATIVE
  control** — because pc1 = LD **+** structure and a cross maximises LD by construction. Controls are
  therefore selected **BY CONSTRUCTION** from each panel's `design` field, fixed before any number was read,
  with a test pinning that the selector never reads `pc1`; cluster shape agrees by a different route.
- **Why it is blocked, and the blocker is a substrate not a bug.** All four cached panels are intact (bloom
  1008×11623, arabmagic 703×1260, bxd 198×7320, dgrp 205×12365 — full parse, not a presence check). But a
  grouping can clear the panel-level 60% dominant-cluster bound and still be unusable for *k*-fold CV, where
  a group above **n/k** forces one fold over its share: across the whole ladder `dgrp` has **no rung that is
  both fold-compatible (largest ≤ 1/5) and not mostly singletons** (p1–p30 are 66–84% singletons; p40–p50
  fail both; p60 is 0.522 > 1/5). The three crosses each have such a rung. **Unblocking means acquiring a
  natural-population panel whose relatedness is not concentrated in one clump — a USER decision.**
- **The criterion is a CONTRAST between two controls, which is what makes them a pair.** A natural panel may
  carry structure *and* real functional signal, and a correct de-confounder removes the former while leaving
  the latter — so an absolute "the positive control falls to its own null" bar would condemn a working
  instrument. Both adverse verdicts are genuinely reachable (`INVALID_OVER_AGGRESSIVE`,
  `INVALID_INSENSITIVE`) and all 8 verdict states have a test that reaches them.
- **`eval/regime.py::DECONFOUNDER_CALIBRATION` + `deconfounder_calibration_status()`** record the status
  (`BUILT_NOT_CALIBRATED`), what is and is **not** established, the blocker and the unblock, and surface it
  as a condition on **every** `REQUIRES_DECONFOUNDING` screen (so it also prints from
  `scripts/regime_map.py --screen`). **Augment-only, verified by a with/without diff over all 144
  (population, endpoint, method, target, claim) combinations** — conditions only, nothing else touched.
- Scripts: `scripts/f3_substrate_census.py` (read-only integrity + structure census, exit 0 always) and
  `scripts/f3_deconfound_calibration.py` (double-control harness, 8 frozen verdicts). Artifacts:
  `wiki/f3_deconfound_calibration_2026-10-09.{md,json}`, `wiki/f3_substrate_census_2026-10-09.json`.
- **Honest limits, from the memo:** a blocked run bounds **nothing** about the instrument's quality — neither
  validated nor invalidated; `design` is recorded by construction, not measured; `pc1_excess` uses 3
  permutations at 1200 subsampled markers (an ordering, not an effect size); the two controls would have had
  different traits, so the between-control comparison is two-sample, not paired; the positive control's
  structure is measured while the negative control's randomisation is by construction, a deliberate asymmetry
  in evidence strength; IBS-greedy-representative is **one** grouping, so an `INVALID_INSENSITIVE` verdict
  could not distinguish the grouping's blindness from the instrument's; and `MIN_TRAITS_FOR_SIGN_TEST`,
  `MAX_TRAITS`, `IBS_PERCENTILE_LADDER`, `MAX_LARGEST_CLUSTER_FRACTION`, `MAX_SINGLETON_FRACTION` are
  **asserted, not derived**.

### Added — a cross-organism essentiality transfer ladder, and its verdict is INDETERMINATE (2026-10-06)

Extends the F1 Phase 0 entry below: that work made "which split produced this number" machine-readable and
reported **8 of 8** regimes with no held-out-organism evidence. This builds the instrument that produces one,
and the instrument shipped while **the verdict did not**. Evaluation-layer only — no decoder change, no new
console entry point. `core_decoder.py` is byte-unchanged (a retuned decoder would void the transfer
condition, so a test pins its sha256); frozen AMR surface byte-unchanged and the 2026-08-31 prospective lock
re-verifies.

- **`coverage_lift` replaces AUROC as the primary metric, for two measured reasons rather than a preference.**
  `coverage_lift` = coverage(essential) − coverage(non-essential). (i) The decay is **silence, not error**:
  83.1% of human essentials score *exactly* zero and 11 of 13 core patterns have
  `P(hit | non-essential) = 0.0000`, so AUROC over that distribution is largely a tie-mass statistic.
  (ii) Its two components move in **opposite directions** across the two rungs that already had numbers —
  coverage 0.3789 → 0.1689 while precision-where-it-fires 0.3684 → **0.9583** — so a single AUROC hides both.
  Both `coverage_lift` terms are class-conditioned, hence base-rate robust and genuinely cross-rung
  comparable, which AUROC is not here (BAGEL is two curated extremes at base rate 0.431 against a
  genome-wide 0.0928). Measured: E. coli **0.3125**, human **0.1633**, each ≳4× its own permutation-null MAX.
- **Verdict `INDETERMINATE_INSUFFICIENT_RUNGS`, which was PRE-COMMITTED for this case.** Only 2 of 5 rungs
  scored; `paeruginosa` / `saureus` / `scerevisiae` emit `WALL_SCHEMA_UNVERIFIED` because no label file for
  any of them is on this host — and neither NTML nor the PLOS GOLD set has a resolvable URL recorded anywhere
  in-repo, so their reachability was a **hypothesis**, never established. Every rung is reported with its
  wall and the route tried; none is dropped.
- **Rung ordering is DERIVED from fetched, name-verified NCBI Taxonomy lineages, and the derivation changed
  the design.** *S. cerevisiae* and *H. sapiens* share **equal** depth with E. coli (1 rank each), so the
  ladder has **four** distance classes, not five — the eukaryote pair is a consistency check, not two rungs.
  *P. aeruginosa* (5 shared ranks) is the **nearer** rung than *S. aureus* (2), which familiarity reverses.
- **The reconcile gate caught a real divergence on its first run.** It refused at 0.3122 against the
  committed 0.3125. Cause: 9 duplicate gene symbols in the E. coli feature table, 7 with differing product
  text, exactly **one** (`mrcB`) whose score differs — first occurrence `"peptidoglycan glycosyltransferase"`
  scores 2.0, last `"PBP-1Bgamma"` scores 0.0; `mrcB` is label 0, so the choice moves coverage(non-essential)
  by exactly 1/3432 = 0.0003. Both rules were **measured** against the committed targets rather than chosen:
  `load_annotation(..., on_duplicate=)` now defaults to `"last"` because that reproduces 0.3125 / 0.6952.
  **Open authority call:** `"first"` is arguably the better rule (a function-matching decoder can only lose
  by reading `"PBP-1Bgamma"`) and switching it would change two published numbers.
- **A W0 schema probe gates every parser.** `parse_or_refuse` raises `SchemaUnverified` unless a pinned
  record verifies the source, because two prose-written parsers had already failed *silently* on this work
  (a wrong-shape source; a header that is not row 0, which mis-joined 3936/372 against the true 351/3432).
  First sweep: 3 of 6 verified.
- **~10% of the human miss is a catalogue PHRASING gap, not phylogeny** — floor 57/566 = 0.1007 against
  host-specific 141/566 = 0.2491, so `coverage_lift_adjusted` ships beside the raw lift and deliberately
  **under-corrects**. The floor's vocabulary is provenance-gated at import against the decoder's own
  patterns.
- **`dna_decode/eval/regime.py` gained its first `held_out_organism` row** (`organism_transfer_is_unmeasured`
  8/8 → 8/9, verdict `OPEN`), and the restated string "no regime in this map carries one today" — which that
  row made false — is now **derived from the live table**. Report card 2 → 7 rows, augment-only verified by
  diff. Artifacts: `wiki/essentiality_transfer_ladder_2026-10-06.{md,json}`,
  `wiki/essentiality_ladder_w0_probe_2026-10-06.json`. Suite 5773 → 5912 passed, 0 failed.

### Added — the regime axis now records WHICH SPLIT produced each number (2026-10-03)

F1 Phase 0. Every regime row in `dna_decode/eval/regime.py` already carried a verdict; none said what kind
of hold-out the verdict rested on. Evaluation-layer only — no decoder, no CLI surface, no new console entry
point. Frozen AMR surface byte-unchanged; the 2026-08-31 prospective lock re-verifies.

- **Two fields, deliberately NOT one ladder.** `split_unit` is an **unordered** `frozenset` over
  `{position, study, protein, organism, clade, condition, none}`; `organism_transfer` is the **only** ordered
  field (`unmeasured` < `held_out_organism` < `held_out_clade`). A single weakest-to-strongest ladder was
  rejected because a cross-**PROTEIN** split and a leave-one-**STUDY** split are different questions, not
  weaker and stronger versions of one — ranking them would let the module announce a relation nobody
  measured. `_transfer_rank` **raises** when handed a split unit.
- **Headline, now machine-readable and rendered by `scripts/regime_map.py`: 8 of 8 regimes carry no
  held-out-ORGANISM transfer evidence.** (As of 2026-10-06 the live table renders **8 of 9** — the
  essentiality transfer ladder added the first `held_out_organism` row. The 8-of-8 figure is correct for
  this dated entry; re-derive with `scripts/regime_map.py` rather than quoting either number from prose.)
  `screen_proposal(..., claims_organism_transfer=)` is augment-only,
  proved by diff (0 non-`conditions` fields changed; 32 cases gained a condition).
- **The G2 replay inputs are a verified sidecar** — `wiki/phase2_arabidopsis_result_2026-06-12.json`,
  hand-transcribed and checked by a markdown re-parse test (proved non-vacuous: a one-digit corruption fails
  it). It records three real parsing traps in the source markdown: the minus signs are **U+2212** (not an
  ASCII hyphen, so `float()` raises), `r²` is **U+00B2**, and the structure-only cell carries a leading `+`.
- **NEW `dna_decode/eval/transfer.py`** — held-out-group folds that are disjoint *by construction*, a
  `fold_report` surfacing largest-group and singleton **fractions** rather than just a count,
  `skipped_groups` naming what `cv_r2` silently drops, a **derived** k grid, paired shot draws, a
  `power_check`, and a fail-closed leakage audit.
- **NEW `dna_decode/eval/transfer_gauntlet.py`** — five continuous controls plus a four-cell verdict matrix,
  with **no statistics of its own**: an AST guard forbids `sklearn`/`scipy` imports *and* any `.fit(` call,
  so all de-confounding maths stays in `dna_decode/deconfound/`.
- **NEW `scripts/transfer_benchmark_falsifier.py`** — three arms against a bar frozen before any arm ran.
  Real run exit 0, `DISCRIMINATED_BOTH_DIRECTIONS`, with `transfer_positive` =
  **`TRANSFER_POSITIVE_UNMEASURED`**: every genotype-phenotype panel on disk is a single constructed
  population, so a held-out-organism fold has nothing to hold out. That is a **measured absence, not an
  omission**. Artifact `wiki/transfer_benchmark_falsifier_2026-10-03.{md,json}`.
- `WITHIN_GROUP_UNSCORABLE` is a **required** verdict, not a courtesy: `within_group_r2`'s `min_n=30` is the
  binding floor (not `MIN_SCORED=10`). Measured at 6 groups × 20 members it returns `(nan, 0 groups used)`
  while `cv_r2` returns a confident-looking **−0.4230** on the identical data — and the de-confounded cell
  is what a PASS verdict reads, so the pooled-cell fallback is closed by test.
- Tests 5,424 → **5,497** at plan close (+73 across 4 new files), 12 skipped, 0 failed, zero regressions.
  `/test-epilogue` has since added more on top — **re-derive with `uv run pytest tests/ -q` rather than
  quoting this line**; a written-down test count has a decay rate (see `LESSONS_LEARNED.md` 2026-10-03).

### Added — a constraint layer, and the genetic code is no longer assumed universal (2026-10-01)

- **NEW non-frozen package `dna_decode/constraints/`.** Two kinds of rule: `axiomatic` universal laws
  (reading frame, mass balance, single-nt codon reachability, reference-base agreement) that transfer to an
  uncharacterised organism by construction, and `sourced` clade facts that are **refused registration**
  without `source_url` + `verbatim_quote`. Leaf layer — imports only `eval/regime.py`; the frozen decoder
  surface is byte-unchanged and the prospective lock still verifies.
- **Clade-aware genetic code.** Eleven separate copies of NCBI table 1 existed across the repo; all now
  resolve to one object. Tables 1/2/4/6/11 are stored as the verbatim NCBI `AAs`/`Base1`/`Base2`/`Base3`
  strings and the 64-codon map is derived, so no assignment is hand-typed. Measured impact: **341 of 476
  (71.6%) clean real *M. genitalium* G37 CDS are false-nonsense under table 1 and clean under table 4**
  (committed fixture under `data/mycoplasma_ref/`). Not a live defect — every shipped cell uses standard
  assignments — but a latent assumption as the organism set widens.
- **Kill-count reporting.** Every constraint reports what it actually refuted (`active` / `inert` /
  `not_evaluated`), and `assert_no_silent_inert()` forces an inert filter to be acknowledged rather than
  read as protection. Artifact: `wiki/constraint_kill_count_2026-10-01.json`.
- Four further clade properties (splicing, operons, HGT, ploidy) are deliberately **not** shipped — the
  provenance gate refused them — and are declared in `DEFERRED_CLADE_PROPERTIES`.


## [0.13.1] — the frozen decoder now says where it is MEASURED to under-call (2026-08-24)

The first prospective-lock cohort exposed E. coli x gentamicin at **sens 0.429**, traced to 16S rRNA
methyltransferases (`rmt*`/`armA`) that AMRFinder files under the generic `AMINOGLYCOSIDE` subclass, where
a `Subclass=GENTAMICIN` rule cannot see them. This release makes that visible **without changing a single
prediction** — the decoder rule stays sha256-pinned and byte-identical to its 2026-06-13 lock.

- **A call now discloses determinants the rule did not count**, and says so loudest where the gap is
  *measured*: an `S` call on an isolate carrying a mechanism the rule is known to miss prints an explicit
  "treat that S as UNRELIABLE". Gating is evidence-backed — two broader triggers were rejected **by
  measurement**, not taste (class-relevant fired on 70% of gentamicin calls; primary-mechanism still fired
  on 48% of *ceftriaxone* calls, where excluding a narrow-spectrum `blaTEM-1` is correct). The shipped
  trigger fires on 2%.
- **Machine consumers get a severity field, not just prose.** `negative_call_reliability` is `compromised`
  when an S call carries a measured-gap mechanism, alongside `measured_gap_misses` /
  `primary_mechanism_misses` / `uncounted_class_determinants` as widening audit tiers, plus a `disclosure`
  block naming and sha256-hashing the catalog that produced the warning. `prediction` is untouched.
- **The authoritative support surface admits it too.** `dna-decode list` prints a live prospective-regression
  line read from the report card at run time (its per-trait validation strings are static and quote
  in-distribution accuracy), and every call's badge carries the contradiction beside the metric it
  contradicts. The annotation is applied where the badge is ASSEMBLED, not inside one evidence card's
  branch -- E. coli x gentamicin resolves at the AMR-Portal card, so a card-local fix would have reached
  nothing. Tier and metric are unchanged.
- **The report card surfaces prospective results** in a namespace-separate table, and raises a top-level
  `prospective_regression` + `deployment_caveat` on a powered cell that under-calls — so a consumer
  filtering `state == SCORED` cannot miss it. The state itself is not demoted: the provenance-disjoint
  result is still what it was.
- **Docs fixes:** `docs/quickstart.md` and `examples/README.md` advertised `--json` for `dna-amr`, which
  exposes `--json-only`; README advertised a `--legacy-6class` pathotype flag that was never implemented.
  A new guard asserts every flag named in the docs is declared somewhere in the repo.

## [0.13.0] — reachability: two shipped decoders were unrunnable, and `dna-forward` now takes real DNA (2026-08-24)

- **`clinvar` + `hla` are routable from `dna-decode`.** Both had console entries AND `cell_registry`
  evidence contracts but no `cli.py::TRAITS` row, so `dna-decode clinvar` failed and `dna-decode list`
  hid them — while their sibling `pgx` (same human/VCF shape) worked. Routing parity, not new decoders.
- **`dna-forward` decodes a GENOME edit, not just a protein mutation.** `predict_genome_edit` shipped
  validated (0.7611 over 1,715 variants) but was reachable only as a library import. Now:
  `--cds-fasta`/`--cds-seq` with HGVS `c.205G>A`; `--genome-fasta` + `--annotations` + `--gene gyrA`
  (strand-aware CDS extraction, `gene_symbol` matched first — the cross-strain identifier); and
  `--genomic-pos N --ref B --alt B` straight off a VCF row, which finds the covering CDS itself and flips
  both coordinate and bases on a minus-strand gene. Verified end-to-end on the real E. coli K-12 MG1655
  reference: `gyrA` → S83L and `parC` → S80I, both minus-strand. Everything fails CLOSED — REF must match
  the CDS, frame must be a multiple of 3, a supplied protein must agree with the translation, only
  single-base `c.` substitutions parse, and an ambiguous gene name is refused with the field that
  actually separates the hits (alternative products vs a joined multi-segment CDS).
- **`dna-hla --help` no longer advertises two DEMOTED clinical screens.** It claimed
  "abacavir/allopurinol/carbamazepine" and showed `--allele b5801`, when only B\*57:01/abacavir ships:
  the allopurinol (B\*58:01) and carbamazepine (A\*31:01) tags were measured against 1000G HLA truth and
  rejected (sens 0.61 / PPV 0.18 — "unsafe for an SJS/TEN screen"; and sens 0.0). An over-claim in
  `--help` is a trust-surface falsehood.
- **Fixed 5 commands the input router advertised that its own CLIs reject** (positional-vs-`--vcf`,
  an uppercase `--gene` choice, and a flag that never existed), plus 2 more in CLI docstrings.
- **Fixed 3 `print()` lines that CRASH on a Windows cp1252 console** — all terminal *verdict* lines, so
  the crash landed after the analysis had finished. All 48 shipped console scripts' `--help` swept: clean.
- **Guards added** so none of the above can regress: every advertised command must parse through its real
  parser; every console script must be routable and importable; every shipped `--help` must survive a
  legacy console encoding; the README's "verified output" must really be the output.

- **Track B complete — a novel regulatory part CAN be scored from its sequence, for BOTH elements.**
  Kosuri 2013 (12,563 promoter x RBS constructs, measured protein). 25 repeated GroupShuffleSplits held
  out by element; the held-out element is never seen in training. **Held-out RBS: 0.7762 +/- 0.034**
  (baseline 0.4991, identity 0.2678); **held-out PROMOTER: 0.4967 +/- 0.097** (baseline 0.2471, identity
  0.0304). Confound-free per-element means from sequence alone: **RBS 0.6123** (111 pts),
  **promoter 0.4165** (112 pts). Features are mechanistic, not learned: k-mers + length + GC, plus the
  Shine-Dalgarno core for RBSs and the sigma70 -35/-10 boxes with spacer for promoters.
  **The interesting finding: the promoter is HARDER than the RBS** (0.417 vs 0.612 confound-free) despite
  explaining more of the protein variance. **The comparator is not a strawman** — ridge on the same
  features collapses on held-out groups (RBS 0.068 p5 -1.77; promoter **-3.37** p5 -7.72), so the additive
  baseline is strong. **deltaG is now an explicitly-named ORACLE bound, never the headline** — it is
  dataset-provided, spans promoter TSS->+30 GFP, and is not design-time recomputable; `TSS.best` is
  excluded from promoter features for the same reason. Corrects a previous version that headlined 0.781
  (the deltaG arm). Held-out COMBINATION unchanged: 0.795 -> 0.919. Pre-registered "beat 0.82 split BY
  ELEMENT" still reported as a **FAIL** (best 0.776), with the bar itself noted as mis-specified for that
  split.
  **Out-of-distribution stress test (leave-one-library-out):** every part is DESIGNED (BIOFAB /
  BioBrick-Anderson / Salis / vectors) and provenance survives in the names, so whole libraries can be
  held out. Each holdout is paired with a **size-matched random control**, because holding out a library
  also shrinks the training set (BIOFAB holdout leaves just 22 promoters) — the GAP isolates library shift
  from data starvation. Result: transfer HOLDS across 3 of 4 RBS boundaries (0.61-0.71, one above the
  within-distribution 0.612) and degrades materially only when **BIOFAB** is held out (RBS gap -0.385 at
  ~4.6 sigma; promoter gap -0.601) — and BIOFAB is 50% of RBSs, 80% of promoters. The control earned its
  place: promoter-BIOFAB's raw -0.655 looks catastrophic but a RANDOM split at the same train size scores
  -0.054, so most of that collapse is small-data, not unfamiliarity. Small holdouts (n=7-15) have control
  sigma up to 0.54 and are explicitly not load-bearing.
  18 tests; data not committed. Write-up: `wiki/kosuri_expression_2026-08-11.md`.

## [0.12.1] — CORRECTNESS FIX: the FBA cross-organism registry shipped two wrong-organism models (2026-08-07)

**This supersedes 0.12.0 (tagged but never published). Anyone who ran `--organism saureus` or
`--organism paeruginosa` on 0.11.0 got a result for a DIFFERENT SPECIES.**

- **Fixed — `--organism` loaded the wrong organism's model for two of four aliases.** Verified against
  the BiGG Models API: `saureus` resolved to **iYS1720**, which is a ***Salmonella* pan-reactome**
  (1262/1707 gene ids carry the *S.* Typhimurium `STM` prefix), and `paeruginosa` resolved to
  **iJN1463**, which is ***Pseudomonas putida* KT2440**. Corrected registry:
  `saureus`→**iYS854** (*S. aureus* USA300_TCH1516), `salmonella`→iYS1720, `pputida`→iJN1463,
  `ecoli`→iML1515, `yeast`→iMM904 — every alias now loads a model of that actual organism.
- **Fixed — `--organism paeruginosa` now RAISES instead of silently substituting.** BiGG has no
  *P. aeruginosa* reconstruction at all; the alias reports that plainly and names the affected versions
  rather than handing back another species' model.
- **Fixed — emitted records hardcoded `"model": "iML1515"` / `"organism": "Escherichia coli K-12"`
  regardless of `--organism`.** Every `fba-metabolic-trait-v1` record (and the human-readable output +
  the `medium` field, which asserted E. coli's glucose-M9 default on any organism) now stamps provenance
  from the LOADED model via the new `model.MODEL_ORGANISM` / `organism_for()` source of truth.
- **Corrected framing — S. aureus / P. aeruginosa were never "LABEL_WALLED".** 0.12.0 reported both as
  blocked on a missing measured label. The real blocker was the wrong model. They are now separated:
  `LABEL_WALLED` (a model exists, no joinable label — S. aureus, Salmonella, P. putida) vs the new
  `MODEL_WALLED` (no model exists at all — P. aeruginosa; its gold standard *is* fetchable at PLOS
  `pcbi.1013945.s011`, sheets GOLD_84/GOLD_115, but is PA14-keyed with nothing to join to).
- **Regression guard** — `tests/test_fba.py` now asserts the invariant that would have caught this: the
  organism named by an alias must appear in the organism its resolved model actually reconstructs, every
  registered model must declare an organism, and `paeruginosa` must refuse. The previous tests *pinned
  the bug* (`assert resolve_model_id("saureus") == "iYS1720"`).

E. coli (iML1515, Keio-validated, MCC 0.652) and yeast (iMM904 vs SGD, MCC 0.252 -- SUPERSEDED
2026-08-11 by 0.377 on a label-matched rich medium; the SGD labels come from YPD) results are
**UNAFFECTED** — both were correctly assigned. Frozen AMR/forward surfaces byte-unchanged.
Full evidence: `wiki/fba_wrong_organism_model_bug_2026-08-07.md`.

## [0.12.0] — the FBA cell matures: cross-organism generalization + honest per-organism validation, and the first NON-metabolic trait catalog (2026-08-03)

Purely **additive** — the frozen AMR/forward surfaces are **byte-unchanged from 0.11.0**. This release
hardens the v0.11.0 FBA metabolic cell with real per-organism + carbon-source validation (the cross-organism
claim is now *quantified*, not assumed), and opens a new axis with the first **non-metabolic** trait catalog
(motility). The recurring honest finding across all three: FBA/curated-catalog decoding is E. coli-strong and
label-walled elsewhere — the binding constraint is measured LABELS, not model capacity.

- **`dna-decode motility` — the first NON-metabolic trait catalog (flagellar swimming).** The AMR/metabolic
  determinant→phenotype paradigm applied to a physical BEHAVIOUR: gene presence → can the cell SWIM?
  MOTILE iff all 5 flagellar modules present (master `flhDC` → sigma-28 `fliA` → flagellin `fliC/fljB` →
  motor `motAB` → basal-body/export `fliF/fliG/flhA/fliI`); **chemotaxis (cheA/W/Y/Z) is reported SEPARATELY
  and does NOT gate motility** (a che-mutant still swims — gating on it would be a biology error).
  `dna-decode motility --genes flhD,flhC,... | --feature-table X.txt.gz`. KNOWLEDGE_BASELINE — curated
  flagellar catalog vs literature anchors (MG1655 + Salmonella motile; Shigella non-motile; flhDC/fliC/motAB
  KO non-motile); presence-based DIRECTION not speed; can't see a present-but-IS-disrupted flhD (v0.1
  sequence-mode). `dna_decode/motility/` + 12 tests; the four CLI-trait guards fire. Frozen AMR surface
  byte-unchanged. See `wiki/motility_catalog_v0_2026-08-03.md`.

- **FBA carbon-source growth validation — the QUANTITATIVE-growth axis (complement to essentiality).**
  `scripts/fba_carbon_growth_validate.py` + `dna_decode/fba/carbon_growth.py`: for a carbon source, swap it
  into iML1515's known-growing medium as the sole carbon (robust `model.medium` swap, not zero-then-reopen)
  → predicted growth RATE (/h). **RECALL 1.000 (21/21)** on measured-positive K-12 carbon sources
  (Keio/Wetmore), with a quantitative rate spread 0.21–0.94 /h (pentoses slower than glucose — biologically
  ordered). **Honest scope (R2 web probe):** a clean *measured growth-rate across carbon sources* dataset
  doesn't exist fetchably, and Biolog pos+neg for the K-12 strain is SI-locked (the 190-source Biolog set is
  E. coli Nissle — strain mismatch), so full specificity + a rate correlation are **EXTERNAL-walled**
  (named). Verify-in-batch surfaced a real finding: **BW25113 grows on sucrose but iML1515 has no sucrose
  transport → a false negative the validation exposes** (an honest model-gap, not a mapping gap). +3 tests +
  `wiki/fba_carbon_growth_validation_2026-08-03.md`. Frozen AMR/forward surfaces byte-unchanged.

- **Per-organism FBA essentiality validation — the cross-organism claim is now QUANTIFIED, not assumed.**
  `scripts/fba_essentiality_validate.py --organism <org>` generalizes the E. coli Keio validation: load the
  GEM → genome-wide single-gene-deletion essentiality → join a per-organism experimental gold standard →
  full metric panel (accuracy/MCC/precision/recall/ROC-AUC/PR-AUC). **Finding (honest): FBA essentiality does
  NOT transfer strongly from E. coli.** E. coli iML1515 = strong (MCC 0.652); yeast iMM904 vs SGD inviable-null
  (Giaever/SGD, keyed by systematic ORF) = **weak (accuracy 0.824 but MCC 0.252** — accuracy is flattered by
  the imbalanced majority, so MCC is the reported signal). S. aureus (iYS1720, Salmonella-style STM#### ids)
  + P. aeruginosa (iJN1463) are honest **LABEL_WALLED** (external — need a crosswalk / a fetchable Tn-seq set).
  > **⚠️ CORRECTED IN 0.12.1:** the S. aureus / P. aeruginosa half of this bullet is WRONG. iYS1720 is a
  > *Salmonella* model and iJN1463 is *P. putida* — the blocker was the wrong MODEL, not a missing label.
  > The E. coli + yeast numbers stand.
  `dna_decode/fba/essentiality_labels.py` (per-organism sources + pure parsers) + 4 tests + status roll-up
  `wiki/fba_per_organism_essentiality_2026-08-03.md`. Frozen AMR/forward surfaces byte-unchanged.

## [0.11.0] — the FBA metabolic-model cell: edit → quantitative cell-level trait (gene-KO, point-mutation, synthetic-lethality, cross-organism) (2026-08-03)

The **first GENERAL "gene edit → quantitative cell-level trait" cell** — mechanistic flux-balance analysis
over genome-scale metabolic models, in the OPEN mechanistic regime (computes from stoichiometry, sidesteps
the population-structure confounding that closed the learned organism-level track). The frozen AMR/forward
surfaces are **byte-unchanged**; this is purely additive. Ships the whole edit→cell-trait ladder: gene-KO,
point-mutation (composing `forward`), synthetic-lethality, and cross-organism generalization.

- **`dna-decode fba --organism` — the FBA cell generalizes across organisms.** The engine is organism-agnostic;
  `--organism ecoli|saureus|paeruginosa|yeast` (or `--model-id <BiGG id>`) loads the matching genome-scale
  model from BiGG (fetched + cached like iML1515). Verified on *S. aureus* iYS1720 (1707 genes, WT growth
  0.489/h, KO smoke).
  > **⚠️ CORRECTED IN 0.12.1:** `saureus` did NOT load an S. aureus model — iYS1720 is a *Salmonella*
  > pan-reactome, and `paeruginosa`'s iJN1463 is *P. putida*. The "verified on S. aureus iYS1720" claim
  > above is a **Salmonella** result. E. coli + yeast were correctly assigned. **Only E. coli is Keio-validated** — other organisms are v0 "the engine generalizes"
  with their own essentiality gold standard deferred (honest scope). `dna_decode/fba/model.py` `_BIGG_MODELS`
  registry + `resolve_model_id`.

- **`dna-decode fba --knockout A,B --synthetic-lethality` — two-gene edit → synthetic-lethality call.** Detects
  when a gene PAIR is lethal even though neither single is (each buffered by an isozyme/alternate route; the
  double breaks it) — how metabolic drug-target *pairs* are found. Verified on the real *dadX+alr* alanine-
  racemase isozyme pair (both singles viable, double lethal) vs a non-SL control (pgi+zwf). `model.synthetic_lethality`.

- **`dna-decode fba` point-mutation mode — composes `forward` + `fba` so a single MISSENSE edit → cell-level
  trait.** `dna-decode fba --gene gltA --mutation D362A --protein-seq S`: `forward` scores whether the
  missense breaks the enzyme (its own method-aware LOF call), and if damaging the gene is modelled as a
  knockout → FBA growth/essentiality; a *preserved* variant → wild-type (no metabolic change); an
  *uncertain* variant → the **conditional reported both-ways** (never a forced binary — the anti-theater
  rail). This is the rung above gene-KO: the user's original "minor edit to a genotype" (a point mutation),
  not just full knockouts. The chain **inherits** forward's DMS validation (missense→LOF) + fba's Keio
  validation (LOF→trait, accuracy 0.954); the only new piece is the ranker→LOF binarization, labelled a
  heuristic (forward's threshold), not a calibrated LOF probability. `--forward-method esm2/prosst/gemme/hybrid`
  upgrades the LOF call to the stronger DMS scorers. `dna_decode/fba/compose.py` + 5 tests; frozen AMR
  surface byte-unchanged (READ-only composition). See `wiki/fba_variant_compose_2026-08-03.md`.

- **`dna-decode fba` — the first GENERAL edit → quantitative cell-level-trait cell (mechanistic, not learned).**
  Knock out ANY of the 1515 genes in the **iML1515** E. coli genome-scale model → predicted **growth rate (/h)**
  + **essential/non-essential**, via flux-balance analysis (`cobrapy`). Unlike the learned organism-level regime
  (a closed negative — it learns population structure, not causation), FBA computes phenotype from stoichiometry
  + known biochemistry, so it sidesteps population-structure confounding by construction. `dna-decode fba
  --gene gltA` / `--knockout b0720,b0721` / `--wildtype`; `pip install dna-decode[fba]` (iML1515 auto-fetched
  from BiGG + cached; cobra bundles the GLPK solver). **Scope (honest): METABOLIC traits only** — growth /
  essentiality / secretion; NOT virulence / regulation. **Validated** genome-wide vs the free Keio-collection
  mutant-fitness gold standard (Bernstein 2023 method): **accuracy 0.954, MCC 0.652, ROC-AUC 0.863, PR-AUC 0.526**
  over 1339 genes (7.2% essential prevalence) — matching the published iML1515-vs-Keio literature (~0.93); 101
  FBA-essential genes corroborated by having no viable Keio mutant. In-distribution vs a knowledge baseline, not
  an independent-lab claim. `dna_decode/fba/` + `scripts/fba_keio_validate.py` + 10 tests; frozen AMR surface
  byte-unchanged. See `wiki/fba_keio_validation_2026-08-03.md`.

## [0.10.0] — the visible-trait animal fleet + more microbial/viral cells + the confound-free decoding-validation arm (2026-08-02)

Purely **additive** — the **frozen AMR decoder surface (`amr_rules.py` + `calibrated_amr_rules.json` +
`mic_tiers.py` + `shipped_decoder_surface.py`) is byte-unchanged from 0.9.0**, so every existing R/S call is
identical. This release expands the fleet toward the north-star "DNA → visible trait" direction and folds in
the confound-free genotype→phenotype validation arm.

**New visible-trait / physical-trait animal cells** (the north-star direction):

- `dna-coatcolor` — dog coat colour (E/K/A/B/D epistasis; Darwin's-Ark-validated) — first physical/visible
  animal-trait cell.
- `dna-morphology` — dog body size + ear type (pinned + Darwin's-Ark-validated catalog).
- `dna-horsecolor` — horse coat colour (E/A/CR/D/G epistasis).
- `dna-catcolor` — cat coat colour (W/O/A/B/D/C; X-linked orange → tortoiseshell).
- `dna-plumage` — chicken plumage (E/B/S/I/Bl/lav/c; Z-linked barring/silver).
- `dna-pigeoncolor` — pigeon plumage (B/TYRP1 Z-linked, SOX10, SLC45A2, NDP).
- A **shared mammalian coat-colour engine** spanning ~14 organisms (rabbit, mouse, goat, alpaca, guinea pig,
  fox, donkey, buffalo, camel, mink, roe-deer, …).

**More microbial + viral cells:**

- `dna-essentiality` — single-gene KO → essential/non-essential (conserved-core decoder).
- `dna-metabolic` — E. coli carbon-source utilization (uptake-gated catabolism decoder).
- `dna-kleb` — Klebsiella phage depolymerase → capsule KL-type (cross-organism, fetch-only).
- `dna-phage` — first-class bacteriophage genome/lineage → host-receptor class.
- HCMV v0.1 target-site (ganciclovir/cidofovir/foscarnet/letermovir) via `dna-amr --observed`.

**Confound-free decoding-validation arm** (research): genomic prediction (cv-ridge + gradient-boosted trees
+ permutation null) DECODES quantitative traits across **three kingdoms** on confound-free crosses — yeast
Bloom-2013 (12/12 traits), mouse BXD (brain weight r=0.57), Arabidopsis MAGIC (bolting r=0.57). Layer-2
finding: the nonlinear/epistasis advantage is **trait-architecture-dependent, not sample-size** (settled two
ways — a yeast power curve + a dense plant cross).

**FM-value regime map:** the definitive "when does a foundation model add value for genotype→phenotype"
synthesis — Regime A (reconstruction) = calibration not signal; Regime B (in-distribution) = the genotype is
a sufficient statistic → a simple model is near-optimal; Regime C (transfer / unseen variants) = the FM adds
real value (the DMS-validated `forward` cell, ProteinGym median Spearman ~0.49).

**Packaging:** sdist 8.4 MB → 588 KB (14×) via an explicit sdist include-list.

**Unchanged:** the frozen AMR/viral/fungal R/S surface, every evidence-contract, and all prior validation
numbers. No breaking changes.

## [0.9.0] — the usable-tool productization layer: input router + deployable strong-method variant-effect (2026-07-23)

Purely **additive** — the **frozen AMR decoder surface (`amr_rules.py` + `calibrated_amr_rules.json` +
`mic_tiers.py` + `shipped_decoder_surface.py`) is byte-unchanged from 0.8.1**, so every existing R/S call is
identical. This release turns the ~20-decoder fleet into a coherently *usable* tool and makes the
DMS-validated learned variant-effect frontier runnable, not just validated.

**Additions:**

- **`dna-decode decode <file>` — input-aware router.** Sniffs the input kind (nucleotide/protein FASTA or
  VCF) and lists every applicable decoder with its one-line claim, honest evidence tier (read live from the
  cell registry), and the exact command to run — the missing "I have a file, which decoders apply?" entry.
  It surfaces the 5 previously-orphaned cells (pgx/clinvar/hla/coloc/profile).
- **`dna-decode decode <file> --run`** — actually *runs* the auto-runnable decoders in one report (genome →
  the `profile` suite; protein → `inverse`), reporting the ones that need a specific parameter
  (`--mutation` / `--gene`) rather than guessing it.
- **Deployable strong-method variant-effect from the CLI.** `dna-decode forward` gains `--method
  esm2/prosst/gemme/hybrid/auto` + `--capabilities` (a preflight of which learned methods this host can
  run) + honest graceful degradation with provenance (`method_requested`/`method_used`/`degraded`). The
  strong methods (ESM2 / ProSST / GEMME / the validated ESM2+ProSST hybrid) were API-only.
- **Packaging extras for the learned frontier.** `pip install 'dna-decode[forward]'` (torch + transformers)
  for ESM2; `[forward,prosst]` (+ torch_geometric + biotite + pathos, plus a one-time AI4Protein/ProSST repo
  clone) for the structure quantizer. `[forward]` intentionally pins `transformers>=5` and is declared as a
  uv conflict with the closed-negative `[ml]` embedding extra (`transformers<5`). ProSST's local quantizer
  verified on this host: a raw AlphaFold PDB re-quantizes to the reference structure tokens 79/79.

**Unchanged:** the frozen AMR/viral/fungal R/S surface, every evidence-contract, and all prior validation
numbers. No breaking changes.

## [0.7.0] — the multi-kingdom decoder fleet: viral + human-PGx + typing cells + genome-map browser (2026-07-11)

First PyPI release since 0.6.4 (0.6.5 was an internal version bump, never published). The **frozen
bacterial/viral/fungal AMR decoder surface (`amr_rules.py` + `calibrated_amr_rules.json`) is byte-unchanged
from 0.6.4** — this release is purely additive, so every existing R/S call is identical. 310 commits since
0.6.4; themed per-release, not per-PR.

**Major additions since 0.6.4:**

- **Typing-cell fleet** — new `dna-decode` subcommands: `plasmid` (Inc-replicon), `serotype` (E. coli O:H),
  `resfinder` / `pointfinder` / `disinfinder` (independent cross-tool AMR checks), `mlst` (PubMLST ST),
  `ktype` (Klebsiella K-antigen), `salmserovar` (Salmonella Kauffmann-White), `pneumoserotype` (S. pneumoniae
  capsular — INDEPENDENT vs phenotypic Quellung, serogroup 0.939). Deterministic blastn callers, offline-safe degrade.
- **Human pharmacogenomics (`dna-pgx`)** — CYP2C19 / CYP2C9 / VKORC1 + CYP2D6 (real short-read WGS, 5 PGP-UK
  humans) + DPYD / NUDT15 / UGT1A1 / CYP4F2 / ABCG2; unified `dna-pgx --all` one-command 14-gene decode with drug
  annotations; PGx trust-surface report card; independent functional-evidence + trio co-segregation QC.
- **Viral expansion** — HIV-1 PI + INSTI + CAI classes (5 classes / 4 genes) with mutant-specific deconfounded
  v0.1 catalogs (NRTI / PI / INSTI); SARS-CoV-2 Mpro cell (Stanford CoV-RDB). Validated against free, independent,
  isolate-level wet-lab fold-change.
- **Genome-map graphical browser** (`dna_decode/genome_map/browser.py` + `scripts/genome_map_browser.py`) —
  self-contained HTML feature-track render with the evidence-tier honesty wall carried into the visual; a 5th
  `virulence-determinant` overlay tier.
- **Evidence-Contract Registry + certification capstone** — one test-enforced contract per shipped cell
  (67 cells / 5 tracks); no aggregate verdict (anti-"trust-theater" guardrail). Agent-era discoverability
  (`AGENTS.md`, quickstart / validation docs, CI green).
- **ABO blood-group decoder** (O/A/B/AB, free-label validated 0.902 on openSNP); photic-sneeze + asparagus
  single-locus falsification cells (both honestly fail vs the null baseline).
- **Validation infrastructure** — provenance-disjoint + external-cohort re-validation arms, clonality/lineage
  disclosure (Mash greedy-representative clustering), the prospective-lock accrual harness, a reproducibility
  freeze + negative-results map, and a fresh-cohort re-validation (the decoder reproduces on unseen genomes
  across all 10 SCORED cells).
- **Negative results (characterized, not hidden)** — a protein LM (ESM2) does NOT beat the curated catalog on
  antagonistically-selected AMR phenotypes (ESM2 peaks at 650M; below chance on HIV NNRTI), and the
  DNA-LLM-via-functional-alphabet path is a soft-negative. The binding constraint remains labels, not compute.

The 2026-06-26 infrastructure closeout that opened this release window (Evidence-Contract Registry +
certification capstone + agent-discoverability + the non-neural DNA-LLM probe) is detailed below.

- **Evidence-Contract Registry** (`dna_decode/data/cell_registry{,_vocab}.py`, `tests/test_cell_registry.py`):
  one checked-in, test-enforced contract per shipped cell so a new decoder cannot ship invisibly and
  abstention speaks ONE controlled vocabulary (not a confidence scale). **67 cells / 5 tracks** {amr 25
  (projected verbatim from the frozen `shipped_decoder_surface` via `canonical_cell_key`), viral 29 (HIV-1
  + SARS-CoV-2 — the CLI-routable-but-surface-absent gap), pgx 3, typing 6, finder 4}; `cli_routable_manifest()`
  derived LIVE from the CLI catalogs (drift-proof); `build_validation_report_card.py` now reads its AMR grid
  from the registry. NO numeric confidence / NO aggregate score (anti-"trust-layer-theater" guardrails).
- **Certification capstone** (`scripts/build_certification_capstone.py` → `wiki/certification_capstone.{md,json}`):
  a thin read-only presentation over the registry + per-domain report cards + the freeze/negative-results
  boundaries. NO aggregate boolean verdict (a 6-tier surface reduced to one bool would certify the weakest
  cell as strongly as the strongest) — `no_aggregate_verdict=True` pinned by test.
- **Agent-era discoverability** (`AGENTS.md`, `.claude/skills/dna-decode-demo/SKILL.md`, `Makefile`,
  `SECURITY.md`, `CITATION.cff`, `docs/quickstart.md`, `docs/validation.md`, `examples/README.md`,
  `.github/workflows/tests.yml`, richer `pyproject` keywords/urls): a `dna-decode list`-authoritative agent
  surface so coding agents can install/run/verify the tool. Research-use, not-clinical guardrails written
  down explicitly. CI verified green (1760 passed).
- **Non-neural functional-alphabet probe** (`dna_decode/eval/functional_tokens.py`,
  `scripts/functional_alphabet_probe.py`): the cheap CPU gate before any "DNA-LLM" GPU spend — a drug-general
  functional-determinant alphabet vs base-level k-mers, scored on the de-confounded within-lineage metric.
  Result across two mechanism regimes: cipro functional within-lineage **1.000** (concentrated QRDR), tet
  **0.963** (distributed efflux/ribosomal). The curated determinant alphabet separates R/S within-lineage on
  BOTH — **no demonstrated headroom for a learned model**; the DNA-LLM-via-alphabet path is a soft-negative.
  Re-confirms the project thesis: the binding constraint is labels, not compute. Closeout:
  `wiki/functional_alphabet_probe_closeout_2026-06-26.md`.
- FROZEN bacterial/viral/fungal AMR surface (`amr_rules.py` + `calibrated_amr_rules.json`) byte-unchanged
  throughout. 0 regressions (full suite 1760 passed; the 10 errors are the pre-existing xgboost-`[ml]`-extra
  predict-e2e, unrelated).

## [0.6.4] — PGx trust-surface report card + CYP2C9 sentinel v0.1 (2026-06-26)

Consolidation: a standing trust surface for the human-PGx phase + closing CYP2C9's non-core residual.

- **PGx trust-surface report card** (`scripts/build_pgx_report_card.py` → `wiki/pgx_report_card.{md,json}`):
  read-only roll-up (exit 0 always, a report not a gate) of every shipped PGx cell × validation axis
  (GeT-RM concordance / PharmCAT fixtures / functional-evidence verdicts / trio Mendelian QC), per the AMR
  report-card pattern. NO aggregate headline; each cell's honest tier stands alone; a missing sidecar renders
  NOT_RUN (never a fabricated number). 3 cells: CYP2C19 (72/72), CYP2C9 (73/73), VKORC1.
- **CYP2C9 sentinel v0.1** — honesty-parity with CYP2C19: the non-core SNP alleles **\*5/\*8/\*9/\*11**
  (rs28371686/rs7900194/rs2256871/rs28371685, GRCh38 coords grounded via Ensembl REST) are now **withheld**
  (any-non-ref-ALT-at-site sentinel) instead of silently mis-called \*1. GeT-RM re-validation: **core 73/73
  held; 10 non-core now correctly WITHHELD; genuine silent mis-call 14→4** (the remaining \*6-indel / \*61 /
  undefined tail — documented residual). The wildcard-ALT sentinel mode added to the shared caller.
- 3 new tests (`tests/test_pgx_report_card.py` + CYP2C9-sentinel assertions); 100 pgx-suite pass. FROZEN
  bacterial/viral/fungal AMR surface byte-unchanged.

## [0.6.3] — PGx independent functional-evidence + trio co-segregation layer (2026-06-25)

From `/hypothesise` → the two units that attack the PGx cells' one circular link (the per-allele FUNCTION
assignment is CPIC's own) + add a free internal QC. No new CLI surface (validation/evidence layer).

- **Unit A — independent functional-evidence cross-check** (`dna_decode/pgx/functional_evidence.py` +
  `scripts/pgx_functional_evidence.py` → `wiki/pgx_functional_evidence_2026-06-25.{md,json}`): per allele,
  a NON-CPIC signal + an AGREE/DISAGREE/FLAG/NO_SIGNAL verdict vs CPIC's function. Missense → Ensembl VEP
  predictors (live-fetched at curation: SIFT/PolyPhen); stop/splice → consequence class; regulatory →
  documented cis-regulatory expression effect (Sim 2006 / Rieder 2005). **6 alleles: AGREE 4 / DISAGREE 1 /
  FLAG 1.** The informative findings: **CYP2C9 *3 (I359L) DISAGREE** — predictors call it benign but CPIC =
  no-function (faithful-to-CPIC rests on clinical evidence the predictors miss); **CYP2C19 *2 FLAG** — VEP
  surface consequence is synonymous, the no-function mechanism is a documented cryptic splice. Honest tier:
  orthogonal cross-check, NOT ground truth; GTEx-eQTL confirmation deferred (didn't resolve via the v2 API).
- **Unit B — trio Mendelian co-segregation QC** (`scripts/pgx_trio_concordance.py` →
  `wiki/pgx_trio_mendelian_2026-06-25.{md,json}`): the 1000G 602 trios → **CYP2C19 602/602 + CYP2C9 602/602
  (100%) Mendelian-consistent, 0 violations** — an independent CALLING check (inheritance-physics axis,
  distinct from GeT-RM). One-pass VCF read (the 3202-column wide-line re-read footgun → fixed: 9-min stall
  → 0.9s).
- 13 new tests (`tests/test_pgx_functional_evidence.py` + `tests/test_pgx_trio.py`); 98 pgx-suite pass.
  FROZEN bacterial/viral/fungal AMR surface byte-unchanged.

## [0.6.2] — the warfarin pair: CYP2C9 (activity-score) + VKORC1 (2026-06-25)

Expands the human-PGx phase with the next two genes, reusing the CYP2C19 harness (the data-source research's
rec #1). The caller is now **gene-parameterized** (backward-compatible — CYP2C19 byte-behaviour unchanged,
72/72 GeT-RM regression held).

- **CYP2C9** (`dna_decode/pgx/cyp2c9_catalog.py`): core SNP-defined *2 (rs1799853, chr10:94942290) + *3
  (rs1057910, chr10:94981296) + *1; CPIC **ACTIVITY-SCORE** phenotype (*1=1.0/*2=0.5/*3=0.0 → AS 2=NM,
  1–1.5=IM, 0–0.5=PM). **Validated vs GeT-RM consensus on real 1000G: core diplotype 73/73 (100%)**
  (`scripts/pgx_getrm_concordance.py --gene cyp2c9` → `wiki/pgx_getrm_concordance_cyp2c9_2026-06-25.{md,json}`),
  caller independent of the consensus tools. 14/87 (16.1%) non-core residual (*5/*6/*8/*9/*11/*61 — no
  sentinel in v0; sentinel layer = v0.1, mirroring the CYP2C19 arc).
- **VKORC1** (`dna_decode/pgx/vkorc1.py`): single-SNP rs9923231 (c.-1639G>A) → warfarin sensitivity. Encodes
  the **minus-strand subtlety** (genomic chr16:31096368 C>T == cDNA G>A; genomic-T = the sensitive "A"
  allele) → G/G normal / G/A intermediate / A/A high-sensitivity (low dose). Absent record → assumed-ref,
  flagged.
- Wired into `dna-pgx --gene {cyp2c19,cyp2c9,vkorc1}` + the `dna-decode pgx` dispatch + `dna-decode list`.
  Coordinates grounded at dbSNP. 17 tests (`tests/test_pgx_cyp2c9.py`) + a CYP2C9 GeT-RM concordance test.
  FROZEN bacterial/viral/fungal AMR surface byte-unchanged.

## [0.6.1] — CYP2C19 v0.1 hardening: non-core sentinel withhold + honesty fields (2026-06-25)

Closes the safety gaps a review surfaced on the v0.6.0 cell (the *4b→*17 silent alias was a real
clinical-mis-call risk on real genomes — quantified at 0.16% *4-family / 1.37% *35 in the 1000G run):

- **Sentinel non-core layer** (`dna_decode/pgx/cyp2c19_catalog.py::SENTINELS`): rs28399504 (*4) +
  rs12769205 (*35). When a sentinel proves a non-core allele the single-SNP core proxy cannot resolve,
  the phenotype is **WITHHELD**, not mis-called. *35 fires only on an rs12769205 copy in EXCESS of the
  *2 (rs4244285) copies (so a plain *1/*2 with rs12769205 is NOT falsely withheld; the NA19122-style
  *2/*35 excess-copy case IS caught).
- **`phenotype_status` split from parse `status`** (`ok` / `phenotype_withheld` / `phase_ambiguous`);
  phenotype is `None` when withheld; `core_proxy_diplotype` always exposed. **CLI exits nonzero (3) when
  the phenotype is withheld** so automation can't consume a withheld call as valid.
- **Phase ambiguity surfaced:** ≥2 unphased het core sites whose two phase resolutions give different
  phenotypes → kept (standard trans call) but `phenotype_confidence=low` + `alternate_diplotype/phenotype`.
- **Provenance honesty fix:** the per-record `calling_is_independent_baseline=True` overclaim is replaced by
  `calling_independently_validatable` + `independent_validation_status` (`pending: faithful-to-PharmCAT
  6/6 done; GeT-RM not yet run`) + `is_core_marker_proxy=True` (NOT a full PharmVar star-allele caller).
- **`rs3758581` coordinate corrected** to chr10:**94842866** (GRCh38, verified at dbSNP; was 94852738).
- **Raises on a missing `--sample`** column (was a silent fall-back to the first sample).
- Re-validated: PharmCAT fixtures **core 6/6 hold** + the 2 non-core cases (`s1s35`, `s1s4b`) now **withheld**
  (2/2) instead of mis-called. Tests: `tests/test_pgx_cyp2c19.py` (29) + `tests/test_pgx_validate.py` (16).
  FROZEN bacterial/viral/fungal AMR surface byte-unchanged.
- **THE independent number landed — GeT-RM consensus concordance on real 1000G genomes**
  (`scripts/pgx_getrm_concordance.py` + `wiki/pgx_getrm_concordance_2026-06-25.{md,json}`): scored the caller
  vs the **GeT-RM NGS consensus** (Astrolabe+Stargazer+Aldy; Gaedigk 2022, via the ursaPGx benchmark table,
  vendored under `tests/data/pgx_getrm/`) on the **87** samples overlapping the 1000G 30× panel — genotypes
  from the public VCF (Docker bcftools), caller independent of the 3 consensus tools. **Core diplotype
  concordance 72/72 (100%)**; +7 `*38`==`*1` phenotype-equivalent (79/87 phenotype-correct); 2 non-core
  correctly **withheld** (`*4`/`*35`, incl. the real NA19122 `*2/*35`); **6/87 (6.9%) genuine non-core silent
  residual** (`*8`/`*13`/`*15`/`*39` — beyond the v0 SNP set + 2 sentinels, honestly disclosed). This is the
  strongest star-allele-CALLING validation tier available (vs the field's accepted consensus truth set). The
  per-record `independent_validation_status` is upgraded from "pending" to this achieved number. 4 tests
  (`tests/test_pgx_getrm.py`).

## [0.6.0] — the first HUMAN cell: CYP2C19 pharmacogenomics (2026-06-25)

- **NEW `dna-pgx`** (`dna_decode/pgx/`) — the first **human** decoder cell + the honest catalog-tractable form
  of the "higher organism" jump (the complex-trait/embedding path stays a closed 0-for-4 negative). A phased
  VCF (GRCh38) → CYP2C19 defining-SNP genotypes → **star-allele → diplotype → CPIC metabolizer phenotype**
  (PM/IM/NM/RM/UM). Pure-stdlib VCF parse (no pysam/Docker); handles phased/unphased, multiallelic, no-call,
  and absent-record (assumed-reference, **explicitly flagged**, never silent ref-by-absence).
- **Curated catalog** `dna_decode/pgx/cyp2c19_catalog.py` — core SNP-defined alleles **\*2 (rs4244285,
  chr10:94781859), \*3 (rs4986893, chr10:94780653), \*17 (rs12248560, chr10:94761900)** + \*1; GRCh38
  coordinates grounded vs PharmVar/dbSNP + Botton 2021 + Gaedigk 2022. CPIC standardized function +
  diplotype→phenotype table (Caudle 2020), incl. \*2/\*17 = provisional IM.
- **Honesty tier (load-bearing, two distinct claims):** star-allele **CALLING is independently validatable**
  vs the free GeT-RM consensus panel (`calling_is_independent_baseline=True`); the metabolizer **PHENOTYPE is
  FAITHFUL-TO-CPIC** (assigned, not measured; reference tool = PharmCAT;
  `phenotype_is_independent_baseline=False`). v0 covers the core SNP set; a non-core star allele is mis-called
  \*1 — a flagged blind spot. **NOT a clinical tool.**
- Wired into the `dna-decode` dispatcher (`dna-decode pgx`) + `dna-decode list`. 23 tests
  (`tests/test_pgx_cyp2c19.py`). FROZEN bacterial/viral/fungal AMR surface byte-unchanged.
- **VALIDATED** against the reference tool's own real VCF fixtures (`scripts/pgx_cyp2c19_validate.py` +
  `wiki/pgx_cyp2c19_report_card.{md,json}`): **core diplotype 6/6 + phenotype 6/6** on PharmCAT's CYP2C19
  test VCFs (`*1/*1, *1/*2, *1/*17, *2/*2, *2/*3` + a `*17`-site-missing no-call case). Honest tier =
  **FAITHFUL-TO-PHARMCAT** (in-distribution; the reference tool's expectations) — NOT yet the GeT-RM
  independent number. Two blind spots surfaced honestly: `*35` (rs12769205-defined, non-core)→ mis-called
  `*1/*1`; `*4b`→ aliases to `*1/*17` (shares the *17 SNP rs12248560 — clinically meaningful). 14 harness
  tests (`tests/test_pgx_validate.py`); fixtures vendored under `tests/data/pgx_cyp2c19/` (PharmCAT, MPL-2.0).
- **REAL-1000G run (`scripts/pgx_1000g_population.py` + `wiki/pgx_1000g_population_2026-06-25.{md,json}`):**
  ran the caller on the REAL 1000 Genomes 30× panel (**n=3202**), region fetched via Docker bcftools
  remote-querying the public VCF (the "no-htslib-on-Windows" wall dissolved — Docker provides it). Result:
  biologically-sane population distribution (NM 38.3% / IM 32.4% / RM 19.5% / PM 6.7% / UM 3.2%); blind-spot
  exposure quantified on real data (*35→*1 1.37%, *4-family 0.16%); grounded GeT-RM check NA19122 (consensus
  *2/*35 → v0 *1/*2, *35 haplotype confirmed invisible to v0). The full GeT-RM consensus concordance % is
  now a **data-access** step (labels in paper supplements), NOT a tooling wall; the harness consumes it via
  `--source getrm --expected-tsv`. Scoping: `plans/EP_PGx_CYP2C19_Cell_Scoping_2026-06-25.md`.

## [0.5.3] — salmserovar bugfix + pneumococcus AMR engines (2026-06-25)

- **FIX `dna-salmserovar` (was wrong on real genomes in 0.5.2):** `_best_per_axis` selected the H antigen by
  coverage only, but flagellin (fliC/fljB) alleles cross-hybridize at full coverage → it picked the WRONG
  antigen (S. Typhimurium LT2 gave 4:r:1,5,7 instead of 4:i:1,2). Now **identity-primary** → correct
  (LT2 → Typhimurium, all 100%). Regression test added.
- **NEW (library) `dna_decode/organism_rules/pneumo_betalactam.py`** — S. pneumoniae β-lactam PBP-type→MIC→R/S
  engine (CDC `Ref_PBPtype_MIC` lookup + context-aware breakpoints). Validated vs measured AST:
  penicillin@meningitis 0.974. Plus `organism_rules/pneumo_amr.py` (gene-presence macrolide/tet, 0.961/0.932,
  fully-independent via AMRFinder swap) + `data/pneumo_breakpoints.py`. Non-frozen overlays; FROZEN E. coli
  AMR surface byte-unchanged. (Engines are library modules; their DBs are gitignored, built via `scripts/`.)

## [0.5.2] — two new typing decoders (2026-06-25)

- **NEW `dna-salmserovar`** — Salmonella enterica serovar via the Kauffmann-White antigenic formula
  (O + H1=fliC + H2=fljB; SeqSero2-style antigen DB). Deterministic, offline-safe, faithful-to-tool.
- **NEW `dna-pneumo-serotype`** — S. pneumoniae capsular serotype via the cps-locus reference scheme
  (PneumoCaT/SeroBA-style). **INDEPENDENTLY validated vs phenotypic Quellung** (GPS Poland cohort, n=230):
  serogroup concordance 0.939 / exact 0.661 — the first independent measured-label validation for a non-AMR
  typing trait. See `wiki/pneumo_serotype_report_card.md`.
- Both wired into the `dna-decode` dispatcher + `dna-decode list`. The published 0.5.1 wheel predated them.
- Non-frozen pneumococcus AMR groundwork (library only, no new console script): `organism_rules/pneumo_amr.py`
  (gene-presence macrolide/tet rule; validated vs measured AST 0.961/0.932) + `data/pneumo_breakpoints.py`
  (context-keyed β-lactam breakpoints). FROZEN E. coli AMR surface byte-unchanged.

## [Unreleased] — Anchor-4: standing decoder-suite validation report card (2026-06-10)

- **NEW `dna_decode/eval/cohort_manifest.py`** — data-driven accession-manifest registry. `build_manifest()`
  scans EVERY `data/raw/*/selected.tsv` + EVERY `data/processed/*.parquet`; `prior_accessions(exclude_cohort
  =name)` excludes prior accessions by **EXACT-self cohort identity (not substring)**, and `Manifest.incomplete
  =True` on any load failure. REPLACES the hardcoded `_FLAGSHIP_PARQUET_COHORTS` list (3 cohorts) in
  `scripts/provenance_disjoint_validate.py` — leakage exclusion now covers all 8 parquet cohorts (744
  accessions vs ~175 before).
- **`scripts/provenance_disjoint_validate.py` now FAILS CLOSED on an incomplete manifest** (`INCOMPLETE_MANIFEST`,
  exit 2) unless `--allow-incomplete-manifest` is passed (which stamps degraded independence into the artifact).
  Artifact carries `manifest_complete` / `manifest_degraded`.
- **`scripts/ncbi_pd_provenance_census.py` now SELF-PERSISTS its powering verdict** to
  `wiki/provdisjoint_census_results.json` (group→organism normalizer; idempotent upsert per `(organism, drug)`;
  REFUSES to persist error/row-capped rows so a degraded run can't overwrite a good powering verdict).
  Previously stdout-only.
- **NEW `dna_decode/data/shipped_decoder_surface.py`** — the authoritative DEPLOYED-CLAIM surface registry
  (organism, drug, engine, organism_scope, phenotype_source_status, census_group).
- **`scripts/build_validation_report_card.py`** — rows now = shipped surface ∪ observed cells (a new decoder
  can't ship invisibly); added a 7th cell-state `LABEL_CONFOUNDED` (oxacillin×S.aureus, unreliable mecA
  surrogate); `NO_FREE_PHENOTYPE_SOURCE` is now surface-driven. Honest per-cell tier + no aggregate headline
  preserved. Writes `wiki/decoder_validation_report_card.{md,json}`. Current card: 25 cells (6 SCORED /
  4 NOT_CENSUSED / 1 UNDERPOWERED / 2 ABSTAINS_BY_DESIGN / 1 LABEL_CONFOUNDED / 11 NO_FREE_PHENOTYPE_SOURCE).

## [Unreleased] — intron-aware multi-HSP codon mapping (engine)

- **`observed_substitutions` (the shared target-site codon-mapper) is now INTRON-AWARE.** It stitches the
  query(CDS-reference)-position → subject-nucleotide map across ALL HSPs on the gene's best contig (not just
  the single best HSP). Because codon numbering is by *query* position (contiguous CDS), a codon that spans
  an exon-exon boundary — its 3 nts in two different HSPs (exons separated by an intron in the genome) — is
  still translated correctly. This generically improves **every** genome-mode caller (fungal ERG11, K13)
  for multi-exon / split-across-contigs genes, and **unblocks intron-containing targets** (pfcrt has 13
  exons; GenBank deposits are ~2471 bp genomic). Intronless genes are the single-HSP special case →
  identical prior behavior (guarded by the existing fungal/K13 tests; 967 passed, 0 regressions). Validated
  on the real (non-repetitive) 3D7 K13 CDS artificially split into exons: exon1 + deep-exon2 mutations both
  detected across the intron; a mid-codon boundary assembles to WT with no spurious call. 2 tests
  (`tests/test_intron_aware_mapping.py`). Known limit: a periodic CDS self-aligns at its period (use a real
  non-repetitive reference — real CDSs are).
- **pfcrt genome mode FLIPPED ON** (same run) — committed the 3D7 pfcrt CDS reference
  (`data/antimalarial_ref/Pf3D7_pfcrt_cds.fna`, NCBI RefSeq XM_001348968, 424aa, WT Lys@76) so
  `dna-amr --drug chloroquine --genome-fasta X.fna` works (`--pfcrt-ref` to override). **Validated on REAL
  13-exon genomic pfcrt alleles** (the 2471 bp GenBank field isolates): the intron-aware mapper recovered
  **K76T across the introns** + the full canonical CQ-R haplotype (A220S/Q271E/I356T/R371I = CVIET-type) on
  all 6 tested; WT 3D7 → S. Genome-mode ref is picked by target gene (K13 → `--k13-ref`, pfcrt →
  `--pfcrt-ref`); the intron guard is replaced by a ref-existence check. Real genomic fixture committed
  (`Pf_pfcrt_MN419894_K76T.fna`). This is the first REAL multi-exon end-to-end validation of the engine.

## [Unreleased] — antimalarial vertical: P. falciparum K13 (the 3rd kingdom, protozoan)

- **`dna_decode/data/antimalarial_amr.py`** + **`scripts/pf_kelch13_caller.py`** — extends the proven
  deterministic target-site method (bacterial AMRFinder → fungal ERG11) to *Plasmodium falciparum*
  artemisinin partial resistance via the WHO-validated **Pfkelch13 (K13)** propeller markers (C580Y, R561H,
  R539T, I543T, A675V, R622I, …). Hand-curated catalog (no AMRFinder-equivalent for Plasmodium); the caller
  REUSES the fungal caller's gene-generic `observed_substitutions` (BLAST K13-CDS-vs-genome → gap-aware
  codon-map → catalog), so the only new surface is the catalog + a thin wrapper. Artemisinin partial
  resistance is a clearance phenotype, not an MIC — the validated K13 marker IS the genotypic call; an S
  call surfaces non-K13 / partner-drug blind spots. Real 3D7 K13 reference committed
  (`data/antimalarial_ref/Pf3D7_K13_cds.fna`, NCBI XM_001350122.1, 726aa, WT Cys@580); G0-completion test
  validates C580Y numbering on the **real** reference. Offline-safe (absent BLAST+ → INDETERMINATE).
  6 tests. **3rd kingdom decoded** (bacteria → fungi → protozoa).
- **Wired into the unified `dna-amr` CLI** (`--drug artemisinin|artesunate|dihydroartemisinin`) — routes to
  the K13 engine (`--genome-fasta` real-BLAST, or `--observed K13:C580Y` wheel-only), mirroring the fungal
  productization; emits the same `amr-mechanism-call-v1` record; `--organism` default relabels to
  `Plasmodium_falciparum`. Shared `_target_site_record` + `_emit_target_site` now back both the fungal and
  antimalarial branches (extracted, not duplicated). 4 CLI tests. So `dna-amr` now spans **3 kingdoms**.
- **+ chloroquine (pfcrt K76T)** — extends the antimalarial vertical to the iconic chloroquine-resistance
  marker (`dna-amr --drug chloroquine --observed pfcrt:K76T` → R). `gene_for_drug` routes drug→target
  gene; K76T → CQ-R is unambiguous (pfmdr1 partner-drug markers deliberately omitted — their direction
  flips between amodiaquine and lumefantrine). Shipped first as `--observed`-only; **genome mode was then
  flipped on** once the intron-aware mapper + committed pfcrt CDS reference landed (see the intron-aware
  entry above) — `dna-amr --drug chloroquine --genome-fasta X.fna` now works on real 13-exon genomic pfcrt.
  5 tests.

## [Unreleased] — self-calibrating AMR rule (`calibrate_organism`)

- **`dna_decode/eval/calibrate_organism.py`** — auto-selects the per-organism AMR rule config from a
  ≥~15R/15S labeled cohort: chooses the determinant COUNTER (`qrdr_point` vs broad drug-class) and the
  count THRESHOLD by leave-one-out balanced accuracy, and auto-excludes INTRINSIC gene families (≥90% of
  both R and S, grouped at gene-family granularity so polymorphic intrinsics like blaOXA-51-family are
  caught). Returns a `CalibratedRule` (`.predict()` applies it); ABSTAINS with verdict `EXPRESSION_FLOOR`
  when no presence config clears the 0.70 LOO floor (expression-driven R that gene-presence cannot decode).
  Motivated by the wider-AMR boundary taxonomy (CONTENT/TUNING/EXPRESSION) — the counter, not just the
  threshold, is organism-specific (the Klebsiella-vs-Salmonella cipro contrast). Validated on cached cohorts
  (`wiki/calibrate_organism_validation_2026-06-08.md`): Campylobacter→1, Klebsiella→2 (+oqxAB excluded),
  Salmonella→broad@1 (deployed 0.567→1.0) all LOO 1.0; Acinetobacter + Pseudomonas meropenem → abstain.
  16 unit tests.
- **Wired into `call_resistance(..., organism=...)`** (opt-in) via a committed registry
  `dna_decode/data/calibrated_amr_rules.json` (built by `scripts/build_calibrated_registry.py`). When an
  organism is passed AND has a registry entry: a CALIBRATED entry applies its counter/threshold/intrinsic
  exclusions; an EXPRESSION_FLOOR entry returns **`prediction: "ABSTAIN"`** (refuses to predict an
  expression-driven organism×drug rather than over-call). `organism=None` (or unknown organism, or an
  explicit `resistance_threshold`) keeps the unchanged `DRUG_RULE` default — backward-compatible. Registry
  is IN-SAMPLE (N≈30) and opt-in by design; abstain verdicts are conservative. 9 wiring tests.
- **Design-review hardening (2026-06-09):** (a) `INSUFFICIENT_EVIDENCE` verdict + `MIN_CLASS_COUNT` guard —
  a one-class/under-powered cohort no longer yields a bogus `EXPRESSION_FLOOR` (fixed a degenerate
  Pseudomonas registry entry); (b) `loo_balanced_accuracy` now truly balanced (was plain accuracy), `None`
  when a class is absent; (c) deployed config is the deterministic full-cohort `_select_best_config` pick
  (removed the modal/tie-break ambiguity), LOO separately estimates the selection procedure; (d)
  `build_calibrated_registry` resolves runs via the validator `reuse_glob` (Pseudomonas under-load fix —
  all 5 entries now on valid 15R/15S); (e) promotion gate adds a **specificity floor** + min-10/class and
  treats config-match as a **flag, not a gate** (non-inferior OOS perf suffices) — all 3 cipro configs
  `promotion_eligible=True`. M2 (AMRFinder `Method`-column propagation) documented + deferred. 947 tests.

## [Unreleased] — cross-decoder analyses (concordance + profile + co-localization)

Three ANALYSES that compose the shipped decoders (no new DB) — variety roadmap Waves 1-2.

- **`dna-coloc`** (`dna-decode coloc`, Wave 2) — links each acquired resistance gene to plasmid replicon(s)
  on the SAME assembly contig → "is *this* AMR gene plasmid-borne?". Enabled by a new opt-in engine
  positions-mode (`call_alleles(..., with_positions=True)` returns each hit's subject contig+coords;
  default-off, every existing caller unchanged). Same-contig is suggestive, not proof (caveat shipped).
  Pure core + real-BLAST e2e (blaNDM-1 on plasmid-contig → plasmid-borne; sul1 on chrom-contig → not).

- **`dna-concordance`** (`dna-decode concordance`) — compares the two independent acquired-gene callers,
  AMRFinder (`dna-amr` main.tsv) vs ResFinder (`dna-resfinder` blastn), at the gene-family level (allele
  variant stripped; `sul1`≠`sul2`, `blaNDM-1`≈`blaNDM-19`) + Jaccard agreement. The cross-check `resfinder`
  was built to enable.
- **`dna-profile`** (`dna-decode profile`) — runs every assembly-FASTA decoder (pathotype + serotype +
  plasmid + resfinder) on one genome → a single unified report; each section degrades independently.
- Kept out of the `TRAITS` decoder registry (new `ANALYSES` dict; disjoint namespaces). 15 new tests.

## [Unreleased] — MLST sequence-typing decoder (the blocked one, unblocked via PubMLST)

- **`dna-mlst`** (`dna-decode mlst`) — 8th decoder. 7-gene MLST: exact per-locus allele (blastn 100/100 on
  the shared engine) → profile → Sequence Type via the PubMLST profiles table. v0: E. coli Achtman
  (adk/fumC/gyrB/icd/mdh/purA/recA, 16,242 STs). The earlier blocker was DB-discovery (CGE `mlst_db` raw
  paths 404); resolved by using **PubMLST's REST API** (`pubmlst_ecoli_achtman_seqdef` scheme 4).
  `dna-mlst --fetch-db` installs the scheme (DB on demand, gitignored). Novel/incomplete profiles report
  "ST not called", never guessed. **Validated end-to-end: K-12 MG1655 → ST10** (real DB + real genome) +
  synthetic real-BLAST e2e + pure-core tests. New shared `mlst/core.py` (profiles parse + ST lookup). 5 tests.

## [Unreleased] — DisinFinder biocide-resistance decoder (roadmap W4) + profile completion

- **`dna-disinfinder`** (`dna-decode disinfinder`) — 7th decoder. Acquired biocide/disinfectant resistance
  genes (quaternary-ammonium qac* + formaldehyde formA) via the DisinFinder DB on the shared engine (reuses
  resfinder's CGE gene parser). Hospital infection-control relevant; qac genes often share plasmids with AMR
  → pair with `dna-coloc`. Offline-safe; DB on demand. 3 tests.
- **`dna-profile` now also runs `pointfinder`** — the run-all covers all 5 assembly-FASTA decoders
  (pathotype/serotype/plasmid/resfinder/pointfinder).
- MLST (roadmap remainder) stays deferred: DB raw-paths 404 + it needs exact-allele/profile→ST semantics
  (a distinct batch, not the presence/codon pattern).

## [Unreleased] — PointFinder chromosomal point-mutation decoder (roadmap W3)

- **`dna-pointfinder`** (`dna-decode pointfinder`) — 6th decoder. Chromosomal AMR point mutations via the
  PointFinder DB: blastn each reference gene CDS vs the assembly, map the subject amino acid at each
  catalogued codon (new shared `typing/codon_map.py` — gap-aware codon→subject-AA, the proven fungal-ERG11
  pattern, now in-package), call a mutation when the subject AA matches a `Res_codon` in
  `resistens-overview.txt`. v0 scope: E. coli FQ QRDR (gyrA/parC/gyrB/parE). An INDEPENDENT point-mutation
  caller (`caller_is_independent_baseline: true`) complementing `amr` (AMRFinder POINT) + `resfinder`
  (acquired only). Epistasis (`Required_mut`) recorded, not enforced. Offline-safe; DB on demand.
  Validated on synthetic (S83L) + the real committed E. coli DB (gyrA codon83=S/87=D). 5 tests.

## [Unreleased] — typing-decoder family (plasmid + serotype + resfinder on one shared engine)

Three new deterministic curated-DB decoders — the tool grows from 2 traits to 5, all on one engine.

- **Shared engine** `dna_decode/typing/blast_caller.py` (`call_alleles`) — the generic best-HSP-per-allele
  blastn core (reuses pathotype/vf_runner's resolvers). The CGE curated-DB pattern (pathotype + plasmid)
  is now config-per-decoder, not a from-scratch build. Plasmid refactored onto it (DRY).
- **`dna-serotype`** (`dna-decode serotype`) — E. coli O:H serotyping via SerotypeFinder allele DB
  (best O-antigen + best H-antigen → `O25:H4`, partial → `O104:H?`). A genuinely new trait.
- **`dna-resfinder`** (`dna-decode resfinder`) — acquired-AMR-gene detection via ResFinder allele DB,
  per-class. Deliberately an **independent** caller vs the AMRFinder-based `dna-amr`
  (`caller_is_independent_baseline: true`) — the cross-tool concordance check the AMR decoder lacked.
- All offline-safe (status `unavailable`, exit 3); DBs downloaded on demand (not committed). ~16 new tests.

### plasmid replicon-typing decoder (earlier in this Unreleased cycle)

New deterministic trait decoder `dna-plasmid` (`dna-decode plasmid`) — the tool grows beyond AMR.

- **New capability:** plasmid incompatibility (Inc) replicon typing from a genome assembly via the curated
  PlasmidFinder allele DB + real blastn (identity 95 / coverage 60, PlasmidFinder defaults). Reports the Inc
  replicons present (IncF/IncH/IncI/IncX/IncN/…) — composing with `dna-amr`: AMR says *what* resistance,
  plasmid typing says whether it likely rides a known mobile element.
- Sibling architecture to `dna-pathotype` (curated-DB blastn caller; reuses `pathotype/vf_runner`'s blastn
  resolvers — DRY). Offline-safe: no blastn / no DB → `status: "unavailable"` (exit 3), never a crash.
  `caller_is_independent_baseline: false` (faithful to PlasmidFinder's own method, not an independent check).
- DB downloaded on demand (not committed), like the VirulenceFinder DB. 7 tests
  (`tests/test_plasmid_decoder.py`); cli-dispatch registry contract updated to the 3-decoder set.

## [0.5.0] — 2026-06-08 — Fungal AMR decoder (the kingdom jump)

`dna-amr` now decodes **fungal** azole/echinocandin resistance, not just bacterial — the determinant-scan
method validated across the bacteria→fungi kingdom boundary.

- **New capability:** `dna-amr --drug fluconazole|voriconazole|caspofungin|micafungin` routes to a
  BLAST-ERG11/FKS1 target-site engine (vs the AMRFinder engine for bacterial drugs — there is no
  AMRFinder-for-fungi). Two source modes: `--genome-fasta` (BLAST the committed C. auris ERG11 reference)
  and `--observed GENE:SUB[,...]` (pure, wheel-only, no BLAST). Emits the same `amr-mechanism-call-v1`
  record as the bacterial path (uniform tool surface); S calls surface the efflux/aneuploidy blind spots.
- **Validation (Gate G1, `wiki/fungal_ep7_g1_closeout_2026-06-08.md`):** on a de-confounded C. auris
  WGS+MIC cohort (S. Africa bloodstream, PRJNA737309 + AraPheno-style Table S1 MICs), the deterministic
  caller found the catalogued ERG11 mutation in **100% of fluconazole-MIC-R isolates across two clades**
  (clade I Y132F, clade III F126L/VF125AL) — sensitivity 1.0. Specificity is label-limited (reduced-
  susceptibility F126L carriers fall below the CDC tentative breakpoint), the documented "suspect the
  label" pattern; the genotype is the trustworthy output.
- **Infra shipped:** `dna_decode/data/fungal_amr.py` (hand-curated catalog + CDC tentative breakpoints),
  `scripts/fungal_erg11_caller.py` (BLAST→codon-map→catalog), `scripts/build_fungal_cohort.py` (cohort
  validation + within-clade de-confound + LABEL_LIMITED_FAILURE verdict), `scripts/assemble_sra_cohort.py`
  (targeted ERG11 read-mapping, ~4 min/isolate vs ~45 min full assembly). Committed real C. auris reference
  + 3 public allele fixtures (`data/fungal_ref/`).
- **Eukaryotic Path B (Arabidopsis flowering-time embedding test, Gate G2)** pre-staged + brainstorm-revised
  + CPU-only dry-manifest gate coded (`scripts/g2_dry_manifest.py`); GPU run deferred to the workhorse.
- ~43 new tests (fungal catalog/caller/cohort/CLI + dry-manifest). Bacterial path unchanged.

## [0.4.0] — 2026-06-07 — Multi-Organism AMR Decoder (capstone)

Milestone release consolidating the AMR arc. No new code — a capstone over v0.3.x.

`dna-amr` is a deterministic, interpretable AMR R/S decoder validated across **6 drugs × 4 organisms ×
4 mechanism classes, spanning the gram divide** (E. coli, K. pneumoniae, P. aeruginosa, S. aureus),
deployed as `dna-amr` / `dna-decode`. Every per-drug rule beats naive AMRFinder on independent data.

- **One engineering principle** held across every organism/mechanism: count the drug's SPECIFIC
  resistance determinants (target point-mutations / drug-specific Subclass / acquired gene-family), not
  the broad drug-class bag — intrinsic chromosomal genes (efflux) are the cross-organism gotcha.
- **Honest limits, named in every output:** `undetectable_mechanisms` (efflux/porin/regulatory expression
  phenotypes) + label-quality caveats (oxacillin → use cefoxitin). The recurring binding constraint is the
  de-confounded, reliably-labeled substrate — not the method.
- Capstone: `wiki/amr_multiorganism_capstone_2026-06-07.md`. 108 tests green.

**This is the milestone.** Further organism/drug breadth is diminishing-returns (re-confirms the same two
findings). The genuinely-different next leaps (cross-lab validation, a non-AMR sampling-independent
substrate, multimodal/eukaryotic) require resources beyond autonomous code work.

## [0.3.7] — 2026-06-07

1st Gram-positive: S. aureus oxacillin (MRSA/mecA) — genotype transfers; honest label finding.

### Added
- **oxacillin** (6th drug, 1st Gram-positive): mecA-based MRSA rule (threshold 1 + METHICILLIN-subclass,
  excludes blaZ penicillinase). Added to mic_tiers (breakpoints, classes, mec loci, primary mechanism) +
  DRUG_RULE. `supported_drugs()` now 6. +2 tests (104 → 106 → 108 green).
- **S. aureus oxacillin validation (4th organism, 1st Gram-positive):** N=30.
  `wiki/staphylococcus_aureus_oxacillin_validate_2026-06-07.md`.

### Finding (the honest result)
- **mecA genotype detection TRANSFERS to Gram-positive: sens 1.000** (all 15 R strains carry mecA). The
  acquired-gene + Subclass-refinement approach works on a Gram-positive, as on the gram-negatives.
- **spec 0.333 is oxacillin-LABEL noise, NOT a rule defect:** 10/15 "oxacillin-susceptible"-labeled strains
  carry full-length mecA — far above genuine OS-MRSA (<5%). Oxacillin direct AST is the documented unreliable
  comparator for mecA; CLSI/EUCAST recommend **cefoxitin** as the surrogate. The proper-label re-test is
  **substrate-blocked** (cefoxitin = only 3R on this NCBI dataset).
- **Terminal:** Gram-positive mecA detection generalizes; phenotype-label validation is the limit — the
  project's recurring "substrate/label is the binding constraint" lesson, now confirmed on a Gram-positive.

## [0.3.6] — 2026-06-07

3rd organism (Pseudomonas) + cross-organism shipped in the CLI.

### Added
- **`dna-amr --organism <O>`** (genome mode) — passes through to AMRFinder `-O` (organism-specific QRDR
  point-mutation detection); recorded in `provenance.amrfinder_organism`. Default Escherichia. Closes the
  gap where cross-organism support lived only in validation scripts, not the shipped CLI. +2 CLI tests.
- **Pseudomonas aeruginosa cipro VALIDATED** (3rd organism): N=30 acc 0.867 / sens 0.80 / spec 0.933
  (beats naive AMRFinder 0.767). The QRDR-POINT rule transfers UNCHANGED to a *less-similar* gram-negative
  (MexAB-OprM efflux, intrinsic AmpC — no oqxAB). 3 FN = efflux-mediated cipro-R (expected blind spot).
  `wiki/pseudomonas_aeruginosa_ciprofloxacin_validate_2026-06-07.md`.
- **`scripts/organism_drug_validate.py`** — generalized any-NCBI-organism × any-drug validator
  (auto-discovers latest PDG metadata, reuses cached runs). Every future organism is now a one-command run.

### Result
dna-amr validated across **3 organisms** (E. coli, K. pneumoniae, P. aeruginosa). The "count the drug's
specific determinants, not the broad class bag" principle holds across all three — strong evidence it is
organism-general, not E. coli-specific.

## [0.3.5] — 2026-06-07

Klebsiella full drug matrix complete — dna-amr validated 5 drugs × 2 organisms.

### Added
- **Klebsiella cef + gent + tet validated** (rules applied unchanged from E. coli):
  - ceftriaxone: acc 0.800 / sens 1.0 / spec 0.6 ✅
  - gentamicin: acc 0.867 / sens 0.867 / spec 0.867 ✅
  - tetracycline: acc 0.800 / spec 1.0 / **sens 0.600** ⚠️ PARTIAL (efflux blind spot — see below)
  - `scripts/klebsiella_drug_validate.py` (drug-agnostic; reuses cached Klebsiella runs across cohorts).
  - Consolidated: `wiki/klebsiella_drug_matrix_2026-06-07.md`.
- **`gene_prefixes` rule refinement** (`amr_rules.py`): tetracycline now counts only acquired `tet*` genes,
  excluding intrinsic K. pneumoniae OqxAB efflux (AMRFinder-tagged TETRACYCLINE but present in susceptible
  isolates). Same cross-organism principle as cipro QRDR-POINT. **Also improved E. coli tet 0.833 → 0.917.**

### Findings
- **tetracycline / Klebsiella is the honest PARTIAL:** the acquired-`tet*` rule is precise (spec 1.0) but
  sens 0.600 — 6/15 R strains are efflux-mediated (oqxAB overexpression), undetectable by ANY
  curated-determinant rule (an expression phenotype, surfaced in `undetectable_mechanisms`). A documented
  biological limit, not a rule defect.
- **Cross-organism principle confirmed 3× (cipro/tet/the gent+cef+mero Subclass refinements):** count the
  drug's specific resistance determinants, not the broad drug-class bag; intrinsic chromosomal determinants
  (efflux) are the organism-specific gotcha.

### Result
dna-amr spans **5 drugs × 2 organisms × 4 mechanism classes**; 4/5 Klebsiella drugs clear the bar
zero-tuning, all beat naive AMRFinder. +3 tet tests (104 green).

## [0.3.4] — 2026-06-07

Klebsiella meropenem — 2nd organism, NEW mechanism class (carbapenem). Phase 3 slice 2.

### Added
- **meropenem decoder** (5th drug): acquired-carbapenemase rule (threshold 1 + CARBAPENEM-subclass
  refinement — blaKPC/NDM/OXA-48). **Klebsiella N=30 acc 0.867 / sens 1.0 / spec 0.733** (vs naive
  AMRFinder 0.533; the CARBAPENEM-subclass refinement lifts spec 0.067→0.733 by excluding ESBL/AmpC that
  raise meropenem MIC without hydrolyzing it). `wiki/klebsiella_meropenem_validate_2026-06-07.md`.
  Carbapenem is the defining K. pneumoniae clinical threat — a mechanism class E. coli AMR never covered.
- meropenem added to `mic_tiers.py` (breakpoints CLSI R≥4/S≤1 + EUCAST; AMRFinder classes;
  carbapenemase loci catalog; primary mechanism). `supported_drugs()` now returns 5.
- `scripts/klebsiella_meropenem_validate.py` (reuses cached cipro-cohort AMRFinder runs on strain overlap).
- +2 tests (carbapenemase counted / ESBL excluded). 102 green.

### Honest scope
The meropenem rule is blind to porin-loss-mediated carbapenem resistance (no carbapenemase gene) — the
expected FN mode; surfaced in `undetectable_mechanisms`. 4 FP (susceptible strains carrying a carbapenemase
gene — likely low-expression / borderline MIC).

## [0.3.3] — 2026-06-07

Cross-organism: Klebsiella + the QRDR-POINT cipro rule (roadmap Phase 3, slice 1).

### Added
- **Cross-organism transfer (Klebsiella pneumoniae cipro):** N=30 NCBI cohort, **acc 1.000** with the
  deployed rule. The method generalizes across organisms. `scripts/klebsiella_cipro_transfer.py`,
  `wiki/klebsiella_cipro_transfer_2026-06-07.md`. `_run_amrfinder` gained an `organism` param
  (`-O Klebsiella_pneumoniae`).
- `qrdr_point_count` / `qrdr_point_determinants` in `amr_rules.py` — count fluoroquinolone QRDR
  target-alteration POINT mutations (gyrA/parC/parE) only.

### Changed (ratified — changes the deployed cipro number)
- **cipro `DRUG_RULE` switched to the QRDR-POINT rule globally** (`counter='qrdr_point'`): count QRDR
  target POINT mutations ≥2, not the broad QUINOLONE-class determinant bag. Rationale: the broad rule
  FAILED on Klebsiella (acc 0.5 — intrinsic chromosomal OqxAB efflux, absent in E. coli, saturates the
  count). The canonical target-mutation count is cross-organism-robust. Net effect:
  - Klebsiella cipro 0.5 → **1.000**
  - E. coli cipro in-cohort 0.939 → 0.925 (−1.4pp; dropped cases were qnr/efflux-mediated)
  - E. coli cipro **cross-source (NCBI) 0.955 → 1.000** (+4.5pp — QRDR-POINT generalizes better; the
    in-cohort −1.4pp was tuning-cohort overfit).
- **Platform finding:** cross-organism transfer requires counting the drug's TARGET-alteration mutations,
  not the broad drug-class bag; intrinsic chromosomal determinants are the organism-specific gotcha.
- Tests: cipro tests updated to QRDR-POINT (point-mutation rows); +4 new (qrdr helpers + intrinsic-exclusion);
  cohort regression re-pinned to 0.925/0.875/0.973. 24 total green.

## [0.3.2] — 2026-06-06

Trust-hardening + honesty taxonomy (adversarial-review follow-through). No new science — makes the
shipped decoders auditable + honest about their blind spots.

### Added
- **Blind-spot honesty:** every SUSCEPTIBLE `dna-amr` call now carries `undetectable_mechanisms`
  (`efflux` / `porin_loss` / `regulatory` — expression/regulatory resistance absent from AMRFinder's
  curated determinants) + a caveat that a negative means "no curated determinant found", not "definitely
  susceptible". `UNDETECTABLE_MECHANISMS` in `amr_rules.py`.
- **Discordance taxonomy:** `discordance_bucket(prediction, true_label)` + `evaluate_cohort` now emit a
  failure-mode breakdown — `FN_undetected_mechanism` (R missed → the blind spots) vs
  `FP_determinant_without_phenotype` (called R but susceptible → label noise / silent-or-low-expression /
  borderline MIC). The "failure-tolerant tool" deliverable: names where it fails.
- **Provenance pin:** output JSON `provenance.amrfinder_image` records the pinned AMRFinderPlus image
  (`ncbi/amr:4.2.7-2026-03-24.1`; tag encodes the DB date) so an R/S verdict is reproducible against a
  known determinant source. `AMRFINDER_IMAGE_PINNED` in `amr_rules.py`.
- **Value-add headline** in `wiki/dna_amr_multidrug_validation_2026-06-06.md`: explicit naive-AMRFinder
  vs dna-amr table (cef +0.28 acc/+0.50 spec; gent +0.43/+0.57) — proves the per-drug policy adds value
  over vanilla "any determinant → R", not just re-prints AMRFinder hits.
- 5 new tests (blind-spots on S/R calls, discordance taxonomy, cohort discordance breakdown). 20 total.

### Fixed
- Stale gentamicin "NOT yet cohort-validated" claims (`amr_rules.py` docstring + wiki caveat) reconciled
  with the N=128 acc 0.945 validation that DRUG_RULE/README/CHANGELOG already recorded (claim-hygiene).

### Validated (cross-source — closes the same-database gap)
- **Independent NCBI Pathogen Detection validation** (`scripts/xsource_validation.py`,
  `wiki/dna_amr_xsource_validation_2026-06-07.md`): 22 E. coli, balanced ~11R/11S per drug, **zero
  accession overlap** with the 176 BV-BRC cohort accessions (enforced at selection). Result: cipro 0.955,
  cef 0.864, gent 1.000, tet 0.909 — comparable to / better than in-cohort. **Answers the product
  question:** dna-amr beats naive "any-determinant→R" AMRFinder on UN-tuned data by +0.09 (cipro) /
  +0.23 (cef) / +0.41 (gent) / +0.0 (tet) accuracy — the per-drug threshold + Subclass refinement IS the
  value-add, not determinant discovery. Sensitivity 1.0 on all 4 drugs (FN=0); all errors are FP
  (determinant-present-but-susceptible). Honest scope: NCBI Pathogen Detection is a different
  source/curation, not a controlled different-lab study.

## [0.3.1] — 2026-06-06

The "one coherent tool" consolidation (after the v0.3.0 build settled the embedding question).

### Added
- **Unified `dna-decode` console entry** (`dna_decode/cli.py`) — single tool that dispatches to the
  trait decoders: `dna-decode amr …`, `dna-decode pathotype …`, `dna-decode list` (capability +
  validation status), `dna-decode --version`. Thin pass-through (argv delegated verbatim); the
  per-decoder entries (`dna-amr`, `dna-pathotype`) stay independently usable + unchanged. 6 dispatch tests.

### Changed
- Project ledger (`project_state/dna-decode-2026-05-11.md`) updated to record the strategic inflection:
  embedding frontier closed (0-for-3), deterministic mechanism-feature decoders are the product.

## [0.3.0] — 2026-06-06

The "deterministic decoders win" release. The frozen-genome-embedding (NT mean-pool) thesis was tested
to a decisive conclusion and the project committed to deterministic, interpretable mechanism-feature
decoders as the shipping path.

### Added
- **Multi-drug deterministic AMR caller** (`dna-amr`). Extended from cipro-only to **all 4 drugs**, with
  per-drug validated rules baked into `dna_decode/eval/amr_rules.py::DRUG_RULE`:
  - ciprofloxacin — threshold 2 (QRDR point-mutations) — N=147 acc 0.939.
  - ceftriaxone — threshold 1 + **extended-spectrum subclass refinement** (CEPHALOSPORIN/CARBAPENEM;
    excludes intrinsic blaTEM-1/blaEC that are ampicillin-R not ceftriaxone-R) — N=60 acc 0.933.
  - tetracycline — threshold 1 (acquired tet genes) — N=12 acc 0.833 (small N, provisional).
  - gentamicin — threshold 1 + **GENTAMICIN-subclass refinement** (excludes aph/aadA
    streptomycin-kanamycin genes that don't confer gentamicin-R) — N=128 acc 0.945.
  - General fix: a broad AMR class over-calls (cef spec 0.41, gent spec 0.39) because it counts genes for
    OTHER class members; AMRFinder's Subclass field is the drug-specific discriminator. One-line refinement.
  - `call_resistance(tsv, drug)` now auto-selects the per-drug rule; explicit threshold still overrides.
  - Validation: `wiki/dna_amr_multidrug_validation_2026-06-06.md`.
- **De-confound gate** (`dna_decode/eval/cohort_deconfound.py`) — within-lineage label-contrast
  precondition (3-state DE_CONFOUNDED/WARN/CONFOUNDED + promotability) for any embedding-vs-classical
  falsifier. The reusable guard against study==class confounding.
- **AMR embedding falsifier** (`scripts/amr_falsifier.py`) + **QRDR-POINT knowledge baseline**
  (`dna_decode/eval/point_baseline.py`) + within-lineage diagnostic.
- **dna-amr external validation** — held-out N=29 acc 0.862 / sens 0.882 / spec 0.833
  (`wiki/dna_amr_external_validation_2026-06-05.md`).
- **EP-6 carbon-utilization substrate infra** — `dna_decode/data/bacdive.py` loader +
  `scripts/bacdive_carbon_util_feasibility.py` census + `scripts/bacdive_li2023_to_long.py` adapter.

### Findings (recorded, not code)
- **AMR embedding thesis FALSIFIED on the cleanest substrate.** Cipro N=147 (de-confounded): NT-XGBoost
  0.914 beats k-mer (+8.9 pp) but **LOSES to QRDR-POINT 0.943**; NT within-lineage concordance = chance
  (0.605, p=0.365) → it learned lineage, not mechanism. Decision: `plans/AMR_embedding_niche_decision_2026-06-05.md`.
- **Carbon-utilization (EP-6) E. coli-INFEASIBLE.** Data acquired (Li et al. 2023 OSF jwkr7); E. coli
  slice = 27 strains, 0 carbon sources clear the ≥100 floor. The embedding-niche test needs a THIRD
  requirement beyond sampling-independent-label + no-catalog: **organism-specific depth at scale**.
  `wiki/bacdive_carbon_util_feasibility_2026-06-06.md`.

### Changed
- `dna-amr` CLI `--resistance-threshold` now defaults to the per-drug validated config (was hard-coded 2).
- README decoder table + `plans/Trait_Decoding_Roadmap.md` Phase 2/4 updated.

## [0.2.0] — 2026-06-05

- In-package `dna-amr` console entry (deterministic AMR mechanism caller, cipro-validated).
- `dna-pathotype` console entry (deterministic VirulenceFinder-marker pathotype resolver + abstention +
  canonical-VF diff; ExPEC recall 0.917).
- Packaging: both decoders ship in the wheel (`[project.scripts]`).

## [pathotype-v0] / [phase-1-shipped] — 2026-05/06

- Phase-1 closeout: NT-frozen-pooling characterized (passes concentrated-signal mechanisms, fails
  distributed). v0 cipro decoder + pathotype v0 resolver shipped. See git history + `wiki/`.

## [expression-context-v0] — 2026-06-10

- `dna_decode/eval/expression_context.py` — deterministic IS-element-upstream-of-target detector (blastn ISAba1+OXA-51 vs assembly; all-hits, no truncation; same-contig + strand-aware upstream proximity; offline-safe). Reads regulatory CONTEXT, not gene presence, to cross the EXPRESSION abstain floor.
- `amr_rules.call_resistance` gains an optional `genome_fasta` + a GATED EXPRESSION_FLOOR ABSTAIN->R override (registry `expression_context.enabled`; ships **off/experimental** — opt-in only, never default-on; default decoder behavior unchanged).
- Independent-cohort validation (15R/15S disjoint from the cached 30): **HOLD — UNDERPOWERED, not a falsification**. A mechanism audit found 14/15 R carry strong acquired carbapenemases (non-target); only 1 strain is intrinsic-only-R (the signal's target subset), detector-negative. The validator was stratified by acquired-carbapenemase and now gates on `target_R_rescues>=1 AND n_target_R>=10` — the cohort cannot test the signal (intrinsic-only carbapenem-R Acinetobacter is rare; acquired OXA-23 dominates). Override remains disabled (opt-in/off). 18 new tests, 0 regressions.
