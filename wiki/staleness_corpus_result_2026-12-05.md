# The drift scan found one real stale claim, and the false positives name a document problem

**Date:** 2026-12-05 · **Kernel:** `dna-staleness-corpus-154-20261203` (Qwen3-8B, T4, 15,723 s)
**Corpus:** 154 (claim, artifact) pairs over 146 distinct artifacts, from 120 CLAUDE.md bullets of
which 79 make a status claim. Prior run 2026-08-27: 110 pairs. **154/154 parsed, 0 unparseable.**

| | |
|---|---:|
| SUPPORTED | 135 |
| STALE | 12 |
| UNCLEAR (abstentions) | 7 |
| **real findings after hand adjudication** | **1** |
| precision on STALE verdicts | **1/12 = 0.083** |

Every flag was adjudicated by hand. Per the standing rule, **the adjudication is the product** and
editing the document on the model's say-so is not licensed.

## The one real finding

`dna_decode/data/ecoff_catalog.py` asserted, in its module docstring, **"STATUS 2026-09-11: EVERY
ENTRY IS UNSOURCED"** and that EUCAST publishes **"no stable per-result URL"** — while the same file,
same date, ships four entries with `status=SOURCED`, each citing
`https://mic.eucast.org/search/diagram/<id>` and carrying a verbatim quote. Confirmed from the live
module: `sourced_drugs()` returns 4, `unsourced_drugs()` returns `[]`, and
`ecoff_for("ciprofloxacin")` returns `0.06` instead of raising `UnsourcedEcoffError`.

This is the `--help` over-claim class **inverted** — a shipped module under-claiming what it ships —
and it is the worst place for it, because that docstring's purpose is a fabrication rail. A reader who
trusts the STATUS line concludes no values exist and may "helpfully" supply remembered ones, which is
exactly the hazard the rail was written to stop.

**Fixed** by appending a correction and preserving the original paragraph as the record, plus three
guards in `tests/test_ecoff_catalog.py` pinning the prose against the live catalog. **Proven
non-vacuous:** both fire on the pre-fix state and pass after restore. `ecoff_catalog.py` is not one of
the five sha256-pinned files, so this cannot retire the prospective lock.

**Reusable:** a module-level STATUS line is a claim with no owner. Nothing recomputes it, so it goes
stale the moment the data changes — the same shape as a restated lock cutoff, which is why
`resolve_active_lock` derives rather than restates. Prefer deriving status from the data.

## The false positives are one mechanism, and it is the memory problem

Six of the eleven false positives are **sentence-truncation across an in-bullet correction**.
CLAUDE.md states a past-state claim and its own correction inside one bullet — *"the supervised
sibling was never run, **and when it was** … 0.8142"* — and the claim window plus the 6000-character
artifact head can cut before the correction. The model then judges the superseded first clause against
an artifact showing the corrected state, and reports a contradiction the document does not make.

That is the append-only shape discussed on 2026-12-03: the document is honest *because* it preserves
what it used to say, and hard to read *for the same reason*. A cold reader — human, model or detector —
meets the superseded clause first.

**Widening the excerpt is not the remedy.** Shrinking it 6000 → 3000 previously halved recall, so the
trade runs the wrong way. The remedy is document-side ordering, which is a user-authority call.

## CORRECTED 2026-12-05 — the mechanism above is wrong, and the ordering remedy is withdrawn

The two paragraphs above are kept as the record. Their diagnosis does not survive reading the claim
text the model was actually sent (recovered verbatim from `scripts/kaggle/staleness_corpus_items.json`).

**At most one of the six is a window cut.** Four contained the correction in full, one contained the
fix announcement with only its numbers cut, and one genuinely lost it. The decisive case is
`b086_1_tb_registry_gap`, whose shipped claim *opens* with "BUILT, VALIDATED, AND UNREACHABLE —
`dna-tb` shipped 2026-10-04": problem and resolution forty-five characters apart in the first
sentence, and the model still returned STALE. One is not truncation in any form —
`b080_1_test_typing_cli_threshold_drift` cites the test **as its own guard**, and the model read the
guard as a contradiction.

**Why the first diagnosis was wrong:** it rested on marker substrings rather than the shipped text,
and two markers were bad. For `b080` the marker was the artifact *path*, which sits inside a
path-centred extraction window by construction and so could never be absent. For `b100` the marker
was not a correction at all.

**The geometry that matters is the extractor's, not the artifact's.** `staleness_corpus._LOCAL_WINDOW`
is 400 characters around the cited path, and `scripts/staleness_corpus.py:88` says outright that the
claim shipped is "the LOCAL region around the citation, not the whole bullet". The original text
blamed the 6000-char artifact head instead.

**Consequence, narrowly: do not spend a user decision on document ordering AS A FIX FOR THIS
DETECTOR.** It would not have changed five of the six. This says nothing about ordering for HUMAN readers --
the standing corrections-first preference rests on a different argument (a wrong belief a reader still
holds is actively costing them) which this measurement neither tests nor touches. What would help is narrower and extractor-side: stop a claim from beginning mid-sentence
inside a defect description (`b100`), and decline to pair a claim with a path it cites as its own
guard (`b080`). For the four in-view misreads, nothing document-side or extractor-side applies —
that is a detector-capability limit and is recorded as one.

Full per-item classification: `mechanism_correction_2026-12-05` in the JSON sidecar.

Two further flags were category errors (`powered: false` is not `NOT_CENSUSED`; a script existing on
disk is not a script in the current workflow), and two were plain misreads of the artifact — including
one whose title literally reads "(Step-6 run, **LOCAL**)". Two UNCLEARs were parser artifacts, one of
them a nested `{"verdict": "supported"}` inside the evidence string that `parse_verdict` did not
unwrap. Three were claim-artifact **mispairings** by the extractor rather than staleness.

## Honest limits

Precision 0.083 is below the prior run's nominal 0.25, but the corpus changed — CLAUDE.md was actively
corrected during this session, so a lower real-flag rate partly reflects a document in better shape,
and one run cannot separate the two. One real finding is one case, not a rate: nothing here says how
many stale claims remain. The scan sees only claims that cite a repo path *and* make a status claim
(79 of 120 bullets). And adjudication was done by the same session that wrote much of the audited
document; an independent adjudicator would be a stronger check.
