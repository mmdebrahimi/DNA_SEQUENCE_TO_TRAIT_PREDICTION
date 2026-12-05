"""Audit every project_state ledger for candidate rows whose `[done:]` marker does not bind.

WHY THIS EXISTS. `advance_ranker` picks a family's next action from its `### Candidate next actions`
table, and `candidate_replay` is the guard that stops it re-serving work already delivered. The guard
has TWO mechanisms and they are not equivalent:

  * DETERMINISTIC -- an Action-Log `[done:<id>]` marker whose id matches `candidate_id(row_text)`.
    A match retires the row: `advance_ranker` reports `SKIPPED an already-done candidate`.
  * ADVISORY -- a LEXICAL term-overlap ratio, used only when no marker matches. The skill's own
    text says it "over-flags and is never sufficient to skip on."

WHAT THIS MEASURES, STATED PRECISELY -- and an earlier version of this docstring got it wrong.
For each advisory-flagged row it asks only whether the ROW ITSELF asserts completion (strikethrough,
or a bold DELIVERED / RAN / DISCHARGED note). A row that fails that test is UN-ANNOTATED. It is NOT
thereby "live pending work", and reporting it as such was an overclaim: this script has no way to
know whether an un-annotated row is done. The false-positive rate of the lexical matcher is
UNMEASURED here.

SPOT-CHECKED 2026-12-03, and the check went AGAINST the overclaim. Two rows this audit flagged as
lacking evidence were checked against the repo record and BOTH are done: "G0 - fungal BLAST caller
works" (`fungal_erg11_caller` ships and `CLAUDE.md` records `G1-validated 2026-06-08`, for which G0
was the precondition) and "(ACTIVE) Populate NT cache for N=40 cipro cohort" (`nt_n40_cipro.h5` is a
populated cache with a committed Stage-1 result packet, so the `(ACTIVE)` label is STALE). On those
the lexical matcher was RIGHT and the ledger was merely un-annotated.

THE RULE, which does not depend on that rate. Re-journal a candidate ONLY on evidence you have
actually checked -- the row's own annotation, or the artifact. Never on the ratio alone. The reason is
the ASYMMETRY, not the error rate: a marker added to a row that is still pending makes
`advance_ranker` skip it DETERMINISTICALLY and deletes it from the plan, while leaving a done row
listed costs one redo. Guessing in the retire direction is the expensive mistake.

THE DEFECT THAT MOTIVATED IT. `candidate_id` hashes the candidate's ACTION TEXT, so annotating a row
changes its id. `glm-generator-finetune` journaled four ids in the same commit (b4a387a6) that
rewrote those rows as struck-through DELIVERED, so the ids were stale the moment they were written
and the family served delivered work as `next_action` for a month. Journal the row as it will be
LEFT, not the action as you completed it.

A PARSER TRAP THIS SCRIPT HAD TO FIX. Several ledgers QUOTE the string `### Candidate next actions`
in prose (the finetune ledger does it 4 times, condition-conditioning 5). `text.split(HEADING)[1]`
then returns only the text between the first two occurrences, which for those two ledgers is EMPTY --
so an earlier sweep silently reported 13 ledgers and dropped the two families this audit is about.
`split(HEADING, 1)[1]` is correct, and `--check-parser` cross-checks the row set against the ranker's
own `_section_slice` so a future divergence is visible rather than silent.

AND THE GATE FIRED ON ITS FIRST RUN, so the totals are an UPPER BOUND. `--check-parser` reports
1 divergence of 15 ledgers: on `eukaryotic-trait-decoding-cycle` this audit finds 38 candidate
rows where the ranker's own `_section_slice` returns about 3. That slicer anchors on an EXACT
line (`^### Candidate next actions[ 	]*$`), so a heading carrying any suffix reads differently.
For that ledger the audit's row set is a SUPERSET of what `advance_ranker` would ever rank.

Read-only. No network. Exit 0 always -- this is a report, not a gate.
"""

from __future__ import annotations

import glob
import re
import sys
from pathlib import Path

# The guard lives in the soraya skill, not in this repo. Resolve it explicitly and say so when it is
# absent, rather than failing with an opaque ImportError on a path the reader cannot guess.
SORAYA_SCRIPTS = Path.home() / ".claude" / "skills" / "soraya" / "scripts"

# Evidence carried by the row itself. Deliberately NOT a term-overlap ratio -- that is the thing this
# script exists to refuse to act on.
DONE_WORDS = re.compile(
    r"\*\*(DELIVERED|RAN|DISCHARGED|DONE|SHIPPED|CLOSED|COMPLETE[D]?|SUPERSEDED|WITHDRAWN|"
    r"RETIRED|ANSWERED|FALSIFIED)\b",
    re.I,
)

CANDIDATE_HEADING = "### Candidate next actions"
CANDIDATE_END = "<!-- project-state:end:candidate-actions -->"
ACTION_LOG_HEADING = "## Action Log"


def candidate_rows(text: str) -> list[str]:
    """The action cell of each data row of the candidate table -- what advance_ranker ranks."""
    if CANDIDATE_HEADING not in text:
        return []
    section = text.split(CANDIDATE_HEADING, 1)[1].split(CANDIDATE_END, 1)[0]
    rows: list[str] = []
    for line in section.split("\n"):
        line = line.strip()
        if not line.startswith("|") or set(line) <= set("|- "):
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        if not cells or not cells[0] or cells[0].lower() in {"#", "action", "candidate"}:
            continue
        # Rows may or may not be numbered; the action is the first non-number cell.
        rows.append(cells[1] if cells[0].isdigit() and len(cells) > 1 else cells[0])
    return rows


def row_asserts_completion(row: str) -> bool:
    return ("~~" in row) or bool(DONE_WORDS.search(row))


def check_parser_against_ranker() -> int:
    """Cross-check `candidate_rows` against the ranker's own section slicer.

    The audit is only meaningful if it reads the SAME rows `advance_ranker` ranks. An earlier sweep
    silently dropped two whole families because its slicer stopped at a prose mention of the heading,
    so this divergence must be visible rather than silent. Returns the number of divergences.
    """
    sys.path.insert(0, str(SORAYA_SCRIPTS))
    import advance_ranker as ar  # noqa: PLC0415

    slicer = getattr(ar, "_section_slice", None)
    if not callable(slicer):
        print("  ranker exposes no _section_slice; cannot cross-check")
        return 0

    divergences = 0
    for path in sorted(glob.glob("project_state/*.md")):
        text = Path(path).read_text(encoding="utf-8")
        if CANDIDATE_HEADING not in text:
            continue
        mine = candidate_rows(text)
        try:
            theirs_text = slicer(text, CANDIDATE_HEADING, CANDIDATE_END)
        except TypeError:
            try:
                theirs_text = slicer(text, CANDIDATE_HEADING)
            except Exception as exc:  # noqa: BLE001
                print(f"  {Path(path).name}: slicer signature unknown ({exc})")
                continue
        theirs = len(
            [
                ln
                for ln in str(theirs_text).split(chr(10))
                if ln.strip().startswith("|") and not set(ln.strip()) <= set("|- ")
            ]
        )
        # their count includes header + separator rows; allow that fixed offset
        if theirs and abs(len(mine) - (theirs - 2)) > 1:
            divergences += 1
            print(f"  DIVERGES {Path(path).name}: audit={len(mine)} ranker~={theirs - 2}")
    print(f"  parser cross-check: {divergences} divergence(s)")
    return divergences


def main() -> int:
    if "--check-parser" in sys.argv:
        print('=== parser cross-check vs advance_ranker._section_slice ===')
        if not SORAYA_SCRIPTS.is_dir():
            print(f"UNAVAILABLE: {SORAYA_SCRIPTS}")
            return 0
        check_parser_against_ranker()
        return 0
    if not SORAYA_SCRIPTS.is_dir():
        print(f"UNAVAILABLE: candidate_replay not found at {SORAYA_SCRIPTS}")
        print("  This audit reads the soraya skill's guard; it cannot run without it.")
        return 0
    sys.path.insert(0, str(SORAYA_SCRIPTS))
    import candidate_replay as cr  # noqa: PLC0415  (resolved only after the path check above)

    safe_total = unsafe_total = deterministic_total = n_ledgers = 0
    print("=== candidate `[done:]` marker audit ===")
    print()
    for path in sorted(glob.glob("project_state/*.md")):
        text = Path(path).read_text(encoding="utf-8")
        if ACTION_LOG_HEADING not in text:
            continue
        log = text.split(ACTION_LOG_HEADING, 1)[1]
        rows = candidate_rows(text)
        if not rows:
            continue
        n_ledgers += 1
        journaled = cr.journaled_ids(log)
        with_evidence: list[tuple[str, str]] = []
        no_evidence: list[str] = []
        deterministic = 0
        for row in rows:
            status = cr.replay_status(row, log, journaled)
            if status.status == "journaled":
                deterministic += 1
                continue
            if status.status != "likely-done":
                continue
            if row_asserts_completion(row):
                with_evidence.append((cr.done_marker(row), row))
            else:
                no_evidence.append(row)
        if not (with_evidence or no_evidence or deterministic):
            continue
        safe_total += len(with_evidence)
        unsafe_total += len(no_evidence)
        deterministic_total += deterministic
        print(f"  {Path(path).name}")
        print(f"  {Path(path).name}")
        print(f"    deterministic (already retired):          {deterministic}")
        print(f"    row ASSERTS completion -> re-journalable:  {len(with_evidence)}")
        for marker, row in with_evidence:
            print(f"      {marker}  {row[:68]}")
        print(f"    NO row evidence -> status UNKNOWN:         {len(no_evidence)}")
        for row in no_evidence:
            print(f"      (verify before journaling) {row[:62]}")
        print()

    advisory_total = safe_total + unsafe_total
    print("=== TOTALS ===")
    print(f"  ledgers with a candidate table:  {n_ledgers}")
    print(f"  rows already retired (marker):   {deterministic_total}")
    print(f"  advisory-flagged rows:           {advisory_total}")
    print(f"    row asserts completion:        {safe_total}  -> re-journalable from the row alone")
    print(f"    NO row evidence:               {unsafe_total}  -> status UNKNOWN from the row")
    print()
    print("  The second bucket is UN-ANNOTATED, not known-pending: this script cannot tell whether")
    print("  those rows are done, and spot-checks have found some that ARE (see the module docstring).")
    print("  Re-journal only on evidence you have checked -- the row's annotation or the artifact.")
    print("  Never on the lexical ratio alone, because the mistake is ASYMMETRIC: a marker on a still")
    print("  -pending row makes advance_ranker skip it deterministically and deletes it from the plan,")
    print("  while leaving a done row listed costs one redo.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
