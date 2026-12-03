"""Audit every project_state ledger for candidate rows whose `[done:]` marker does not bind.

WHY THIS EXISTS. `advance_ranker` picks a family's next action from its `### Candidate next actions`
table, and `candidate_replay` is the guard that stops it re-serving work already delivered. The guard
has TWO mechanisms and they are not equivalent:

  * DETERMINISTIC -- an Action-Log `[done:<id>]` marker whose id matches `candidate_id(row_text)`.
    A match retires the row: `advance_ranker` reports `SKIPPED an already-done candidate`.
  * ADVISORY -- a LEXICAL term-overlap ratio, used only when no marker matches. The skill's own
    text says it "over-flags and is never sufficient to skip on."

MEASURED 2026-12-03, and the number is the point of this script: of 97 advisory flags across 13
ledgers, only 6 sat on rows that independently assert completion. The other 91 -- 94% -- are LIVE
PENDING WORK ("Acquire a non-public wet-lab/clinical measured-label source", "G0 -- fungal BLAST
caller works", "sequence_withheld re-score of both preserved v5 checkpoints"). So a bulk re-journal
driven by the advisory count would add markers to live rows and make the ranker skip them
DETERMINISTICALLY -- silently deleting pending work from the project's own plan. That is strictly
worse than the defect it would fix: a stale row costs one redo, a falsely retired row loses the work.

THE RULE THIS ENFORCES. Re-journal a candidate ONLY on evidence carried by the ROW ITSELF
(strikethrough, or an explicit bold DELIVERED / RAN / DISCHARGED note). Never on the advisory ratio.

AND THE DEFECT THAT MOTIVATED IT. `candidate_id` hashes the candidate's ACTION TEXT, so annotating a
row changes its id. `glm-generator-finetune` journaled four ids in the same commit (b4a387a6) that
rewrote those rows as struck-through DELIVERED, so the ids were stale the moment they were written
and the family served delivered work as `next_action` for a month. Journal the row as it will be
LEFT, not the action as you completed it.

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


def main() -> int:
    if not SORAYA_SCRIPTS.is_dir():
        print(f"UNAVAILABLE: candidate_replay not found at {SORAYA_SCRIPTS}")
        print("  This audit reads the soraya skill's guard; it cannot run without it.")
        return 0
    sys.path.insert(0, str(SORAYA_SCRIPTS))
    import candidate_replay as cr  # noqa: PLC0415  (resolved only after the path check above)

    safe_total = unsafe_total = deterministic_total = 0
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
        journaled = cr.journaled_ids(log)
        safe: list[tuple[str, str]] = []
        unsafe: list[str] = []
        deterministic = 0
        for row in rows:
            status = cr.replay_status(row, log, journaled)
            if status.status == "journaled":
                deterministic += 1
                continue
            if status.status != "likely-done":
                continue
            if row_asserts_completion(row):
                safe.append((cr.done_marker(row), row))
            else:
                unsafe.append(row)
        if not (safe or unsafe or deterministic):
            continue
        safe_total += len(safe)
        unsafe_total += len(unsafe)
        deterministic_total += deterministic
        print(f"  {Path(path).name}")
        print(f"    deterministic (already retired):      {deterministic}")
        print(f"    SAFE to re-journal (row says done):   {len(safe)}")
        for marker, row in safe:
            print(f"      {marker}  {row[:70]}")
        print(f"    UNSAFE -- advisory only, DO NOT TOUCH: {len(unsafe)}")
        for row in unsafe:
            print(f"      (reported) {row[:70]}")
        print()

    advisory_total = safe_total + unsafe_total
    pct = (100.0 * unsafe_total / advisory_total) if advisory_total else 0.0
    print("=== TOTALS ===")
    print(f"  deterministic (retired):  {deterministic_total}")
    print(f"  advisory flags:           {advisory_total}")
    print(f"    safe to re-journal:     {safe_total}")
    print(f"    LIVE pending work:      {unsafe_total}  ({pct:.0f}% of advisory flags)")
    print()
    print("  Re-journal ONLY the safe set. The advisory ratio over-flags; acting on it in bulk")
    print("  would make advance_ranker deterministically skip real pending work.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
