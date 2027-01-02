"""REPRODUCTION: a TABLE-format MVP bar is reported as an HONEST EMPTY BAR, which licenses
an executor to propose a new one -- silently redefining frozen acceptance criteria.

Found 2026-12-06 by running Soraya's `--until-mvp` step-2 diagnosis against this project's REAL
family ledgers. It is a defect in the SKILL (`C:/my_skills/skills/soraya/scripts/mvp_criteria.py`),
not in dna_decode; dna_decode is where it was measured.

THE CHAIN, each link verified below:
  1. `parse_mvp_criteria` collects criteria from LIST ITEMS only (`_LIST_ITEM.findall`).
  2. Two of this project's GLM families write their frozen bar as a markdown TABLE.
  3. A table yields zero list items, so `parse_diagnosis` hits its `if not items` branch and
     returns `empty-section` -- "the section exists but carries no list items, an honest empty bar".
  4. Soraya's `--until-mvp` step 2 lists `empty-section` among the diagnoses that LICENSE
     proposing a bar: "Absent (diagnosis `no-section` / `empty-section`) -> propose a bar".
  => An executor on those families is licensed to WRITE A NEW BAR over a populated frozen one.

WHY THIS IS THE DANGEROUS DIRECTION, in the author's own words. The same function already fails
CLOSED on two sibling variants: unclassifiable list items return `unparseable-items:N`, and a
heading the regex misses returns `unparseable-items:0` with "Do not propose a new bar over this
ledger." The intent is unmistakable -- format variants were meant to fail closed. The table case
slips through because the SECTION matches and only the ITEM shape differs.

NOT APPLIED. The fix is one predicate, and this script verifies it closes the hole, but the file is
the LIVE load path for every project on this machine and a peer session is running under it, so
editing it unattended is out of scope. Run this, read the verdict, then patch deliberately.
"""

from __future__ import annotations

import pathlib
import re
import sys

SKILL_SCRIPTS = r"C:/my_skills/skills/soraya/scripts"
sys.path.insert(0, SKILL_SCRIPTS)

try:
    from mvp_criteria import parse_diagnosis, parse_mvp_criteria, _LIST_ITEM, _SECTION
except Exception as e:                                    # pragma: no cover - environment probe
    print(f"REFUSED: cannot import the skill's parser from {SKILL_SCRIPTS}: {e}")
    raise SystemExit(2)

ROOT = pathlib.Path(__file__).resolve().parents[1]

#: Families whose bar is written as a TABLE. Named explicitly so the repro cannot silently pass by
#: pointing at a ledger that happens to use list items.
TABLE_FAMILIES = (
    "glm-generator-finetune-2026-10-07",
    "glm-condition-conditioning-2026-10-07",
)

#: The proposed predicate: a section with no list items is only an HONEST empty bar if it also
#: carries no table and no other content that could BE a bar. A markdown table row is `| ... |`.
_TABLE_ROW = re.compile(r"^\s*\|.*\|\s*$", re.M)


def proposed_diagnosis(ledger_text: str) -> tuple[str, str]:
    """What `parse_diagnosis` SHOULD return. Only the `if not items` branch changes.

    Everything else is delegated, so this cannot drift from the real function's other verdicts.
    """
    verdict, detail = parse_diagnosis(ledger_text)
    if verdict != "empty-section":
        return verdict, detail
    m = _SECTION.search(ledger_text or "")
    body = m.group(1) if m else ""
    rows = [r for r in _TABLE_ROW.findall(body) if not set(r.strip()) <= set("|- :")]
    if rows:
        return ("unparseable-items:%d" % len(rows),
                "the section carries a %d-row TABLE and no list items. The parser reads list items "
                "only, so this is a PARSE FAILURE, not an absent bar -- proposing a new bar here "
                "would silently redefine the frozen acceptance criteria. Inspect the rows first."
                % len(rows))
    return verdict, detail


def main() -> int:
    print(__doc__.split("\n")[0])
    print("=" * 100)
    licensing = {"no-section", "empty-section"}   # the two step-2 treats as "propose a bar"
    defect_rows, ok_rows = [], []

    for fam in TABLE_FAMILIES:
        p = ROOT / "project_state" / f"{fam}.md"
        if not p.exists():
            print(f"  SKIP {fam}: ledger absent"); continue
        text = p.read_text(encoding="utf-8")
        m = _SECTION.search(text)
        body = m.group(1) if m else ""
        n_items = len(_LIST_ITEM.findall(body))
        n_rows = len([r for r in _TABLE_ROW.findall(body)
                      if not set(r.strip()) <= set("|- :")])
        live, _ = parse_diagnosis(text)
        prop, _ = proposed_diagnosis(text)
        parsed = len(parse_mvp_criteria(text))

        print(f"\n  {fam}")
        print(f"    section found      : {bool(m)}")
        print(f"    list items         : {n_items}")
        print(f"    TABLE rows (real)  : {n_rows}")
        print(f"    criteria parsed    : {parsed}")
        print(f"    live diagnosis     : {live}")
        print(f"    licenses a new bar : {live in licensing}")
        print(f"    proposed diagnosis : {prop}")
        print(f"    would still license: {prop in licensing}")
        (defect_rows if (live in licensing and n_rows > 0) else ok_rows).append(fam)

    # NON-VACUITY: the fix must leave a GENUINELY empty section alone, or it just blocks everything.
    truly_empty = "## MVP Criteria\n\nNothing decided yet.\n\n## State Snapshot\n"
    e_live, _ = parse_diagnosis(truly_empty)
    e_prop, _ = proposed_diagnosis(truly_empty)
    print(f"\n  CONTROL -- a genuinely empty section")
    print(f"    live={e_live}  proposed={e_prop}  (must BOTH stay 'empty-section')")
    control_ok = e_live == e_prop == "empty-section"

    print("\n" + "=" * 100)
    if defect_rows and control_ok:
        print(f"  DEFECT REPRODUCED on {len(defect_rows)} family/families: {defect_rows}")
        print("  A populated TABLE bar reads as an honest EMPTY bar, which licenses an executor to")
        print("  propose a new bar over frozen acceptance criteria. The proposed predicate closes")
        print("  it and leaves a genuinely empty section untouched.")
        return 1
    if not control_ok:
        print("  INCONCLUSIVE: the proposed predicate changed the genuinely-empty control, so it")
        print("  over-fires and must not be adopted as written.")
        return 3
    print("  NOT REPRODUCED: no table-format bar reported a licensing diagnosis.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
