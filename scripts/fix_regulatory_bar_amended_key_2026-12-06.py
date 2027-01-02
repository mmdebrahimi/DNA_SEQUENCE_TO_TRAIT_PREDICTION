"""Forward-fix: the 2026-12-06 amendment left the bar's top-level `amended` key at "2026-12-02".

MY OWN DEFECT, from the amendment earlier the same day. `amend_regulatory_activity_bar_2026-12-06.py`
listed every decision-bearing key it must not change and added its own amendment record, but it never
touched `amended` -- so the bar asserted it was last amended 2026-12-02 while carrying a 12-06
retirement, an amendment record dated 12-06 and a `panel_order` the 12-02 amendment explicitly
asserted it had not touched. The 12-02 script sets this key (`out["amended"] = "2026-12-02"`); I read
that script's head and tail and not its body, so I inherited the pattern without the line.

WHY IT MATTERS more than a date typo: `amended` is the field a reader checks to ask "is what I am
looking at current?". Left stale it says the 12-06 changes are not there.

This fix touches EXACTLY one scalar. Every other key, including the new amendment record and
`panel_order`, is asserted byte-identical, so the fix cannot smuggle a second change.

Run: python scripts/fix_regulatory_bar_amended_key_2026-12-06.py [--dry-run]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BAR_PATH = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"

PRE_SHA256 = "4c7c72f9772132310a7e3abf59e4764b1f594d1a08bb1bd531ecedaeb1894a20"
STALE, CORRECT = "2026-12-02", "2026-12-06"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)

    raw = BAR_PATH.read_bytes()
    actual = hashlib.sha256(raw).hexdigest()
    assert actual == PRE_SHA256, "bar on disk is not the 12-06 amended artifact:\n  %s" % actual

    before = json.loads(raw.decode("utf-8"))
    assert before["amended"] == STALE, "already %r" % before["amended"]
    after = json.loads(json.dumps(before))
    after["amended"] = CORRECT

    # EXACTLY ONE scalar may differ. Asserted over every key rather than a chosen list, so a future
    # edit to this script cannot widen it silently.
    diff = [k for k in set(before) | set(after)
            if json.dumps(before.get(k), sort_keys=True) != json.dumps(after.get(k), sort_keys=True)]
    assert diff == ["amended"], "this fix must change only `amended`; it changed %s" % diff
    assert after["amendment_record_2026_12_06"] == before["amendment_record_2026_12_06"]
    assert after["panel_order"] == before["panel_order"] == ["gc_content", "kmer_ridge"]
    assert after["check_order"] == before["check_order"]

    text = json.dumps(after, indent=2, ensure_ascii=False) + "\n"
    post = hashlib.sha256(text.encode("utf-8")).hexdigest()
    if args.dry_run:
        print("DRY RUN -- amended %r -> %r; only key changed: %s" % (STALE, CORRECT, diff))
        print("post sha256 would be: %s" % post)
        return 0

    BAR_PATH.write_text(text, encoding="utf-8", newline="\n")
    print("fixed `amended`: %r -> %r" % (STALE, CORRECT))
    print("  pre  %s" % PRE_SHA256)
    print("  post %s" % hashlib.sha256(BAR_PATH.read_bytes()).hexdigest())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
