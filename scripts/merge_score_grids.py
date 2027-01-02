"""Merge two or more score-only grids into ONE grid.

    DO NOT REACH FOR THIS TO GRADE A CONTRAST WHOSE ARMS LIVE IN DIFFERENT FILES.
    scripts/grade_cds_duration_nway.py now takes --fresh-subtrahend, because contrast() always
    read each arm from its own grid and only main() passed one grid twice. Keeping the arms in
    SEPARATE files means their '<arm>|<set>|<seed>' keys are never combined, so the
    silent-overwrite trap documented below CANNOT ARISE rather than merely being detected.
    That is strictly safer than merging and then guarding, so the grader flag is the route to a
    base-vs-l3 grade and this tool is NOT.

    What survives here is the guard-rail: the refusals below are the only executable statement
    that a grid carrying a DO_NOT_MERGE marker must not be combined, and the only proof that
    wiki/glm_cds_base_probe_a_grid_2026-12-19.json really carries one. Use it if something
    genuinely must be merged; prefer not to need it.

WHY IT WAS WRITTEN
    scripts/grade_cds_duration_nway.py reads BOTH arms of a contrast out of a SINGLE grid
    (`seeds_in(g, a.minuend)` and `seeds_in(g, a.subtrahend)` are both taken from `--fresh`).
    The base arm and the duration arms were produced by different runs and live in different
    files, so a base-vs-l3 contrast cannot be graded without first putting both arms in one
    grid. Nothing in the repo did that. This does, and it refuses rather than guesses.

WHAT IT REFUSES, AND WHY EACH REFUSAL IS HERE
    1. A MARKED grid. `wiki/glm_cds_base_probe_a_grid_2026-12-19.json` carries the key
       EVERY_CELL_IN_THIS_GRID_IS_A_CPU_ARTIFACT_DO_NOT_MERGE because every cell in it was
       produced on CPU. Three of its four seeds (23, 29, 31) are ALSO in the n=45 fresh set,
       under keys byte-identical to the GPU ones. Merging it would substitute CPU values for
       GPU values invisibly -- the shared-key silent-overwrite trap. Any top-level key
       containing DO_NOT_MERGE refuses the whole file.
    2. A GLOB. The tool takes explicit file arguments. A glob is how the wrong grid gets in
       without anyone naming it, and the marker check above only helps for files that carry a
       marker. Refusing the pattern is cheaper than auditing what it matched.
    3. A CONFLICTING shared key. If two inputs both hold `arm|set|seed` with different values,
       one would win by argument order. Which file wins is not a fact about the data.
    4. A SEED-SET MISMATCH between the two arms being compared. The grader refuses an unpaired
       contrast anyway; refusing here names the missing seeds instead of a count.

WHAT IT WILL NOT DO SILENTLY
    Dropping a seed is a NAMED, LOGGED operation (--drop-seed, with --drop-reason). The arms
    of a real contrast can legitimately differ by the published reconcile seed -- l3 covers 46
    seeds (11 plus 45 fresh), a base run covers the 45 fresh ones. Intersecting the two sets
    automatically would paper over that difference, and would equally paper over a seed that
    is missing because a cell genuinely failed. So the caller states the drop; the tool records
    it; an undeclared difference is a refusal.

NOT A GRADER. It emits a grid. It computes no contrast, no statistic and no verdict.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import sys
from pathlib import Path

MARKER_SUBSTRING = "DO_NOT_MERGE"
GLOB_CHARS = ("*", "?", "[")


class MergeRefusal(SystemExit):
    """Raised as SystemExit so a refusal is a non-zero exit, never a return value."""


def _refuse(msg: str) -> "MergeRefusal":
    return MergeRefusal("REFUSE: " + msg)


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def marker_keys(doc: dict) -> list:
    """Top-level keys that mark the file as unmergeable. Read from the file, not assumed."""
    return sorted(k for k in doc if MARKER_SUBSTRING in str(k).upper())


def load_grid_file(path_str: str) -> tuple:
    if any(c in path_str for c in GLOB_CHARS):
        raise _refuse(
            "%r looks like a glob. This tool takes explicit file arguments only -- a pattern "
            "is how an unintended grid joins a merge without anyone naming it." % path_str)
    path = Path(path_str)
    if not path.is_file():
        raise _refuse("no such grid file: %s" % path)
    doc = json.loads(io.open(path, encoding="utf-8").read())
    marks = marker_keys(doc)
    if marks:
        raise _refuse(
            "%s carries %d marker key(s) forbidding merge: %s. The file says its own cells must "
            "not be combined with others; honour it rather than overriding it here."
            % (path, len(marks), ", ".join(marks)))
    if "grid" not in doc or not isinstance(doc["grid"], dict):
        raise _refuse("%s has no dict-valued 'grid' key; this is not a score grid." % path)
    return path, doc


def parse_key(key: str) -> tuple:
    parts = key.split("|")
    if len(parts) != 3:
        raise _refuse("grid key %r is not '<arm>|<set>|<seed>'." % key)
    arm, nat, seed = parts
    if not seed.lstrip("-").isdigit():
        raise _refuse("grid key %r has a non-integer seed %r." % (key, seed))
    return arm, nat, int(seed)


def seeds_for(grid: dict, arm: str) -> set:
    return {parse_key(k)[2] for k in grid if parse_key(k)[0] == arm}


def merge(inputs: list, drop_seeds: set, drop_reason: str,
          require_same: tuple | None) -> dict:
    # Validate BEFORE opening anything: a guard that sits after the work can be pre-empted by
    # a later failure, so it is never shown to fire on the case it exists for (R5 below did
    # exactly that -- a shared-key conflict fired first and hid this check entirely).
    if drop_seeds and not drop_reason:
        raise _refuse("--drop-seed was given without --drop-reason. A dropped seed without a "
                      "recorded reason is indistinguishable from a lost one.")

    merged: dict = {}
    origin: dict = {}
    provenance = []

    for path_str in inputs:
        path, doc = load_grid_file(path_str)
        grid = doc["grid"]
        kept = dropped = 0
        for k, v in grid.items():
            arm, nat, seed = parse_key(k)
            if seed in drop_seeds:
                dropped += 1
                continue
            if k in merged:
                if merged[k] != v:
                    raise _refuse(
                        "key %r appears in both %s and %s with DIFFERENT values. One would win "
                        "by argument order, and argument order is not a fact about the data."
                        % (k, origin[k], path))
                # identical duplicate: harmless, but still recorded as seen twice
            merged[k] = v
            origin.setdefault(k, str(path))
            kept += 1
        provenance.append({
            "path": str(path),
            "sha256": sha256_of(path),
            "n_cells_in_file": len(grid),
            "n_cells_taken": kept,
            "n_cells_dropped_by_seed_filter": dropped,
            "arms": sorted({parse_key(k)[0] for k in grid}),
        })

    if require_same:
        a_arm, b_arm = require_same
        sa, sb = seeds_for(merged, a_arm), seeds_for(merged, b_arm)
        if not sa:
            raise _refuse("merged grid holds no cell for arm %r." % a_arm)
        if not sb:
            raise _refuse("merged grid holds no cell for arm %r." % b_arm)
        if sa != sb:
            only_a, only_b = sorted(sa - sb), sorted(sb - sa)
            raise _refuse(
                "arms %r and %r do not cover the same seeds after the declared drops. "
                "Only in %s: %s. Only in %s: %s. Declare the difference with --drop-seed, or "
                "find the missing cells -- an automatic intersection here would hide a seed "
                "that is absent because its cell failed."
                % (a_arm, b_arm, a_arm, only_a or "none", b_arm, only_b or "none"))

    out = {
        "record": "merged-score-grid-v1",
        "grid": merged,
        "n_cells": len(merged),
        "arms": sorted({parse_key(k)[0] for k in merged}),
        "merge_provenance": {
            "inputs": provenance,
            "dropped_seeds": sorted(drop_seeds),
            "drop_reason": drop_reason or None,
            "produced_by": "scripts/merge_score_grids.py",
            "WHAT_THIS_IS_NOT": "Not a grade. No contrast, statistic or verdict is computed "
                                "here. Arm labels and cell values are carried through "
                                "unchanged from the named inputs.",
        },
    }
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Merge explicit score grids into one grid. Refuses marked grids, globs, "
                    "conflicting shared keys and undeclared seed-set mismatches.")
    ap.add_argument("--grid", action="append", default=[], metavar="FILE",
                    help="an explicit grid file; repeat for each input (NO globs)")
    ap.add_argument("--drop-seed", action="append", type=int, default=[], metavar="N",
                    help="drop this seed from every input (named, logged)")
    ap.add_argument("--drop-reason", default=None,
                    help="why the dropped seeds are dropped; required if --drop-seed is used")
    ap.add_argument("--require-same-seeds", nargs=2, default=None, metavar=("ARM_A", "ARM_B"),
                    help="refuse unless these two arms cover an identical seed set")
    ap.add_argument("--out", default=None, help="write the merged grid here")
    a = ap.parse_args(argv)

    if len(a.grid) < 2:
        ap.error("--grid must be given at least twice; merging one file is a copy")

    out = merge(a.grid, set(a.drop_seed), a.drop_reason,
                tuple(a.require_same_seeds) if a.require_same_seeds else None)

    if a.out:
        Path(a.out).write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n",
                               encoding="utf-8")
        print("wrote %s" % a.out)
    print("merged %d cells from %d inputs; arms: %s"
          % (out["n_cells"], len(out["merge_provenance"]["inputs"]), ", ".join(out["arms"])))
    if out["merge_provenance"]["dropped_seeds"]:
        print("dropped seeds %s (%s)" % (out["merge_provenance"]["dropped_seeds"],
                                         out["merge_provenance"]["drop_reason"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
