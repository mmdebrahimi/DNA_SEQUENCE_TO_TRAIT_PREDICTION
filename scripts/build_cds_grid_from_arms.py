#!/usr/bin/env python
"""Build the grading grid from a scoring link's RAW per-arm files. Read-only; writes only with --out.

WHY THIS EXISTS AT ALL. Percent-of-headroom-closed is `(null - model) / (null - ceiling) * 100`, per
seed against THAT seed's own chain and ceiling -- and the kernel's summary `cds_cond_results.json`
carries model and null but DROPS `control_self_natural_vs_natural_max`, which is the denominator. So
the summary alone cannot be graded, and Arm A's grid had to be committed by hand for exactly that
reason. This turns the hand step into a checkable one.

  uv run python scripts/kaggle_push_poll.py pull <slug> <dir> --pattern 'arm_.*\\.json'
  uv run python scripts/build_cds_grid_from_arms.py --dir <dir> --out grid.json

VALIDATED AGAINST THE RECORD, not against its own output: `--validate` rebuilds Arm A's committed
grid from Arm A's raw files and demands EXACT equality on all 30 cells x 3 modes. A reader should
not have to trust this parser; it reproduces a grid that was already published.

THREE REFUSALS, each for a way the parse can be quietly wrong:
  * the arm LABEL is not in the file contents, only in the filename -- and both labels and set names
    contain underscores (`finetuned_bare_padmasked`, `cds_frameshift1`), so splitting on `_` is
    ambiguous. The set and seed are read from the CONTENTS (unambiguous), the label is what remains,
    and the filename is RECONSTRUCTED from the three and must match byte-for-byte or the file is
    refused. A mis-parsed label would silently file one arm's numbers under another's name.
  * the MODEL candidate is whichever is neither `markov-k3` nor `uniform` -- identified by exclusion
    because its name carries the checkpoint (`hf:GENERator-v2-prokaryote-1.2b-base` for the
    untrained arm, `hf:glm_cds_merged` for a trained one), so it cannot be matched by name. Anything
    other than exactly one such candidate per (file, mode) is refused rather than guessed.
  * `ceiling` must equal the max of its own `control_self_values`, which is a property the committed
    grid's own test asserts. A ceiling that is not its own max means the field moved.

Exit 0 built / 2 inputs unusable / 3 --validate did not reproduce the committed grid.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ARM_A_GRID = ROOT / "wiki" / "glm_cds_cond_matched_raw_grid_2026-12-13.json"
NULL_CANDIDATE = "markov-k3"
UNIFORM_CANDIDATE = "uniform"


def parse_arm_file(path: Path) -> tuple[str, str, int, dict]:
    """-> (arm_label, natural_set, seed, {mode: {null, ceiling, ceiling_values, uniform, model}})."""
    d = json.loads(path.read_text(encoding="utf-8"))
    nset = d.get("natural_set_arg")
    seed = (d.get("seeds") or {}).get("master")
    if not nset or seed is None:
        raise SystemExit("REFUSE: %s carries no natural_set_arg / seeds.master, so its cell cannot "
                         "be identified from contents and the filename alone is ambiguous" % path.name)
    tail = "_%s_s%s.json" % (nset, seed)
    if not (path.name.startswith("arm_") and path.name.endswith(tail)):
        raise SystemExit("REFUSE: %s does not reconstruct from its own contents (expected a name "
                         "ending %r). The arm label is only in the filename, so a mismatch here "
                         "means the numbers could be filed under the wrong arm." % (path.name, tail))
    label = path.name[len("arm_"):-len(tail)]
    if not label:
        raise SystemExit("REFUSE: %s yields an empty arm label" % path.name)

    by_mode: dict[str, dict] = {}
    for e in d.get("results", []):
        mode = e.get("feature_mode")
        cell = by_mode.setdefault(mode, {"model_candidates": []})
        cand = e.get("candidate")
        auroc = e.get("distinguishability_auroc_LOWER_IS_BETTER")
        if cand == NULL_CANDIDATE:
            cell["null"] = auroc
        elif cand == UNIFORM_CANDIDATE:
            pass                       # read from the control field, which every row carries
        else:
            cell["model_candidates"].append((cand, auroc))
        cell["ceiling"] = e.get("control_self_natural_vs_natural_max")
        cell["ceiling_values"] = e.get("control_self_values")
        cell["uniform"] = e.get("control_uniform_vs_natural")

    out: dict[str, dict] = {}
    for mode, cell in by_mode.items():
        cands = cell.pop("model_candidates")
        if len(cands) != 1:
            raise SystemExit(
                "REFUSE: %s mode %r has %d candidates that are neither %r nor %r (%r). The model "
                "candidate is identified BY EXCLUSION because its name carries the checkpoint, so "
                "anything but exactly one is a parse this script will not guess at."
                % (path.name, mode, len(cands), NULL_CANDIDATE, UNIFORM_CANDIDATE,
                   [c for c, _ in cands]))
        cell["model"] = cands[0][1]
        vals = cell.get("ceiling_values")
        if not isinstance(vals, list) or not vals:
            raise SystemExit("REFUSE: %s mode %r carries no control_self_values" % (path.name, mode))
        if abs(max(vals) - (cell.get("ceiling") or -1)) > 1e-9:
            raise SystemExit(
                "REFUSE: %s mode %r has ceiling %r which is not the max of its own values %r -- the "
                "field moved, and percent-closed's denominator would be wrong"
                % (path.name, mode, cell.get("ceiling"), vals))
        for field in ("null", "uniform", "model"):
            if cell.get(field) is None:
                raise SystemExit("REFUSE: %s mode %r is missing %r" % (path.name, mode, field))
        out[mode] = cell
    if not out:
        raise SystemExit("REFUSE: %s has an empty results list" % path.name)
    return label, nset, int(seed), out


def build_grid(d: Path) -> dict:
    files = sorted(d.glob("arm_*.json"))
    if not files:
        raise SystemExit("REFUSE: no arm_*.json under %s. Pull with "
                         "--pattern 'arm_.*\\.json' -- the summary alone cannot be graded, because "
                         "it drops the ceiling that percent-closed divides by." % d)
    grid: dict[str, dict] = {}
    for f in files:
        label, nset, seed, cell = parse_arm_file(f)
        key = "%s|%s|%d" % (label, nset, seed)
        if key in grid:
            raise SystemExit("REFUSE: two files map to cell %r" % key)
        grid[key] = cell
    return grid


def validate() -> int:
    """Rebuild Arm A's COMMITTED grid from Arm A's raw files and demand exact equality."""
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument("--arm-a-dir", required=True)
    args, _ = ap.parse_known_args()
    want = json.loads(ARM_A_GRID.read_text(encoding="utf-8"))["grid"]
    got = build_grid(Path(args.arm_a_dir))
    if set(got) != set(want):
        print("VALIDATE FAILED: cell keys differ.\n  only rebuilt: %r\n  only committed: %r"
              % (sorted(set(got) - set(want)), sorted(set(want) - set(got))), file=sys.stderr)
        return 3
    diffs = []
    for key in sorted(want):
        for mode in sorted(want[key]):
            for field in ("null", "ceiling", "uniform", "model", "ceiling_values"):
                a, b = got[key].get(mode, {}).get(field), want[key][mode].get(field)
                if a != b:
                    diffs.append((key, mode, field, a, b))
    n_cells = sum(len(v) for v in want.values())
    if diffs:
        print("VALIDATE FAILED: %d field(s) differ, e.g. %r" % (len(diffs), diffs[:3]),
              file=sys.stderr)
        return 3
    print("VALIDATE OK: rebuilt %d cells / %d (cell,mode) pairs from raw files and every field "
          "matches the COMMITTED Arm A grid exactly." % (len(got), n_cells))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", default=None, help="directory of pulled arm_*.json")
    ap.add_argument("--out", default=None)
    ap.add_argument("--validate", action="store_true",
                    help="rebuild Arm A's committed grid from --arm-a-dir and compare exactly")
    ap.add_argument("--arm-a-dir", default=None)
    a = ap.parse_args()
    if a.validate:
        return validate()
    if not a.dir:
        print("REFUSE: pass --dir (or --validate --arm-a-dir)", file=sys.stderr)
        return 2
    grid = build_grid(Path(a.dir))
    arms = sorted({k.split("|")[0] for k in grid})
    doc = {"record": "glm-cds-cond-raw-grid", "source_dir": str(a.dir),
           "n_cells": len(grid), "arms": arms,
           "note": ("the ceiling is control_self_natural_vs_natural_max, which the kernel's summary "
                    "DROPS and which percent-closed divides by"),
           "grid": grid}
    print(json.dumps({k: v for k, v in doc.items() if k != "grid"}, indent=1))
    if a.out:
        Path(a.out).write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
        print("wrote %s" % a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
