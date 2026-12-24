"""Turn a score-only raw grid into the three ABSOLUTE duration-curve levels.

WHY THIS IS A SEPARATE THIN SCRIPT AND NOT A FORMULA. `scripts/grade_cds_duration_nway.py` owns
`percent_closed` and is the grader the duration record names, but it emits a pairwise CONTRAST
(DEFAULT_MINUEND l3_88287 minus DEFAULT_SUBTRAHEND l1_6792) and NO absolute levels -- while a curve
needs the levels. The gap is real, so this closes it by IMPORTING the owner's four functions
(`load_grid`, `seeds_in`, `cell`, `percent_closed`) rather than restating the arithmetic. A second
copy of `(null - model) / (null - ceiling) * 100` is how a sign or a denominator silently diverges,
and the whole point is that these levels be computed by the SAME code that produced the published
5.8291 and 10.3364.

THE INPUT IS A BUILT GRID, NOT THE KERNEL SUMMARY -- AND THAT IS NOT A STYLE CHOICE. The scoring
kernel writes `cds_cond_results.json` by dumping its whole STATE, whose `arms` is a LIST, and it
carries model and null but DROPS `control_self_natural_vs_natural_max` -- which IS the denominator of
percent_closed. So the summary cannot be graded AT ALL, no matter how it is parsed. The gradeable
inputs are the RAW per-arm files the kernel also writes (`arm_<label>_<set>_s<seed>.json`, line 1675
of the score-only kernel), and `scripts/build_cds_grid_from_arms.py` is their OWNER -- it is the
thing that reconstructs the ceiling and keys cells as `<label>|<set>|<seed>`. The pipeline is:

  uv run python scripts/kaggle_push_poll.py pull <slug> <dir> --pattern 'arm_.*\.json'
  uv run python scripts/build_cds_grid_from_arms.py --dir <dir> --out grid.json
  uv run python scripts/kaggle/extract_curve_levels.py grid.json
  uv run python scripts/kaggle/duration_curve_verdict.py --l1=.. --l2=.. --l3=.. --n-seeds=..

`refuse_if_not_a_grid` below exists because the natural mistake -- handing this the summary -- used
to surface as "grid holds no cell for arm 'l1_6792'", which is TRUE and tells the reader nothing
about what to run instead. It now names the converter.

THE SEED SET, NOT THE SEED COUNT. The curve's levels are only comparable to each other if every arm
was scored on the SAME seeds, because `percent_closed` is per-seed against THAT seed's own chain and
ceiling. Equal counts are not enough -- two arms can each hold 23 seeds and not the same 23 -- so
this refuses on a set mismatch and names the symmetric difference. (The sibling rule, that a curve
may not mix seed COUNTS across runs, lives in duration_curve_verdict.py; this is the within-run
half.)
"""
from __future__ import annotations

import importlib.util
import io
import json
import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[2]
_SPEC = importlib.util.spec_from_file_location(
    "grade_cds_duration_nway", _ROOT / "scripts" / "grade_cds_duration_nway.py")
_G = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_G)

CURVE_ARMS = {"l1_6792": 6792, "l2_61198": 61198, "l3_88287": 88287}


def refuse_if_not_a_grid(obj: dict, path: str) -> None:
    """A kernel SUMMARY handed here is the natural mistake; say what to run, not just what is absent.

    The summary has `arms` as a list and no `<label>|<set>|<seed>` keys. It is not merely the wrong
    shape -- it lacks the ceiling entirely, so no parser can rescue it.
    """
    if any("|" in k for k in obj):
        return
    looks_like_summary = isinstance(obj.get("arms"), list) or "scoring_cell_minutes" in obj
    raise SystemExit(
        "REFUSE: %s is %s, not a built grid -- it has no '<label>|<set>|<seed>' cells.\n"
        "        The kernel summary carries model and null but DROPS "
        "control_self_natural_vs_natural_max,\n"
        "        which IS percent_closed's denominator, so it cannot be graded at all.\n"
        "        Pull the RAW per-arm files and build the grid first:\n"
        "          kaggle_push_poll.py pull <slug> <dir> --pattern 'arm_.*\\.json'\n"
        "          build_cds_grid_from_arms.py --dir <dir> --out grid.json"
        % (path, "a kernel summary (STATE dump)" if looks_like_summary else "not grid-shaped"))


def levels(grid: dict, arms: dict[str, int], natural_set: str = "cds") -> dict:
    seeds = {}
    for arm in arms:
        seeds[arm] = _G.seeds_in(grid, arm, natural_set)   # reads seeds FROM the grid, not a constant
    first = arms and sorted(arms)[0]
    ref = set(seeds[first])
    for arm in sorted(arms):
        got = set(seeds[arm])
        if got != ref:
            raise SystemExit(
                "REFUSE: arm %r was scored on a DIFFERENT seed set than %r. percent_closed is "
                "per-seed against that seed's own chain and ceiling, so levels from unequal seed "
                "sets are not comparable and the curve would measure the seeds.\n"
                "        only in %s: %s\n        only in %s: %s"
                % (arm, first, arm, sorted(got - ref) or "none", first, sorted(ref - got) or "none"))
    out = {}
    for arm, step in sorted(arms.items(), key=lambda kv: kv[1]):
        vals = [_G.percent_closed(_G.cell(grid, arm, natural_set, s)) for s in seeds[arm]]
        out[arm] = {"steps": step, "n_seeds": len(vals),
                    "mean_percent_closed": round(sum(vals) / len(vals), 6),
                    "per_seed": [round(v, 4) for v in vals]}
    return out


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        print("usage: extract_curve_levels.py <raw-grid.json> [--natural-set cds]")
        return 2
    ns = "cds"
    for a in argv[1:]:
        if a.startswith("--natural-set="):
            ns = a.split("=", 1)[1]
    grid = _G.load_grid(argv[0])
    refuse_if_not_a_grid(grid, argv[0])
    lv = levels(grid, CURVE_ARMS, ns)
    n = {v["n_seeds"] for v in lv.values()}
    flags = " ".join("--l%d=%s" % (i + 1, lv[a]["mean_percent_closed"])
                     for i, a in enumerate(sorted(lv, key=lambda k: lv[k]["steps"])))
    print(json.dumps({"record": "cds-duration-curve-levels", "natural_set": ns,
                      "levels": lv, "n_seeds": sorted(n),
                      "next_command": ("uv run python scripts/kaggle/duration_curve_verdict.py "
                                       "%s --n-seeds=%d" % (flags, sorted(n)[0]))}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
