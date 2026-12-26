#!/usr/bin/env python
"""Grade Arm B's duration contrast against its frozen bar. Read-only; writes nothing unless --out.

THE BAR THIS IMPLEMENTS, and every rule here is quoted from it rather than chosen here:
  * the STANDARD (frozen bar, ONE_STANDARD_NUMERICALLY_DEFINED): a contrast CLEARS when all 5 seeds
    agree in sign AND a paired two-sided t-test on the per-seed differences gives |t| > 2.776 at
    df=4, in BOTH units -- percent-closed AND raw gap, conjunctively.
  * SPREAD is sd/sqrt(5), NOT max-minus-min, which is anti-monotone in n and would punish adding
    seeds. Arm A's grade stands on max-minus-min only because it was frozen there.
  * the EQUIVALENCE BOUND (AMENDMENT_1): DURATION_BUYS_NOTHING needs POSITIVE evidence of smallness
    -- the 95 percent CI must lie ENTIRELY within 3.00 points / 0.0135 gap, in both units. A mere
    failure to clear is INDETERMINATE_UNDERPOWERED, which TAKES PRECEDENCE and kills nothing.
  * the COVERAGE CONTROL (AMENDMENT_6 as re-specified by 7's third defect and 8D): the duration
    contrast's DEFAULT label is DURATION_PLUS_COVERAGE. The control can only UPGRADE it by landing
    INSIDE the equivalence bound -- failing to detect a coverage effect is not evidence of none.
  * the frameshift cells are SCORED and NOT GRADED (AMENDMENT_3): the band carries a constant null
    offset every arm inherits for free, so a positive band is not by itself frame sensitivity.

PERCENT-CLOSED NEEDS THE CEILING, WHICH THE KERNEL'S SUMMARY DROPS. `(null - model) / (null -
ceiling) * 100` is per seed against THAT seed's own chain and ceiling, and `cds_cond_results.json`
carries model and null but not the ceiling -- so grading needs the RAW per-arm files pulled with
`pull <slug> <dir> --pattern 'arm_.*\\.json'`, not just the summary. That is why Arm A's raw grid was
committed in the first place.

  self-check : uv run python scripts/grade_cds_cond_arm_b.py --self-check
  grade      : uv run python scripts/grade_cds_cond_arm_b.py --link1-grid A.json --link3-grid B.json

Exit 0 graded / 2 inputs unusable / 3 the self-check failed.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ARM_A_GRID = ROOT / "wiki" / "glm_cds_cond_matched_raw_grid_2026-12-13.json"
SEEDS = [7, 11, 13, 17, 19]
PRIMARY_MODE = "codon"
T_CRIT_DF4 = 2.776
#: AMENDMENT_1, derived rather than asserted: 3.00 points is three-quarters of what conditioning
#: itself bought, and the gap bound is 3.00 x the MEASURED gap-per-point ratio 0.004487.
EQUIV_POINTS = 3.00
EQUIV_GAP = 0.0135


def cell(grid: dict, arm: str, natural_set: str, seed: int, mode: str = PRIMARY_MODE) -> dict:
    key = "%s|%s|%d" % (arm, natural_set, seed)
    if key not in grid:
        raise SystemExit("REFUSE: grid has no cell %r. Grading a partial grid would report a "
                         "contrast computed on whichever seeds happened to land." % key)
    return grid[key][mode]


def percent_closed(e: dict) -> float:
    """Per seed, against THAT seed's own chain and ceiling. The bar's basis, not a re-derivation."""
    denom = e["null"] - e["ceiling"]
    if denom == 0:
        raise SystemExit("REFUSE: null equals ceiling, so percent-closed has no denominator")
    return (e["null"] - e["model"]) / denom * 100.0


def raw_gap(e: dict) -> float:
    """model minus its OWN seed-matched null. LOWER IS BETTER, so a NEGATIVE gap beats the chain."""
    return e["model"] - e["null"]


def paired(diffs: list[float]) -> dict:
    """Paired two-sided t on the per-seed differences, with the bar's own spread definition."""
    n = len(diffs)
    mean = sum(diffs) / n
    var = sum((d - mean) ** 2 for d in diffs) / (n - 1)
    sd = math.sqrt(var)
    se = sd / math.sqrt(n)                      # THE BAR'S SPREAD. Not max-minus-min.
    t = mean / se if se else float("inf") if mean else 0.0
    try:
        from scipy import stats
        p = float(2 * stats.t.sf(abs(t), n - 1))
    except Exception:
        p = None                                # the decision rests on |t| > 2.776, not on p
    half = T_CRIT_DF4 * se
    return {"n": n, "per_seed": [round(d, 6) for d in diffs], "mean": mean, "sd": sd, "se": se,
            "t": t, "p_two_sided": p, "ci95": [mean - half, mean + half],
            "all_same_sign": all(d > 0 for d in diffs) or all(d < 0 for d in diffs),
            "clears_t": abs(t) > T_CRIT_DF4,
            "spread_definition": "sd/sqrt(n); max-minus-min is NOT used"}


def contrast(grid_a: dict, arm_a: str, grid_b: dict, arm_b: str, natural_set="cds") -> dict:
    """arm_a (in grid_a) MINUS arm_b (in grid_b), per seed, in BOTH units."""
    pts, gaps = [], []
    for s in SEEDS:
        ca, cb = cell(grid_a, arm_a, natural_set, s), cell(grid_b, arm_b, natural_set, s)
        pts.append(percent_closed(ca) - percent_closed(cb))
        gaps.append(raw_gap(ca) - raw_gap(cb))
    points, gap = paired(pts), paired(gaps)
    return {
        "minuend": arm_a, "subtrahend": arm_b, "natural_set": natural_set,
        "points": points, "gap": gap,
        # CONJUNCTIVE IN BOTH UNITS, inherited from Arm A's Amendment 3 and retained because it
        # earned its place: the base frame-band contrast cleared in points and failed in gaps.
        "CLEARS_THE_STANDARD": bool(points["all_same_sign"] and gap["all_same_sign"]
                                    and points["clears_t"] and gap["clears_t"]),
        "WITHIN_EQUIVALENCE_BOUND": bool(
            abs(points["ci95"][0]) <= EQUIV_POINTS and abs(points["ci95"][1]) <= EQUIV_POINTS
            and abs(gap["ci95"][0]) <= EQUIV_GAP and abs(gap["ci95"][1]) <= EQUIV_GAP),
    }


def self_check() -> int:
    """Reproduce Arm A's ATTRIBUTION contrast from the committed grid: 5/5 and p = 0.0098.

    This is the only way to know the arithmetic here matches the arithmetic that produced the
    numbers the bar was written around. A grader that cannot reproduce the one contrast already in
    the record cannot be trusted with the one that is not.
    """
    grid = json.loads(ARM_A_GRID.read_text(encoding="utf-8"))["grid"]
    c = contrast(grid, "finetuned", grid, "finetuned_bare_padmasked")
    print(json.dumps({"attribution_contrast": c}, indent=1, default=float))
    ok = True
    if not c["points"]["all_same_sign"]:
        print("SELF-CHECK FAILED: the attribution contrast is not 5/5 in points", file=sys.stderr)
        ok = False
    p = c["points"]["p_two_sided"]
    if p is None or abs(p - 0.0098) > 0.0005:
        print("SELF-CHECK FAILED: p = %r, the record says 0.0098" % p, file=sys.stderr)
        ok = False
    mean = c["points"]["mean"]
    if abs(mean - 4.28) > 0.15:
        print("SELF-CHECK FAILED: conditioning effect %.4f, the record says 4.28 points" % mean,
              file=sys.stderr)
        ok = False
    print("\nSELF-CHECK: %s" % ("the arithmetic reproduces the committed contrast" if ok
                                else "DOES NOT REPRODUCE"))
    return 0 if ok else 3


def grade(g1: dict, g3: dict) -> dict:
    """The duration contrast, its label, and the outcome ladder with its own precedence."""
    duration = contrast(g3, "finetuned", g1, "finetuned")
    base_rel = contrast(g1, "base", g3, "finetuned")
    out = {"record": "glm-cds-cond-arm-b-grade", "duration_contrast": duration,
           "base_minus_cond_at_full": base_rel}

    # The coverage control decides what the duration contrast may be CALLED.
    try:
        coverage = contrast(g1, "finetuned_shuffled_slice", g1, "finetuned")
        out["coverage_control"] = coverage
        out["duration_label"] = ("DURATION" if coverage["WITHIN_EQUIVALENCE_BOUND"]
                                 else "DURATION_PLUS_COVERAGE")
        out["why_that_label"] = (
            "the coverage control's sorted-vs-shuffled contrast lands inside the equivalence bound, "
            "so WHICH sequences the cap reached does not measurably matter at matched duration"
            if coverage["WITHIN_EQUIVALENCE_BOUND"] else
            "DURATION_PLUS_COVERAGE is the DEFAULT and the control did not land inside the "
            "equivalence bound. Failing to detect a coverage effect is not evidence of none, so the "
            "contrast moves gradient steps AND corpus coverage together and is reported as such.")
    except SystemExit as exc:
        out["coverage_control"] = {"error": str(exc)}
        out["duration_label"] = "DURATION_PLUS_COVERAGE"
        out["why_that_label"] = ("the coverage control is absent, so the default label stands; it "
                                 "can only ever be UPGRADED by the control, never by its absence")

    # THE LADDER. INDETERMINATE_UNDERPOWERED precedes DURATION_BUYS_NOTHING wherever both could read.
    if duration["CLEARS_THE_STANDARD"]:
        helps = duration["points"]["mean"] > 0
        if not helps:
            out["OUTCOME"] = "DURATION_ACTIVELY_HURTS"
            out["reading"] = ("the full-duration model is measurably WORSE. The lever is the "
                              "OBJECTIVE or the corpus, not the budget; diagnose before spending "
                              "further and do NOT re-run longer.")
        elif base_rel["CLEARS_THE_STANDARD"]:
            out["OUTCOME"] = "DURATION_HELPS_BUT_NOT_ENOUGH"
            out["reading"] = ("more training genuinely helps and still does not reach "
                              "not-training-at-all. Both facts are real and must be reported "
                              "together. Report the slope and stop.")
        else:
            out["OUTCOME"] = "DURATION_CLOSES_THE_GAP_TO_BASE"
            out["reading"] = ("the deficit to the untrained model was a duration artifact. The "
                              "fine-tuning direction is LIVE; whether it EXCEEDS base is a new arm.")
    elif duration["WITHIN_EQUIVALENCE_BOUND"]:
        out["OUTCOME"] = "DURATION_BUYS_NOTHING"
        out["reading"] = ("positive evidence of smallness: the 95 percent CI lies entirely inside "
                          "the equivalence bound in both units. Per R7 the kill must be recorded "
                          "with its SCOPE and its REVIVAL CONDITION -- it is not a claim about "
                          "fine-tuning in general.")
    else:
        out["OUTCOME"] = "INDETERMINATE_UNDERPOWERED"
        out["reading"] = ("the CI spans both nothing and something, so the run cannot distinguish a "
                          "null duration effect from a real one. This says NOTHING about duration "
                          "and specifically kills NOTHING. The direction stays open.")
    out["frameshift_cells"] = ("SCORED, NOT GRADED (AMENDMENT_3): the band carries a constant null "
                               "offset every arm inherits, so a positive band is not by itself "
                               "evidence of frame sensitivity.")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--self-check", action="store_true")
    ap.add_argument("--link1-grid", default=None)
    ap.add_argument("--link3-grid", default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.self_check:
        return self_check()
    if not (a.link1_grid and a.link3_grid):
        print("REFUSE: grading needs --link1-grid and --link3-grid (or --self-check)",
              file=sys.stderr)
        return 2

    def _g(p):
        d = json.loads(Path(p).read_text(encoding="utf-8"))
        return d["grid"] if "grid" in d else d
    res = grade(_g(a.link1_grid), _g(a.link3_grid))
    print(json.dumps(res, indent=1, default=float))
    if a.out:
        Path(a.out).write_text(json.dumps(res, indent=1, default=float) + "\n", encoding="utf-8")
        print("\nwrote %s" % a.out)
    print("\nOUTCOME: %s  (duration label: %s)" % (res["OUTCOME"], res["duration_label"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
