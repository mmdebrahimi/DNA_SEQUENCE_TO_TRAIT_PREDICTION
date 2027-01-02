"""Score the duration curve against the reading registered BEFORE its data existed.

Written while the run is still training, deliberately: a bar frozen in prose is weaker than a bar
frozen in code, and writing the scorer blind is what stops the analysis being improvised after the
numbers are seen. Every condition below is transcribed literally from
wiki/duration_curve_preregistration_2026-12-31.json -- not re-derived.

TWO READOUTS. The PRIMARY is the oracle score and it alone decides the verdict. The SECONDARY is the
6-mer profile distance, added by the addendum, and it can only corroborate or diverge -- a moving
distance can never rescue a flat score.

A GAP IN MY OWN PRE-REGISTRATION, found by writing this and NOT papered over: the five registered
conditions are NOT exhaustive. A curve that rises monotonically but by less than the resolvable
0.0308 matches none of them -- it is not CLOSES, not HELPS (the delta bar fails), not HURTS, and not
FLAT (FLAT additionally requires no monotone trend). Rather than silently snapping such a result to
the nearest neighbour, this returns UNCLASSIFIED_BY_THE_PREREGISTRATION and reports the numbers. A
pre-registration that cannot classify an outcome should say so out loud.
"""
from __future__ import annotations

import argparse
import json
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

# Transcribed from the frozen artifact. Do not recompute these.
FOURMER_NULL = 0.2073           # DURATION_CLOSES_THE_GAP target
RESOLVABLE = 0.0308             # smallest_resolvable_change
SLOPE_REACHABLE = 0.00045       # per 1000 steps; the 10x-training bar
BASELINE_36K = 0.0631           # run A, the curve's first point
EXPECTED_STEPS = (36000, 54000, 72000, 90000, 108000)
DRAWS_REQUIRED = 8              # the addendum's named invalidator
SATURATION_RATIO = 1.05         # below this the distance proxy is saturated, not good


def fit_slope_per_1000(steps: list[int], rho: list[float]) -> float:
    """Least-squares slope of rho on steps, expressed per 1000 steps."""
    n = len(steps)
    mx, my = statistics.fmean(steps), statistics.fmean(rho)
    num = sum((x - mx) * (y - my) for x, y in zip(steps, rho))
    den = sum((x - mx) ** 2 for x in steps)
    return (num / den) * 1000.0 if den else 0.0


def is_monotone(rho: list[float]) -> bool:
    up = all(b > a for a, b in zip(rho, rho[1:]))
    down = all(b < a for a, b in zip(rho, rho[1:]))
    return up or down


def primary_verdict(points: dict[int, float]) -> tuple[str, dict]:
    """The frozen ladder, ordered, first match wins. Conditions transcribed, not re-derived."""
    steps = sorted(points)
    rho = [points[s] for s in steps]
    last, first = points[max(steps)], points[min(steps)]
    delta = last - first
    slope = fit_slope_per_1000(steps, rho)
    facts = {"first_step": min(steps), "last_step": max(steps),
             "first_rho": round(first, 4), "last_rho": round(last, 4),
             "delta": round(delta, 4), "slope_per_1000_steps": round(slope, 5),
             "monotone": is_monotone(rho),
             "all_within_resolvable_of_baseline":
                 all(abs(r - BASELINE_36K) <= RESOLVABLE for r in rho)}

    if last >= FOURMER_NULL:
        return "DURATION_CLOSES_THE_GAP", facts
    if delta >= RESOLVABLE and slope >= SLOPE_REACHABLE:
        return "DURATION_HELPS_AND_EXTRAPOLATES_TO_REACHABLE", facts
    if delta >= RESOLVABLE and slope < SLOPE_REACHABLE:
        return "DURATION_HELPS_BUT_NOT_ENOUGH", facts
    if facts["all_within_resolvable_of_baseline"] and not facts["monotone"]:
        return "DURATION_IS_FLAT", facts
    if delta <= -RESOLVABLE:
        return "DURATION_HURTS", facts
    return "UNCLASSIFIED_BY_THE_PREREGISTRATION", facts


def secondary_verdict(points: dict[int, float], dists: dict[int, float],
                      ratios: dict[int, float]) -> tuple[str, dict]:
    """The addendum's second instrument. Corroborates or diverges; never decides."""
    steps = sorted(points)
    rho = [points[s] for s in steps]
    dist = [dists[s] for s in steps]
    rho_moved = abs(rho[-1] - rho[0]) >= RESOLVABLE
    # a distance change is "real" if it exceeds the smallest gap between adjacent rungs
    dist_moved = abs(dist[-1] - dist[0]) >= 0.010
    saturated = [s for s in steps if ratios.get(s, 9.9) < SATURATION_RATIO]
    facts = {"rho_moved": rho_moved, "distance_moved": dist_moved,
             "first_distance": round(dist[0], 5), "last_distance": round(dist[-1], 5),
             "saturated_checkpoints": saturated}
    if saturated:
        return "SECONDARY_SATURATED_AT_SOME_CHECKPOINTS", facts
    if not rho_moved and not dist_moved:
        return "BOTH_FLAT", facts
    if rho_moved and dist_moved and (rho[-1] - rho[0]) * (dist[0] - dist[-1]) > 0:
        # NOTE added 2027-01-02, after the shuffled-label control was scored. This verdict says the
        # two readouts MOVED TOGETHER. It does NOT say the distance is evidence about CONDITIONING,
        # and on 2026-12-31 it was cited as if it were. Measured: the control's distance fell 0.1620
        # against this arm's 0.0183 -- 8.9x further -- so the distance tracks DURATION and does not
        # discriminate the arms. The logic here is not defective (run on the control it correctly
        # returns INSTRUMENTS_DIVERGE); the string is left unchanged because editing a frozen bar's
        # output after seeing a later result is the move this project refuses. See
        # wiki/control_arm_result_2027-01-02.json.
        return "TWO_INSTRUMENTS_AGREE", facts
    return "INSTRUMENTS_DIVERGE", facts


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--points", required=True,
                    help='JSON: {"36000": {"rho":..,"se":..,"n_draws":..,'
                         '"distance":..,"ratio":..}, ...}')
    ap.add_argument("--out", required=True)
    ap.add_argument("--allow-missing-secondary", action="store_true")
    a = ap.parse_args()

    raw = json.loads(Path(a.points).read_text(encoding="utf-8"))
    pts = {int(k): v for k, v in raw.items()}

    missing = [s for s in EXPECTED_STEPS if s not in pts]
    if missing:
        print("REFUSE: missing checkpoints %s; the registered ladder reads a five-point curve."
              % missing)
        return 3
    thin = {s: pts[s].get("n_draws") for s in pts if pts[s].get("n_draws", 0) < DRAWS_REQUIRED}
    if thin:
        print("REFUSE: %s have fewer than %d draws. The pre-registration NAMES this as an "
              "invalidator: one draw carries a 0.0817 resolvable difference, 2.7x the whole effect."
              % (thin, DRAWS_REQUIRED))
        return 3

    rho = {s: pts[s]["rho"] for s in pts}
    verdict, facts = primary_verdict(rho)
    print("  PRIMARY (the oracle score -- this alone decides)")
    for s in sorted(rho):
        print("    step %6d  rho %+.4f +- %.4f" % (s, rho[s], pts[s].get("se", float("nan"))))
    print("    delta %+.4f (bar %.4f) | slope %+.5f per 1000 (bar %.5f) | monotone %s"
          % (facts["delta"], RESOLVABLE, facts["slope_per_1000_steps"], SLOPE_REACHABLE,
             facts["monotone"]))
    print("  -> %s" % verdict)

    sec, sec_facts = None, None
    have_sec = all("distance" in pts[s] for s in pts)
    if have_sec:
        dists = {s: pts[s]["distance"] for s in pts}
        ratios = {s: pts[s].get("ratio", 9.9) for s in pts}
        sec, sec_facts = secondary_verdict(rho, dists, ratios)
        print("  SECONDARY (6-mer distance -- corroborates, never decides)")
        for s in sorted(dists):
            print("    step %6d  distance %.5f  ratio %.2f" % (s, dists[s], ratios[s]))
        print("  -> %s" % sec)
    elif not a.allow_missing_secondary:
        print("REFUSE: the addendum registered a second readout; supply 'distance' per checkpoint "
              "or pass --allow-missing-secondary to record that it was deliberately skipped.")
        return 3

    rec = {
        "record": "duration-curve-scored-2026-12-31",
        "primary_verdict": verdict, "primary_facts": facts,
        "secondary_verdict": sec, "secondary_facts": sec_facts,
        "points": {str(k): v for k, v in pts.items()},
        "bars_transcribed_from_the_frozen_artifact": {
            "fourmer_null": FOURMER_NULL, "resolvable": RESOLVABLE,
            "slope_reachable_per_1000": SLOPE_REACHABLE, "baseline_36k": BASELINE_36K,
            "draws_required": DRAWS_REQUIRED},
        "scorer_written_before_the_data_existed": True,
        "the_gap_I_found_in_my_own_preregistration": (
            "the five registered conditions are NOT exhaustive. A curve rising monotonically by less "
            "than 0.0308 matches none of them, so this scorer returns "
            "UNCLASSIFIED_BY_THE_PREREGISTRATION rather than snapping it to the nearest neighbour."),
        "what_the_secondary_cannot_do": (
            "a moving distance cannot rescue a flat score. The bar is the oracle score; the distance "
            "is a proxy for it, never a substitute."),
    }
    Path(a.out).write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    print("-> %s" % a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
