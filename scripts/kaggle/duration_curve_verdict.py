"""Apply the FROZEN duration-continuation outcome table to the measured curve.

WHY THIS EXISTS, AND WHY IT IS WRITTEN BEFORE THE THIRD POINT LANDS. The frozen table's
SATURATED_EARLY_STOP reads "the 3-point fit shows slope below the rate needed to reach +3.0 inside
the authorized budget" and does NOT name the fit's SHAPE in that sentence. That omission is
outcome-determinative: a line through l1 and l3 in STEP space extrapolates to the target in about
1.4 further links, while a saturating curve never reaches it. Choosing the shape after seeing l2
would be fitting the rule to the result, which is the optional stopping the table forbids in its own
first clause. So the shape is resolved here, from the bar, before the number exists.

THE SHAPE IS NOT A CHOICE -- THE BAR ALREADY MADE IT. `THE_POWER_FINDING_THAT_SIZES_THE_RUN` names
"secant_points_per_e_fold: 1.7572" with `secant_derivation: 4.507.../ln(13)`, and every budget in it
is a RATIO of step counts (plus_2_points_needs_ratio 3.121, plus_3 5.514). That is log-linear in
steps. Reproduced to 4 decimals from the two published points, so this is a re-derivation and not a
restatement.

THE ONE THING THIS REFUSES TO DO, and it is the load-bearing part. The curve's percent_closed values
and the bar's `l{1,3}_minus_base` comparisons are DIFFERENT QUANTITIES ON DIFFERENT SEED SETS, and
they sit close enough in value to look subtractable: the curve gives l3 = 10.3364 against
base = 11.3226, a difference of -0.9862, while the bar reports l3_minus_base = +0.1450 on "n=34
unexposed pre-registered seeds". Both are real; neither is the other. So this module computes the
SATURATION decision from the curve and REFUSES to compute CROSSES_BASE / PARITY / UNRESOLVED from
it, because those three each require a CI the curve does not carry. Same failure class the project
already recorded once, where a cross-organism 0.5805 was read against a within-organism 0.5718.
"""
from __future__ import annotations

import io
import json
import math
import sys
from pathlib import Path

BAR = "wiki/glm_cds_duration_continuation_bar_2026-12-24.json"
RESOLUTION_FLOOR_POINTS = 1.97   # bar: instrument_floor, CI half-width at n=34


class CurveRefusal(RuntimeError):
    pass


def load_bar(root: Path) -> dict:
    p = root / BAR
    if not p.is_file():
        raise CurveRefusal("REFUSE: the frozen bar is absent at %s. Every constant here is read "
                           "from it; restating them from prose is how a frozen bar drifts." % p)
    return json.loads(io.open(p, encoding="utf-8").read())


def secant_per_e_fold(points: dict[int, float]) -> float:
    """Gain per e-fold of step count, from the two EXTREME points.

    Two points define the secant the bar published; a third point does not change it, it TESTS it.
    Keeping this as the extremes rather than a least-squares fit is deliberate: the bar's 1.7572 is
    reproducible from it, so the published budget and this function agree by construction.
    """
    if len(points) < 2:
        raise CurveRefusal("REFUSE: a secant needs two points; got %d." % len(points))
    lo, hi = min(points), max(points)
    return (points[hi] - points[lo]) / math.log(hi / lo)


def curvature(points: dict[int, float]) -> dict:
    """Is the middle point ABOVE or BELOW the chord in log-step space?

    This is the whole question Stage 0 buys. Above the chord => concave => the gain arrived early and
    the remaining budget buys less than the secant promises (saturating). Below => convex =>
    accelerating. The sign is what the table's SATURATED_EARLY_STOP turns on.
    """
    if len(points) != 3:
        raise CurveRefusal("REFUSE: curvature needs exactly 3 points; got %d. With 2 points there "
                           "is no bend to measure and the secant is an ASSUMPTION -- which is the "
                           "stated weakness Stage 0 exists to remove." % len(points))
    lo, mid, hi = sorted(points)
    t = math.log(mid / lo) / math.log(hi / lo)
    chord = points[lo] + t * (points[hi] - points[lo])
    resid = points[mid] - chord
    return {"mid_steps": mid, "observed": points[mid], "chord_prediction": chord,
            "residual_points": resid,
            "shape": "concave_saturating" if resid > 0 else
                     ("convex_accelerating" if resid < 0 else "exactly_log_linear"),
            "per_e_fold_lower_leg": (points[mid] - points[lo]) / math.log(mid / lo),
            "per_e_fold_upper_leg": (points[hi] - points[mid]) / math.log(hi / mid)}


def steps_to_gain(from_steps: int, gain_points: float, per_e_fold: float) -> float:
    if per_e_fold <= 0:
        return float("inf")
    return from_steps * math.exp(gain_points / per_e_fold)


def saturation_verdict(points: dict[int, float], bar: dict) -> dict:
    """SATURATED_EARLY_STOP or not -- the ONLY curve-derived verdict this module will emit."""
    pf = bar["THE_POWER_FINDING_THAT_SIZES_THE_RUN"]
    authorized_max_steps = int(pf["plus_3_points_total_steps"])
    out = {"published_secant_per_e_fold": float(pf["secant_points_per_e_fold"]),
           "rederived_secant_per_e_fold": round(secant_per_e_fold(points), 4),
           "authorized_max_steps": authorized_max_steps,
           "resolution_floor_points": RESOLUTION_FLOOR_POINTS}
    if len(points) < 3:
        out["verdict"] = "AWAITING_THIRD_POINT"
        out["why"] = ("Only %d curve points exist. The table's SATURATED_EARLY_STOP is a 3-point "
                      "criterion; on 2 points log-linearity is ASSUMED and the bar says so itself "
                      "(THE_WEAKNESS_IN_THIS_ESTIMATE). No verdict." % len(points))
        return out
    c = curvature(points)
    out["curvature"] = c
    # The forward-looking rate is the UPPER leg, not the whole-range secant: what the remaining
    # budget buys is governed by the most recent segment, and using the full secant would carry the
    # early, cheap gain forward into a region it was not measured in.
    fwd = c["per_e_fold_upper_leg"]
    out["forward_rate_per_e_fold"] = round(fwd, 4)
    out["forward_rate_basis"] = ("upper leg (%d -> %d), not the full secant: the remaining budget is "
                                 "spent in the upper region, and reusing the full-range rate would "
                                 "carry early cheap gain into a region where it was not measured."
                                 % (c["mid_steps"], max(points)))
    hi = max(points)
    need = steps_to_gain(hi, RESOLUTION_FLOOR_POINTS, fwd)
    out["steps_needed_for_one_resolvable_increment"] = (None if need == float("inf")
                                                        else int(round(need)))
    if fwd <= 0 or need > authorized_max_steps:
        out["verdict"] = "SATURATED_EARLY_STOP"
        out["why"] = ("At the measured forward rate %.4f points/e-fold, moving even ONE resolvable "
                      "increment (%.2f points, the n=34 CI half-width) from %d steps needs %s steps, "
                      "past the authorized ceiling of %d. Report the asymptote; do not spend the "
                      "remainder." % (fwd, RESOLUTION_FLOOR_POINTS, hi,
                                      "infinite" if need == float("inf") else str(int(round(need))),
                                      authorized_max_steps))
    else:
        out["verdict"] = "CURVE_SUPPORTS_CONTINUATION"
        out["why"] = ("Forward rate %.4f points/e-fold reaches a resolvable increment by %d steps, "
                      "inside the authorized %d. The curve does NOT cancel the run. This is NOT a "
                      "result about base -- see refusal below." % (fwd, int(round(need)),
                                                                   authorized_max_steps))
    return out


def refuse_base_comparison_from_curve() -> str:
    return ("REFUSED_BY_DESIGN: CROSSES_BASE / PARITY_DURATION_DOES_NOT_CROSS / "
            "UNRESOLVED_UNDERPOWERED are NOT computable from these curve points. Each requires a "
            "CI95, and the curve carries none. The bar's own numbers show why subtracting is wrong: "
            "curve l3 10.3364 minus curve base 11.3226 is -0.9862, while the bar reports "
            "l3_minus_base as +0.1450 on n=34 unexposed pre-registered seeds. Two quantities, two "
            "seed sets, close enough in value to look subtractable. The base verdict comes from the "
            "paired comparison at the FINAL checkpoint, never from this fit.")


PUBLISHED_N_SEEDS = 45       # the l1/l3 levels in the bar
STAGE0_N_SEEDS = 23          # glm_cds_scoreonly_curve_kernel.py CDS_SEEDS default


def refuse_mixed_seed_sets(given_n: int) -> str:
    return ("REFUSE: a curve may not mix seed sets. The bar's l1 and l3 levels are means over %d "
            "SCORING seeds (PROVENANCE: glm-cds-scoreonly-a2 23 + glm-cds-scoreonly-b 22), while "
            "the Stage 0 kernel's CDS_SEEDS default is %d seeds. THE LEVEL ITSELF MOVES WITH THE "
            "SEED COUNT, which is measured, not feared: the same record's MOVED_SINCE_n23 reports "
            "l3 at 11.2958 on n=23 against 10.3364 on n=45, a 0.96-point shift -- larger than half "
            "the equivalence bound. So dropping an n=%d midpoint between two n=%d endpoints "
            "measures curvature that the seed count put there.\n"
            "        THE FIX IS ALREADY IN THE DESIGN: Stage 0 re-scores ALL THREE adapters "
            "(l1_6792, l2_61198, l3_88287) in ONE run on ONE seed set, so its own three levels are "
            "internally consistent. Pass all three from that artifact:\n"
            "        --l1=<v> --l2=<v> --l3=<v> --n-seeds=%d"
            % (PUBLISHED_N_SEEDS, STAGE0_N_SEEDS, given_n, PUBLISHED_N_SEEDS, given_n))


def load_points(argv: list[str], bar: dict) -> tuple[dict[int, float], int, str]:
    """Either the bar's published 2-point pair, or a self-consistent triple from ONE run."""
    flags = {}
    for a in argv:
        for k in ("--l1=", "--l2=", "--l3=", "--n-seeds="):
            if a.startswith(k):
                # NORMALISE THE HYPHEN. `"--n-seeds=".strip("-=")` yields "n-seeds", and the
                # lookup below asks for "n_seeds" -- so --n-seeds was silently never seen and the
                # triple path was unreachable. It failed SAFE (refusing rather than fitting on an
                # unknown seed count) but made the only correct invocation impossible. Found by
                # running it, and it is the same hyphen-vs-underscore mismatch this repo has been
                # bitten by before.
                flags[k.strip("-=").replace("-", "_")] = float(a.split("=", 1)[1])
    given = {k for k in ("l1", "l2", "l3") if k in flags}
    if not given:
        known = bar["WHAT_IS_ALREADY_KNOWN"]
        return ({6792: float(known["l1_6792_steps"]),
                 88287: float(known["l3_88287_steps"])}, PUBLISHED_N_SEEDS, "bar (published)")
    if given != {"l1", "l2", "l3"}:
        n = int(flags.get("n_seeds", STAGE0_N_SEEDS))
        raise CurveRefusal(refuse_mixed_seed_sets(n))
    if "n_seeds" not in flags:
        raise CurveRefusal("REFUSE: --n-seeds is required with a supplied triple. A level is only "
                           "comparable to another level at the same seed count, so the count is "
                           "part of the measurement and is not inferable from the values.")
    n = int(flags["n_seeds"])
    return ({6792: flags["l1"], 61198: flags["l2"], 88287: flags["l3"]}, n,
            "supplied triple, one run, n_seeds=%d" % n)


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    root = Path(".").resolve()
    bar = load_bar(root)
    try:
        points, n_seeds, source = load_points(argv, bar)
    except CurveRefusal as exc:
        print(str(exc))
        return 4
    rep = {"record": "cds-duration-curve-verdict", "points": points,
           "n_seeds": n_seeds, "points_source": source,
           "saturation": saturation_verdict(points, bar),
           "base_comparison": refuse_base_comparison_from_curve()}
    print(json.dumps(rep, indent=1))
    return 0 if rep["saturation"]["verdict"] != "SATURATED_EARLY_STOP" else 3


if __name__ == "__main__":
    raise SystemExit(main())
