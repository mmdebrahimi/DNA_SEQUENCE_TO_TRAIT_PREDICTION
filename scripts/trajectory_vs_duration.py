"""Which variance component does the duration curve's error bar use, and is it the one the
contrast varies?

The duration curve reports a rise of +0.0700 in target monotonicity between 36,000 and 108,000
training steps, with a combined standard error of 0.0133. That error bar is built from the spread
across SAMPLING DRAWS at a fixed checkpoint. But the five points of that curve are five
checkpoints of ONE training trajectory, so the claim "longer training raises the score" is a
claim about DURATION, while the thing that could produce the same observation without any
duration effect is TRAJECTORY -- this particular run drifting upward.

This module measures the trajectory component from data that already existed: three independently
seeded training runs of the same arm at the same 36,000 steps, scored on 2026-12-31 and committed
in wiki/human_design_run_set_2026-12-31.json. Each of those three carries exactly ONE sampling
draw, so their spread is run variance PLUS draw variance, and the draw component is separately
known from the eight-draw spread at that same checkpoint. Subtracting gives the run component.

It does NOT retract the rise. The rise is real within its trajectory, monotone across all five
checkpoints, with every checkpoint's own spread consistent with sampling noise, and corroborated
by two readouts that do not share the oracle's. What this adds is the denominator the headline
did not carry.
"""
from __future__ import annotations

import argparse
import json
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

RUN_SET = ROOT / "wiki" / "human_design_run_set_2026-12-31.json"
SPREAD = ROOT / "wiki" / "human_sampling_spread_2026-12-31.json"
CURVE = ROOT / "wiki" / "duration_curve_points_2026-12-31.json"
#: Steps whose difference IS the claim. Read from the curve, not retyped.
LO, HI = 36000, 108000
#: A normal sd estimated from n observations has se ~ sd / sqrt(2(n-1)). At n=3 that is sd/2,
#: which is why the upper bound below is so much wider than the point estimate -- the imprecision
#: is a property of having three runs, not of the method.
Z = 1.96


class DecompositionRefused(RuntimeError):
    """Raised instead of publishing a decomposition whose inputs do not support it."""


def conditioned_runs(run_set: dict) -> dict[int, float]:
    """The per-TRAINING-RUN monotonicity of the conditioned arm, keyed by seed.

    Selected on the manifest-derived `arm` field, never on the tag string: the control's tag
    differs only by a suffix, and a substring match would silently fold the shuffled arm into a
    spread that is supposed to describe the conditioned one."""
    out = {}
    for tag, rec in run_set["runs"].items():
        if rec.get("arm") != "conditioned":
            continue
        out[int(rec["seed"])] = rec["generated"]["target_monotonicity_spearman"]
    if len(out) < 2:
        raise DecompositionRefused(
            "need at least two independently seeded runs of the conditioned arm to say anything "
            "about run variance; found %d" % len(out))
    return out


def decompose(run_values: list[float], draw_sd: float, n_runs: int | None = None) -> dict:
    """Split the spread of SINGLE-DRAW run values into run and draw components.

    Each run value is one draw from one run, so its variance is var_run + var_draw. The draw
    component is measured separately at the same checkpoint, so the run component is the
    difference. A negative difference means the runs are no more spread than draws alone would
    make them -- reported as zero with the raw negative kept, because rounding it away would
    hide that the data are consistent with no run effect at all."""
    n = n_runs or len(run_values)
    sd_tot = statistics.stdev(run_values)
    var_raw = sd_tot ** 2 - draw_sd ** 2
    se_sd = sd_tot / math.sqrt(2 * (n - 1))
    sd_hi = sd_tot + Z * se_sd
    var_hi = sd_hi ** 2 - draw_sd ** 2
    return {
        "n_runs": n,
        "run_values": run_values,
        "sd_total_single_draw": round(sd_tot, 4),
        "range": round(max(run_values) - min(run_values), 4),
        "draw_sd_measured_separately": draw_sd,
        "var_run_raw": round(var_raw, 6),
        "sd_run_point_estimate": round(math.sqrt(var_raw), 4) if var_raw > 0 else 0.0,
        "se_of_the_sd_at_this_n": round(se_sd, 4),
        "sd_total_upper_95": round(sd_hi, 4),
        "sd_run_upper_95": round(math.sqrt(var_hi), 4) if var_hi > 0 else 0.0,
        "consistent_with_no_run_effect": var_raw <= 0,
    }


def qualify(rise: float, rise_se: float, dec: dict) -> dict:
    """Express the rise in each denominator, and say which one the claim needs."""
    pt, hi = dec["sd_run_point_estimate"], dec["sd_run_upper_95"]
    return {
        "rise": round(rise, 4),
        "in_draw_se": round(rise / rise_se, 1),
        "in_run_sd_point_estimate": round(rise / pt, 1) if pt > 0 else None,
        "in_run_sd_upper_95": round(rise / hi, 1) if hi > 0 else None,
        "the_denominator_the_claim_NEEDS": "run",
        "why": (
            "the five curve points are five checkpoints of ONE trajectory, so the error bar built "
            "from sampling draws measures a different thing from what the claim varies. A rise "
            "that is large against draw noise and small against trajectory noise is exactly what "
            "a single drifting run looks like."),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    rs = json.loads(RUN_SET.read_text(encoding="utf-8"))
    sp = json.loads(SPREAD.read_text(encoding="utf-8"))
    cv = json.loads(CURVE.read_text(encoding="utf-8"))

    runs = conditioned_runs(rs)
    draw_sd = sp["observed_sd"]
    lo, hi = cv[str(LO)], cv[str(HI)]
    rise = hi["rho"] - lo["rho"]
    rise_se = math.sqrt(lo["se"] ** 2 + hi["se"] ** 2)

    dec = decompose([runs[k] for k in sorted(runs)], draw_sd)
    q = qualify(rise, rise_se, dec)

    print("conditioned runs at %d steps (one draw each): %s" % (LO, dec["run_values"]))
    print("  sd across runs %.4f | draw sd at this checkpoint %.4f (measured separately)"
          % (dec["sd_total_single_draw"], draw_sd))
    print("  -> run component: point %.4f, upper 95%% at n=%d %.4f"
          % (dec["sd_run_point_estimate"], dec["n_runs"], dec["sd_run_upper_95"]))
    print("the rise %+.4f is %.1f draw-SE, %.1f run-SD (point), %.1f run-SD (upper bound)"
          % (rise, q["in_draw_se"], q["in_run_sd_point_estimate"], q["in_run_sd_upper_95"]))

    out = {
        "record": "trajectory-vs-duration-which-variance-the-error-bar-uses-v1",
        "verdict": ("THE_RISE_CLEARS_SAMPLING_NOISE_AND_IS_NOT_SEPARATED_FROM_TRAJECTORY_NOISE_"
                    "AT_WHAT_THREE_RUNS_CAN_BOUND"),
        "what_this_does_not_do": (
            "it does not retract the rise. The rise is monotone across five checkpoints, each "
            "checkpoint's own eight-draw spread is consistent with sampling noise, and two "
            "readouts that do not share the oracle's agree. This adds the denominator the "
            "headline did not carry; it removes nothing."),
        "between_training_run_decomposition": dec,
        "the_rise_in_each_denominator": q,
        "nothing_was_bought_for_this": (
            "the three runs were trained and scored on 2026-12-31 and committed in "
            "human_design_run_set_2026-12-31.json. This is arithmetic over data already owned."),
        "honest_limits": [
            "n=3, so the sd of the sd is half the sd itself; the upper bound is wide because "
            "three runs cannot bound a spread tightly, not because the method is weak.",
            "all three runs sit at 36,000 steps, so this bounds trajectory spread at the "
            "BASELINE and not at the endpoint. A second trajectory carried to 108,000 steps is "
            "what would test whether the rise itself replicates.",
            "the subtraction assumes the draw component measured at seed 0 applies to seeds 1 "
            "and 2; it is the only draw-spread measured at this checkpoint.",
            "a negative var_run would mean the runs are no more spread than draws alone; it is "
            "reported rather than clipped silently.",
        ],
        "inputs_read_not_retyped": {
            "runs": RUN_SET.name, "draw_sd": SPREAD.name, "curve": CURVE.name},
    }
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\n")
    print("wrote %s" % a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
