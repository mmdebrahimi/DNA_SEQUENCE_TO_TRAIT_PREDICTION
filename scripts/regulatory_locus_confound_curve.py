"""How much confound is there to remove, as a function of locus size? Measured, with its null.

WHY THIS EXISTS. On 2026-11-30 the regulatory arm produced its first number and the number
diagnosed the bar: at the 500 kb grouping its own 30-row floor forces, de-confounding moved the best
baseline from pooled 0.2958 to within-locus 0.2884 (-0.0074), and the locus-label-shuffled null --
which randomizes only the grouping -- landed at 0.2976 against its own pooled 0.2958 (+0.0018). So
destroying the grouping did not change the statistic, which means the conditioning was doing almost
nothing. That left one question unanswered and it is the one that decides what to do next:

    IS THERE ANY LOCUS SIZE AT WHICH THIS SUBSTRATE HAS A REAL LOCUS MAIN EFFECT TO CANCEL?

If the answer is no at every scale, the bar's conditioning premise is simply wrong for lentiMPRA and
no regrouping rescues it. If the answer is yes at some finer scale, then the floor and the
de-confounding purpose are in a quantified tension and the fix direction is a substrate with more
elements per region, not a different statistic. Either answer is decision-bearing; neither needs a
model, a GPU, or any new data.

THE STATISTIC, AND THE TRAP IT WALKS INTO IF TAKEN RAW. The natural measure is eta-squared: the
fraction of activity variance explained by locus means. But eta-squared RISES MECHANICALLY WITH THE
NUMBER OF GROUPS -- with 32,379 groups over 98,332 points, group means fit noise, and at the limit of
one element per group it is exactly 1.0 with no structure whatsoever. A raw eta-squared curve would
therefore show "more confound at finer scales" even on data with no spatial structure at all, which
is the recorded trap of a statistic that is partly a function of the DESIGN rather than the data.

So every rung is reported against a SIZE-MATCHED SHUFFLED NULL: the same number of groups with the
same group-size distribution, membership randomized. The honest quantity is the EXCESS over that
null, and the raw value is reported beside it so the inflation is visible rather than hidden.

WHAT THIS DOES NOT DO. It measures the CONFOUND available to cancel. It says nothing about whether a
predictor explains within-locus variation, which is the arm's actual question, and it is not a model
score. It also cannot tell you that a scale with real confound is USABLE -- that depends on the
floor, so each rung carries how much of the substrate would survive it.
"""

from __future__ import annotations

import argparse
import json
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

SCHEMA = "regulatory-locus-confound-curve-v1"
BAR_PATH = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"

#: Finest to coarsest. Spans two orders of magnitude so a real spatial scale cannot hide between
#: rungs, and includes the 500 kb rung the 2026-11-30 run actually used so the two are comparable.
LADDER_BP = (10_000, 25_000, 50_000, 100_000, 250_000, 500_000, 1_000_000, 5_000_000)

#: Draws for the size-matched shuffled null at each rung. The null is cheap (a permutation plus a
#: group-mean pass), so this is generous enough to quote a maximum rather than only a mean.
NULL_DRAWS = 50


class CurveError(RuntimeError):
    pass


def eta_squared(y: np.ndarray, group_index: np.ndarray, n_groups: int) -> float:
    """Fraction of variance in `y` explained by group means. 0 = no group structure, 1 = all of it.

    Computed by summing within-group deviations rather than looping over groups, so the cost is one
    pass regardless of how many groups a rung has.
    """
    total = float(np.sum((y - y.mean()) ** 2))
    if total <= 0.0:
        raise CurveError("activity has zero total variance; eta-squared is undefined")
    sums = np.bincount(group_index, weights=y, minlength=n_groups)
    counts = np.bincount(group_index, minlength=n_groups)
    nonempty = counts > 0
    means = np.zeros(n_groups, dtype=float)
    means[nonempty] = sums[nonempty] / counts[nonempty]
    between = float(np.sum(counts[nonempty] * (means[nonempty] - y.mean()) ** 2))
    return between / total


def size_matched_null(y: np.ndarray, counts: np.ndarray, draws: int, seed: int) -> dict:
    """Eta-squared under the SAME group-size distribution with membership randomized.

    This is the control that makes the curve readable. It holds the design -- group count and group
    sizes -- exactly fixed and destroys only the spatial assignment, so whatever it reports is the
    part of eta-squared that the DESIGN produces on its own.
    """
    rng = np.random.default_rng(seed)
    n_groups = len(counts)
    index = np.repeat(np.arange(n_groups), counts)
    if len(index) != len(y):
        raise CurveError("size-matched index has %d slots for %d values" % (len(index), len(y)))
    values = []
    for _ in range(draws):
        shuffled = rng.permutation(y)
        values.append(eta_squared(shuffled, index, n_groups))
    return {"draws": draws, "mean": float(np.mean(values)), "max": float(np.max(values)),
            "min": float(np.min(values))}


def rung(rows: list[dict], bin_bp: int, floor: int, draws: int, seed: int) -> dict:
    """One locus size: observed eta-squared, its size-matched null, and floor survivability."""
    keys = [(r["chrom"], r["start"] // bin_bp) for r in rows]
    order = {k: i for i, k in enumerate(sorted(set(keys)))}
    index = np.fromiter((order[k] for k in keys), dtype=np.int64, count=len(keys))
    y = np.fromiter((r["activity"] for r in rows), dtype=float, count=len(rows))
    n_groups = len(order)
    counts = np.bincount(index, minlength=n_groups)

    observed = eta_squared(y, index, n_groups)
    null = size_matched_null(y, counts, draws, seed)
    clearing = int(np.sum(counts >= floor))
    rows_in_clearing = int(np.sum(counts[counts >= floor]))

    return {
        "bin_bp": bin_bp,
        "n_loci": n_groups,
        "median_rows_per_locus": int(np.median(counts)),
        "eta_squared_observed": round(observed, 6),
        "eta_squared_null_mean": round(null["mean"], 6),
        "eta_squared_null_max": round(null["max"], 6),
        "excess_over_null": round(observed - null["mean"], 6),
        "exceeds_null_max": bool(observed > null["max"]),
        "n_loci_clearing_floor": clearing,
        "n_rows_in_clearing_loci": rows_in_clearing,
        "floor_coverage": round(rows_in_clearing / len(rows), 4),
    }


def classify(curve: list[dict], floor_coverage_rule: float = 0.50) -> dict:
    """Name the outcome from the curve. Vocabulary frozen before any number is read."""
    usable = [r for r in curve if r["floor_coverage"] > floor_coverage_rule]
    with_confound = [r for r in curve if r["exceeds_null_max"]]
    usable_with_confound = [r for r in usable if r["exceeds_null_max"]]

    if not with_confound:
        verdict = "NO_LOCUS_CONFOUND_AT_ANY_SCALE"
    elif usable_with_confound:
        verdict = "CONFOUND_AND_FLOOR_COMPATIBLE"
    else:
        verdict = "CONFOUND_ONLY_BELOW_THE_FLOOR"

    return {
        "verdict": verdict,
        "vocabulary_frozen_before_any_number": [
            "NO_LOCUS_CONFOUND_AT_ANY_SCALE",
            "CONFOUND_AND_FLOOR_COMPATIBLE",
            "CONFOUND_ONLY_BELOW_THE_FLOOR",
        ],
        "floor_coverage_rule": floor_coverage_rule,
        "scales_with_confound_above_null_max": [r["bin_bp"] for r in with_confound],
        "scales_clearing_the_coverage_rule": [r["bin_bp"] for r in usable],
        "scales_satisfying_both": [r["bin_bp"] for r in usable_with_confound],
        "what_each_verdict_means": {
            "NO_LOCUS_CONFOUND_AT_ANY_SCALE": (
                "the bar's conditioning premise does not hold on this substrate at any probed "
                "scale; no regrouping rescues it and the arm needs a different substrate or a "
                "different question"
            ),
            "CONFOUND_AND_FLOOR_COMPATIBLE": (
                "some locus size both has a real main effect to cancel and keeps most of the "
                "substrate above the floor; the 2026-11-30 inertness was a consequence of the "
                "SELECTED scale, not of the substrate"
            ),
            "CONFOUND_ONLY_BELOW_THE_FLOOR": (
                "a real main effect exists only at scales where the 30-row floor discards most of "
                "the substrate, so the floor and the de-confounding purpose are in measured "
                "tension and the fix is more elements per region, not another statistic"
            ),
        },
    }


def self_check() -> int:
    # A substrate with REAL group structure must beat its size-matched null.
    rng = np.random.default_rng(3)
    structured, index_s = [], []
    for g in range(40):
        level = float(g)
        for _ in range(30):
            structured.append(level + rng.normal(0, 0.2))
            index_s.append(g)
    y_s = np.asarray(structured)
    idx_s = np.asarray(index_s)
    counts_s = np.bincount(idx_s, minlength=40)
    obs_s = eta_squared(y_s, idx_s, 40)
    null_s = size_matched_null(y_s, counts_s, draws=20, seed=1)
    assert obs_s > null_s["max"], "real group structure must exceed its null (%f vs %f)" % (
        obs_s, null_s["max"])
    assert obs_s > 0.9, "this fixture is almost pure between-group variance, got %f" % obs_s

    # A substrate with NO group structure must NOT beat its null -- the trap this control exists for.
    y_n = rng.normal(0, 1, 1200)
    idx_n = np.repeat(np.arange(40), 30)
    obs_n = eta_squared(y_n, idx_n, 40)
    null_n = size_matched_null(y_n, np.bincount(idx_n, minlength=40), draws=20, seed=2)
    assert not (obs_n > null_n["max"]), (
        "structureless data beat its own null, so the control is not controlling: %f vs %f"
        % (obs_n, null_n["max"]))

    # And the inflation the control exists to expose must be VISIBLE: many tiny groups push raw
    # eta-squared high on the SAME structureless data.
    idx_tiny = np.repeat(np.arange(600), 2)
    obs_tiny = eta_squared(y_n, idx_tiny, 600)
    assert obs_tiny > obs_n * 2, (
        "raw eta-squared must inflate with group count on structureless data, else the trap this "
        "script is built around does not exist here: %f vs %f" % (obs_tiny, obs_n))
    null_tiny = size_matched_null(y_n, np.bincount(idx_tiny, minlength=600), draws=20, seed=4)
    assert not (obs_tiny > null_tiny["max"]), "the null must absorb that inflation, got %f vs %f" % (
        obs_tiny, null_tiny["max"])

    try:
        eta_squared(np.ones(10), np.zeros(10, dtype=np.int64), 1)
    except CurveError:
        pass
    else:
        raise AssertionError("zero-variance activity must be refused, not divided by")

    fake = [{"bin_bp": 1000, "exceeds_null_max": False, "floor_coverage": 0.9},
            {"bin_bp": 2000, "exceeds_null_max": False, "floor_coverage": 0.9}]
    assert classify(fake)["verdict"] == "NO_LOCUS_CONFOUND_AT_ANY_SCALE"
    fake[0]["exceeds_null_max"] = True
    assert classify(fake)["verdict"] == "CONFOUND_AND_FLOOR_COMPATIBLE"
    fake[0]["floor_coverage"] = 0.01
    fake[1]["floor_coverage"] = 0.9
    assert classify(fake)["verdict"] == "CONFOUND_ONLY_BELOW_THE_FLOOR"
    print("self-check OK: eta-squared, the size-matched null, the inflation it absorbs, classify")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--bar", default=str(BAR_PATH))
    parser.add_argument("--out")
    parser.add_argument("--draws", type=int, default=NULL_DRAWS)
    parser.add_argument("--seed", type=int, default=20261201)
    parser.add_argument("--self-check", action="store_true")
    args = parser.parse_args(argv)

    if args.self_check:
        return self_check()

    bar = json.loads(Path(args.bar).read_text(encoding="utf-8"))
    floor = int(bar["primary_measurement"]["minimum_rows_per_locus"])

    # Reuse the loader that already owns this join rather than writing a second reader of the same
    # files (R21): one definition of how an element reaches its hg38 coordinate.
    first_score = __import__("regulatory_arm_first_score")
    rows = first_score.load_rows()
    print("elements with activity, joined : %d" % len(rows))

    curve = []
    for bin_bp in LADDER_BP:
        r = rung(rows, bin_bp, floor, args.draws, args.seed)
        curve.append(r)
        print("%9d bp | loci %6d | med rows %4d | eta2 %.4f | null %.4f (max %.4f) | "
              "excess %+.4f | >null_max %-5s | floor cov %.4f"
              % (r["bin_bp"], r["n_loci"], r["median_rows_per_locus"], r["eta_squared_observed"],
                 r["eta_squared_null_mean"], r["eta_squared_null_max"], r["excess_over_null"],
                 r["exceeds_null_max"], r["floor_coverage"]), flush=True)

    verdict = classify(curve)
    report = {
        "schema": SCHEMA,
        "date": "2026-12-01",
        "question": ("Is there any locus size at which this substrate has a real locus main effect "
                     "to cancel, and is any such scale compatible with the bar's 30-row floor?"),
        "why": ("The 2026-11-30 first score found the conditioning nearly inert at 500 kb. This "
                "asks whether that is a property of the SELECTED scale or of the substrate."),
        "bar": {"path": "wiki/regulatory_activity_acceptance_bar.json", "floor": floor,
                "read_only": True},
        "substrate": {"cell_type": first_score.CELL, "n_elements": len(rows)},
        "statistic": {
            "name": "eta-squared (fraction of activity variance explained by locus means)",
            "control": "size-matched shuffled null: same group count AND group-size distribution, "
                       "membership randomized",
            "why_the_control_is_load_bearing": (
                "eta-squared rises MECHANICALLY with group count -- at one element per group it is "
                "exactly 1.0 with no structure at all -- so a raw curve would report more confound "
                "at finer scales even on structureless data. The excess over a size-matched null "
                "is the part that is about the data rather than the design."
            ),
            "null_draws": args.draws,
            "seed": args.seed,
        },
        "curve": curve,
        **verdict,
        "honest_limits": [
            "This measures the CONFOUND AVAILABLE TO CANCEL. It says nothing about whether any "
            "predictor explains within-locus variation, which is the arm's actual question.",
            "One cell type (K562) and one assay. lentiMPRA activity is an episomal reporter "
            "readout, not endogenous function.",
            "Fixed-width bins are a crude proxy for a regulatory domain. A real domain definition "
            "(TADs, insulator boundaries) could carry structure that a bin boundary splits.",
            "eta-squared is a variance-explained measure and is not the Spearman-based statistic "
            "the bar uses, so the two are related in direction but not on one scale.",
            "A scale with confound above its null is not thereby USABLE: floor_coverage on each "
            "rung says how much of the substrate would survive the bar's 30-row floor there.",
        ],
    }

    print("\nVERDICT: %s" % report["verdict"])
    print("  scales with confound above null max : %s" % report["scales_with_confound_above_null_max"])
    print("  scales keeping >50%% of substrate    : %s" % report["scales_clearing_the_coverage_rule"])
    print("  scales satisfying BOTH              : %s" % report["scales_satisfying_both"])
    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
