"""Is the judge's score a FUNCTION of 6-mer distance alone, or does the SHAPE of the error matter?

The Markov curve gave six arms with a known oracle score each. The k-mer probe gives a way to
measure how far an arm's per-band 6-mer profile sits from the real one. Putting them together tests
something neither can alone: if score is a function of distance, the six rungs trace a curve, the
generator lands ON it, and the whole problem reduces to minimising one number. If the generator
lands OFF it, then WHICH 6-mers are wrong matters and not merely how wrong they are.

MEASUREMENT DISCIPLINE, and it is the reason this is a separate script rather than a join of two
artifacts: a profile distance GROWS as the sample shrinks, so distances measured at different n are
not comparable. The committed k-mer artifact used n=1920 per band against the TRAINING corpus; the
Markov rungs hold 600 per band and approximate the HELD bands. Joining those numbers directly would
compare reference choice and sample size, not arm quality. So every arm here is re-measured at the
SAME n, against the SAME reference (the held fold-9 bands the oracle actually scores), with a floor
from a DISJOINT matched subsample of the same reference.

PRE-REGISTERED READING (ordered, first match wins):

  SCORE_IS_A_FUNCTION_OF_SIXMER_DISTANCE   the generator's score sits within 2 SE of what its own
                                           distance predicts from the rungs. The problem reduces to
                                           one number and the duration curve is a distance curve.

  GENERATOR_UNDERPERFORMS_ITS_DISTANCE     it scores materially BELOW the prediction. The SHAPE of
                                           the 6-mer error matters -- its profile is about as close
                                           as a rung that scores better, so it is wrong in a
                                           costlier WAY.

  GENERATOR_OUTPERFORMS_ITS_DISTANCE       above the prediction -- shape matters in its favour.

REFUSAL: rung distance must DECREASE with order. Higher order means a closer profile by
construction, so a non-monotone series means the measurement is broken and no verdict is reported.
"""
from __future__ import annotations

import argparse
import json
import random
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.conditioning_reaches_output_probe import kmer_profile, profile_distance  # noqa: E402
from scripts.glm_human_activity_oracle import LOCAL_DIR, WORKING_HELD_OUT_FOLDS  # noqa: E402
from scripts.glm_human_stratified_null import quintiles  # noqa: E402
from scripts.markov_order_recovers_the_ceiling import fit_markov, sample_markov  # noqa: E402
from scripts.score_generated_design_bar import (  # noqa: E402
    N_BINS, ReconcileFailed, _strip, fit_and_reconcile,
)

K = 6                      # the oracle's own order
N_PER_BAND = 600           # every arm measured at this n, floor needs 2x from the reference
SEED = 20261231
ORDERS = (0, 1, 2, 3, 4, 5)
# rho measured by scripts/markov_order_recovers_the_ceiling.py, same seeds, same bands
RUNG_RHO = {0: 0.0351, 1: 0.0531, 2: 0.0880, 3: 0.2327, 4: 0.3574, 5: 0.4807}
RUN_A = {"rho": 0.0631, "se": 0.0109}
CONTROL = {"rho": -0.0008, "se": 0.0095}


def read_tsv_by_band(paths) -> dict[int, list[str]]:
    by: dict[int, list[str]] = {}
    for p in sorted(paths):
        for i, line in enumerate(p.read_text(encoding="utf-8").splitlines()):
            if i == 0 or not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                by.setdefault(int(parts[0]), []).append(_strip(parts[1]))
    return by


def arm_distance(arm_by_band, ref_by_band, floor_by_band, rng) -> tuple[float, float]:
    """Median per-band distance and median floor, both at N_PER_BAND."""
    ds, fs = [], []
    for qi in range(N_BINS):
        p_ref = kmer_profile(ref_by_band[qi], K)
        ds.append(profile_distance(kmer_profile(arm_by_band[qi][:N_PER_BAND], K), p_ref))
        fs.append(profile_distance(kmer_profile(floor_by_band[qi], K), p_ref))
    return statistics.median(ds), statistics.median(fs)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", default="K562")
    ap.add_argument("--data-dir", default=str(LOCAL_DIR))
    ap.add_argument("--held-fold", type=int, default=sorted(WORKING_HELD_OUT_FOLDS)[0])
    ap.add_argument("--run-a-dir", required=True)
    ap.add_argument("--control-dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    try:
        _oracle, reconcile, ctx = fit_and_reconcile(a.cell, Path(a.data_dir), a.held_fold)
    except ReconcileFailed as exc:
        print("REFUSE: %s" % exc)
        return 3

    strata = quintiles(ctx["held"], N_BINS)
    held = {qi: [_strip(r.seq) for r in st] for qi, st in enumerate(strata)}
    rng = random.Random(SEED)
    ref, floor = {}, {}
    for qi in range(N_BINS):
        if len(held[qi]) < 2 * N_PER_BAND:
            print("REFUSE: band %d holds %d, needs %d for two DISJOINT matched subsamples."
                  % (qi, len(held[qi]), 2 * N_PER_BAND))
            return 3
        pick = rng.sample(range(len(held[qi])), 2 * N_PER_BAND)
        ref[qi] = [held[qi][i] for i in pick[:N_PER_BAND]]
        floor[qi] = [held[qi][i] for i in pick[N_PER_BAND:]]
    print("  reference + floor: %d per band each, DISJOINT, from the held bands" % N_PER_BAND)

    rows = []
    for k in ORDERS:
        srng = random.Random(SEED + k)
        arm = {}
        for qi in range(N_BINS):
            trans, starts = fit_markov(held[qi], k)
            cums: dict[str, list[float]] = {}
            arm[qi] = [sample_markov(trans, starts, cums, k, len(held[qi][0]), srng)
                       for _ in range(N_PER_BAND)]
        d, f = arm_distance(arm, ref, floor, rng)
        rows.append({"arm": "markov_order_%d" % k, "order": k, "distance": round(d, 5),
                     "floor": round(f, 5), "ratio": round(d / f, 3), "rho": RUNG_RHO[k]})
        print("  order %d  distance %.5f  floor %.5f  ratio %5.2f   rho %+.4f"
              % (k, d, f, d / f, RUNG_RHO[k]))

    dists = [r["distance"] for r in rows]
    if any(dists[i] <= dists[i + 1] for i in range(len(dists) - 1)):
        print("REFUSE: rung distance is NOT monotonically decreasing in order; measurement broken.")
        Path(a.out).write_text(json.dumps(
            {"verdict": "REFUSED_RUNG_DISTANCE_NOT_MONOTONE", "rows": rows}, indent=2) + "\n",
            encoding="utf-8")
        return 3

    for name, d_dir, meta in (("run_A", a.run_a_dir, RUN_A), ("control", a.control_dir, CONTROL)):
        by = read_tsv_by_band(Path(d_dir).glob("samples_*.tsv"))
        if sorted(by) != list(range(N_BINS)) or min(len(v) for v in by.values()) < N_PER_BAND:
            print("REFUSE: %s has too few sequences for a matched n=%d read." % (name, N_PER_BAND))
            return 3
        d, f = arm_distance(by, ref, floor, rng)
        rows.append({"arm": name, "order": None, "distance": round(d, 5), "floor": round(f, 5),
                     "ratio": round(d / f, 3), "rho": meta["rho"], "rho_se": meta["se"]})
        print("  %-8s distance %.5f  floor %.5f  ratio %5.2f   rho %+.4f +- %.4f"
              % (name, d, f, d / f, meta["rho"], meta["se"]))

    # Predict run A's rho from its distance by interpolating the rung curve.
    ra = [r for r in rows if r["arm"] == "run_A"][0]
    rungs = sorted([r for r in rows if r["order"] is not None], key=lambda r: -r["distance"])
    pred, bracket = None, None
    for lo, hi in zip(rungs, rungs[1:]):
        if hi["distance"] <= ra["distance"] <= lo["distance"]:
            span = lo["distance"] - hi["distance"]
            w = (lo["distance"] - ra["distance"]) / span if span else 0.0
            pred = lo["rho"] + w * (hi["rho"] - lo["rho"])
            bracket = (lo["order"], hi["order"])
            break
    if pred is None:
        verdict = "GENERATOR_DISTANCE_OUTSIDE_THE_RUNG_RANGE"
        gap = None
    else:
        gap = ra["rho"] - pred
        verdict = ("SCORE_IS_A_FUNCTION_OF_SIXMER_DISTANCE" if abs(gap) <= 2 * RUN_A["se"]
                   else "GENERATOR_UNDERPERFORMS_ITS_DISTANCE" if gap < 0
                   else "GENERATOR_OUTPERFORMS_ITS_DISTANCE")

    rec = {
        "record": "is-the-score-a-function-of-sixmer-distance-2026-12-31",
        "verdict": verdict, "k": K, "n_per_band": N_PER_BAND, "seed": SEED,
        "cell": a.cell, "held_fold": a.held_fold,
        "rows": rows,
        "run_A_prediction": {"predicted_rho_from_its_distance": None if pred is None else round(pred, 4),
                             "observed_rho": ra["rho"], "gap": None if gap is None else round(gap, 4),
                             "gap_in_run_A_SE": None if gap is None else round(gap / RUN_A["se"], 1),
                             "bracketed_by_orders": bracket},
        "why_every_arm_was_re_measured_here": (
            "a profile distance grows as the sample shrinks, so the committed k-mer artifact's "
            "n=1920-against-training numbers cannot be joined to 600-per-band Markov rungs. Every arm "
            "in this table shares n=%d, one reference (the held bands the oracle scores) and a floor "
            "from a DISJOINT matched subsample of it." % N_PER_BAND),
        "reconcile": reconcile,
        "honest_limits": [
            "the rung rho values are imported from the Markov run, not re-measured here -- same "
            "seeds and same bands, so they describe the same sequences, but they are not a fresh "
            "measurement.",
            "interpolating the generator's predicted score between two rungs is linear on a convex "
            "curve, so the prediction is crude; read the bracket, not the point.",
            "one distance metric at one order. A different metric could order the arms differently.",
            "one cell, one held fold, one judge.",
        ],
    }
    Path(a.out).write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    print("-> %s" % a.out)
    print()
    print("VERDICT: %s" % verdict)
    if pred is not None:
        print("  run A's distance predicts rho %+.4f; it scored %+.4f (gap %+.4f = %+.1f SE)"
              % (pred, ra["rho"], gap, gap / RUN_A["se"]))
    return 0 if not verdict.startswith("REFUSED") else 3


if __name__ == "__main__":
    raise SystemExit(main())
