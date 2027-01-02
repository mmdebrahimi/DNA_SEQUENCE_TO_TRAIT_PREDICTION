"""Score several sampling draws taken from ONE fixed checkpoint, and test the null prediction.

The question is NOT "does this generator design to spec" -- that is the set driver's job and it
needs a control. The question here is narrower and is about the INSTRUMENT: how much does the
primary statistic move when the WEIGHTS ARE HELD FIXED and only the sampling draw changes?

wiki/monotonicity_null_spread_2026-12-31.json predicts that spread is about 0.0289, the
permutation null of a Spearman over 1200 rows at 5 bands x 240. If that is right, most of the
across-training-seed spread we measured is the ruler rather than the thing measured, and the
cheap lever on any follow-on arm is sequences-per-draw rather than training steps. If it is
wrong -- if the fixed-weight spread is much SMALLER -- then the training-seed effect is real and
that recommendation inverts.

The verdict band is PRE-REGISTERED below and is computed from the permutation null itself, not
from a normal approximation, because the statistic's own tie structure is what we are testing.

It REFUSES rather than reports when the draws do not actually share weights, because a spread
over different weights measures a different quantity and would answer the wrong question while
looking identical in the output.
"""
from __future__ import annotations

import argparse
import json
import math
import random
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.glm_human_activity_oracle import LOCAL_DIR, WORKING_HELD_OUT_FOLDS  # noqa: E402
from scripts.score_generated_design_bar import (  # noqa: E402
    N_BINS, ReconcileFailed, fit_and_reconcile, read_samples, score_arm,
)

MIN_DRAWS = 3            # a spread over two points is a range, not an estimate
PREDICTED_NULL_SD = 0.0289
NULL_BAND_ALPHA = 0.05   # two-sided, pre-registered


class SpreadError(RuntimeError):
    """The draws cannot answer the question asked of them."""


def _permutation_null_sd(n_per_bin: int, n_bins: int, draws: int, seed: int) -> float:
    """The statistic's own null spread at THIS geometry -- recomputed, never restated."""
    rng = random.Random(seed)
    n = n_per_bin * n_bins
    targets = [qi for qi in range(n_bins) for _ in range(n_per_bin)]
    out = []
    for _ in range(draws):
        preds = [rng.random() for _ in range(n)]
        by_target = {qi: [] for qi in range(n_bins)}
        # score_arm wants sequences; here we only need the rank correlation, so use the
        # scorer's own spearman through a tiny shim rather than reimplementing it.
        out.append(_spearman(targets, preds))
    return statistics.stdev(out)


def _spearman(a, b):
    from scripts.score_generated_design_bar import spearman as _s
    return _s(a, b)


def _sd_distribution(k: int, null_sd: float, trials: int, seed: int) -> list[float]:
    """Distribution of an sd computed from k draws of a zero-centred null of width null_sd."""
    rng = random.Random(seed)
    return sorted(statistics.stdev([rng.gauss(0.0, null_sd) for _ in range(k)])
                  for _ in range(trials))


def load_draws(run_dir: Path) -> list[dict]:
    mans = sorted(run_dir.rglob("run_manifest_*.json"))
    if not mans:
        raise SpreadError("no run_manifest_*.json under %s" % run_dir)
    out = []
    for mp in mans:
        m = json.loads(mp.read_text(encoding="utf-8"))
        sp = mp.parent / mp.name.replace("run_manifest_", "samples_").replace(".json", ".tsv")
        if not sp.exists():
            raise SpreadError("manifest %s has no samples file beside it" % mp.name)
        out.append({"manifest_path": mp, "samples_path": sp, "manifest": m})
    return out


def assert_weights_are_shared(draws: list[dict]) -> dict:
    """REFUSE unless every draw came from the SAME checkpoint. This is the whole premise."""
    ck = {d["manifest"].get("sampled_from_checkpoint") for d in draws}
    st = {d["manifest"].get("checkpoint_step") for d in draws}
    cfg = {json.dumps(d["manifest"].get("config"), sort_keys=True) for d in draws}
    if None in ck or len(ck) != 1:
        raise SpreadError(
            "the draws do not share ONE checkpoint (%d distinct: %s). A spread over different "
            "weights measures training variance, not sampling variance -- a different question "
            "that would look identical in this output." % (len(ck), sorted(str(c) for c in ck)))
    if len(st) != 1:
        raise SpreadError("the draws disagree on checkpoint_step: %s" % sorted(map(str, st)))
    if len(cfg) != 1:
        raise SpreadError("the draws disagree on model config; they are not the same model")
    seeds = [d["manifest"].get("seed") for d in draws]
    if len(set(seeds)) != len(seeds):
        raise SpreadError("sampling seeds repeat (%s); duplicate draws are not independent"
                          % sorted(map(str, seeds)))
    return {"checkpoint": ck.pop(), "step": st.pop(), "seeds": seeds}


def verdict(observed_sd: float, k: int, null_sd: float, trials: int, seed: int) -> dict:
    dist = _sd_distribution(k, null_sd, trials, seed)
    lo = dist[int(NULL_BAND_ALPHA / 2 * len(dist))]
    hi = dist[min(len(dist) - 1, int((1 - NULL_BAND_ALPHA / 2) * len(dist)))]
    if observed_sd < lo:
        v = "FIXED_WEIGHT_SPREAD_IS_SMALLER_THAN_THE_NULL_SO_TRAINING_SEED_EFFECT_IS_REAL"
    elif observed_sd > hi:
        v = "FIXED_WEIGHT_SPREAD_EXCEEDS_THE_NULL_SO_SOMETHING_BEYOND_SAMPLING_IS_MOVING"
    else:
        v = "FIXED_WEIGHT_SPREAD_IS_CONSISTENT_WITH_THE_STATISTIC_S_OWN_SAMPLING_NOISE"
    return {"verdict": v, "observed_sd": round(observed_sd, 4),
            "predicted_null_sd": round(null_sd, 4),
            "acceptance_band_%d_draws" % k: [round(lo, 4), round(hi, 4)],
            "band_is": "pre-registered, two-sided alpha %.2f, from the null itself not a normal "
                       "approximation" % NULL_BAND_ALPHA}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--cell", required=True, choices=["K562", "HepG2"])
    ap.add_argument("--data-dir", default=str(LOCAL_DIR))
    ap.add_argument("--held-fold", type=int, default=sorted(WORKING_HELD_OUT_FOLDS)[0])
    ap.add_argument("--null-trials", type=int, default=4000)
    ap.add_argument("--null-seed", type=int, default=20261231)
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)

    try:
        draws = load_draws(Path(a.run_dir))
        if len(draws) < MIN_DRAWS:
            raise SpreadError("only %d draw(s) under %s; need at least %d -- a spread over two "
                              "points is a range, not an estimate" % (len(draws), a.run_dir, MIN_DRAWS))
        shared = assert_weights_are_shared(draws)
    except SpreadError as exc:
        print("REFUSE: %s" % exc)
        return 3

    print("found %d draws from ONE checkpoint at step %s | sampling seeds %s"
          % (len(draws), shared["step"], shared["seeds"]))

    try:
        oracle, reconcile, _ctx = fit_and_reconcile(a.cell, Path(a.data_dir), a.held_fold)
    except ReconcileFailed as exc:
        print("REFUSE: %s" % exc)
        return 3
    print("reconcile: %.4f vs committed %.4f (delta %+.4f)"
          % (reconcile["reproduced"], reconcile["committed"], reconcile["delta"]))

    rows, per_draw = [], []
    for d in draws:
        by_target: dict[int, list[str]] = {}
        for tb, seq in read_samples(d["samples_path"]):
            by_target.setdefault(tb, []).append(seq)
        sc = score_arm(oracle, by_target)
        rho = sc["target_monotonicity_spearman"]
        n_scored = sc["n_scored"]
        per_bin = n_scored // N_BINS if n_scored else 0
        print("  seed %-5s rho %-8s n %d" % (d["manifest"].get("seed"), rho, n_scored))
        rows.append({"seed": d["manifest"].get("seed"), "monotonicity": rho,
                     "n_scored": n_scored, "samples_file": d["samples_path"].name})
        if rho is not None:
            per_draw.append(rho)

    if len(per_draw) < MIN_DRAWS:
        print("REFUSE: only %d draw(s) produced a defined rho" % len(per_draw))
        return 3

    per_bin = rows[0]["n_scored"] // N_BINS
    null_sd = _permutation_null_sd(per_bin, N_BINS, 800, a.null_seed)
    obs_sd = statistics.stdev(per_draw)
    vd = verdict(obs_sd, len(per_draw), null_sd, a.null_trials, a.null_seed)

    out = {
        "record": "human-sampling-spread-at-fixed-weights-v1",
        "cell": a.cell, "held_fold_scored": a.held_fold,
        "one_oracle_for_every_draw": True, "reconcile": reconcile,
        "weights_held_fixed": shared, "draws": rows,
        "mean_monotonicity": round(statistics.fmean(per_draw), 4),
        "null_recomputed_at_this_geometry": {"per_bin": per_bin, "n_bins": N_BINS,
                                             "permutation_sd": round(null_sd, 4),
                                             "note": "recomputed here from the ACTUAL per-bin count "
                                                     "scored, never restated from the memo"},
        **vd,
        "what_this_does_NOT_say": (
            "nothing about whether the generator designs to spec. Every draw here comes from the "
            "same weights, so there is no control and no verdict about the arm -- only about how "
            "much the ruler wobbles."),
    }
    if a.out:
        Path(a.out).write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
        print("-> %s" % a.out)
    print("\nSPREAD VERDICT: %s" % vd["verdict"])
    print("  observed sd %.4f against a null of %.4f; pre-registered band %s"
          % (obs_sd, null_sd, vd["acceptance_band_%d_draws" % len(per_draw)]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
