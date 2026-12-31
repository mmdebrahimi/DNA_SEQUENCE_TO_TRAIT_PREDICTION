#!/usr/bin/env python
"""Is MARKOV_ORDER_5_RECOVERS_THE_CEILING a finding, or a property of the judge?

The deployed human oracle is a ridge on 6-MER FREQUENCIES (`ORACLE_MODE = "kmer6"`,
4096 features, confirmed by reading `glm_human_activity_oracle.build`). An order-5 Markov
chain's parameters ARE the 6-mer conditionals, so it reproduces each band's 6-mer profile by
construction. If that is why order 5 reaches 97.8% of ceiling, the result says nothing about
biology -- it says the judge reads 6-mers and the chain writes 6-mers.

THE PREDICTION, REGISTERED BEFORE THE RUN AND BEFORE ANY NUMBER WAS SEEN:

    the first order to reach its judge's ceiling is (judge_k - 1), for every judge.

So a 2-mer judge saturates at order 1, a 4-mer judge at order 3, a 6-mer judge at order 5.
A higher order also preserves every LOWER k (an order-5 chain fixes the 6-mer distribution,
which marginalises to the 4-mer one), so each judge's curve should be a SATURATING STEP:
low below its threshold order, flat-high at and above it.

  CONFIRMED  -> the saturation order moves with the judge. The ceiling-recovery headline is a
               statement about the INSTRUMENT, not about the data, and must be rewritten.
  REFUTED    -> every judge saturates at the same order. Then order-5's success is a fact about
               the sequences, and the headline stands as written.

TWO GATES, because this re-implements the deployed fitter to reach an arbitrary k and a
re-implemented harness is worthless until it reproduces its runner
([[feedback_gate_a_reimplemented_harness_against_its_runner]]):

  gate 1  the local k=6 fitter must reproduce the DEPLOYED `fit_oracle` ceiling to 1e-9. Same
          data, same alpha, same standardisation -- a mismatch means my copy is not the oracle.
  gate 2  with the SAME seed and PER_BAND as the committed run, the k=6 column must reproduce
          `wiki/markov_order_recovers_the_ceiling_2026-12-31.json` EXACTLY. That pins the
          generation path too, not just the scorer.

Either gate failing REFUSES (exit 3) rather than reporting a comparison between two things that
are not the same instrument.

Each judge is normalised by ITS OWN ceiling -- real held-out sequences scored by that judge. A
percentage of another judge's ceiling would be the denominator error this project already has a
rule about (F8).
"""
from __future__ import annotations

import argparse
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.glm_human_activity_oracle import (  # noqa: E402
    LOCAL_DIR, ORACLE_TRAIN_FOLDS, WORKING_HELD_OUT_FOLDS, kmer_feats, spearman,
)
from dna_decode.glm.lentimpra import load_cell  # noqa: E402
from scripts.glm_human_stratified_null import fit_oracle, quintiles  # noqa: E402
from scripts.markov_order_recovers_the_ceiling import (  # noqa: E402
    N_BINS, ORDERS, PER_BAND, SEED, ReconcileFailed, _strip, fit_and_reconcile,
    fit_markov, sample_markov,
)

#: Judges to compare. Each is the SAME ridge, differing only in the k of its k-mer features.
JUDGE_KS = (2, 4, 6)
#: The registered prediction: judge_k - 1.
PREDICTED_SATURATION = {k: k - 1 for k in JUDGE_KS}
#: "Reached its ceiling" bar. Same 0.80 the committed Markov run used, so the two agree on what
#: saturation MEANS; changing it here would make the columns incomparable.
CEILING_FRACTION = 0.80
GATE1_TOL = 1e-9
#: The committed k=6 curve this run must reproduce (gate 2).
COMMITTED_CURVE = {0: 0.0351, 1: 0.0531, 2: 0.0880, 3: 0.2327, 4: 0.3574, 5: 0.4807}


def fit_ridge_k(seqs, ys, k: int, alpha: float = 1.0):
    """Mirror of the deployed `fit_oracle`, reaching an arbitrary k. Gate 1 proves it is a mirror."""
    import numpy as np
    A = np.asarray([kmer_feats(s, k) for s in seqs], dtype=np.float64)
    mu, sd = A.mean(0), A.std(0)
    sd[sd == 0] = 1.0
    A = np.hstack([(A - mu) / sd, np.ones((A.shape[0], 1))])
    reg = alpha * np.eye(A.shape[1])
    reg[-1, -1] = 0.0
    w = np.linalg.solve(A.T @ A + reg, A.T @ np.asarray(ys, dtype=np.float64))

    def predict(xs):
        B = np.asarray([kmer_feats(s, k) for s in xs], dtype=np.float64)
        B = np.hstack([(B - mu) / sd, np.ones((B.shape[0], 1))])
        return (B @ w).tolist()
    return predict


def band_rho(oracle, by_band: dict[int, list[str]]) -> float:
    t, p = [], []
    for qi in range(N_BINS):
        pr = oracle(by_band[qi])
        t.extend([qi] * len(pr))
        p.extend(pr)
    return spearman(t, p)


def first_saturating_order(curve: dict[int, float], ceiling: float) -> int | None:
    """Lowest order reaching CEILING_FRACTION of its own judge's ceiling, else None."""
    for k in sorted(curve):
        if curve[k] >= CEILING_FRACTION * ceiling:
            return k
    return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cell", default="K562")
    ap.add_argument("--data-dir", default=str(LOCAL_DIR))
    ap.add_argument("--held-fold", type=int, default=sorted(WORKING_HELD_OUT_FOLDS)[0])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    try:
        deployed, reconcile, ctx = fit_and_reconcile(a.cell, Path(a.data_dir), a.held_fold)
    except ReconcileFailed as exc:
        print("REFUSE: %s" % exc)
        return 3

    strata = quintiles(ctx["held"], N_BINS)
    real_by_band = {qi: [_strip(r.seq) for r in st] for qi, st in enumerate(strata)}
    length = len(real_by_band[0][0])

    # The oracle-fit rows, loaded exactly as the deployed path loads them (folds 7+8). Gate 1
    # fails loudly if this set is not the one the deployed oracle was fitted on.
    all_recs, _ = load_cell(a.cell, Path(a.data_dir))
    ora_recs = [r for r in all_recs if r.fold in ORACLE_TRAIN_FOLDS]
    tr_seqs = [_strip(r.seq) for r in ora_recs]
    tr_ys = [r.activity for r in ora_recs]
    print("local fitter trains on %d rows (folds %s)" % (len(tr_seqs), sorted(ORACLE_TRAIN_FOLDS)))

    # ---- gate 1: the local k=6 fitter must BE the deployed oracle -----------------------
    local6 = fit_ridge_k(tr_seqs, tr_ys, 6)
    dep_rho = band_rho(deployed, real_by_band)
    loc_rho = band_rho(local6, real_by_band)
    print("gate 1  deployed ceiling %.10f | local k=6 ceiling %.10f | delta %.2e"
          % (dep_rho, loc_rho, abs(dep_rho - loc_rho)))
    if abs(dep_rho - loc_rho) > GATE1_TOL:
        print("REFUSE: the local fitter is NOT the deployed oracle; no judge comparison reported.")
        return 3
    print("        PASS -- the local fitter reproduces the deployed oracle, so k=2 and k=4 are"
          " the same instrument at a different k.")

    judges = {k: (fit_ridge_k(tr_seqs, tr_ys, k) if k != 6 else local6) for k in JUDGE_KS}
    ceilings = {k: band_rho(j, real_by_band) for k, j in judges.items()}
    print("\nceilings (real held-out sequences, each judge its OWN denominator):")
    for k in JUDGE_KS:
        print("  %d-mer judge  ceiling rho %+.4f" % (k, ceilings[k]))

    # ---- generate ONCE per order, score with every judge --------------------------------
    print("\norder curve (%d per band, seed %d, element %d nt):" % (PER_BAND, SEED, length))
    curves: dict[int, dict[int, float]] = {k: {} for k in JUDGE_KS}
    for order in ORDERS:
        rng = random.Random(SEED + order)
        by_band = {}
        for qi in range(N_BINS):
            trans, starts = fit_markov(real_by_band[qi], order)
            cums: dict[str, list[float]] = {}
            by_band[qi] = [sample_markov(trans, starts, cums, order, length, rng)
                           for _ in range(PER_BAND)]
        row = []
        for k in JUDGE_KS:
            r = band_rho(judges[k], by_band)
            curves[k][order] = round(r, 4)
            row.append("%d-mer %+.4f (%5.1f%%)" % (k, r, 100 * r / ceilings[k]))
        print("  order %d  preserves %d-mers | %s" % (order, order + 1, "  ".join(row)))

    # ---- gate 2: the k=6 column must reproduce the committed curve ----------------------
    drift = {o: (COMMITTED_CURVE[o], curves[6][o])
             for o in ORDERS if abs(curves[6][o] - COMMITTED_CURVE[o]) > 1e-9}
    if drift:
        print("\nREFUSE: k=6 column drifted from the committed curve: %s" % drift)
        return 3
    print("\ngate 2  PASS -- k=6 column reproduces wiki/markov_order_recovers_the_ceiling"
          "_2026-12-31.json exactly, so the generation path is pinned too.")

    sat = {k: first_saturating_order(curves[k], ceilings[k]) for k in JUDGE_KS}
    print("\nfirst order reaching 80%% of its OWN ceiling:")
    for k in JUDGE_KS:
        print("  %d-mer judge -> order %s   (predicted %d)"
              % (k, sat[k], PREDICTED_SATURATION[k]))

    matches = sum(1 for k in JUDGE_KS if sat[k] == PREDICTED_SATURATION[k])
    distinct = len({v for v in sat.values() if v is not None})
    if any(v is None for v in sat.values()):
        verdict = "INCONCLUSIVE_A_JUDGE_NEVER_SATURATED"
    elif matches == len(JUDGE_KS):
        verdict = "CONFIRMED_SATURATION_ORDER_IS_THE_JUDGES_K_MINUS_ONE"
    elif distinct == 1:
        verdict = "REFUTED_EVERY_JUDGE_SATURATES_AT_THE_SAME_ORDER"
    else:
        verdict = "PARTIAL_SATURATION_MOVES_WITH_THE_JUDGE_BUT_NOT_AT_K_MINUS_ONE"

    rec = {
        "record": "saturation-order-tracks-the-judges-k-2026-12-31",
        "verdict": verdict,
        "question": ("is MARKOV_ORDER_5_RECOVERS_THE_CEILING a fact about the sequences or about"
                     " the judge, which is a ridge on 6-mer frequencies"),
        "registered_prediction": {str(k): v for k, v in PREDICTED_SATURATION.items()},
        "observed_saturation_order": {str(k): v for k, v in sat.items()},
        "ceiling_rho_by_judge": {str(k): round(v, 4) for k, v in ceilings.items()},
        "curve_rho_by_judge_by_order": {str(k): {str(o): v for o, v in c.items()}
                                        for k, c in curves.items()},
        "gates": {"local_fitter_equals_deployed_oracle": True,
                  "k6_column_reproduces_committed_curve": True,
                  "deployed_ceiling": round(dep_rho, 10)},
        "cell": a.cell, "held_fold": a.held_fold, "per_band": PER_BAND, "seed": SEED,
        "element_length": length, "ceiling_fraction": CEILING_FRACTION,
        "what_this_does_NOT_show": [
            "it does not make the 6-mer judge wrong -- the judge is the deployed oracle and its"
            " 0.4912 ceiling on REAL held-out sequences is what it is",
            "it does not say matching band-conditional 6-mer frequencies is easy; the generator"
            " sits at 12.8% of that ceiling, between a 1st- and a 2nd-order chain",
            "one cell, one held fold, one set of judges differing only in k",
        ],
    }
    Path(a.out).write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    print("\nverdict: %s\nwrote %s" % (verdict, a.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
