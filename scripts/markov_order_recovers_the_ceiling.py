"""How much of the judge's ceiling is recoverable from k-th order sequence statistics alone?

The shuffle control showed 92% of this judge's power is ORDER, but a mononucleotide shuffle
destroys every scale of order at once, so it cannot say WHICH scale matters. This resolves that
into a curve.

For each band, fit an order-k Markov model on the real held-out sequences and sample fresh
sequences from it. An order-k model preserves (k+1)-mer statistics and nothing longer. So:

  k=0  composition only           -- should land near the shuffle and the i.i.d. arm
  k=1  dinucleotide
  k=2  trinucleotide
  ...
  k=5  HEXAMER statistics

PRE-REGISTERED PREDICTION, written before the run. The deployed oracle is a 6-MER RIDGE, so
sequences that match real 6-mer statistics per band should score AT THE CEILING BY CONSTRUCTION --
there is nothing else for the model to read. So I predict rho rises with k and k=5 lands at or very
near 0.4912.

  MARKOV_ORDER_5_RECOVERS_THE_CEILING   k=5 reaches >= 0.80 x ceiling. The judge is fully
                                        characterised by per-band 6-mer statistics, and the whole
                                        'order' question reduces to matching that distribution --
                                        which is exactly what the k-mer gap probe measures.

  CEILING_NEEDS_MORE_THAN_HEXAMER_STATISTICS
                                        k=5 stays under 0.80 x ceiling. Something the 6-mer ridge
                                        reads is NOT captured by per-band 6-mer frequencies --
                                        position, or length-scale coupling. That would be a real
                                        surprise and worth chasing, since it should be impossible
                                        for a bag-of-6-mers model.

  MARKOV_DOES_NOT_CLIMB                 the curve is flat in k. The resampling is broken, not the
                                        judge -- a flat curve contradicts the shuffle result, which
                                        already proved order carries 92%.

REFUSAL: the real arm must reproduce the committed ceiling; and the k=0 arm must land near the
already-measured composition arms (0.0276 to 0.0391). A k=0 arm far from those means the sampler is
wrong, and then no higher-order number means anything.
"""
from __future__ import annotations

import argparse
import json
import random
import sys
from bisect import bisect
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.glm_human_activity_oracle import LOCAL_DIR, WORKING_HELD_OUT_FOLDS, spearman  # noqa: E402
from scripts.glm_human_stratified_null import quintiles  # noqa: E402
from scripts.score_generated_design_bar import (  # noqa: E402
    N_BINS, ReconcileFailed, _strip, fit_and_reconcile,
)

ORDERS = (0, 1, 2, 3, 4, 5)   # order 5 preserves 6-mer statistics: a 5-mer context plus one base
PER_BAND = 600
SEED = 20261231
BASES = "ACGT"
CEILING_FRACTION = 0.80
K0_EXPECTED = (0.0276, 0.0391)   # the independent-bases and shuffle arms already measured
# rng.choices() rebuilds a cumulative table on EVERY call, and this samples ~3.6M bases, so
# the cumulative per context is cached once and drawn with bisect instead.
K0_TOL = 0.03
RECONCILE_TOL = 0.0001


def fit_markov(seqs: list[str], k: int):
    """Transition counts plus the observed distribution of opening k-mers. Add-one smoothed."""
    trans: dict[str, list[float]] = defaultdict(lambda: [1.0, 1.0, 1.0, 1.0])
    starts: dict[str, float] = defaultdict(float)
    for s in seqs:
        if len(s) <= k:
            continue
        starts[s[:k]] += 1.0
        for i in range(k, len(s)):
            ctx = s[i - k:i]
            j = BASES.find(s[i])
            if j >= 0:
                trans[ctx][j] += 1.0
    return trans, starts


def sample_markov(trans, starts, cums, k: int, length: int, rng: random.Random) -> str:
    if k == 0:
        out = []
    else:
        kmers = list(starts) or [""]
        out = list(rng.choices(kmers, weights=[starts[m] for m in kmers])[0]) if kmers else []
        if len(out) != k:                      # degenerate opening distribution
            out = list(rng.choices(BASES, k=k))
    while len(out) < length:
        ctx = "".join(out[len(out) - k:]) if k else ""
        cum = cums.get(ctx)
        if cum is None:
            w = trans[ctx]
            tot = 0.0
            cum = []
            for x in w:
                tot += x
                cum.append(tot)
            cums[ctx] = cum
        out.append(BASES[bisect(cum, rng.random() * cum[-1])])
    return "".join(out[:length])


def score(oracle, by_band: dict[int, list[str]]) -> float:
    t, p = [], []
    for qi in range(N_BINS):
        pr = oracle(by_band[qi])
        t.extend([qi] * len(pr))
        p.extend(pr)
    return spearman(t, p)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", default="K562")
    ap.add_argument("--data-dir", default=str(LOCAL_DIR))
    ap.add_argument("--held-fold", type=int, default=sorted(WORKING_HELD_OUT_FOLDS)[0])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    try:
        oracle, reconcile, ctx = fit_and_reconcile(a.cell, Path(a.data_dir), a.held_fold)
    except ReconcileFailed as exc:
        print("REFUSE: %s" % exc)
        return 3
    committed = reconcile["committed"]

    strata = quintiles(ctx["held"], N_BINS)
    real_by_band = {qi: [_strip(r.seq) for r in st] for qi, st in enumerate(strata)}
    real = score(oracle, real_by_band)
    print("  REAL rho %.4f (committed %.4f)" % (real, committed))
    if abs(real - committed) > RECONCILE_TOL:
        print("REFUSE: real arm off its committed ceiling; no resampled number reported.")
        return 3
    length = len(real_by_band[0][0])
    print("  element length %d | %d sampled per band per order" % (length, PER_BAND))

    curve = {}
    for k in ORDERS:
        rng = random.Random(SEED + k)
        by_band = {}
        for qi in range(N_BINS):
            trans, starts = fit_markov(real_by_band[qi], k)
            cums: dict[str, list[float]] = {}
            by_band[qi] = [sample_markov(trans, starts, cums, k, length, rng)
                           for _ in range(PER_BAND)]
        r = score(oracle, by_band)
        curve[k] = round(r, 4)
        print("  order %d (preserves %d-mers)  rho %+.4f   %5.1f%% of ceiling"
              % (k, k + 1, r, 100 * r / real))

    k0, k5 = curve[ORDERS[0]], curve[ORDERS[-1]]
    lo, hi = min(K0_EXPECTED) - K0_TOL, max(K0_EXPECTED) + K0_TOL
    if not (lo <= k0 <= hi):
        verdict = "REFUSED_K0_ARM_DISAGREES_WITH_THE_MEASURED_COMPOSITION_ARMS"
    elif max(curve.values()) - k0 < 0.02:
        verdict = "MARKOV_DOES_NOT_CLIMB"
    elif k5 >= CEILING_FRACTION * real:
        verdict = "MARKOV_ORDER_5_RECOVERS_THE_CEILING"
    else:
        verdict = "CEILING_NEEDS_MORE_THAN_HEXAMER_STATISTICS"

    rec = {
        "record": "markov-order-recovers-the-ceiling-2026-12-31",
        "verdict": verdict,
        "cell": a.cell, "held_fold": a.held_fold, "per_band": PER_BAND, "seed": SEED,
        "element_length": length,
        "real_rho": round(real, 4), "committed_ceiling": committed,
        "curve_rho_by_order": curve,
        "curve_pct_of_ceiling": {k: round(100 * v / real, 1) for k, v in curve.items()},
        "what_each_order_preserves": "an order-k model preserves (k+1)-mer statistics and nothing longer",
        "why_order_5_is_the_endpoint": (
            "the deployed oracle is a 6-mer ridge, so per-band 6-mer frequencies are in principle "
            "everything it can read. Order 5 is a 5-mer context plus one base = 6-mer statistics."),
        "k0_sanity_check": {"k0_rho": k0, "expected_range_from_measured_arms": list(K0_EXPECTED),
                            "tolerance": K0_TOL, "passed": lo <= k0 <= hi},
        "reconcile": reconcile,
        "honest_limits": [
            "a Markov resample matches k-mer statistics IN EXPECTATION, not exactly, and add-one "
            "smoothing pulls rare contexts toward uniform -- so each rung is a slight UNDER-estimate "
            "of what that order is worth.",
            "%d sampled per band against %d real, so the resampled rungs carry more sampling noise "
            "than the real arm does." % (PER_BAND, len(real_by_band[0])),
            "this bounds the JUDGE, not the biology.",
            "one cell, one held fold, one judge, one seed per rung.",
        ],
    }
    Path(a.out).write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    print("-> %s" % a.out)
    print()
    print("VERDICT: %s" % verdict)
    return 0 if not verdict.startswith("REFUSED") else 3


if __name__ == "__main__":
    raise SystemExit(main())
