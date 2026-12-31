"""Does the judge's 0.4912 ceiling survive destroying sequence ORDER but keeping COMPOSITION?

This is the tighter version of a control I ran an hour earlier. That one built independent bases
at each band's measured GC and found composition worth almost nothing (+0.0276, indistinguishable
from a flat arm). But independent bases match a band's MEAN composition only -- they do not carry
the real per-sequence spread of composition within a band, so that arm could have UNDERSTATED what
composition is worth.

A within-sequence shuffle fixes exactly that. Take the real held-out sequences, shuffle each one's
letters, and score. Every sequence keeps its OWN composition to the letter; only order dies. So the
arm preserves the band means, the within-band spread, and the full joint distribution of
composition -- everything except order.

PRE-REGISTERED READING, written before the run (ordered, first match wins):

  SHUFFLE_COLLAPSES_THE_CEILING       shuffled rho < 0.10. The judge's power is higher-order
                                      structure, and the earlier composition finding is confirmed
                                      at the stricter control rather than resting on it.

  COMPOSITION_CARRIES_THE_CEILING     shuffled rho >= 0.80 x real. The judge is largely a
                                      composition reader, my i.i.d. arms understated composition,
                                      and THIS MORNING'S CONCLUSION NEEDS RETRACTING.

  COMPOSITION_CARRIES_PART_OF_THE_CEILING
                                      in between. Report the surviving fraction; neither story is
                                      clean and the fraction is the result.

REFUSAL: the real arm must reproduce the committed 0.4912 within the same tolerance the scorer
uses. If the instrument does not land on its own committed ceiling, no shuffled number is reported.
"""
from __future__ import annotations

import argparse
import json
import random
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.glm_human_activity_oracle import LOCAL_DIR, WORKING_HELD_OUT_FOLDS, spearman  # noqa: E402
from scripts.glm_human_stratified_null import quintiles  # noqa: E402
from scripts.score_generated_design_bar import (  # noqa: E402
    N_BINS, ReconcileFailed, _strip, fit_and_reconcile,
)

N_SHUFFLE_SEEDS = 3        # the arm spans ~9,800 sequences, so draw-to-draw variance is tiny
SEED = 20261231
COLLAPSE_BELOW = 0.10
CARRIES_FRACTION = 0.80
RECONCILE_TOL = 0.0001


def shuffled(seq: str, rng: random.Random) -> str:
    """Exact composition, destroyed order. Not a resample -- a permutation of this sequence."""
    chars = list(seq)
    rng.shuffle(chars)
    return "".join(chars)


def score_strata(oracle, strata, transform=None) -> float:
    t, p = [], []
    for qi, st in enumerate(strata):
        seqs = [_strip(r.seq) for r in st]
        if transform is not None:
            seqs = [transform(s) for s in seqs]
        pr = oracle(seqs)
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

    held = ctx["held"]
    strata = quintiles(held, N_BINS)
    counts = [len(s) for s in strata]
    print("  held records %d in bands %s" % (len(held), counts))

    real = score_strata(oracle, strata)
    committed = reconcile["committed"]
    print("  REAL  rho %.4f (committed %.4f, delta %+.4f)" % (real, committed, real - committed))
    if abs(real - committed) > RECONCILE_TOL:
        print("REFUSE: the real arm does not land on its own committed ceiling; no shuffled number.")
        return 3

    rhos = []
    for i in range(N_SHUFFLE_SEEDS):
        rng = random.Random(SEED + i)
        r = score_strata(oracle, strata, transform=lambda s: shuffled(s, rng))
        rhos.append(r)
        print("  SHUFFLED seed %d  rho %+.4f" % (SEED + i, r))
    m = statistics.fmean(rhos)
    sd = statistics.stdev(rhos) if len(rhos) > 1 else 0.0
    frac = m / real if real else float("nan")
    print("  SHUFFLED MEAN %+.4f  sd %.4f  = %.1f%% of the real ceiling" % (m, sd, 100 * frac))

    if m < COLLAPSE_BELOW:
        verdict = "SHUFFLE_COLLAPSES_THE_CEILING"
    elif m >= CARRIES_FRACTION * real:
        verdict = "COMPOSITION_CARRIES_THE_CEILING"
    else:
        verdict = "COMPOSITION_CARRIES_PART_OF_THE_CEILING"

    rec = {
        "record": "shuffle-collapses-the-ceiling-2026-12-31",
        "verdict": verdict,
        "cell": a.cell, "held_fold": a.held_fold,
        "held_records": len(held), "band_counts": counts,
        "real_rho": round(real, 4),
        "shuffled": {"rhos": [round(x, 4) for x in rhos], "mean": round(m, 4), "sd": round(sd, 4)},
        "surviving_fraction_of_the_ceiling": round(frac, 4),
        "what_the_shuffle_preserves": (
            "every sequence's OWN composition exactly -- it is a permutation of that sequence, not a "
            "resample. So the band means, the within-band spread and the whole joint distribution of "
            "composition all survive. Only ORDER dies."),
        "why_this_is_stricter_than_the_iid_arm": (
            "the earlier composition arm drew independent bases at each band's MEAN GC, so it matched "
            "the means and not the spread, and could have understated what composition is worth. This "
            "arm cannot understate it: it keeps composition to the letter."),
        "reconcile": reconcile,
        "honest_limits": [
            "a mononucleotide shuffle destroys ALL order, including dinucleotide structure. It does "
            "not separate 'the judge needs 2-mers' from 'the judge needs longer' -- a "
            "dinucleotide-preserving shuffle would, and was not run.",
            "this bounds the JUDGE, not the biology: it says what the 6-mer ridge reads, not what "
            "drives real regulatory activity.",
            "one cell, one held fold, one judge.",
        ],
    }
    Path(a.out).write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    print("-> %s" % a.out)
    print()
    print("VERDICT: %s" % verdict)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
