"""How far off its own training distribution can the oracle rank, before its ranking dies?

WHY THIS, AND WHY NOW. The project's own CDS duration close (2026-12-27) names the live move
verbatim -- "Generator and oracle must be validated on the same distribution, and right now they are
not" -- and records that no artifact exists for it. That gap is instantiated inside today's human
arm and nobody had placed it there: the oracle is FIT on real MPRA sequence (folds 7-8) and then
APPLIED to GENERATED sequence, which a separate probe measured at 2-6x a same-size real-subsample
k-mer distance from real. So the judge is being asked to rank inputs measurably outside what it was
fit on, and whether it can has never been checked.

THE INTERNAL CONTROL THAT ALREADY BOUNDS THIS, stated before measuring so it cannot be forgotten:
the stratified 4-mer null is ALSO synthetic and ALSO off-distribution, and it scores 0.2073. So the
oracle demonstrably CAN rank some synthetic sequence far above what the generator achieves, which
already rules out the strongest form of "the oracle simply fails off-distribution". What stays open
is the DOSE: how far off-distribution is survivable, and where the generator and the null each sit
on that axis.

THE DESIGN. Take REAL held-out fold-9 records, band them by their TRUE activity exactly as the
generated arm is banded, then corrupt them at increasing per-base mutation rates and re-score. At
rate 0 this must reproduce the committed ceiling, which is the instrument check. At rate 1.0 the
sequence is random and the ranking must die. In between, the curve says how fast ranking degrades
with distance, and the k-mer distance measured at each rate puts the generator and the null on the
SAME axis as the corruption.

READINGS FIXED HERE, BEFORE ANY NUMBER:
  ranking degrades SLOWLY -- real sequence still ranks far above the generated level even at
  distances matching or exceeding the generator's measured distance
      -> the oracle is NOT domain-fragile at the distance that matters, the generated scores are not
         explained by off-distribution judge failure, and the generator is the thing that failed.
  ranking degrades FAST -- it falls to the generated level at a distance SMALLER than the
  generator's measured distance
      -> a confound. The comparison against the 4-mer null stays valid, because both arms go through
         the same judge, but "the generator failed to DESIGN" would be the wrong reading of it; part
         of the deficit would be the judge losing its grip off-distribution.
  the curve is NON-MONOTONIC or rate 0 does not reproduce the ceiling
      -> the probe is broken, report that and draw nothing.

HONEST LIMITS, also fixed in advance. Random per-base mutation is ONE way to move off-distribution
and it is not the way a generator is wrong -- a generator produces sequence that is wrong in
structured ways, not uniformly noisy ways, so a matched k-mer distance does NOT make the two
corruptions equivalent. This bounds the oracle's tolerance along ONE axis of corruption. It is a
statement about the judge, not about the generator.
"""
from __future__ import annotations

import json
import random
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.glm_human_activity_oracle import (  # noqa: E402
    ADAPTOR, LOCAL_DIR, load_cell,
)
from scripts.glm_human_stratified_null import fit_oracle, quintiles  # noqa: E402
from scripts.conditioning_reaches_output_probe import (  # noqa: E402
    kmer_profile, profile_distance,
)

N_BINS = 5
PER_BIN = 240
RATES = (0.0, 0.02, 0.05, 0.10, 0.20, 0.40, 0.80, 1.00)
BASES = "ACGT"


def _strip(seq: str) -> str:
    return seq[ADAPTOR:len(seq) - ADAPTOR]


def mutate(seq: str, rate: float, rnd: random.Random) -> str:
    if rate <= 0:
        return seq
    out = []
    for ch in seq:
        if rnd.random() < rate:
            out.append(rnd.choice([b for b in BASES if b != ch.upper()]))
        else:
            out.append(ch)
    return "".join(out)


def spearman(a: list[float], b: list[float]) -> float:
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    ra, rb = ranks(a), ranks(b)
    n = len(a)
    ma, mb = statistics.fmean(ra), statistics.fmean(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    da = sum((x - ma) ** 2 for x in ra) ** 0.5
    db = sum((y - mb) ** 2 for y in rb) ** 0.5
    return num / (da * db) if da and db else 0.0


def main() -> int:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", default="K562")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="wiki/oracle_domain_fragility_2026-12-31.json")
    a = ap.parse_args()

    rnd = random.Random(a.seed)
    recs, _ = load_cell(a.cell, LOCAL_DIR)
    fit = [r for r in recs if r.fold in (7, 8)]
    held = [r for r in recs if r.fold == 9]
    print("oracle-fit rows %d (folds 7,8) | held fold 9 rows %d" % (len(fit), len(held)), flush=True)
    predict = fit_oracle([_strip(r.seq) for r in fit], [r.activity for r in fit])

    # instrument check FIRST, and it must compute the SAME quantity the scorer reconciles against.
    # That quantity is spearman(BAND INDEX over ALL held records, predictions) -- NOT
    # spearman(continuous activity, predictions). The first version of this probe used the
    # continuous form, got 0.5038 against a committed 0.4912, and read as a broken oracle when it
    # was a different statistic. Both are legitimate; only one is the committed instrument, and the
    # generated arm's target IS a band index, so the band form is the right one here.
    strata = quintiles(held, N_BINS)
    _t, _p = [], []
    for qi, st in enumerate(strata):
        pr = predict([_strip(r.seq) for r in st])
        _t.extend([qi] * len(pr)); _p.extend(pr)
    all_rho = spearman([float(x) for x in _t], _p)
    print("instrument: all-held-out-records rho %.4f (committed 0.4912)" % all_rho, flush=True)

    picked, targets = [], []
    for i, s in enumerate(strata):
        take = rnd.sample(s, min(PER_BIN, len(s)))
        picked += [_strip(r.seq) for r in take]
        targets += [i] * len(take)
    print("banded cohort: %d sequences, %d per band" % (len(picked), len(picked) // N_BINS), flush=True)
    real_profiles = {k: kmer_profile(picked, k) for k in (1, 4)}

    rows = []
    for rate in RATES:
        muts = [mutate(s, rate, rnd) for s in picked]
        rho = spearman([float(t) for t in targets], predict(muts))
        d1 = profile_distance(kmer_profile(muts, 1), real_profiles[1])
        d4 = profile_distance(kmer_profile(muts, 4), real_profiles[4])
        rows.append({"mutation_rate": rate, "target_monotonicity_spearman": round(rho, 4),
                     "kmer1_distance_from_real": round(d1, 4),
                     "kmer4_distance_from_real": round(d4, 4)})
        print("  rate %.2f -> rho %+.4f | k1 dist %.4f | k4 dist %.4f"
              % (rate, rho, d1, d4), flush=True)

    monotone = all(rows[i]["target_monotonicity_spearman"] >= rows[i+1]["target_monotonicity_spearman"] - 0.02
                   for i in range(len(rows)-1))
    rec = {
        "record": "oracle-domain-fragility-2026-12-31",
        "cell": a.cell, "seed": a.seed,
        "instrument_check": {"all_held_out_records_rho": round(all_rho, 4),
                             "committed": 0.4912,
                             "passed": abs(all_rho - 0.4912) < 0.0005},
        "curve": rows,
        "curve_is_monotone_within_0.02": monotone,
        "generated_reference": {
            "three_seed_mean": 0.0529, "per_seed": [0.0332, 0.0948, 0.0306],
            "measured_kmer_distance_multiple_of_real_subsample_floor": {
                "seed_0": {"k1": 2.0, "k4": 2.2}, "seed_1": {"k1": 4.6, "k4": 6.0}}},
        "null_reference": {"stratified_4mer_null_monotonicity": 0.2073,
                           "why_it_is_the_bounding_control":
                               "it is synthetic and off-distribution too, and it scores far above the "
                               "generator, so the strongest form of oracle-domain-failure is already "
                               "ruled out before this probe runs"},
        "honest_limits": [
            "random per-base mutation is ONE axis of corruption and a generator is wrong in "
            "STRUCTURED ways, so a matched k-mer distance does not make the two equivalent",
            "this bounds the JUDGE's tolerance along that one axis; it says nothing about the "
            "generator itself",
            "one cell, one oracle mode, one seed for the corruption draw"],
    }
    Path(a.out).write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("-> %s" % a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
