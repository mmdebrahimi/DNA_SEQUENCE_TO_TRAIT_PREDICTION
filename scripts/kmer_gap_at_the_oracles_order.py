"""Does the generator's composition match fail at the order the ORACLE actually reads?

PRE-REGISTERED READING, written before any number existed:

The deployed human oracle is a ridge over kmer6 frequencies (4096-wide, verified in
glm_human_activity_oracle's own self-check). The committed conditioning probe measured the
generated-vs-real composition deficit at k=1 and k=4 only, and found it was "not order-specific".
Neither order is the one the oracle reads.

The deduction that makes this worth measuring: the oracle maps a 6-mer profile to an activity
prediction, so two sequences with the same 6-mer profile receive the same prediction. Real held-out
sequences score 0.4912 and generated ones score 0.0631. For that to happen, the generated per-band
6-mer profiles MUST be materially less separated across bands than the real ones are -- even though
GC alone is separated at 94% of the real gradient. So:

  - if the k=6 ratio to its own floor is MUCH larger than k=1 and k=4, the gap is order-specific
    after all and sits exactly at the oracle's order. The duration arm gets a concrete target.
  - if k=6 sits at roughly the same multiple as k=1 and k=4, the "wrong order" story dies too, and
    the remaining explanation is that the oracle separates bands using structure a frequency
    profile of any order up to 6 does not capture.

THE FLOOR IS THE WHOLE METHOD. A distance between two frequency profiles grows as either sample
shrinks, so a raw distance is uninterpretable. Here the real side is split into two DISJOINT
subsamples of the same size as the generated side: one is the reference, the other measures what
distance real-vs-real produces at that n. Every reported number is a ratio to that floor.
"""
from __future__ import annotations

import json
import random
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.conditioning_reaches_output_probe import (  # noqa: E402
    _strip, kmer_profile, profile_distance,
)
from scripts.glm_human_activity_oracle import LOCAL_DIR, load_cell  # noqa: E402
from scripts.score_generated_design_bar import N_BINS  # noqa: E402

GENERATOR_FOLDS = (1, 2, 3, 4, 5, 6)
ORDERS = (1, 4, 6)
SEED = 20261231


def quintiles(recs, n_bins):
    s = sorted(recs, key=lambda r: r.activity)
    per = len(s) // n_bins
    return [s[i * per:(i + 1) * per] if i < n_bins - 1 else s[i * per:] for i in range(n_bins)]


def generated_by_band(paths):
    by: dict[int, list[str]] = {}
    for p in paths:
        for i, line in enumerate(p.read_text(encoding="utf-8").splitlines()):
            if i == 0 or not line.strip():
                continue
            b, seq = line.split("\t")[:2]
            by.setdefault(int(b), []).append(_strip(seq))
    return by


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples-dir", required=True)
    ap.add_argument("--cell", required=True, choices=["K562", "HepG2"])
    ap.add_argument("--data-dir", default=str(LOCAL_DIR))
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)

    gen = generated_by_band(sorted(Path(a.samples_dir).glob("samples_*.tsv")))
    if sorted(gen) != list(range(N_BINS)):
        print("REFUSE: generated samples cover bands %s, expected 0..%d" % (sorted(gen), N_BINS - 1))
        return 3
    n_per_band = min(len(v) for v in gen.values())

    recs, _ = load_cell(a.cell, Path(a.data_dir))
    train = [r for r in recs if r.fold in GENERATOR_FOLDS]
    strata = quintiles(train, N_BINS)
    rng = random.Random(SEED)

    print("generated %d per band | real train %d | matched n per side %d"
          % (n_per_band, len(train), n_per_band))

    rows = []
    for k in ORDERS:
        per_band = []
        for qi in range(N_BINS):
            real = [_strip(r.seq) for r in strata[qi]]
            if len(real) < 2 * n_per_band:
                print("REFUSE: band %d holds %d real sequences; need %d for two DISJOINT matched "
                      "subsamples. Without disjoint halves the floor is measured against itself."
                      % (qi, len(real), 2 * n_per_band))
                return 3
            pick = rng.sample(range(len(real)), 2 * n_per_band)
            ref = [real[i] for i in pick[:n_per_band]]
            floor_arm = [real[i] for i in pick[n_per_band:]]
            p_ref = kmer_profile(ref, k)
            d_gen = profile_distance(kmer_profile(gen[qi][:n_per_band], k), p_ref)
            d_floor = profile_distance(kmer_profile(floor_arm, k), p_ref)
            per_band.append({"band": qi, "distance": round(d_gen, 5),
                             "floor": round(d_floor, 5),
                             "ratio": round(d_gen / d_floor, 3) if d_floor else None})
            print("  k=%d band %d  gen %.5f  floor %.5f  ratio %.2f"
                  % (k, qi, d_gen, d_floor, d_gen / d_floor if d_floor else float("nan")))
        ratios = [b["ratio"] for b in per_band if b["ratio"] is not None]
        rows.append({"k": k, "by_band": per_band,
                     "median_ratio": round(statistics.median(ratios), 3),
                     "mean_ratio": round(statistics.fmean(ratios), 3)})
        print("  k=%d MEDIAN ratio to floor %.2f" % (k, statistics.median(ratios)))

    med = {r["k"]: r["median_ratio"] for r in rows}
    escalates = med[6] > 2.0 * max(med[1], med[4])
    verdict = ("THE_GAP_IS_ORDER_SPECIFIC_AND_SITS_AT_THE_ORACLES_OWN_ORDER" if escalates
               else "THE_GAP_IS_NOT_ORDER_SPECIFIC_UP_TO_THE_ORACLES_ORDER")
    out = {"record": "kmer-gap-at-the-oracles-order-v1", "cell": a.cell,
           "n_per_band_each_side": n_per_band, "orders": list(ORDERS),
           "median_ratio_by_order": med, "by_order": rows,
           "escalation_rule_fixed_in_advance": "k=6 median ratio > 2x the max of k=1 and k=4",
           "verdict": verdict,
           "floor_is": ("two DISJOINT real subsamples of the same size as the generated side; one is "
                        "the reference, the other measures real-vs-real distance at that n"),
           "what_this_does_NOT_say": ("nothing about whether a longer run helps. It localises the "
                                      "composition deficit by order, or shows it is not localisable.")}
    if a.out:
        Path(a.out).write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
        print("-> %s" % a.out)
    print("\nVERDICT: %s" % verdict)
    print("  median ratios  k1 %.2f  k4 %.2f  k6 %.2f" % (med[1], med[4], med[6]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
