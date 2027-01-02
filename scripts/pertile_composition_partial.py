"""Composition-adjusted Spearman for any per-tile prediction file on the 44,106-tile cohort.

One instrument for every arm, so a fine-tuned arm and the frozen arm are adjusted by the SAME code.
It owns nothing new: the partial is `dna_decode.deconfound.deconfound.covariate_adjusted_spearman`,
GC is `dna_decode.eval.regulatory_baselines.gc_content`, and the dinucleotide block is
`dna_decode.glm.genomewide.kmer_features(k=2)`.

A per-tile file is either `{seed: {tile_indices, pred}}` or `{"per_seed": {seed: {...}}}`.

Reports, per seed and as medians: raw Spearman, the partial given GC, the partial given the
16-dinucleotide block, and the retained fraction of the CORRELATION (not of the variance; the
squared figure is reported beside it). Never a percent of the 0.941 noise ceiling (rule F8).
"""
import argparse
import json
import statistics as st
import sys

import numpy as np


def load_per_seed(path):
    d = json.load(open(path, encoding="utf-8"))
    per = d["per_seed"] if "per_seed" in d else {k: v for k, v in d.items()
                                                 if isinstance(v, dict) and "pred" in v}
    if not per:
        raise SystemExit("REFUSE: no per-seed predictions found in %s" % path)
    return per


def grade(path, cache="data/mpra"):
    sys.path.insert(0, ".")
    from dna_decode.deconfound.deconfound import covariate_adjusted_spearman
    from dna_decode.eval.regulatory_baselines import gc_content
    from dna_decode.glm.genomewide import kmer_features
    from scripts.positional_arm_probe import load_arm_cohort

    tiles, _ = load_arm_cohort(cache)
    expr = np.asarray([float(t.expression) for t in tiles])
    gc = np.asarray([gc_content(t.seq) for t in tiles])
    di = np.asarray(kmer_features([t.seq for t in tiles], k=2), dtype=float)
    rows = []
    per = load_per_seed(path)
    for s in sorted(per, key=int):
        idx = np.asarray(per[s]["tile_indices"], dtype=int)
        pred = np.asarray(per[s]["pred"], dtype=float)
        if len(idx) != len(pred):
            raise SystemExit("REFUSE: seed %s has %d indices and %d predictions" % (s, len(idx), len(pred)))
        g = covariate_adjusted_spearman(expr[idx], pred, gc[idx])
        d2 = covariate_adjusted_spearman(expr[idx], pred, di[idx])
        for r in (g, d2):
            if not r["status"].startswith("ok"):
                raise SystemExit("REFUSE: seed %s partial status %s" % (s, r["status"]))
        rows.append({"seed": int(s), "n": int(len(idx)), "raw": g["raw"], "partial_gc": g["partial"],
                     "partial_dinuc": d2["partial"], "pred_vs_gc": g["x_vs_z"], "expr_vs_gc": g["y_vs_z"]})
    med = lambda k: st.median(r[k] for r in rows)
    out = {"file": path, "n_seeds": len(rows), "per_seed": rows,
           "median_raw": med("raw"), "median_partial_gc": med("partial_gc"),
           "median_partial_dinuc": med("partial_dinuc"),
           "retained_gc_median_of_per_seed_ratios": st.median(r["partial_gc"] / r["raw"] for r in rows),
           "retained_dinuc_median_of_per_seed_ratios": st.median(r["partial_dinuc"] / r["raw"] for r in rows),
           "median_abs_pred_vs_gc": st.median(abs(r["pred_vs_gc"]) for r in rows)}
    out["retained_gc_squared"] = out["retained_gc_median_of_per_seed_ratios"] ** 2
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("per_tile_file")
    ap.add_argument("--cache", default="data/mpra")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    o = grade(a.per_tile_file, a.cache)
    print("seeds %d | raw %.4f | GC-adjusted %.4f (%.1f%% of the correlation) | dinucleotide-adjusted %.4f (%.1f%%)"
          % (o["n_seeds"], o["median_raw"], o["median_partial_gc"],
             100 * o["retained_gc_median_of_per_seed_ratios"], o["median_partial_dinuc"],
             100 * o["retained_dinuc_median_of_per_seed_ratios"]))
    if a.out:
        json.dump(o, open(a.out, "w", encoding="utf-8", newline=""), indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
