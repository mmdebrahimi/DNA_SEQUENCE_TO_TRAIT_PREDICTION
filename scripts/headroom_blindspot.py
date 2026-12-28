"""How much is LEFT ON THE TABLE, and do all scorers miss the SAME variants?

The three closed arms (orthogonality_proposing / best_proposer / portfolio_vs_depth) each
reported how well a scorer SELECTS. None reported the DENOMINATOR -- how much of the
achievable gain any ranking could ever capture. Without it, "no scorer differs from
another" is uninterpretable: it is unsurprising if the headroom is tiny and important if
it is large.

Metric is the project's OWN established one, not a new invention: `captured_fraction` =
(best measured DMS among the top-k) - median, over (max measured DMS) - median. The GLM
oracle work reports exactly this shape ("79% of achievable SELECTION value at k=10").

SECOND QUESTION, and it is a CROSS-REGIME TEST of this project's most reusable finding.
The FBA D-lactate work established that a PRE-RANKED CANDIDATE SHORTLIST CANNOT FIND a
combination whose members are individually unremarkable -- `PFL` scores exactly 0.0 alone
and sits in every top design, so an unrestricted run evaluated 780 pairs of 2.57 million
and found nothing while a 13-reaction pool found 63. Every arm run here used a pre-ranked
shortlist. So: for each assay's TOP-1% measured variants, what is the BEST rank any of the
95 scorers gives it? If that best-achievable rank is poor for many top variants, then NO
shortlist from ANY scorer reaches them -- a SHARED blind spot, the molecular analogue.

An "oracle over scorers" that peeks at the answer is reported as a CEILING, never as a
deployable method -- it chooses which scorer to trust per assay using the labels.
"""
import csv, os, re, sys, json, statistics
from collections import Counter

PG = os.environ.get("PG_DIR", "D:/dna_decode_cache/proteingym/pg_zeroshot")
BUDGETS = [1, 5, 20]
MIN_VARIANTS, MODE_SHARE_MAX, DISTINCT_MIN, MIN_COL_FRAC = 30, 0.25, 20, 0.90
TOP_FRAC = 0.01                  # "top variant" = top 1% by measured DMS
NON_SCORER = {"mutant", "mutated_sequence", "DMS_score", "DMS_score_bin", "POI", "UniProt_ID"}
SUB = re.compile(r"^([A-Z])(\d+)([A-Z])$")
INC = "ESM2_650M"


def fnum(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def load(path):
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh)
        cols = [c for c in (rd.fieldnames or []) if c not in NON_SCORER]
        dms, sc = [], {c: [] for c in cols}
        for r in rd:
            if not SUB.match((r.get("mutant") or "").strip()):
                continue
            d = fnum(r.get("DMS_score"))
            if d is None:
                continue
            dms.append(d)
            for c in cols:
                sc[c].append(fnum(r.get(c)))
    return dms, sc


def main():
    assays, removed = {}, Counter()
    for fn in sorted(f for f in os.listdir(PG) if f.endswith(".csv")):
        dms, sc = load(os.path.join(PG, fn))
        if len(dms) < MIN_VARIANTS:
            removed["too_few"] += 1; continue
        cnt = Counter(dms)
        if cnt.most_common(1)[0][1] / len(dms) > MODE_SHARE_MAX or len(cnt) < DISTINCT_MIN:
            removed["degenerate"] += 1; continue
        assays[fn.replace(".csv", "")] = (dms, sc)

    complete = None
    for _, (dms, sc) in assays.items():
        here = {c for c, v in sc.items() if sum(1 for x in v if x is not None) >= MIN_COL_FRAC * len(dms)}
        complete = here if complete is None else (complete & here)
    complete = sorted(complete)

    rows = []
    for name, (dms, sc) in assays.items():
        n = len(dms)
        med, mx = statistics.median(dms), max(dms)
        if mx <= med:
            removed["no_achievable_gain"] += 1; continue
        denom = mx - med

        # rank of every variant under every scorer: 1 = that scorer's top pick
        rank_of = {}
        for c in complete:
            col = sc[c]
            idx = [i for i in range(n) if col[i] is not None]
            order = sorted(idx, key=lambda i: -col[i])
            rk = {}
            for pos, i in enumerate(order, start=1):
                rk[i] = pos
            rank_of[c] = rk

        cap = {}
        for k in BUDGETS:
            per_scorer = {}
            for c in complete:
                top = [i for i in range(n) if rank_of[c].get(i, 10**9) <= k]
                per_scorer[c] = (max(dms[i] for i in top) - med) / denom if top else 0.0
            cap[str(k)] = {
                "incumbent": round(per_scorer.get(INC, 0.0), 5),
                "best_of_95_label_peeking_CEILING": round(max(per_scorer.values()), 5),
                "median_scorer": round(statistics.median(per_scorer.values()), 5),
                "worst_scorer": round(min(per_scorer.values()), 5),
            }

        # shared blind spot: for each top-1% variant, the BEST rank any scorer gives it
        n_top = max(1, int(round(TOP_FRAC * n)))
        top_idx = sorted(range(n), key=lambda i: -dms[i])[:n_top]
        best_ranks = [min(rank_of[c].get(i, 10**9) for c in complete) for i in top_idx]
        rows.append({"assay": name, "n": n, "n_top": n_top, "captured": cap,
                     "top_variant_best_rank_median": statistics.median(best_ranks),
                     "top_variant_best_rank_max": max(best_ranks),
                     "frac_top_unreachable_at_20": round(sum(1 for r in best_ranks if r > 20) / n_top, 4),
                     "frac_top_unreachable_at_100": round(sum(1 for r in best_ranks if r > 100) / n_top, 4)})

    if not rows:
        print("REFUSED: no usable assay -- a plumbing signature, not a result"); return 3

    agg = {}
    for k in BUDGETS:
        agg[str(k)] = {key: round(statistics.fmean(r["captured"][str(k)][key] for r in rows), 5)
                       for key in ("incumbent", "best_of_95_label_peeking_CEILING", "median_scorer", "worst_scorer")}
    blind = {
        "median_over_assays_of_top_variant_best_rank": statistics.median(r["top_variant_best_rank_median"] for r in rows),
        "mean_frac_top_unreachable_at_k20": round(statistics.fmean(r["frac_top_unreachable_at_20"] for r in rows), 4),
        "mean_frac_top_unreachable_at_k100": round(statistics.fmean(r["frac_top_unreachable_at_100"] for r in rows), 4),
        "assays_where_every_top_variant_reachable_at_k20": sum(1 for r in rows if r["frac_top_unreachable_at_20"] == 0.0),
    }

    out = {"schema": "headroom-blindspot-v1", "date": "2026-12-28",
           "n_assays": len(rows), "scorers": len(complete), "gates_removed": dict(removed),
           "metric": "captured_fraction = (best measured DMS in top-k - median) / (max - median)",
           "mean_captured_fraction": agg, "shared_blind_spot": blind, "per_assay": rows}
    json.dump(out, open(os.environ.get("OUT", "headroom_blindspot_result.json"), "w"), indent=2)

    print("assays %d | scorers %d | gates removed %s" % (len(rows), len(complete), dict(removed)))
    print("\nmean CAPTURED FRACTION of achievable gain:")
    print("   budget | incumbent | median scorer | worst | best-of-95 (label-peeking CEILING)")
    for k in BUDGETS:
        a = agg[str(k)]
        print("   k=%-4d | %9.4f | %13.4f | %5.4f | %.4f"
              % (k, a["incumbent"], a["median_scorer"], a["worst_scorer"], a["best_of_95_label_peeking_CEILING"]))
    print("\nSHARED BLIND SPOT (top-1%% measured variants, BEST rank across all %d scorers):" % len(complete))
    print("   median of per-assay median best-rank : %.1f" % blind["median_over_assays_of_top_variant_best_rank"])
    print("   mean frac of top variants unreachable at k=20  : %.4f" % blind["mean_frac_top_unreachable_at_k20"])
    print("   mean frac of top variants unreachable at k=100 : %.4f" % blind["mean_frac_top_unreachable_at_k100"])
    print("   assays where EVERY top variant is reachable at k=20: %d of %d"
          % (blind["assays_where_every_top_variant_reachable_at_k20"], len(rows)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
