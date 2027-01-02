"""Does ORTHOGONALITY help PROPOSING, as distinct from scoring?

Pre-registered in wiki/orthogonality_proposing_design_2026-12-28.json.

Orthogonal modalities measurably improve SCORING (rank-average of
ESM2+GEMME+ProSST beat ESM2-650M on 84-90% of ProteinGym proteins). Scoring
and SELECTING are different tasks, and this project has already measured that
utility does not track forward rank. This asks the selection question on the
same substrate, using only pre-computed scores -- no model runs.

OPERATIONAL DEFINITION. For each assay: an oracle RANKS the measured single
substitutions, the top k=5 are taken as its proposals, and the proposal is
graded by the MEASURED DMS_score of the best of those 5 (k=5 because the
project measured top-1 at about 4x worse than best-of-5). The grade is
reported as a PERCENTILE within that assay's own measured distribution, so it
is scale-free and comparable across assays with different units.

NO ORACLE GRADES ITS OWN PROPOSALS -- utility comes only from DMS_score, a
wet-lab measurement sitting in the same row.
"""
import csv, os, re, sys, json, math, random, statistics
from collections import Counter

PG = os.environ.get("PG_DIR", "D:/dna_decode_cache/proteingym/pg_zeroshot")
BLOSUM_JSON = os.environ.get("BLOSUM_JSON", "blosum62.json")
K = int(os.environ.get("K", "5"))
RANDOM_DRAWS = 2000
SEED = 20261228
MIN_VARIANTS = 30
MODE_SHARE_MAX = 0.25     # the project's shipped assay_degeneracy bars,
DISTINCT_MIN = 20         # imported as values, not re-derived here
SUB = re.compile(r"^([A-Z])(\d+)([A-Z])$")

MODALITIES = {"seq": "ESM2_650M", "evo": "GEMME", "struct": "ProSST-2048"}
BL = json.load(open(BLOSUM_JSON))


def fnum(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def avg_ranks(vals):
    """Average ranks, highest value = highest rank. Ties share the mean rank --
    BLOSUM62 especially ties heavily and sorted()-order tie-breaking silently
    shifts results, a trap this project has already paid for once."""
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    out = [0.0] * len(vals)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        mean_rank = (i + j) / 2.0 + 1.0
        for t in range(i, j + 1):
            out[order[t]] = mean_rank
        i = j + 1
    return out


def pct_of(value, sorted_vals):
    """Percentile of `value` within the assay's own measured distribution."""
    lo, hi = 0, len(sorted_vals)
    while lo < hi:
        mid = (lo + hi) // 2
        if sorted_vals[mid] <= value:
            lo = mid + 1
        else:
            hi = mid
    return lo / len(sorted_vals)


def best_of_top_k(scores, dms, k=K):
    """Rank by `scores` descending, take top k, return max measured dms among them."""
    idx = sorted(range(len(scores)), key=lambda i: -scores[i])[:k]
    return max(dms[i] for i in idx)


def load_assay(path):
    muts, dms, mod = [], [], {m: [] for m in MODALITIES}
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh)
        need = list(MODALITIES.values()) + ["mutant", "DMS_score"]
        if any(c not in (rd.fieldnames or []) for c in need):
            return None
        for r in rd:
            m = SUB.match((r.get("mutant") or "").strip())
            if not m:
                continue
            d = fnum(r.get("DMS_score"))
            if d is None:
                continue
            vals = {key: fnum(r.get(col)) for key, col in MODALITIES.items()}
            if any(v is None for v in vals.values()):
                continue
            wt, _, alt = m.groups()
            if wt + alt not in BL:
                continue
            muts.append((wt, alt))
            dms.append(d)
            for key in MODALITIES:
                mod[key].append(vals[key])
    return muts, dms, mod


def main():
    rng = random.Random(SEED)
    files = sorted(f for f in os.listdir(PG) if f.endswith(".csv"))
    removed = {"no_columns": 0, "too_few": 0, "degenerate": 0}
    per_assay = []

    for fn in files:
        loaded = load_assay(os.path.join(PG, fn))
        if loaded is None:
            removed["no_columns"] += 1
            continue
        muts, dms, mod = loaded
        if len(dms) < MIN_VARIANTS:
            removed["too_few"] += 1
            continue
        cnt = Counter(dms)
        mode_share = cnt.most_common(1)[0][1] / len(dms)
        if mode_share > MODE_SHARE_MAX or len(cnt) < DISTINCT_MIN:
            removed["degenerate"] += 1
            continue

        srt = sorted(dms)
        ranks = {key: avg_ranks(mod[key]) for key in MODALITIES}
        hybrid = [(ranks["seq"][i] + ranks["evo"][i] + ranks["struct"][i]) / 3.0
                  for i in range(len(dms))]
        blos = [BL[w + a] for (w, a) in muts]

        arms = {
            "esm2_650m_only": mod["seq"],
            "hybrid_rank_average": hybrid,
            "blosum62": blos,
            "gemme_only": mod["evo"],
            "prosst_only": mod["struct"],
        }
        util = {name: pct_of(best_of_top_k(s, dms), srt) for name, s in arms.items()}

        # non-vacuity control: random selection from the SAME candidate pool
        tot = 0.0
        n = len(dms)
        for _ in range(RANDOM_DRAWS):
            tot += pct_of(max(dms[i] for i in rng.sample(range(n), K)), srt)
        util["random_at_percentile"] = tot / RANDOM_DRAWS

        per_assay.append({"assay": fn.replace(".csv", ""), "n": n, "utility": util})

    if not per_assay:
        print("REFUSED: no usable assay -- a plumbing signature, not a result")
        return 3

    def paired(a, b):
        wins = losses = ties = 0
        deltas = []
        for r in per_assay:
            d = r["utility"][a] - r["utility"][b]
            deltas.append(d)
            if d > 0: wins += 1
            elif d < 0: losses += 1
            else: ties += 1
        dec = wins + losses
        p = None
        if dec:
            p = min(1.0, 2.0 * sum(math.comb(dec, i) for i in range(min(wins, losses) + 1)) / (2.0 ** dec))
        return {"wins": wins, "losses": losses, "ties": ties,
                "win_rate_of_decided": round(wins / dec, 4) if dec else None,
                "median_delta": round(statistics.median(deltas), 5),
                "mean_delta": round(statistics.fmean(deltas), 5),
                "sign_test_p": None if p is None else float("%.3g" % p)}

    primary = paired("hybrid_rank_average", "esm2_650m_only")
    comps = {
        "PRIMARY_hybrid_vs_esm2": primary,
        "hybrid_vs_blosum62": paired("hybrid_rank_average", "blosum62"),
        "esm2_vs_blosum62": paired("esm2_650m_only", "blosum62"),
        "esm2_vs_random": paired("esm2_650m_only", "random_at_percentile"),
        "hybrid_vs_random": paired("hybrid_rank_average", "random_at_percentile"),
        "gemme_only_vs_esm2": paired("gemme_only", "esm2_650m_only"),
        "prosst_only_vs_esm2": paired("prosst_only", "esm2_650m_only"),
    }

    wr = primary["win_rate_of_decided"] or 0.0
    md = primary["median_delta"]
    beats_random = comps["hybrid_vs_random"]["win_rate_of_decided"] or 0.0
    if beats_random <= 0.5 and (comps["esm2_vs_random"]["win_rate_of_decided"] or 0) <= 0.5:
        verdict = "FALSIFIED_NO_ORACLE_BEATS_RANDOM"
    elif wr <= 0.50:
        verdict = "FALSIFIED_HYBRID_DOES_NOT_HELP_PROPOSING"
    elif wr >= 0.70 and md > 0:
        verdict = "ORTHOGONALITY_HELPS_PROPOSING"
    else:
        verdict = "WEAK_NO_DEFAULT_CHANGE"

    means = {name: round(statistics.fmean(r["utility"][name] for r in per_assay), 5)
             for name in per_assay[0]["utility"]}

    out = {
        "schema": "orthogonality-proposing-result-v1", "date": "2026-12-28",
        "verdict": verdict, "k": K, "n_assays_scored": len(per_assay),
        "n_variants_total": sum(r["n"] for r in per_assay),
        "gates_removed": removed,
        "utility_definition": "percentile of the best-of-5 proposals within the assay's own measured DMS distribution",
        "mean_utility_percentile_by_arm": means,
        "paired_comparisons": comps,
        "per_assay": per_assay,
        "host": "server2", "substrate": PG,
    }
    json.dump(out, open(os.environ.get("OUT", "ortho_proposing_result.json"), "w"), indent=2)

    print("VERDICT:", verdict)
    print("assays scored:", len(per_assay), " variants:", out["n_variants_total"], " gates removed:", removed)
    print("\nmean utility (percentile of best-of-5, higher = better):")
    for name, v in sorted(means.items(), key=lambda kv: -kv[1]):
        print("   %-24s %.4f" % (name, v))
    print("\npaired comparisons:")
    for name, c in comps.items():
        print("   %-26s W/L/T %3d/%3d/%3d  win_rate %-7s med_delta %-9s p=%s"
              % (name, c["wins"], c["losses"], c["ties"], c["win_rate_of_decided"],
                 c["median_delta"], c["sign_test_p"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
