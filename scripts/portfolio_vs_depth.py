"""DIVERSITY vs DEPTH at equal assay budget.

Two closed arms tested AVERAGING: the ESM2+GEMME+ProSST rank-average does not help
proposing (wiki/orthogonality_proposing_result_2026-12-28.json), and no single scorer
of 95 is a reliably better proposer (wiki/best_proposer_result_2026-12-28.json).

Both tested a CONSENSUS LIST. A rank-average collapses n modalities into one ordering,
so it destroys proposal diversity by construction. The project's own deployability rule
is propose-k / assay-k / keep-best -- which licenses a different combination entirely:
spend the SAME k assays on one proposal from EACH orthogonal modality and keep the best.
That portfolio has never been measured.

ARMS, at identical budget n (so the comparison is strategy, not spend):
  DEPTH      top-n from ESM2-650M alone (the incumbent)
  DIVERSITY  top-1 from each of the first n modalities, deduped, then TOPPED UP from
             ESM2's ranked list until n UNIQUE variants are held -- without the top-up a
             diverse arm whose modalities agree would quietly assay fewer than n and win
             on a smaller spend
  CONSENSUS  top-n from the rank-average of those same n modalities

MODALITY ORDER IS PRE-SPECIFIED, fixed before running, one per orthogonal family:
  ESM2_650M (sequence) -> GEMME (alignment/evolution) -> ProSST-2048 (structure)
  -> ESM-IF1 (inverse folding: structure, a DIFFERENT method) -> EVmutation (Potts:
  evolution, a DIFFERENT method)

NO SELECTION STEP -- every arm is pre-specified, so no assays are spent choosing a winner
and all 94 carry the comparison. Inference is a PAIRED BOOTSTRAP on per-assay deltas
(uses magnitudes); the sign test is reported beside it but is strictly weaker here.
"""
import csv, os, re, sys, json, math, random, statistics
from collections import Counter

PG = os.environ.get("PG_DIR", "D:/dna_decode_cache/proteingym/pg_zeroshot")
ORDER = ["ESM2_650M", "GEMME", "ProSST-2048", "ESM-IF1", "EVmutation"]
BUDGETS = [2, 3, 5]
MIN_VARIANTS, MODE_SHARE_MAX, DISTINCT_MIN = 30, 0.25, 20
BOOT, SEED = 10000, 20261228
SUB = re.compile(r"^([A-Z])(\d+)([A-Z])$")


def fnum(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def avg_ranks(vals):
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    out = [0.0] * len(vals)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        mr = (i + j) / 2.0 + 1.0
        for t in range(i, j + 1):
            out[order[t]] = mr
        i = j + 1
    return out


def main():
    rng = random.Random(SEED)
    rows, removed = [], Counter()
    for fn in sorted(f for f in os.listdir(PG) if f.endswith(".csv")):
        with open(os.path.join(PG, fn), newline="", encoding="utf-8") as fh:
            rd = csv.DictReader(fh)
            if any(c not in (rd.fieldnames or []) for c in ORDER + ["mutant", "DMS_score"]):
                removed["no_columns"] += 1; continue
            dms, mod = [], {c: [] for c in ORDER}
            for r in rd:
                if not SUB.match((r.get("mutant") or "").strip()):
                    continue
                d = fnum(r.get("DMS_score"))
                vals = {c: fnum(r.get(c)) for c in ORDER}
                if d is None or any(v is None for v in vals.values()):
                    continue
                dms.append(d)
                for c in ORDER:
                    mod[c].append(vals[c])
        if len(dms) < MIN_VARIANTS:
            removed["too_few"] += 1; continue
        cnt = Counter(dms)
        if cnt.most_common(1)[0][1] / len(dms) > MODE_SHARE_MAX or len(cnt) < DISTINCT_MIN:
            removed["degenerate"] += 1; continue

        srt = sorted(dms)
        def pct(v):
            lo, hi = 0, len(srt)
            while lo < hi:
                m = (lo + hi) // 2
                if srt[m] <= v: lo = m + 1
                else: hi = m
            return lo / len(srt)

        n_var = len(dms)
        ranked = {c: sorted(range(n_var), key=lambda i: -mod[c][i]) for c in ORDER}
        rec = {"assay": fn.replace(".csv", ""), "n": n_var, "budgets": {}}
        for nb in BUDGETS:
            mods = ORDER[:nb]
            depth = ranked["ESM2_650M"][:nb]
            # diversity: one pick each, dedupe, TOP UP from ESM2 to equal budget
            div, seen = [], set()
            for c in mods:
                i = ranked[c][0]
                if i not in seen:
                    seen.add(i); div.append(i)
            overlap = nb - len(div)
            for i in ranked["ESM2_650M"]:
                if len(div) >= nb: break
                if i not in seen:
                    seen.add(i); div.append(i)
            ar = {c: avg_ranks(mod[c]) for c in mods}
            cons_scores = [sum(ar[c][i] for c in mods) / nb for i in range(n_var)]
            cons = sorted(range(n_var), key=lambda i: -cons_scores[i])[:nb]
            rec["budgets"][str(nb)] = {
                "depth": pct(max(dms[i] for i in depth)),
                "diversity": pct(max(dms[i] for i in div)),
                "consensus": pct(max(dms[i] for i in cons)),
                "duplicate_picks_before_topup": overlap,
                "random": statistics.fmean(pct(max(dms[i] for i in rng.sample(range(n_var), nb)))
                                          for _ in range(2000)),
            }
        rows.append(rec)

    if not rows:
        print("REFUSED: no usable assay -- a plumbing signature, not a result"); return 3

    def paired(a, b, nb):
        d = [r["budgets"][str(nb)][a] - r["budgets"][str(nb)][b] for r in rows]
        w = sum(1 for x in d if x > 0); l = sum(1 for x in d if x < 0)
        p = None
        if w + l:
            dec = w + l
            p = min(1.0, 2.0 * sum(math.comb(dec, i) for i in range(min(w, l) + 1)) / 2.0 ** dec)
        boots = sorted(statistics.fmean(rng.choice(d) for _ in d) for _ in range(BOOT))
        return {"wins": w, "losses": l, "ties": len(d) - w - l,
                "mean_delta": round(statistics.fmean(d), 5),
                "median_delta": round(statistics.median(d), 5),
                "ci95": [round(boots[int(.025 * BOOT)], 5), round(boots[int(.975 * BOOT)], 5)],
                "sign_test_p": None if p is None else float("%.3g" % p)}

    per_budget = {}
    for nb in BUDGETS:
        m = lambda k: round(statistics.fmean(r["budgets"][str(nb)][k] for r in rows), 5)
        per_budget[str(nb)] = {
            "mean_utility": {k: m(k) for k in ("depth", "diversity", "consensus", "random")},
            "mean_duplicate_picks_before_topup":
                round(statistics.fmean(r["budgets"][str(nb)]["duplicate_picks_before_topup"] for r in rows), 3),
            "diversity_vs_depth": paired("diversity", "depth", nb),
            "consensus_vs_depth": paired("consensus", "depth", nb),
            "diversity_vs_consensus": paired("diversity", "consensus", nb),
        }

    pri = per_budget["3"]["diversity_vs_depth"]
    if pri["ci95"][0] > 0:
        verdict = "DIVERSITY_BEATS_DEPTH_AT_EQUAL_BUDGET"
    elif pri["ci95"][1] < 0:
        verdict = "DIVERSITY_IS_WORSE_THAN_DEPTH"
    else:
        verdict = "NO_DIFFERENCE_DETECTED_CI_SPANS_ZERO"

    out = {"schema": "portfolio-vs-depth-v1", "date": "2026-12-28", "verdict": verdict,
           "primary": "diversity_vs_depth at budget n=3, paired bootstrap CI95",
           "n_assays": len(rows), "gates_removed": dict(removed),
           "modality_order_prespecified": ORDER, "budgets": BUDGETS,
           "per_budget": per_budget, "per_assay": rows}
    json.dump(out, open(os.environ.get("OUT", "portfolio_vs_depth_result.json"), "w"), indent=2)

    print("VERDICT:", verdict, " | assays:", len(rows), " gates removed:", dict(removed))
    for nb in BUDGETS:
        b = per_budget[str(nb)]
        print("\n--- budget n=%d ---" % nb)
        print("  mean utility: depth %.4f | diversity %.4f | consensus %.4f | random %.4f"
              % (b["mean_utility"]["depth"], b["mean_utility"]["diversity"],
                 b["mean_utility"]["consensus"], b["mean_utility"]["random"]))
        print("  duplicate picks before top-up (mean of %d): %.3f" % (nb, b["mean_duplicate_picks_before_topup"]))
        for k in ("diversity_vs_depth", "consensus_vs_depth", "diversity_vs_consensus"):
            c = b[k]
            print("  %-24s W/L/T %3d/%3d/%3d  mean %+.5f  CI95 [%+.5f, %+.5f]  p=%s"
                  % (k, c["wins"], c["losses"], c["ties"], c["mean_delta"], c["ci95"][0], c["ci95"][1], c["sign_test_p"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
