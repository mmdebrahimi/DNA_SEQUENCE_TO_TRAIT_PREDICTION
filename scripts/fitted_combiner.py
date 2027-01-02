"""Can a model FITTED on an assay's own seen positions convert the label-peeking ceiling
into something accessible?

wiki/headroom_blindspot_result_2026-12-28.json measured two things. The headroom is large
(incumbent captures 0.1621 of achievable gain at k=1 against a ceiling of 0.7313), and that
ceiling comes from an oracle that PEEKS AT THE LABELS to choose which scorer to trust per
assay. wiki/best_proposer_result_2026-12-28.json measured that the choice cannot be made
label-free ACROSS proteins.

But a deployed user is not choosing across proteins. They have assayed SOME positions of
THEIR protein and want edits at OTHER positions. That is a WITHIN-assay, POSITION-DISJOINT
problem, and it has never been tested here -- every arm so far used zero-shot scorers, whose
output does not change with any amount of local data.

DESIGN. Per assay, positions are split 50/50 (deterministic, parity of the sorted position
list, fixed before any fit). A ridge regression over the 95 scorer columns is fitted ONLY on
variants at SEEN positions and used to rank variants at UNSEEN positions. Every arm is graded
on the SAME unseen-position pool, so the comparison is method, not candidate set.

LEAKAGE RAILS, all three load-bearing:
  - positions are disjoint by construction; a variant's position is in train or test, never both
  - feature standardisation uses TRAIN statistics only
  - the ridge alpha is chosen on an INNER split of the TRAIN positions, never on the test pool

THE DIRECT BLIND-SPOT TEST: of the unseen-position top variants the fitted model reaches,
how many were reachable by NO single scorer's top-k? That is whether this escapes the
shortlist, not merely whether it scores better.
"""
import csv, os, re, sys, json, statistics
from collections import Counter
import numpy as np

PG = os.environ.get("PG_DIR", "D:/dna_decode_cache/proteingym/pg_zeroshot")
BUDGETS = [1, 5, 20]
ALPHAS = [1.0, 10.0, 100.0, 1000.0, 10000.0]
MIN_VARIANTS, MODE_SHARE_MAX, DISTINCT_MIN, MIN_COL_FRAC = 200, 0.25, 20, 0.90
MIN_TEST, MIN_TRAIN = 50, 50
NON_SCORER = {"mutant", "mutated_sequence", "DMS_score", "DMS_score_bin", "POI", "UniProt_ID"}
SUB = re.compile(r"^([A-Z])(\d+)([A-Z])$")
INC = "ESM2_650M"


def fnum(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def ridge_fit(X, y, alpha):
    """Closed-form ridge with an unpenalised intercept (features are already centred)."""
    n, p = X.shape
    A = X.T @ X + alpha * np.eye(p)
    return np.linalg.solve(A, X.T @ y)


def main():
    rows, removed = [], Counter()
    files = sorted(f for f in os.listdir(PG) if f.endswith(".csv"))

    # first pass: the scorer set complete across every usable assay (same rule as the sibling arms)
    usable, complete = {}, None
    for fn in files:
        with open(os.path.join(PG, fn), newline="", encoding="utf-8") as fh:
            rd = csv.DictReader(fh)
            cols = [c for c in (rd.fieldnames or []) if c not in NON_SCORER]
            pos, dms, sc = [], [], {c: [] for c in cols}
            for r in rd:
                m = SUB.match((r.get("mutant") or "").strip())
                if not m:
                    continue
                d = fnum(r.get("DMS_score"))
                if d is None:
                    continue
                pos.append(int(m.group(2))); dms.append(d)
                for c in cols:
                    sc[c].append(fnum(r.get(c)))
        if len(dms) < MIN_VARIANTS:
            removed["too_few_variants"] += 1; continue
        cnt = Counter(dms)
        if cnt.most_common(1)[0][1] / len(dms) > MODE_SHARE_MAX or len(cnt) < DISTINCT_MIN:
            removed["degenerate"] += 1; continue
        here = {c for c, v in sc.items() if sum(1 for x in v if x is not None) >= MIN_COL_FRAC * len(dms)}
        complete = here if complete is None else (complete & here)
        usable[fn.replace(".csv", "")] = (pos, dms, sc)
    complete = sorted(complete)

    for name, (pos, dms, sc) in usable.items():
        uniq = sorted(set(pos))
        seen_pos = {p for i, p in enumerate(uniq) if i % 2 == 0}
        tr = [i for i in range(len(dms)) if pos[i] in seen_pos]
        te = [i for i in range(len(dms)) if pos[i] not in seen_pos]
        if len(tr) < MIN_TRAIN or len(te) < MIN_TEST:
            removed["split_too_small"] += 1; continue

        # feature matrix; a missing cell becomes the TRAIN mean of that column
        M = np.array([[sc[c][i] if sc[c][i] is not None else np.nan for c in complete]
                      for i in range(len(dms))], dtype=float)
        y = np.array(dms, dtype=float)
        mu = np.nanmean(M[tr], axis=0)
        sd = np.nanstd(M[tr], axis=0); sd[sd == 0] = 1.0
        M = np.where(np.isnan(M), mu, M)
        Z = (M - mu) / sd
        ytr_mean = y[tr].mean()

        # alpha on an INNER split of TRAIN positions only -- never the test pool
        tr_pos = sorted(seen_pos)
        inner_fit_pos = {p for i, p in enumerate(tr_pos) if i % 2 == 0}
        f = [i for i in tr if pos[i] in inner_fit_pos]
        v = [i for i in tr if pos[i] not in inner_fit_pos]
        best_a = ALPHAS[len(ALPHAS) // 2]
        if len(f) >= 20 and len(v) >= 20:
            best_err = None
            for a in ALPHAS:
                w = ridge_fit(Z[f], y[f] - y[f].mean(), a)
                err = float(np.mean((Z[v] @ w + y[f].mean() - y[v]) ** 2))
                if best_err is None or err < best_err:
                    best_err, best_a = err, a
        w = ridge_fit(Z[tr], y[tr] - ytr_mean, best_a)
        pred = Z[te] @ w + ytr_mean

        y_te = y[te]
        srt = sorted(y_te)
        med, mx = statistics.median(y_te), max(y_te)
        if mx <= med:
            removed["no_achievable_gain"] += 1; continue
        denom = mx - med
        cap = lambda sel: (max(y_te[j] for j in sel) - med) / denom

        # every zero-shot scorer, restricted to the SAME unseen-position pool
        zs = {}
        for ci, c in enumerate(complete):
            zs[c] = np.argsort(-Z[te][:, ci])

        rec = {"assay": name, "n": len(dms), "n_train": len(tr), "n_test": len(te),
               "alpha": best_a, "captured": {}}
        order_fit = np.argsort(-pred)
        for k in BUDGETS:
            per = {c: cap(zs[c][:k]) for c in complete}
            rec["captured"][str(k)] = {
                "fitted_ridge": round(cap(order_fit[:k]), 5),
                "incumbent": round(per[INC], 5),
                "best_single_label_peeking_CEILING": round(max(per.values()), 5),
                "median_scorer": round(statistics.median(per.values()), 5),
            }
        # blind-spot escape: does the fitted top-5 contain a variant no scorer ranked in its top-20?
        fit5 = set(int(j) for j in order_fit[:5])
        reach20 = set()
        for c in complete:
            reach20.update(int(j) for j in zs[c][:20])
        rec["fitted_top5_outside_every_scorer_top20"] = len(fit5 - reach20)
        rows.append(rec)

    if not rows:
        print("REFUSED: no usable assay -- a plumbing signature, not a result"); return 3

    agg = {}
    for k in BUDGETS:
        agg[str(k)] = {key: round(statistics.fmean(r["captured"][str(k)][key] for r in rows), 5)
                       for key in ("fitted_ridge", "incumbent", "best_single_label_peeking_CEILING", "median_scorer")}
    wins = {}
    for k in BUDGETS:
        d = [r["captured"][str(k)]["fitted_ridge"] - r["captured"][str(k)]["incumbent"] for r in rows]
        w = sum(1 for x in d if x > 0); l = sum(1 for x in d if x < 0)
        wins[str(k)] = {"wins": w, "losses": l, "ties": len(d) - w - l,
                        "mean_delta": round(statistics.fmean(d), 5),
                        "median_delta": round(statistics.median(d), 5)}

    esc = [r["fitted_top5_outside_every_scorer_top20"] for r in rows]
    out = {"schema": "fitted-combiner-v1", "date": "2026-12-28", "n_assays": len(rows),
           "scorers": len(complete), "gates_removed": dict(removed),
           "mean_captured_fraction": agg, "fitted_vs_incumbent": wins,
           "blind_spot_escape": {"mean_fitted_top5_outside_every_scorer_top20": round(statistics.fmean(esc), 3),
                                 "assays_with_at_least_one_escape": sum(1 for e in esc if e > 0)},
           "per_assay": rows}
    json.dump(out, open(os.environ.get("OUT", "fitted_combiner_result.json"), "w"), indent=2)

    print("assays %d | scorers %d | gates removed %s" % (len(rows), len(complete), dict(removed)))
    print("\nmean CAPTURED FRACTION at UNSEEN positions:")
    print("   budget | fitted ridge | incumbent | median scorer | best-single (label-peeking)")
    for k in BUDGETS:
        a = agg[str(k)]
        print("   k=%-4d | %12.4f | %9.4f | %13.4f | %.4f"
              % (k, a["fitted_ridge"], a["incumbent"], a["median_scorer"], a["best_single_label_peeking_CEILING"]))
    print("\nfitted ridge vs incumbent (paired over assays):")
    for k in BUDGETS:
        c = wins[str(k)]
        print("   k=%-4d W/L/T %3d/%3d/%3d  mean %+.5f  median %+.5f"
              % (k, c["wins"], c["losses"], c["ties"], c["mean_delta"], c["median_delta"]))
    print("\nBLIND-SPOT ESCAPE: fitted top-5 variants outside EVERY scorer's top-20")
    print("   mean per assay: %.3f | assays with >=1 escape: %d of %d"
          % (out["blind_spot_escape"]["mean_fitted_top5_outside_every_scorer_top20"],
             out["blind_spot_escape"]["assays_with_at_least_one_escape"], len(rows)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
