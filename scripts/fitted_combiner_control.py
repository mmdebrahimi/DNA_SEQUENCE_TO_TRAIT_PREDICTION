"""Negative control + paired CI for the fitted-combiner arm.

THE CONTROL: refit the SAME ridge on SHUFFLED train labels. The features, the position
split, the standardisation and the alpha search are untouched; only the train response is
permuted. A model that learns nothing from the labels must land near random on the unseen
pool. If the shuffled fit still beats the incumbent, the gain is structural leakage rather
than learning, and the arm is dead.

Also: a paired bootstrap CI over assays, and a sign test, because a mean of +0.0996 against
a median of +0.0043 is the signature of a heavy tail, not of a broad effect.
"""
import csv, os, re, sys, json, random, statistics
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
BOOT, SEED = 10000, 20261228


def fnum(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def ridge_fit(X, y, alpha):
    return np.linalg.solve(X.T @ X + alpha * np.eye(X.shape[1]), X.T @ y)


def fit_and_rank(Z, y, tr, te, seen_pos, pos, rng=None):
    """Fit ridge on train rows; return the test-row ranking. rng != None shuffles train y."""
    ytr = y[tr].copy()
    if rng is not None:
        rng.shuffle(ytr)
    tr_pos = sorted(seen_pos)
    inner = {p for i, p in enumerate(tr_pos) if i % 2 == 0}
    f = [i for i, g in enumerate(tr) if pos[g] in inner]
    v = [i for i, g in enumerate(tr) if pos[g] not in inner]
    best_a, best_err = ALPHAS[len(ALPHAS) // 2], None
    if len(f) >= 20 and len(v) >= 20:
        for a in ALPHAS:
            w = ridge_fit(Z[tr][f], ytr[f] - ytr[f].mean(), a)
            err = float(np.mean((Z[tr][v] @ w + ytr[f].mean() - ytr[v]) ** 2))
            if best_err is None or err < best_err:
                best_err, best_a = err, a
    w = ridge_fit(Z[tr], ytr - ytr.mean(), best_a)
    return np.argsort(-(Z[te] @ w))


def main():
    files = sorted(f for f in os.listdir(PG) if f.endswith(".csv"))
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
            continue
        cnt = Counter(dms)
        if cnt.most_common(1)[0][1] / len(dms) > MODE_SHARE_MAX or len(cnt) < DISTINCT_MIN:
            continue
        here = {c for c, v in sc.items() if sum(1 for x in v if x is not None) >= MIN_COL_FRAC * len(dms)}
        complete = here if complete is None else (complete & here)
        usable[fn.replace(".csv", "")] = (pos, dms, sc)
    complete = sorted(complete)

    rng = random.Random(SEED)
    rows = []
    for name, (pos, dms, sc) in usable.items():
        uniq = sorted(set(pos))
        seen_pos = {p for i, p in enumerate(uniq) if i % 2 == 0}
        tr = [i for i in range(len(dms)) if pos[i] in seen_pos]
        te = [i for i in range(len(dms)) if pos[i] not in seen_pos]
        if len(tr) < MIN_TRAIN or len(te) < MIN_TEST:
            continue
        M = np.array([[sc[c][i] if sc[c][i] is not None else np.nan for c in complete]
                      for i in range(len(dms))], dtype=float)
        y = np.array(dms, dtype=float)
        mu = np.nanmean(M[tr], axis=0); sd = np.nanstd(M[tr], axis=0); sd[sd == 0] = 1.0
        Z = (np.where(np.isnan(M), mu, M) - mu) / sd
        y_te = y[te]; med, mx = statistics.median(y_te), max(y_te)
        if mx <= med:
            continue
        cap = lambda sel: (max(y_te[j] for j in sel) - med) / (mx - med)

        real = fit_and_rank(Z, y, tr, te, seen_pos, pos, rng=None)
        shuf = fit_and_rank(Z, y, tr, te, seen_pos, pos, rng=rng)
        inc_i = complete.index(INC)
        inc = np.argsort(-Z[te][:, inc_i])
        rand_pool = list(range(len(te)))

        rec = {"assay": name, "n_test": len(te), "cap": {}}
        for k in BUDGETS:
            rnd = statistics.fmean(cap(rng.sample(rand_pool, min(k, len(te)))) for _ in range(200))
            rec["cap"][str(k)] = {"fitted": cap(real[:k]), "shuffled_control": cap(shuf[:k]),
                                  "incumbent": cap(inc[:k]), "random": rnd}
        rows.append(rec)

    agg = {str(k): {key: round(statistics.fmean(r["cap"][str(k)][key] for r in rows), 5)
                    for key in ("fitted", "shuffled_control", "incumbent", "random")} for k in BUDGETS}

    stats = {}
    for k in BUDGETS:
        d = [r["cap"][str(k)]["fitted"] - r["cap"][str(k)]["incumbent"] for r in rows]
        n = len(d)
        boots = sorted(statistics.fmean(d[rng.randrange(n)] for _ in range(n)) for _ in range(BOOT))
        w = sum(1 for x in d if x > 0); l = sum(1 for x in d if x < 0)
        # exact two-sided sign test over the non-tied pairs
        m = w + l
        if m:
            c = [1.0]
            for i in range(1, m + 1):
                c.append(c[-1] * (m - i + 1) / i)
            tot = sum(c); lo = min(w, l)
            p = min(1.0, 2.0 * sum(c[i] for i in range(lo + 1)) / tot)
        else:
            p = 1.0
        sc_d = [r["cap"][str(k)]["shuffled_control"] - r["cap"][str(k)]["incumbent"] for r in rows]
        stats[str(k)] = {"mean_delta": round(statistics.fmean(d), 5),
                         "median_delta": round(statistics.median(d), 5),
                         "ci95": [round(boots[int(0.025 * BOOT)], 5), round(boots[int(0.975 * BOOT)], 5)],
                         "wins": w, "losses": l, "ties": n - w - l, "sign_p": round(p, 6),
                         "shuffled_control_mean_delta_vs_incumbent": round(statistics.fmean(sc_d), 5)}

    out = {"schema": "fitted-combiner-control-v1", "date": "2026-12-28", "n_assays": len(rows),
           "scorers": len(complete), "boot": BOOT, "seed": SEED,
           "mean_captured_fraction": agg, "fitted_vs_incumbent": stats}
    json.dump(out, open(os.environ.get("OUT", "fitted_control_result.json"), "w"), indent=2)

    print("assays %d | scorers %d" % (len(rows), len(complete)))
    print("\nmean CAPTURED FRACTION (unseen positions):")
    print("   budget | fitted | SHUFFLED ctrl | incumbent | random")
    for k in BUDGETS:
        a = agg[str(k)]
        print("   k=%-4d | %6.4f | %13.4f | %9.4f | %.4f"
              % (k, a["fitted"], a["shuffled_control"], a["incumbent"], a["random"]))
    print("\nfitted - incumbent, paired over assays (bootstrap %d):" % BOOT)
    for k in BUDGETS:
        s = stats[str(k)]
        print("   k=%-4d mean %+.5f  median %+.5f  CI95 [%+.5f, %+.5f]  W/L/T %d/%d/%d  sign-p %.2e"
              % (k, s["mean_delta"], s["median_delta"], s["ci95"][0], s["ci95"][1],
                 s["wins"], s["losses"], s["ties"], s["sign_p"]))
    print("\nCONTROL CHECK -- shuffled-train minus incumbent (must be <= 0, i.e. no leak):")
    for k in BUDGETS:
        print("   k=%-4d %+.5f" % (k, stats[str(k)]["shuffled_control_mean_delta_vs_incumbent"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
