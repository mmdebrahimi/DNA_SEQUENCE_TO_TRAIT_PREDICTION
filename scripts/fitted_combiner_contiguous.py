"""Does the fitted-combiner gain survive a CONTIGUOUS-BLOCK position split?

The parity split in scripts/fitted_combiner.py puts positions 100 and 101 on OPPOSITE sides.
If fitness is autocorrelated along the sequence, the train half is then informative about the
test half in a way a real deployment is not -- a user assays a REGION and predicts elsewhere.
That was recorded as the sharpest limit of wiki/fitted_combiner_result_2026-12-28.json and as
UNRUN. It is nearly free, so it is run here rather than left as a caveat.

Split: sorted unique positions cut in half. BOTH DIRECTIONS are scored and averaged
(first-half-train and second-half-train), because one direction alone confounds the result
with N-terminal-vs-C-terminal biology -- termini differ systematically in constraint.

Everything else is byte-identical in logic to the parity runner: same ridge, same inner-split
alpha search, same train-only standardisation, same captured-fraction metric on the held-out
pool, same shuffled-label control.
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


def ridge_fit(X, y, a):
    return np.linalg.solve(X.T @ X + a * np.eye(X.shape[1]), X.T @ y)


def fit_rank(Z, y, tr, te, trpos_sorted, pos, rng=None):
    ytr = y[tr].copy()
    if rng is not None:
        rng.shuffle(ytr)
    # inner split of TRAIN by the SAME contiguous rule, so alpha never sees the test pool
    half = len(trpos_sorted) // 2
    inner = set(trpos_sorted[:half])
    f = [i for i, g in enumerate(tr) if pos[g] in inner]
    v = [i for i, g in enumerate(tr) if pos[g] not in inner]
    best_a, best_err = ALPHAS[len(ALPHAS) // 2], None
    if len(f) >= 20 and len(v) >= 20:
        for a in ALPHAS:
            w = ridge_fit(Z[tr][f], ytr[f] - ytr[f].mean(), a)
            e = float(np.mean((Z[tr][v] @ w + ytr[f].mean() - ytr[v]) ** 2))
            if best_err is None or e < best_err:
                best_err, best_a = e, a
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
    inc_i = complete.index(INC)

    rng = random.Random(SEED)
    per_dir = {"first_half_train": [], "second_half_train": []}
    for name, (pos, dms, sc) in usable.items():
        uniq = sorted(set(pos))
        half = len(uniq) // 2
        y = np.array(dms, dtype=float)
        Mraw = np.array([[sc[c][i] if sc[c][i] is not None else np.nan for c in complete]
                         for i in range(len(dms))], dtype=float)
        for label, trpos in (("first_half_train", set(uniq[:half])),
                             ("second_half_train", set(uniq[half:]))):
            tr = [i for i in range(len(dms)) if pos[i] in trpos]
            te = [i for i in range(len(dms)) if pos[i] not in trpos]
            if len(tr) < MIN_TRAIN or len(te) < MIN_TEST:
                continue
            mu = np.nanmean(Mraw[tr], axis=0); sd = np.nanstd(Mraw[tr], axis=0); sd[sd == 0] = 1.0
            Z = (np.where(np.isnan(Mraw), mu, Mraw) - mu) / sd
            y_te = y[te]; med, mx = statistics.median(y_te), max(y_te)
            if mx <= med:
                continue
            cap = lambda sel: (max(y_te[j] for j in sel) - med) / (mx - med)
            trs = sorted(trpos)
            real = fit_rank(Z, y, tr, te, trs, pos)
            shuf = fit_rank(Z, y, tr, te, trs, pos, rng=rng)
            inc = np.argsort(-Z[te][:, inc_i])
            rec = {"assay": name, "n_test": len(te), "cap": {}}
            for k in BUDGETS:
                rnd = statistics.fmean(cap(rng.sample(range(len(te)), min(k, len(te)))) for _ in range(200))
                rec["cap"][str(k)] = {"fitted": cap(real[:k]), "shuffled": cap(shuf[:k]),
                                      "incumbent": cap(inc[:k]), "random": rnd}
            per_dir[label].append(rec)

    def summarise(rows):
        agg = {str(k): {key: round(statistics.fmean(r["cap"][str(k)][key] for r in rows), 5)
                        for key in ("fitted", "shuffled", "incumbent", "random")} for k in BUDGETS}
        st = {}
        for k in BUDGETS:
            d = [r["cap"][str(k)]["fitted"] - r["cap"][str(k)]["incumbent"] for r in rows]
            n = len(d)
            b = sorted(statistics.fmean(d[rng.randrange(n)] for _ in range(n)) for _ in range(BOOT))
            w = sum(1 for x in d if x > 0); l = sum(1 for x in d if x < 0); m = w + l
            if m:
                c = [1.0]
                for i in range(1, m + 1):
                    c.append(c[-1] * (m - i + 1) / i)
                p = min(1.0, 2.0 * sum(c[i] for i in range(min(w, l) + 1)) / sum(c))
            else:
                p = 1.0
            st[str(k)] = {"mean_delta": round(statistics.fmean(d), 5),
                          "median_delta": round(statistics.median(d), 5),
                          "ci95": [round(b[int(.025 * BOOT)], 5), round(b[int(.975 * BOOT)], 5)],
                          "wins": w, "losses": l, "ties": n - w - l, "sign_p": round(p, 6),
                          "shuffled_minus_incumbent": round(statistics.fmean(
                              r["cap"][str(k)]["shuffled"] - r["cap"][str(k)]["incumbent"] for r in rows), 5)}
        return {"n_assays": len(rows), "mean_captured_fraction": agg, "fitted_vs_incumbent": st}

    out = {"schema": "fitted-combiner-contiguous-v1", "date": "2026-12-28", "scorers": len(complete),
           "boot": BOOT, "seed": SEED,
           "directions": {k: summarise(v) for k, v in per_dir.items() if v}}
    json.dump(out, open(os.environ.get("OUT", "fitted_contig_result.json"), "w"), indent=2)

    for lab, s in out["directions"].items():
        print("\n=== %s (n=%d assays) ===" % (lab, s["n_assays"]))
        print("   budget | fitted | shuffled | incumbent | random")
        for k in BUDGETS:
            a = s["mean_captured_fraction"][str(k)]
            print("   k=%-4d | %6.4f | %8.4f | %9.4f | %.4f"
                  % (k, a["fitted"], a["shuffled"], a["incumbent"], a["random"]))
        for k in BUDGETS:
            t = s["fitted_vs_incumbent"][str(k)]
            print("   k=%-4d delta %+.5f (med %+.5f) CI95 [%+.5f, %+.5f] W/L/T %d/%d/%d sign-p %.2e | shuf-inc %+.4f"
                  % (k, t["mean_delta"], t["median_delta"], t["ci95"][0], t["ci95"][1],
                     t["wins"], t["losses"], t["ties"], t["sign_p"], t["shuffled_minus_incumbent"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
