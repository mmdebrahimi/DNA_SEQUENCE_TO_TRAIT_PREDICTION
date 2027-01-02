"""Is the conditional rescue DEPLOYABLE? Can local labels tell you WHEN to use it?

wiki/fitted_combiner_result_2026-12-28.json measured that a locally-fitted combiner beats the
zero-shot incumbent only where the incumbent is WEAK (rho -0.57; +0.1996 below median vs -0.0120
above). That is descriptive. It becomes USEFUL only if the weakness is detectable WITHOUT the
test labels -- otherwise the rescue needs an oracle to know when to fire, which is the same wall
wiki/best_proposer_result_2026-12-28.json hit.

THE INFORMATION SETTING IS DIFFERENT HERE, and that is the whole point. best_proposer asked
whether the per-assay scorer choice transfers ACROSS proteins with no local data, and it did not.
A user fitting on their own seen positions HAS labels for those positions, so they can measure
the incumbent's quality directly on the half of the protein they already assayed, and ask whether
that predicts its quality on the half they have not.

POLICY: compute Spearman(incumbent score, measured DMS) on the SEEN positions only -- a quantity
the user can actually compute -- and if it falls below a threshold, propose from the fitted
combiner instead of the incumbent.

THE THRESHOLD IS CHOSEN ON A HELD-OUT SET OF PROTEINS, not on the assays it is graded on
(protein-level, the same split best_proposer used after its assay-level version collapsed). The
policy is then graded against FOUR comparators: always-incumbent, always-fitted, the LABEL-PEEKING
per-assay oracle (the ceiling a perfect gate would reach), and random.

SPLIT: contiguous blocks, BOTH directions, because the parity split was measured to overstate the
gain. Each (assay, direction) is one unit. This is the deployment-realistic shape.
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
SEED = 20261228
GRID = [round(x, 2) for x in np.arange(-0.10, 0.65, 0.05)]


def fnum(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def protein_of(a):
    p = a.split("_")
    return "_".join(p[:2]) if len(p) >= 2 else a


def ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        m = (i + j) / 2.0 + 1
        for t in range(i, j + 1):
            r[o[t]] = m
        i = j + 1
    return r


def spearman(x, y):
    a, b = ranks(x), ranks(y); n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((p - ma) * (q - mb) for p, q in zip(a, b))
    den = (sum((p - ma) ** 2 for p in a) * sum((q - mb) ** 2 for q in b)) ** 0.5
    return num / den if den else 0.0


def ridge_fit(X, y, a):
    return np.linalg.solve(X.T @ X + a * np.eye(X.shape[1]), X.T @ y)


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
    complete = sorted(complete); inc_i = complete.index(INC)

    rng = random.Random(SEED)
    units = []
    for name, (pos, dms, sc) in usable.items():
        uniq = sorted(set(pos)); half = len(uniq) // 2
        y = np.array(dms, dtype=float)
        Mraw = np.array([[sc[c][i] if sc[c][i] is not None else np.nan for c in complete]
                         for i in range(len(dms))], dtype=float)
        for lab, trpos in (("first_half_train", set(uniq[:half])), ("second_half_train", set(uniq[half:]))):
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
            # THE OBSERVABLE: incumbent quality on the SEEN half, computed from seen labels only
            seen_q = spearman([Z[i][inc_i] for i in tr], [y[i] for i in tr])
            trs = sorted(trpos); ih = len(trs) // 2; inner = set(trs[:ih])
            f = [i for i, g in enumerate(tr) if pos[g] in inner]
            v = [i for i, g in enumerate(tr) if pos[g] not in inner]
            ytr = y[tr]
            best_a, best_err = ALPHAS[len(ALPHAS) // 2], None
            if len(f) >= 20 and len(v) >= 20:
                for a in ALPHAS:
                    w = ridge_fit(Z[tr][f], ytr[f] - ytr[f].mean(), a)
                    e = float(np.mean((Z[tr][v] @ w + ytr[f].mean() - ytr[v]) ** 2))
                    if best_err is None or e < best_err:
                        best_err, best_a = e, a
            w = ridge_fit(Z[tr], ytr - ytr.mean(), best_a)
            fit_order = np.argsort(-(Z[te] @ w))
            inc_order = np.argsort(-Z[te][:, inc_i])
            u = {"assay": name, "protein": protein_of(name), "direction": lab,
                 "incumbent_spearman_on_SEEN": round(seen_q, 5), "cap": {}}
            for k in BUDGETS:
                rnd = statistics.fmean(cap(rng.sample(range(len(te)), min(k, len(te)))) for _ in range(200))
                u["cap"][str(k)] = {"fitted": cap(fit_order[:k]), "incumbent": cap(inc_order[:k]), "random": rnd}
            units.append(u)

    proteins = sorted({u["protein"] for u in units})
    sel_p = {p for i, p in enumerate(proteins) if i % 2 == 0}
    sel = [u for u in units if u["protein"] in sel_p]
    hol = [u for u in units if u["protein"] not in sel_p]

    out = {"schema": "rescue-selector-v1", "date": "2026-12-28",
           "n_units": len(units), "n_proteins": len(proteins),
           "n_selection_units": len(sel), "n_holdout_units": len(hol),
           "scorers": len(complete), "seed": SEED, "grid": GRID, "per_budget": {}}

    print("units %d over %d proteins | selection %d / holdout %d" % (len(units), len(proteins), len(sel), len(hol)))
    print("\nIs the observable predictive? Spearman(incumbent-on-SEEN, fitted-minus-incumbent-on-UNSEEN):")
    for k in BUDGETS:
        q = [u["incumbent_spearman_on_SEEN"] for u in units]
        d = [u["cap"][str(k)]["fitted"] - u["cap"][str(k)]["incumbent"] for u in units]
        print("   k=%-4d rho %+.4f" % (k, spearman(q, d)))

    for k in BUDGETS:
        ks = str(k)
        def policy(us, thr):
            return statistics.fmean((u["cap"][ks]["fitted"] if u["incumbent_spearman_on_SEEN"] < thr
                                     else u["cap"][ks]["incumbent"]) for u in us)
        best_thr = max(GRID, key=lambda t: policy(sel, t))
        hp = policy(hol, best_thr)
        hi = statistics.fmean(u["cap"][ks]["incumbent"] for u in hol)
        hf = statistics.fmean(u["cap"][ks]["fitted"] for u in hol)
        hr = statistics.fmean(u["cap"][ks]["random"] for u in hol)
        ho = statistics.fmean(max(u["cap"][ks]["fitted"], u["cap"][ks]["incumbent"]) for u in hol)
        n_fire = sum(1 for u in hol if u["incumbent_spearman_on_SEEN"] < best_thr)
        out["per_budget"][ks] = {"threshold_chosen_on_selection_proteins": best_thr,
            "selection_policy": round(policy(sel, best_thr), 5),
            "holdout": {"policy": round(hp, 5), "always_incumbent": round(hi, 5),
                        "always_fitted": round(hf, 5), "label_peeking_oracle": round(ho, 5),
                        "random": round(hr, 5)},
            "holdout_policy_minus_incumbent": round(hp - hi, 5),
            "holdout_policy_minus_fitted": round(hp - hf, 5),
            "oracle_gap_closed": round((hp - hi) / (ho - hi), 5) if ho > hi else None,
            "units_where_rescue_fires": n_fire, "of_holdout_units": len(hol)}
        print("\n=== k=%d ===  threshold %.2f (chosen on selection proteins)" % (k, best_thr))
        print("   HOLDOUT  policy %.4f | always-incumbent %.4f | always-fitted %.4f | ORACLE %.4f | random %.4f"
              % (hp, hi, hf, ho, hr))
        print("   policy - incumbent %+.5f | policy - fitted %+.5f | oracle gap closed %s | rescue fires on %d/%d"
              % (hp - hi, hp - hf,
                 ("%.1f%%" % (100 * (hp - hi) / (ho - hi))) if ho > hi else "n/a", n_fire, len(hol)))

    out["units"] = units
    json.dump(out, open(os.environ.get("OUT", "rescue_selector_result.json"), "w"), indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
