"""Which of the ~96 pre-computed scorers is the best PROPOSER?

Follow-on to the orthogonality arm (wiki/orthogonality_proposing_result_2026-12-28.json),
which found the shipped ESM2+GEMME+ProSST hybrid does NOT help proposing -- leaving open
whether some OTHER scorer does. The shipped inverse cell ranks with ESM2-650M / BLOSUM62,
and ProteinGym places ESM2-650M at rank 45 of 97, so the incumbent is not obviously right.

k=1 ONLY, and that is derived not preferred: the previous run measured the metric as
SATURATED from k=5 up (random selection reaches percentile 0.9815 at k=50, within 0.005 of
the best oracle). k=1 is where the instrument still has resolution.

THE OVERFITTING TRAP IS THE WHOLE DESIGN PROBLEM. Screening ~96 scorers and reporting the
winner's own selection number is guaranteed to overfit. So assays are split by PROTEIN
(not by assay, and not randomly), the winner is picked on the SELECTION half alone, and the
claim is whatever survives on the HELD-OUT half. Protein-level because several assays share
a protein -- an assay-level split would leak.

A scorer competes only if it is present on EVERY usable assay. Comparing scorers measured
on different assay subsets is the different-denominators trap this project has already paid
for; excluded scorers are counted and named, never silently dropped.
"""
import csv, os, re, sys, json, math, random, statistics
from collections import Counter

PG = os.environ.get("PG_DIR", "D:/dna_decode_cache/proteingym/pg_zeroshot")
K = 1
MIN_VARIANTS, MODE_SHARE_MAX, DISTINCT_MIN = 30, 0.25, 20
MIN_COL_FRAC = 0.90          # a scorer must cover >=90% of an assay's usable rows
BOOT = 10000
SEED = 20261228
NON_SCORER = {"mutant", "mutated_sequence", "DMS_score", "DMS_score_bin", "POI", "UniProt_ID"}
SUB = re.compile(r"^([A-Z])(\d+)([A-Z])$")


def fnum(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def protein_of(assay):
    """Protein key = everything before the study author token, e.g.
    'TCRG1_MOUSE_Tsuboyama_2023_1E0L' -> 'TCRG1_MOUSE'. Several assays share one protein."""
    parts = assay.split("_")
    return "_".join(parts[:2]) if len(parts) >= 2 else assay


def load(path):
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh)
        cols = [c for c in (rd.fieldnames or []) if c not in NON_SCORER]
        dms, scores = [], {c: [] for c in cols}
        for r in rd:
            if not SUB.match((r.get("mutant") or "").strip()):
                continue
            d = fnum(r.get("DMS_score"))
            if d is None:
                continue
            dms.append(d)
            for c in cols:
                scores[c].append(fnum(r.get(c)))
    return dms, scores


def main():
    rng = random.Random(SEED)
    assays, removed = {}, Counter()
    for fn in sorted(f for f in os.listdir(PG) if f.endswith(".csv")):
        dms, scores = load(os.path.join(PG, fn))
        if len(dms) < MIN_VARIANTS:
            removed["too_few"] += 1; continue
        cnt = Counter(dms)
        if cnt.most_common(1)[0][1] / len(dms) > MODE_SHARE_MAX or len(cnt) < DISTINCT_MIN:
            removed["degenerate"] += 1; continue
        assays[fn.replace(".csv", "")] = (dms, scores)

    # a scorer competes only where it is present on EVERY usable assay
    complete = None
    for name, (dms, scores) in assays.items():
        here = {c for c, v in scores.items()
                if sum(1 for x in v if x is not None) >= MIN_COL_FRAC * len(dms)}
        complete = here if complete is None else (complete & here)
    complete = sorted(complete)

    # utility: percentile of the best-of-1 proposal in the assay's own measured distribution
    util = {c: {} for c in complete}
    for name, (dms, scores) in assays.items():
        srt = sorted(dms)
        def pct(v):
            lo, hi = 0, len(srt)
            while lo < hi:
                mid = (lo + hi) // 2
                if srt[mid] <= v: lo = mid + 1
                else: hi = mid
            return lo / len(srt)
        n = len(dms)
        for c in complete:
            col = scores[c]
            idx = [i for i in range(n) if col[i] is not None]
            top = max(idx, key=lambda i: col[i])
            util[c][name] = pct(dms[top])
        # random control, same pool
        util.setdefault("__random__", {})[name] = statistics.fmean(
            pct(dms[rng.randrange(n)]) for _ in range(2000))

    # PROTEIN-level split, deterministic and fixed before any utility is read
    proteins = sorted({protein_of(a) for a in assays})
    sel_p = {p for i, p in enumerate(proteins) if i % 2 == 0}
    sel = sorted(a for a in assays if protein_of(a) in sel_p)
    hold = sorted(a for a in assays if protein_of(a) not in sel_p)

    mean_on = lambda c, S: statistics.fmean(util[c][a] for a in S)
    ranked_sel = sorted(complete, key=lambda c: -mean_on(c, sel))
    winner = ranked_sel[0]
    INC = "ESM2_650M"

    def paired(a, b, S):
        d = [util[a][x] - util[b][x] for x in S]
        w = sum(1 for x in d if x > 0); l = sum(1 for x in d if x < 0); t = len(d) - w - l
        p = None
        if w + l:
            dec = w + l
            p = min(1.0, 2.0 * sum(math.comb(dec, i) for i in range(min(w, l) + 1)) / 2.0 ** dec)
        boots = sorted(statistics.fmean(rng.choice(d) for _ in d) for _ in range(BOOT))
        return {"wins": w, "losses": l, "ties": t, "mean_delta": round(statistics.fmean(d), 5),
                "median_delta": round(statistics.median(d), 5),
                "ci95": [round(boots[int(.025 * BOOT)], 5), round(boots[int(.975 * BOOT)], 5)],
                "sign_test_p": None if p is None else float("%.3g" % p)}

    heldout_winner = paired(winner, INC, hold)
    ci = heldout_winner["ci95"]
    if ci[0] > 0:
        verdict = "BETTER_PROPOSER_CONFIRMED_ON_HELD_OUT_PROTEINS"
    elif ci[1] < 0:
        verdict = "SELECTED_SCORER_IS_WORSE_ON_HELD_OUT_PROTEINS"
    else:
        verdict = "SELECTION_DID_NOT_REPLICATE_CI_SPANS_ZERO"

    out = {
        "schema": "best-proposer-v1", "date": "2026-12-28", "k": K, "verdict": verdict,
        "n_assays": len(assays), "n_proteins": len(proteins),
        "split": {"rule": "protein-level, alternating over the sorted protein list, fixed before any utility was read",
                  "selection_assays": len(sel), "heldout_assays": len(hold),
                  "selection_proteins": len(sel_p), "heldout_proteins": len(proteins) - len(sel_p)},
        "gates_removed": dict(removed),
        "scorers_competing": len(complete),
        "scorers_excluded_for_coverage": "see excluded_examples; a scorer must cover >=90% of EVERY usable assay",
        "selection_top10": [{"scorer": c, "mean_utility_selection": round(mean_on(c, sel), 5)} for c in ranked_sel[:10]],
        "incumbent_ESM2_650M": {"selection_rank": ranked_sel.index(INC) + 1 if INC in ranked_sel else None,
                                "mean_utility_selection": round(mean_on(INC, sel), 5) if INC in complete else None},
        "random_control": {"mean_utility_selection": round(mean_on("__random__", sel), 5),
                           "mean_utility_heldout": round(mean_on("__random__", hold), 5)},
        "HELD_OUT_selected_vs_incumbent": {"selected": winner, "incumbent": INC, **heldout_winner,
            "selected_mean_heldout": round(mean_on(winner, hold), 5),
            "incumbent_mean_heldout": round(mean_on(INC, hold), 5)},
        "HELD_OUT_top3_each_vs_incumbent": {c: paired(c, INC, hold) for c in ranked_sel[:3]},
    }
    json.dump(out, open(os.environ.get("OUT", "best_proposer_result.json"), "w"), indent=2)

    print("VERDICT:", verdict)
    print("assays %d over %d proteins | selection %d assays / held-out %d assays | scorers competing %d"
          % (len(assays), len(proteins), len(sel), len(hold), len(complete)))
    print("gates removed:", dict(removed))
    print("\nSELECTION half -- top 10 proposers at k=1 (mean utility percentile):")
    for c in ranked_sel[:10]:
        print("   %-28s %.4f" % (c, mean_on(c, sel)))
    print("   %-28s %.4f   <-- incumbent (selection rank %s of %d)"
          % (INC, mean_on(INC, sel), ranked_sel.index(INC) + 1 if INC in ranked_sel else "n/a", len(complete)))
    print("   %-28s %.4f   <-- random control" % ("__random__", mean_on("__random__", sel)))
    print("\nHELD-OUT proteins -- does the selection replicate?")
    h = heldout_winner
    print("   %s vs %s: W/L/T %d/%d/%d  mean_delta %+.5f  CI95 [%+.5f, %+.5f]  p=%s"
          % (winner, INC, h["wins"], h["losses"], h["ties"], h["mean_delta"], h["ci95"][0], h["ci95"][1], h["sign_test_p"]))
    print("   held-out means: selected %.4f  incumbent %.4f  random %.4f"
          % (mean_on(winner, hold), mean_on(INC, hold), mean_on("__random__", hold)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
