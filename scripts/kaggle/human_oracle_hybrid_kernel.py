"""Kaggle CPU kernel: conv encoder vs the DEPLOYED 6-mer oracle on human lentiMPRA, shared folds.

Bar: wiki/human_oracle_hybrid_acceptance_bar.json, FROZEN 2026-12-30 before any number here existed.

WHAT IT DOES, per cell (HepG2, K562), per published fold 1..10, on IDENTICAL train/test rows:
  gc      = fit_predict_ridge(feature="gc")       -- the baseline both incumbents are scored against
  kmer6   = fit_predict_ridge(feature="kmer6")    -- THE DEPLOYED HUMAN ORACLE
  conv    = fit_encoder(widths=(6,20,75))         -- the 2026-11-01 eukaryotic arm's encoder
  hybrid  = rank-average(conv, kmer6)             -- the question

It IMPORTS THE REPO'S OWN MODULES rather than vendoring them (they ship in the input dataset and
their sha256 is stamped into the result), so there is no second copy to drift from the owner. That
is the opposite choice from the fine-tune scoring kernel, which had to re-implement because the
model class there was a notebook-local object; here the owners are plain importable modules.

TWO GATES, both of which can only FAIL the run, never pass it quietly:
  RECONCILE -- the conv's per-fold Spearman must reproduce the committed eukaryotic-arm values
               (median within 0.0200). Failure stamps INDETERMINATE_NOT_ANCHORED and the delta is
               still reported: a provenance failure is not a validity failure.
  DEGENERACY -- the shipped assay_degeneracy bar, imported from the prepared substrate.

Exit 0 complete / 3 a rail FIRED (a RESULT, not a crash) / 4 a harness fault.
"""
from __future__ import annotations

import glob
import hashlib
import json
import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path

SEED = 606                 # the eukaryotic arm's seed, reused so the instrument is unchanged
WIDTHS = (6, 20, 75)       # chosen on the BACTERIAL rung and reused unchanged -- NOT a tuned human model
N_BOOT = 10000
BOOT_SEED = 606
RECONCILE_TOL = 0.0200
COMPOSITION_KS = (2, 3, 4)  # k=6 is REFUSED below; see _partials


@dataclass
class Row:
    name: str
    seq: str
    expression: float
    fold: int


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def _find_input() -> Path:
    env = os.environ.get("HH_INPUT")
    if env:
        return Path(env)
    hits = sorted(glob.glob("/kaggle/input/**/human_rows.json", recursive=True))
    if not hits:
        raise SystemExit("harness: human_rows.json not found under /kaggle/input")
    return Path(hits[0]).parent


def _rank(v):
    import numpy as np
    from scipy.stats import rankdata
    return np.asarray(rankdata(np.asarray(v, dtype=float)), dtype=float)


def _spearman(a, b) -> float:
    from scipy.stats import spearmanr
    r = spearmanr(a, b).statistic
    return float(r) if r == r else 0.0


def _partials(measured, conv_pred, seqs) -> dict:
    """Conv's partial Spearman given composition -- the direct human analogue of the bacterial grading.

    THE 4096-COLUMN 6-MER BLOCK IS DELIBERATELY NOT USED AS THE COVARIATE. A fold's test set is
    ~6,100 rows; residualizing against 4,096 covariates on 6,100 points is rank-saturated and would
    drive the partial toward zero BY CONSTRUCTION, which would read as "the conv is redundant" when
    it measures only the adjustment's own degrees of freedom. The composition ladder (mono, k=2,
    k=3, k=4 -> 4/16/64/256 columns) is the same ladder measured on the bacterial rung today. The
    COMBINATION question is answered by the hybrid primary, not by an adjustment.

    TWO FEATURE OWNERS ARE USED, AND THEIR AGREEMENT IS MEASURED RATHER THAN ASSUMED. The kmer6 ARM
    runs `glm.expression.kmer_feature` (which delegates to `glm.falsifier.kmer_features`) because
    that is what the DEPLOYED oracle runs; the COVARIATE LADDER runs `glm.genomewide.kmer_features`
    because that is what today's bacterial composition grading ran, and the whole point of the
    partial is to be comparable to it. MEASURED 2026-12-30 on 300 real HepG2 elements: the two are
    BIT-IDENTICAL at k=1,2,3,4 (max|diff| 0.000e+00), so the comparability is a fact, not a hope.
    They DO diverge on lowercase input -- `genomewide` never calls `.upper()` and returns all zeros
    -- which is a latent duplicate-owner divergence, inert here because every lentiMPRA sequence is
    uppercase. GC is derived from the k=1 block's C+G columns rather than importing
    `eval.regulatory_baselines.gc_content`: on clean ACGT the two are identical by definition
    ((G+C)/len), and deriving it keeps ONE owner for the whole ladder instead of pulling in that
    module's panel_direction / regulatory_metric dependency chain.
    """
    import numpy as np
    sys.path.insert(0, str(_MODS))
    from deconfound import covariate_adjusted_spearman
    from glm.genomewide import kmer_features

    def grade(z, label, out):
        r = covariate_adjusted_spearman(measured, conv_pred, z)
        st = str(r.get("status", "ok"))
        out[label] = round(float(r["partial"]), 4)
        if not st.startswith("ok"):
            out[label + "_status"] = st          # a REFUSAL must never read as a number
        return out

    out = {"raw": round(_spearman(measured, conv_pred), 4), "n_test": len(measured)}
    mono = np.asarray(kmer_features(list(seqs), k=1), dtype=float)
    grade(mono[:, [1, 2]].sum(axis=1), "given_gc", out)      # C + G == gc_content on clean ACGT
    grade(mono, "given_mono", out)
    for k in COMPOSITION_KS:
        grade(np.asarray(kmer_features(list(seqs), k=k), dtype=float), "given_k%d" % k, out)
    out["covariate_note"] = ("k=6 refused: 4096 covariates on ~6.1k test rows is rank-saturated; "
                             "ladder owner is glm.genomewide.kmer_features (bacterial-comparable), "
                             "the kmer6 ARM owner is glm.expression.kmer_feature (deployed oracle)")
    return out


def _bootstrap(deltas: list, n_boot: int = N_BOOT, seed: int = BOOT_SEED) -> dict:
    import numpy as np
    g = np.asarray(deltas, dtype=float)
    rng = np.random.default_rng(seed)
    draws = rng.choice(g, size=(n_boot, g.size), replace=True).mean(axis=1)
    return {"mean": round(float(g.mean()), 4),
            "ci_lo": round(float(np.percentile(draws, 2.5)), 4),
            "ci_hi": round(float(np.percentile(draws, 97.5)), 4),
            "n_boot": n_boot, "n_folds": int(g.size), "seed": seed}


def _classify(ci_lo: float, ci_hi: float) -> tuple:
    if ci_lo > 0.0:
        return ("HYBRID_ADDS",
                "the conv carries judge-relevant signal the deployed 6-mer oracle lacks; changing "
                "the deployed judge is a USER AUTHORITY CALL, surfaced not taken")
    if ci_hi < 0.0:
        return ("HYBRID_HURTS",
                "naive rank-averaging degrades the deployed judge on this substrate; the bacterial "
                "HYBRID_ADDS pattern does NOT transfer, and that non-transfer is the result")
    return ("HYBRID_NEUTRAL",
            "the two arms are REDUNDANT as judges: no detectable complementarity. A real outcome -- "
            "it retires the hybrid question on this rung and leaves the deployed oracle justified")


FLANK = 15  # the lentiMPRA 15 nt adaptors; MEASURED constant, verified before any strip


def _strip_flanks(seqs: list) -> tuple:
    """Strip the constant 15 nt adaptors -> the design bar's PRIMARY 200 nt geometry.

    REFUSES unless the flanks really are constant. The whole justification for stripping is that
    they carry zero natural variability (one distinct value, share 1.0000, identical in both cells,
    re-verified 2026-12-30); stripping a VARIABLE flank would delete real sequence instead of a
    library-construction artefact, so the precondition is checked rather than trusted.
    """
    from collections import Counter
    c5 = Counter(x[:FLANK] for x in seqs)
    c3 = Counter(x[-FLANK:] for x in seqs)
    if len(c5) != 1 or len(c3) != 1:
        raise SystemExit("harness: refusing to strip -- flanks are NOT constant (5' distinct=%d, "
                         "3' distinct=%d)" % (len(c5), len(c3)))
    return ([x[FLANK:-FLANK] for x in seqs],
            {"flank_nt": FLANK, "flank5": c5.most_common(1)[0][0], "flank3": c3.most_common(1)[0][0],
             "flank5_distinct": 1, "flank3_distinct": 1, "stripped_length": len(seqs[0]) - 2 * FLANK})


def run_cell(cell: str, d: dict, *, folds, limit: int, out_path: Path, rec: dict,
             preds: dict) -> dict:
    sys.path.insert(0, str(_MODS))
    from glm.encoder import fit_encoder
    from glm.expression import fit_predict_ridge

    off = float(d["activity_offset"])
    seqs = list(d["seqs"])
    strip_info = None
    if _STRIP:
        seqs, strip_info = _strip_flanks(seqs)
    rows_all = [Row(name="e%d" % i, seq=s, expression=a + off, fold=f)
                for i, (s, a, f) in enumerate(zip(seqs, d["activity"], d["fold"]))]
    if limit:
        rows_all = rows_all[:limit]
    assert min(r.expression for r in rows_all) > 0.0, "shift failed; log1p would produce NaN"

    per_fold, deltas = [], []
    for f in folds:
        t0 = time.time()
        train = [r for r in rows_all if r.fold != f]
        test = [r for r in rows_all if r.fold == f]
        if not train or not test:
            return {"status": "INDETERMINATE_NO_FOLDS",
                    "detail": "fold %r leaves an empty side (train=%d test=%d)" % (f, len(train), len(test))}
        measured = [r.expression for r in test]

        gc = fit_predict_ridge(train, test, feature="gc", return_pred=True)
        k6 = fit_predict_ridge(train, test, feature="kmer6", return_pred=True)
        cv = fit_encoder(train, test, widths=WIDTHS, seed=SEED, device="cpu",
                         group_key=lambda r: str(r.fold))
        cp = cv.get("predictions")
        if cp is None:
            raise SystemExit("harness: fit_encoder returned no predictions")

        hyb = (_rank(cp) + _rank(k6["pred"])) / 2.0
        s_k6 = _spearman(k6["pred"], measured)
        s_cv = _spearman(cp, measured)
        s_hy = _spearman(hyb, measured)
        delta = s_hy - s_k6
        deltas.append(delta)
        row = {"fold": f, "n_train": len(train), "n_test": len(test),
               "gc": round(float(gc["spearman"]), 4), "kmer6": round(s_k6, 4),
               "conv": round(s_cv, 4), "hybrid": round(s_hy, 4),
               "hybrid_minus_kmer6": round(delta, 4),
               "conv_minus_kmer6": round(s_cv - s_k6, 4),
               "seconds": round(time.time() - t0, 1)}
        if f == folds[0]:
            row["conv_partial_given_composition"] = _partials(measured, cp, [r.seq for r in test])
            row["conv_protocol"] = {k: v for k, v in cv.items()
                                    if k in ("epochs_run", "n_train", "n_val", "widths",
                                             "channels", "device", "early_stopped")}
        per_fold.append(row)
        # PERSIST THE PREDICTIONS. The incumbent arm dropped them
        # (`scripts/eukaryotic_arm_run.py:111`: `conv.pop("predictions", None)  # ... never
        # serialised`) and that is exactly why this arm had to RETRAIN the conv to ask a new
        # question of the same folds. v1 of this kernel repeated the mistake: its rows carried only
        # scalars, so the FITTED-combiner follow-up THIS ARM'S OWN FROZEN BAR names -- a fixed
        # rank-average bounds naive combination only -- would have cost another ~3 h of CPU. They go
        # in a SEPARATE sidecar, never in the wiki artifact, so the committed result stays scalar.
        preds.setdefault(cell, {})[str(f)] = {
            "conv": [round(float(v), 6) for v in cp],
            "kmer6": [round(float(v), 6) for v in k6["pred"]],
            "measured": [round(float(v), 6) for v in measured],
            "name": [r.name for r in test],
        }
        print("  %-6s fold %-2d gc %.4f kmer6 %.4f conv %.4f hybrid %.4f delta %+.4f (%.0fs)"
              % (cell, f, row["gc"], row["kmer6"], row["conv"], row["hybrid"], delta, row["seconds"]),
              flush=True)
        rec["cells"][cell] = {"per_fold": per_fold, "status": "RUNNING"}
        _write(out_path, rec)

    import statistics as st
    med = {k: round(st.median([r[k] for r in per_fold]), 4)
           for k in ("gc", "kmer6", "conv", "hybrid", "hybrid_minus_kmer6")}
    anchor = d["reconcile_anchor"]
    if _STRIP:
        # NOT APPLICABLE BY CONSTRUCTION: every committed conv number on this panel is a 230 nt
        # measurement, so there is no 200 nt incumbent to reconcile against. Scoring this as a
        # reconcile FAILURE would report a provenance defect where none exists; the 230 nt anchor
        # is carried through for reference only and explicitly does not gate.
        reconcile = {"applicable": False,
                     "reason": "no_incumbent_at_this_geometry",
                     "detail": ("every committed conv median on this panel (HepG2 0.4853 / K562 "
                                "0.5237) is 230 nt; no 200 nt incumbent exists"),
                     "conv_median_here": med["conv"], "gc_median_here": med["gc"],
                     "conv_median_committed_230nt_for_reference_only": anchor["conv_median"],
                     "pass": True, "source": anchor["source"]}
    else:
        rc_delta = round(med["conv"] - float(anchor["conv_median"]), 4)
        reconcile = {"applicable": True, "conv_median_here": med["conv"],
                     "conv_median_committed": anchor["conv_median"],
                     "delta": rc_delta, "tol": RECONCILE_TOL,
                     "pass": abs(rc_delta) <= RECONCILE_TOL, "source": anchor["source"],
                     "gc_median_here": med["gc"], "gc_median_committed": anchor["gc_median"]}
    out = {"status": "SCORED", "per_fold": per_fold, "medians": med,
           "bootstrap": _bootstrap(deltas), "reconcile": reconcile,
           "geometry": "element_200nt_adaptors_stripped" if _STRIP else "full_230nt_as_shipped"}
    if strip_info:
        out["strip"] = strip_info
    return out


def _write(p: Path, obj: dict) -> None:
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, indent=2, sort_keys=True), encoding="utf-8")
    os.replace(tmp, p)


_MODS = Path(".")
_STRIP = False


def main(argv=None) -> int:
    global _MODS, _STRIP
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", default="HepG2,K562")
    ap.add_argument("--folds", default="")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--strip-flanks", action="store_true",
                    help="strip the constant 15 nt adaptors -> the design bar PRIMARY 200 nt geometry")
    ap.add_argument("--out", default="")
    a = ap.parse_args(argv)

    inp = _find_input()
    _MODS = inp
    _STRIP = bool(a.strip_flanks)
    sub = json.loads((inp / "human_rows.json").read_text(encoding="utf-8"))
    outdir = Path(os.environ.get("HH_OUT", "/kaggle/working"))
    outdir.mkdir(parents=True, exist_ok=True)
    out_path = Path(a.out) if a.out else outdir / "human_oracle_hybrid.json"

    # keyed by RELATIVE PATH, not p.name: three different __init__.py ship here and a name key
    # would silently keep one and drop two from the provenance record.
    mods = {p.relative_to(inp).as_posix(): _sha256(p)
            for p in sorted(inp.rglob("*.py")) if "__pycache__" not in p.parts}
    rec = {"schema": "human-oracle-hybrid-result-v1", "date": time.strftime("%Y-%m-%d"),
           "bar": "wiki/human_oracle_hybrid_acceptance_bar.json",
           "seed": SEED, "widths": list(WIDTHS), "module_sha256": mods,
           "geometry": "element_200nt_adaptors_stripped" if _STRIP else "full_230nt_as_shipped",
           "input_sha256": _sha256(inp / "human_rows.json"),
           "dry_run": bool(a.limit), "cells": {}, "failed_gates": []}
    if a.limit:
        rec["DRYRUN_NOT_A_RESULT"] = ("--limit subsamples rows, so every number here is a PLUMBING "
                                      "check and no verdict is a result")

    folds = ([int(x) for x in a.folds.split(",") if x]
             if a.folds else sorted({int(f) for f in sub["cells"][a.cells.split(",")[0]]["fold"]}))
    preds: dict = {}
    t0 = time.time()
    for cell in [c for c in a.cells.split(",") if c]:
        d = sub["cells"][cell]
        if d["activity_mode_share"] > 0.25 or d["activity_distinct_levels"] < 20:
            rec["cells"][cell] = {"status": "INDETERMINATE_DEGENERATE_TARGET",
                                  "mode_share": d["activity_mode_share"],
                                  "distinct_levels": d["activity_distinct_levels"]}
            rec["failed_gates"].append("DEGENERACY:%s" % cell)
            continue
        print("%s: %d rows, folds %s" % (cell, len(d["seqs"]), folds), flush=True)
        res = run_cell(cell, d, folds=folds, limit=a.limit, out_path=out_path, rec=rec,
                       preds=preds)
        if res["status"] == "SCORED":
            if not res["reconcile"]["pass"] and not a.limit:
                res["verdict"] = "INDETERMINATE_NOT_ANCHORED"
                res["verdict_detail"] = ("conv median %.4f vs committed %.4f (delta %+.4f, tol %.4f): "
                                         "internally valid, NOT anchored to the incumbent"
                                         % (res["reconcile"]["conv_median_here"],
                                            res["reconcile"]["conv_median_committed"],
                                            res["reconcile"]["delta"], RECONCILE_TOL))
                rec["failed_gates"].append("RECONCILE:%s" % cell)
            else:
                v, why = _classify(res["bootstrap"]["ci_lo"], res["bootstrap"]["ci_hi"])
                res["verdict"] = ("SYNTHETIC_DRYRUN:" + v) if a.limit else v
                res["verdict_detail"] = why
        else:
            rec["failed_gates"].append("%s:%s" % (res["status"], cell))
        rec["cells"][cell] = res
        _write(out_path, rec)

    rec["wall_seconds"] = round(time.time() - t0, 1)
    if preds:
        side = out_path.with_name(out_path.stem + "_predictions.json")
        _write(side, {"schema": "human-oracle-hybrid-predictions-v1",
                      "geometry": rec["geometry"], "seed": SEED,
                      "input_sha256": rec["input_sha256"], "cells": preds})
        rec["predictions_sidecar"] = side.name
        rec["predictions_sidecar_bytes"] = side.stat().st_size
    _write(out_path, rec)
    print("wrote %s | failed_gates=%s" % (out_path, rec["failed_gates"]), flush=True)
    return 3 if rec["failed_gates"] else 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except SystemExit:
        raise
    except Exception as e:
        print("harness fault: %r" % (e,), flush=True)
        raise SystemExit(4)
