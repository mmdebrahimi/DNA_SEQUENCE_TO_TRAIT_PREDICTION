"""How noisy is the number the design bar SUBTRACTS? The null arm's own seed spread.

WHY THIS EXISTS, AND IT IS THE ARTIFACT'S OWN WORDS. wiki/glm_human_stratified_null_fold9_2026-11-22.json
ships `frac_sd_note`: "first-order propagation of the DENOMINATOR's spread only. The null arm's own
seed spread is NOT included, so this is a floor on each fraction's uncertainty and not its total."
That is a dated, self-identified gap, and the frozen design bar makes it load-bearing: its SECONDARY
decision quantity is the generator's top-target lift MINUS the activity-stratified null's lift, and
the committed null lift (K562 0.3913, HepG2 read from the same file) is ONE DRAW with no spread.

WHAT THIS IS NOT. It is NOT the bar's tolerance. The bar says the tolerance is the GENERATED set's own
seed spread, and no generator exists yet. Measuring the null's spread and calling it the tolerance
would be substituting one variance for another -- the error this repo already records twice (a power
estimate sized from the wrong variance component; a tolerance band taken from a quantity the contrast
does not vary). What this measures is the SUBTRAHEND's noise, which propagates into the margin no
matter what the generator does, and which nothing has measured.

RECONCILE FIRST. Seed 0 must reproduce the committed stratified rho AND lift for the cell before any
new seed is believed. The sibling purge-sensitivity harness found a real divergence that way, so this
is not ceremony. A mismatch exits 4 and withholds the spread.

REUSE, NOT REIMPLEMENTATION. The arm is rebuilt from the SAME pieces the committed run used --
dna_decode.glm.baselines.MarkovGenerator, scripts.glm_human_stratified_null.{fit_oracle,quintiles},
and the oracle's own ADAPTOR / LOCAL_DIR / ORACLE_TRAIN_FOLDS -- with the per-stratum seed expression
`seed + qi` copied verbatim. The oracle is fit ONCE and reused across seeds: it does not depend on the
seed, and re-fitting it per seed would spend the dominant cost for nothing.
"""
from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dna_decode.glm.baselines import MarkovGenerator  # noqa: E402
from dna_decode.glm.lentimpra import load_cell  # noqa: E402
from scripts.glm_human_activity_oracle import (  # noqa: E402
    ADAPTOR, LOCAL_DIR, ORACLE_TRAIN_FOLDS, spearman,
)
from scripts.glm_human_stratified_null import (  # noqa: E402
    ELEMENT_BP, GENERATOR_FOLDS, ORDER, fit_oracle, quintiles,
)

COMMITTED = ROOT / "wiki" / "glm_human_stratified_null_fold9_2026-11-22.json"
OUT = ROOT / "wiki" / "null_lift_seed_spread_2026-12-31.json"
#: the committed run's own defaults; changing either makes seed 0 a DIFFERENT quantity, not a re-draw
PER_STRATUM = 240
N_STRATA = 5
RECONCILE_TOL = 1e-4


def _strip(s: str) -> str:
    return s[ADAPTOR:len(s) - ADAPTOR]


def stratified_arm(strata, oracle, seed: int):
    """One independent draw of the committed `stratified` arm. Verbatim seed expression."""
    targets, preds, counts = [], [], []
    for qi, stratum in enumerate(strata):
        ch = MarkovGenerator(order=ORDER, seed=seed + qi).fit([_strip(r.seq) for r in stratum])
        p = oracle(ch.generate(PER_STRATUM, ELEMENT_BP))
        counts.append(len(p))
        targets.extend([qi] * len(p))
        preds.extend(p)
    by_q, off = [], 0
    for c in counts:
        by_q.append(statistics.fmean(preds[off:off + c]) if c else None)
        off += c
    return {"rho": round(spearman(targets, preds), 4),
            "lift": round(by_q[-1] - by_q[0], 4),
            "by_target": [round(v, 4) for v in by_q]}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cells", default="K562,HepG2")
    ap.add_argument("--seeds", type=int, default=1, help="seed 0 is the reconcile; >1 adds draws")
    ap.add_argument("--write", action="store_true", help="write the artifact (off by default)")
    a = ap.parse_args()

    committed = json.loads(COMMITTED.read_text(encoding="utf-8"))
    out = {"record": "null-lift-seed-spread-v1", "date": "2026-12-31",
           "measures": "the SUBTRAHEND's own sampling noise in the design bar's secondary quantity",
           "is_NOT": ("the bar's tolerance -- that is the GENERATED set's own seed spread and no "
                      "generator exists yet; substituting this for it would be the wrong-variance error"),
           "closes_gap_named_by": "glm_human_stratified_null_fold9_2026-11-22.json :: frac_sd_note",
           "per_stratum": PER_STRATUM, "n_strata": N_STRATA, "order": ORDER, "cells": {}}

    for cell in [c for c in a.cells.split(",") if c]:
        t0 = time.time()
        recs, _ = load_cell(cell, LOCAL_DIR)
        gen_recs = [r for r in recs if r.fold in GENERATOR_FOLDS]
        ora_recs = [r for r in recs if r.fold in ORACLE_TRAIN_FOLDS]
        oracle = fit_oracle([_strip(r.seq) for r in ora_recs], [r.activity for r in ora_recs])
        strata = quintiles(gen_recs, N_STRATA)
        setup_s = time.time() - t0
        print(f"{cell}: chain-fit {len(gen_recs)} | oracle-fit {len(ora_recs)} | setup {setup_s:.1f}s",
              flush=True)

        draws, per_seed_s = [], []
        for s in range(a.seeds):
            t1 = time.time()
            d = stratified_arm(strata, oracle, s)
            per_seed_s.append(round(time.time() - t1, 1))
            d["seed"] = s
            draws.append(d)
            print(f"   seed {s}: rho {d['rho']:+.4f} lift {d['lift']:+.4f} ({per_seed_s[-1]}s)",
                  flush=True)

        ref = committed["cells"][cell]["arms"]["stratified"]
        rec = {"committed": {"rho": ref["target_monotonicity_spearman"],
                             "lift": ref["top_minus_bottom_lift"]},
               "seed0": {"rho": draws[0]["rho"], "lift": draws[0]["lift"]},
               "reconcile_delta": {"rho": round(draws[0]["rho"] - ref["target_monotonicity_spearman"], 6),
                                   "lift": round(draws[0]["lift"] - ref["top_minus_bottom_lift"], 6)},
               "setup_seconds": round(setup_s, 1), "seconds_per_seed": per_seed_s}
        ok = (abs(rec["reconcile_delta"]["rho"]) <= RECONCILE_TOL
              and abs(rec["reconcile_delta"]["lift"]) <= RECONCILE_TOL)
        rec["reconciles"] = ok
        if not ok:
            rec["spread_WITHHELD"] = ("seed 0 does not reproduce the committed arm, so this harness is "
                                      "not drawing the same quantity and no spread is reportable")
            out["cells"][cell] = rec
            out["verdict"] = "RECONCILE_FAILED_SPREAD_WITHHELD"
            print(f"RECONCILE FAILED for {cell}: {rec['reconcile_delta']}", flush=True)
            if a.write:
                OUT.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
            return 4
        if a.seeds >= 2:
            lifts = [d["lift"] for d in draws]
            rhos = [d["rho"] for d in draws]
            rec["lift_by_seed"] = lifts
            rec["lift_mean"] = round(statistics.fmean(lifts), 4)
            rec["lift_sd"] = round(statistics.stdev(lifts), 4)
            rec["lift_min"], rec["lift_max"] = min(lifts), max(lifts)
            rec["rho_sd"] = round(statistics.stdev(rhos), 4)
            rec["committed_lift_in_sd_units_from_mean"] = (
                round((ref["top_minus_bottom_lift"] - rec["lift_mean"]) / rec["lift_sd"], 2)
                if rec["lift_sd"] else None)
        else:
            rec["note"] = "single seed: reconcile only, no spread (stdev of one value is undefined)"
        out["cells"][cell] = rec

    if a.write:
        OUT.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
        print(f"wrote {OUT}")
    else:
        print(json.dumps(out["cells"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
