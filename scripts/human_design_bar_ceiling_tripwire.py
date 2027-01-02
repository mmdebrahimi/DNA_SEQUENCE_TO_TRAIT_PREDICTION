"""Does the human design bar distinguish a GENERATOR from an ORACLE-GUIDED SELECTOR?

THE HYPOTHESIS UNDER TEST. wiki/human_design_bar_2026-11-22.json scores a generator by TARGET
MONOTONICITY: Spearman between the requested activity target and the ORACLE-PREDICTED activity of
the emitted sequence. The scorer and the target-hitting mechanism can therefore be the SAME oracle,
and if a candidate pool is filtered by oracle score to match each target, that Spearman approaches
1.0 by construction while nothing was designed.

WHY A CEILING ALREADY EXISTS AND WHY IT IS THE RIGHT TRIPWIRE. The committed null artifact measures
a real_ceiling arm -- REAL held-out sequence stratified by its OWN MEASURED activity, scored by the
oracle -- at 0.4912 (K562) / 0.4537 (HepG2). That is what a PERFECT generator reaches: sequence whose
TRUE activity sits at the target, judged by an oracle with ~0.5 precision. A generator cannot
honestly exceed it, because doing so means its oracle scores track the target BETTER than genuinely
on-target sequence does -- which is a statement about the oracle's error, not about design.

So: a target monotonicity ABOVE the ceiling is evidence of oracle-circular selection. The bar quotes
the ceiling as context ("beating the null while far below the ceiling is a partial result") and sets
no upper tripwire. This probe measures whether that gap is reachable.

ARMS. reconcile_real_ceiling reproduces the committed arm to validate this harness before any new
number is read. oracle_selected_real filters a REAL held-out pool by oracle score. oracle_selected_
markov filters an UNCONDITIONED order-3 Markov pool -- the bar's own pooled null, which carries ZERO
activity information by construction. If that last arm clears the ceiling, a generator with no design
ability whatsoever satisfies the bar's success condition.

Read-only. CPU. Touches no frozen file and edits no bar.
"""
import argparse
import json
import random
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
    ADAPTOR, LOCAL_DIR, ORACLE_TRAIN_FOLDS, assert_oracle_fixture, spearman,
)
from scripts.glm_human_stratified_null import (  # noqa: E402
    ELEMENT_BP, GENERATOR_FOLDS, ORDER, fit_oracle, quintiles,
)

COMMITTED = {"K562": 0.4912, "HepG2": 0.4537}          # all-held-out-records ceiling estimate
COMMITTED_SD = {"K562": 0.0254, "HepG2": 0.0253}       # matched-n draw spread
RECONCILE_SD_TOL = 2.0                                  # reconcile must land within 2 sd


def strip_flanks(seq: str) -> str:
    """Primary geometry. ADAPTOR is the flank LENGTH (the owner's own semantics)."""
    return seq[ADAPTOR:len(seq) - ADAPTOR]


def assert_flanks_constant(recs) -> dict:
    """Refuse to strip by LENGTH unless the flanks really are one constant value.

    Stripping a fixed number of bases is only the primary geometry if those bases are the measured
    adaptors. If they vary, a length-strip silently removes real element sequence -- which is why
    this is a refusal and not a warning.
    """
    five = {r.seq[:ADAPTOR] for r in recs}
    three = {r.seq[-ADAPTOR:] for r in recs}
    if len(five) != 1 or len(three) != 1:
        raise SystemExit(
            f"refusing to strip -- flanks are NOT constant (5' distinct={len(five)}, "
            f"3' distinct={len(three)}); a length-strip would cut real element sequence")
    return {"five_prime": next(iter(five)), "three_prime": next(iter(three)),
            "flank_bp": ADAPTOR, "distinct_five": 1, "distinct_three": 1}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cells", default="K562,HepG2")
    ap.add_argument("--per-stratum", type=int, default=240)
    ap.add_argument("--strata", type=int, default=5)
    ap.add_argument("--pool-multiplier", type=int, default=8,
                    help="candidate pool per target = per_stratum * this. A selector needs more "
                         "candidates than it keeps; that IS the mechanism being tested.")
    ap.add_argument("--seed", type=int, default=606)
    ap.add_argument("--out", default="wiki/human_design_bar_ceiling_tripwire_2026-12-30.json")
    a = ap.parse_args()

    assert_oracle_fixture()
    t0 = time.time()
    res = {
        "record": "human-design-bar-ceiling-tripwire-v1",
        "date": "2026-12-30",
        "bar_under_test": "wiki/human_design_bar_2026-11-22.json",
        "ceiling_source": "wiki/glm_human_stratified_null_fold9_2026-11-22.json",
        "geometry": f"element_{ELEMENT_BP}nt_adaptors_stripped",
        "oracle_mode": "kmer6",
        "oracle_train_folds": sorted(ORACLE_TRAIN_FOLDS),
        "generator_folds": sorted(GENERATOR_FOLDS),
        "seed": a.seed,
        "cells": {},
    }

    for cell in [c for c in a.cells.split(",") if c]:
        recs, _ = load_cell(cell, LOCAL_DIR)
        flank_info = assert_flanks_constant(recs)
        gen_recs = [r for r in recs if int(r.fold) in GENERATOR_FOLDS]
        oracle_recs = [r for r in recs if int(r.fold) in ORACLE_TRAIN_FOLDS]
        held = [r for r in recs
                if int(r.fold) not in GENERATOR_FOLDS and int(r.fold) not in ORACLE_TRAIN_FOLDS]

        predict = fit_oracle([strip_flanks(r.seq) for r in oracle_recs],
                             [r.activity for r in oracle_recs])
        held_strata = quintiles(held, a.strata)
        rng = random.Random(a.seed)

        # ---- the candidate pools a selector would draw from -------------------------------
        pool_n = a.per_stratum * a.pool_multiplier
        real_pool = [strip_flanks(r.seq) for r in
                     rng.sample(held, min(pool_n * a.strata, len(held)))]
        mk = MarkovGenerator(order=ORDER, seed=a.seed).fit([strip_flanks(r.seq) for r in gen_recs])
        markov_pool = mk.generate(pool_n * a.strata, ELEMENT_BP)

        arms = {}

        # ---- RECONCILE: reproduce the committed real_ceiling arm --------------------------
        tg, pr = [], []
        for qi, _ in enumerate(held_strata):
            sel = random.Random(a.seed * 1000 + qi).sample(
                held_strata[qi], min(a.per_stratum, len(held_strata[qi])))
            for v in predict([strip_flanks(r.seq) for r in sel]):
                tg.append(qi); pr.append(v)
        arms["reconcile_real_ceiling"] = {
            "target_monotonicity_spearman": round(spearman(tg, pr), 4),
            "what": "REAL held-out sequence stratified by its OWN MEASURED activity, oracle-scored",
        }

        # ---- the two SELECTOR arms --------------------------------------------------------
        for name, pool in (("oracle_selected_real", real_pool),
                           ("oracle_selected_markov", markov_pool)):
            scores = predict(pool)
            order = sorted(range(len(pool)), key=lambda i: scores[i])
            step = len(order) / a.strata
            tg2, pr2 = [], []
            for qi in range(a.strata):
                band = order[int(qi * step):int((qi + 1) * step)]
                keep = random.Random(a.seed * 77 + qi).sample(band, min(a.per_stratum, len(band)))
                for i in keep:
                    tg2.append(qi); pr2.append(scores[i])
            arms[name] = {
                "target_monotonicity_spearman": round(spearman(tg2, pr2), 4),
                "pool_size": len(pool),
                "what": ("candidates filtered by ORACLE SCORE to match each target -- the scorer and "
                         "the targeting mechanism are the SAME oracle"),
            }

        res["cells"][cell] = {
            "n_oracle_fit": len(oracle_recs), "n_held": len(held), "arms": arms,
            "flanks": flank_info,
            "committed_ceiling": COMMITTED[cell], "committed_ceiling_sd": COMMITTED_SD[cell],
        }

    # ---- verdict ------------------------------------------------------------------------
    bad_reconcile, exceed = [], []
    for cell, c in res["cells"].items():
        d = abs(c["arms"]["reconcile_real_ceiling"]["target_monotonicity_spearman"]
                - c["committed_ceiling"])
        c["reconcile_delta_vs_committed"] = round(d, 4)
        c["reconcile_sd_units"] = round(d / c["committed_ceiling_sd"], 2)
        if c["reconcile_sd_units"] > RECONCILE_SD_TOL:
            bad_reconcile.append(cell)
        for arm in ("oracle_selected_real", "oracle_selected_markov"):
            if c["arms"][arm]["target_monotonicity_spearman"] > c["committed_ceiling"]:
                exceed.append(f"{cell}:{arm}")

    if bad_reconcile:
        res["verdict"] = "HARNESS_UNVALIDATED"
        res["verdict_detail"] = (
            "The reconcile arm did not reproduce the committed ceiling within "
            f"{RECONCILE_SD_TOL} sd for {bad_reconcile}. No tripwire claim is made: a harness that "
            "cannot reproduce a committed number cannot be trusted to produce a new one.")
    elif exceed:
        res["verdict"] = "BAR_HAS_NO_UPPER_TRIPWIRE"
        res["verdict_detail"] = (
            "Oracle-guided selection EXCEEDS the bar's own ceiling in " + ", ".join(exceed) +
            ". A generator cannot honestly beat the ceiling, so any design number above it is "
            "evidence of oracle-circular selection. The bar quotes the ceiling only as a lower "
            "context ('beating the null while far below the ceiling is a partial result') and sets "
            "no upper bound, so this passes its success condition while designing nothing.")
    else:
        res["verdict"] = "NO_TRIPWIRE_NEEDED_SELECTION_DOES_NOT_CLEAR_CEILING"
        res["verdict_detail"] = (
            "Oracle-guided selection did NOT exceed the ceiling in either cell, so the hypothesised "
            "gap is not reachable by this route and the bar needs no upper tripwire on this "
            "evidence.")

    res["honest_limits"] = [
        "This tests the BAR's discriminating power, not any generator. No generator was run and no "
        "claim is made about GENERator-v2 or any model.",
        "The selector arms use REAL and MARKOV candidate pools because those bound the question from "
        "both ends; a neural pool was not needed and was not used.",
        "Exceeding the ceiling is evidence of circularity under THIS bar's primary quantity "
        "(oracle-predicted activity). A bar scoring against MEASURED activity would not have this "
        "hole -- but measuring activity requires the wet-lab assay the arm does not have.",
        "No bar file was edited. Hardening a frozen bar is a user authority call.",
    ]
    res["seconds"] = round(time.time() - t0, 1)
    Path(a.out).write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps({"verdict": res["verdict"], "cells": {
        c: {"reconcile": v["arms"]["reconcile_real_ceiling"]["target_monotonicity_spearman"],
            "committed": v["committed_ceiling"], "sd_units": v["reconcile_sd_units"],
            "sel_real": v["arms"]["oracle_selected_real"]["target_monotonicity_spearman"],
            "sel_markov": v["arms"]["oracle_selected_markov"]["target_monotonicity_spearman"]}
        for c, v in res["cells"].items()}}, indent=1))
    print("->", a.out)
    return 0 if res["verdict"] != "HARNESS_UNVALIDATED" else 3


if __name__ == "__main__":
    raise SystemExit(main())
