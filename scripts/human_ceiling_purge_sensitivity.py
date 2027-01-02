"""Does the RULED fold-leak purge move the committed fold-9 ceiling? Read-only.

WHY THIS EXISTS. `wiki/human_design_bar_2026-11-22.json` scores a generator as a FRACTION of the
real_ceiling, so the ceiling is the DENOMINATOR of the project's headline regulatory claim. That
ceiling was measured on 2026-11-22; the coordinate-overlap purge was RULED on 2026-11-23, one day
later, and `dna_decode.glm.fold_leak_purge` is deliberately OPT-IN with `load_cell` untouched. So
the committed ceiling cannot have applied it, and measured here: 141 of 9,833 K562 fold-9 elements
(1.43%) and 29 of 6,146 HepG2 (0.47%) are on the ruled list. A share that small is probably
immaterial, but "probably" is not a measurement, and the direction matters -- a contaminated
denominator inflates every fraction computed against it.

WHAT IT DOES NOT CLAIM. This measures ONE quantity: the all-held-out-records ceiling with and
without the ruled names. It does not re-rule the purge, does not change any committed artifact, and
does not touch folds 1-6 or fold 10. The purge list's own rescore already bounded the effect on a
NARROWER set at 0.0014; this measures the RULED set, which that rescore explicitly does not cover.

RECONCILE FIRST. The unpurged arm must reproduce the committed ceiling to 1e-4 before the purged
number is trusted -- a harness that cannot reproduce the committed measurement cannot be used to
revise it. `scripts/human_design_bar_ceiling_tripwire.py` encodes the same rule; this follows it.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dna_decode.glm.fold_leak_purge import purge_names  # noqa: E402
from dna_decode.glm.lentimpra import load_cell  # noqa: E402
from scripts.glm_human_activity_oracle import (  # noqa: E402
    ADAPTOR, LOCAL_DIR, ORACLE_TRAIN_FOLDS, spearman,
)
from scripts.glm_human_stratified_null import fit_oracle, quintiles  # noqa: E402

#: The committed denominators this probe is checking, read from the artifact rather than retyped.
COMMITTED = ROOT / "wiki" / "glm_human_stratified_null_fold9_2026-11-22.json"
WORKING_HELD_OUT = 9          # fold 10 stays FINAL_ONLY and is never read here
RECONCILE_TOL = 1e-4


def ceiling_all_records(recs, oracle, strip) -> float:
    """The all-held-out-records ceiling: quintiles by MEASURED activity, scored by the oracle.

    Equal-COUNT strata, matching `quintiles()`; the statistic is the Spearman of (stratum index,
    predicted activity) over every record, which is the committed `all_held_out_records_rho`.
    """
    t, p = [], []
    for qi, stratum in enumerate(quintiles(recs, 5)):
        pr = oracle([strip(r.seq) for r in stratum])
        t.extend([qi] * len(pr))
        p.extend(pr)
    return round(spearman(t, p), 4)


def main() -> int:
    committed = json.loads(COMMITTED.read_text(encoding="utf-8"))
    want = committed["ceiling_relative"]["ceiling_spearman"]
    sds = committed["ceiling_relative"]["ceiling_sd_from_matched_n_draws"]
    strip = lambda s: s[ADAPTOR:len(s) - ADAPTOR]  # noqa: E731

    res = {
        "record": "human-ceiling-purge-sensitivity-v1",
        "date": time.strftime("%Y-%m-%d"),
        "question": ("Does applying the RULED coordinate-overlap purge move the committed fold-9 "
                     "real_ceiling, which is the denominator of the human design bar?"),
        "committed_artifact": COMMITTED.name,
        "purge_list": "wiki/human_fold_leak_purge_list_2026-11-23.json",
        "held_out_fold_read": WORKING_HELD_OUT,
        "fold_10_read": False,
        "cells": {},
    }

    for cell in ("K562", "HepG2"):
        recs, _ = load_cell(cell, LOCAL_DIR)
        ora = [r for r in recs if r.fold in ORACLE_TRAIN_FOLDS]
        oracle = fit_oracle([strip(r.seq) for r in ora], [r.activity for r in ora])

        held = [r for r in recs if r.fold == WORKING_HELD_OUT]
        ruled = purge_names(cell)
        kept = [r for r in held if r.name not in ruled]
        dropped = len(held) - len(kept)

        unpurged = ceiling_all_records(held, oracle, strip)
        purged = ceiling_all_records(kept, oracle, strip)

        recon_delta = abs(unpurged - want[cell])
        ok = recon_delta <= RECONCILE_TOL
        sd = sds[cell]
        delta = round(purged - unpurged, 4)

        res["cells"][cell] = {
            "n_oracle_fit": len(ora),
            "n_held_fold9": len(held),
            "n_ruled_in_fold9": dropped,
            "ruled_share_of_fold9": round(dropped / len(held), 6),
            "committed_ceiling": want[cell],
            "reconciled_unpurged_ceiling": unpurged,
            "reconcile_delta": round(recon_delta, 6),
            "reconciled": ok,
            "purged_ceiling": purged,
            "delta_purged_minus_unpurged": delta,
            "ceiling_sd_matched_n": sd,
            "delta_in_sd_units": round(delta / sd, 3) if sd else None,
        }
        flag = "RECONCILED" if ok else "RECONCILE FAILED"
        print(f"{cell}: {flag} committed {want[cell]} vs mine {unpurged} (d={recon_delta:.6f})")
        print(f"   fold9 n={len(held)}  ruled dropped={dropped} ({dropped/len(held):.4%})")
        print(f"   purged ceiling {purged}  delta {delta:+.4f} = {delta/sd:+.3f} sd "
              f"(sd {sd})")

    bad = [c for c, v in res["cells"].items() if not v["reconciled"]]
    if bad:
        res["verdict"] = "RECONCILE_FAILED_NUMBERS_WITHHELD"
        res["verdict_detail"] = (
            "This harness did not reproduce the committed ceiling for %s, so its purged number is "
            "not evidence about the committed one and is withheld from the verdict. A harness that "
            "cannot reproduce the measurement it revises has not earned the right to revise it."
            % ", ".join(bad))
        for c in bad:
            res["cells"][c]["purged_ceiling"] = "WITHHELD_RECONCILE_FAILED"
        print(f"\nVERDICT: {res['verdict']}", file=sys.stderr)
        (ROOT / "wiki" / f"human_ceiling_purge_sensitivity_{res['date']}.json").write_text(
            json.dumps(res, indent=1), encoding="utf-8")
        return 4

    worst = max(abs(v["delta_in_sd_units"]) for v in res["cells"].values())
    res["worst_abs_delta_sd"] = round(worst, 3)
    if worst < 0.5:
        res["verdict"] = "PURGE_DOES_NOT_MOVE_THE_DENOMINATOR"
        res["verdict_detail"] = (
            "Applying the ruled purge moves the fold-9 ceiling by at most %.3f sd of its own "
            "matched-n spread, so every fraction-of-ceiling in the human design bar is unaffected "
            "and the committed denominator stands. This bounds the DENOMINATOR only -- it says "
            "nothing about whether the purge matters for a predictor scored ON fold 9, which is "
            "the question the purge was ruled to answer." % worst)
    else:
        res["verdict"] = "PURGE_MOVES_THE_DENOMINATOR_SURFACE_IT"
        res["verdict_detail"] = (
            "The ruled purge moves the ceiling by %.3f sd, which is large enough that the human "
            "design bar's fraction-of-ceiling figures depend on which cohort the denominator was "
            "measured on. Whether to re-measure the committed ceiling on the purged cohort is a "
            "USER AUTHORITY call: it edits the denominator of a frozen bar." % worst)

    res["honest_limits"] = [
        "ONE quantity: the all-held-out-records ceiling on fold 9. The matched-n draws, the "
        "stratified/pooled/uniform null arms and fold 10 were NOT recomputed.",
        "The oracle is refit here from folds 7+8 exactly as committed; the reconcile check is what "
        "establishes that the refit matches, and it is reported per cell rather than assumed.",
        "A ceiling unchanged by the purge does NOT mean the purge is unnecessary. The purge was "
        "ruled to protect a PREDICTOR scored on held-out folds; this measures a DENOMINATOR. Those "
        "are different consumers of the same fold.",
        "Read on the LOCAL workbooks at data/mpra_human; lentimpra's DEFAULT_DIR points at a D: "
        "path which was not present at measurement time, so the directory is passed explicitly.",
    ]
    out = ROOT / "wiki" / f"human_ceiling_purge_sensitivity_{res['date']}.json"
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(f"\nVERDICT: {res['verdict']}")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
