"""Does truncating a 200 nt element to 198 nt (a whole number of 6-mers) change
what the DEPLOYED oracle says about it?

Why this exists: the GENERator k-mer tokenizer splits DNA into NON-OVERLAPPING
6-mers, and 200 is not a multiple of 6. Measured locally, a 200 nt element
tokenizes to 33 clean 6-mers plus a trailing 2-base fragment that is OUT OF
VOCABULARY -- so every training example would end in <oov> and the model would
learn to emit it. The fix is a frame choice, and this probe settles whether the
cheapest frame (drop the last 2 bases) costs anything the oracle can see.

Read-only. Reuses the committed producer rather than rebuilding it (R21).
"""
from __future__ import annotations
import json, statistics, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from dna_decode.glm.lentimpra import load_cell                      # noqa: E402
from scripts.glm_human_activity_oracle import (                     # noqa: E402
    ADAPTOR, LOCAL_DIR, ORACLE_TRAIN_FOLDS, spearman,
)
from scripts.glm_human_stratified_null import (                     # noqa: E402
    ELEMENT_BP, GENERATOR_FOLDS, fit_oracle,
)

TRUNC_BP = 198          # 33 complete six-mers
CELLS = ("K562", "HepG2")


def strip_flanks(seq: str) -> str:
    """Owner's semantics: ADAPTOR is a flank LENGTH, not a tuple."""
    return seq[ADAPTOR:len(seq) - ADAPTOR]


def pearson(x, y) -> float:
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sx = sum((a - mx) ** 2 for a in x) ** 0.5
    sy = sum((b - my) ** 2 for b in y) ** 0.5
    if sx == 0 or sy == 0:
        raise SystemExit("refusing: a score vector has zero variance, so a correlation is undefined")
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy)


def main() -> int:
    out = {
        "schema": "generator-tokenization-frame-v1",
        "question": ("The tokenizer emits non-overlapping 6-mers and 200 %% 6 == 2, so a 200 nt "
                     "element yields 33 clean tokens plus an OUT-OF-VOCAB 2-base fragment. Does "
                     "dropping those 2 bases change what the deployed oracle says?"),
        "truncation_bp": TRUNC_BP,
        "element_bp": ELEMENT_BP,
        "oracle": "kmer6 ridge fitted on folds 7+8, exactly as deployed; NOT refitted on truncated input",
        "cells": {},
    }
    for cell in CELLS:
        recs, _ = load_cell(cell, LOCAL_DIR)
        oracle_recs = [r for r in recs if int(r.fold) in ORACLE_TRAIN_FOLDS]
        held = [r for r in recs
                if int(r.fold) not in GENERATOR_FOLDS and int(r.fold) not in ORACLE_TRAIN_FOLDS]
        predict = fit_oracle([strip_flanks(r.seq) for r in oracle_recs],
                             [r.activity for r in oracle_recs])

        full = [strip_flanks(r.seq) for r in held]
        if {len(s) for s in full} != {ELEMENT_BP}:
            raise SystemExit(f"refusing: held-out elements are not all {ELEMENT_BP} bp "
                             f"(saw {sorted({len(s) for s in full})[:5]})")
        trunc = [s[:TRUNC_BP] for s in full]
        truth = [r.activity for r in held]

        s_full, s_trunc = predict(full), predict(trunc)
        out["cells"][cell] = {
            "n_held_out": len(held),
            "oracle_spearman_vs_measured_at_200bp": round(spearman(s_full, truth), 4),
            "oracle_spearman_vs_measured_at_198bp": round(spearman(s_trunc, truth), 4),
            "delta_spearman": round(spearman(s_trunc, truth) - spearman(s_full, truth), 4),
            "pearson_between_the_two_score_vectors": round(pearson(s_full, s_trunc), 6),
            "spearman_between_the_two_score_vectors": round(spearman(s_full, s_trunc), 6),
            "mean_abs_score_shift": round(
                statistics.mean(abs(a - b) for a, b in zip(s_full, s_trunc)), 6),
            "score_sd_at_200bp": round(statistics.pstdev(s_full), 6),
        }
        c = out["cells"][cell]
        c["shift_as_fraction_of_score_sd"] = round(
            c["mean_abs_score_shift"] / c["score_sd_at_200bp"], 4)

    worst_delta = max(abs(c["delta_spearman"]) for c in out["cells"].values())
    worst_corr = min(c["pearson_between_the_two_score_vectors"] for c in out["cells"].values())
    if worst_corr >= 0.999 and worst_delta <= 0.005:
        out["verdict"] = "TRUNCATION_TO_198BP_IS_IMMATERIAL_TO_THE_ORACLE"
    elif worst_corr >= 0.99 and worst_delta <= 0.02:
        out["verdict"] = "TRUNCATION_IS_SMALL_BUT_VISIBLE_DECLARE_IT"
    else:
        out["verdict"] = "TRUNCATION_CHANGES_THE_ORACLE_USE_ANOTHER_FRAME"
    out["what_this_does_NOT_settle"] = (
        "Only whether the ORACLE's reading moves. It says nothing about whether 198 nt is the right "
        "geometry for the frozen bar, which names element_200nt_adaptors_stripped, nor about "
        "generation quality. A declared 2-base truncation is still a declared deviation.")
    p = ROOT / "wiki" / "generator_tokenization_frame_2026-12-31.json"
    p.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out["cells"], indent=1))
    print("VERDICT:", out["verdict"])
    print("wrote", p)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
