"""Prepare the human lentiMPRA substrate for the conv-vs-kmer6 hybrid arm.

READ-ONLY over the panel. Calls the OWNER (`dna_decode.glm.lentimpra.load_cell`) rather than
re-parsing the workbooks -- a second reader of this substrate is exactly the duplicate-loader
failure R21 exists to prevent, and the owner already encodes the strand-collision trap in its
`sid` / `sid + ORIENTATION_SUFFIX` two-lookup rule.

Writes one compact JSON the Kaggle CPU kernel consumes, plus the RECONCILE ANCHORS read from the
committed eukaryotic-arm artifacts, so the kernel can prove it reproduces the incumbent arm rather
than being trusted to.

`DEFAULT_DIR` is `D:/dna_decode_cache/mpra_human`, which does NOT exist on this host; the data is
on C: at `data/mpra_human`. That trap is already recorded in the oracle artifact, so the data_dir
is passed explicitly and never defaulted.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

CELLS = ("HepG2", "K562")
DATA_DIR = ROOT / "data" / "mpra_human"
ANCHORS = {
    "HepG2": ROOT / "wiki" / "eukaryotic_arm_result_HepG2_2026-11-01.json",
    "K562": ROOT / "wiki" / "eukaryotic_arm_result_K562_2026-11-01.json",
}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / ".humhyb" / "prep" / "human_rows.json"))
    ap.add_argument("--cells", default=",".join(CELLS))
    a = ap.parse_args(argv)

    from dna_decode.glm.lentimpra import load_cell

    out = {"schema": "human-hybrid-substrate-v1", "data_dir": str(DATA_DIR), "cells": {}}
    for cell in [c for c in a.cells.split(",") if c]:
        t0 = time.time()
        rows, st = load_cell(cell, DATA_DIR)
        seqs = [r.seq for r in rows]
        acts = [float(r.activity) for r in rows]
        folds = [int(r.fold) for r in rows]
        # The incumbent arm shifts activity positive by ONE constant over the WHOLE cell so log1p is
        # defined (activity is log2(RNA/DNA) and goes negative). Spearman is invariant to the shift;
        # only the FIT scale moves. Reproduced here, not re-invented, because reconcile depends on it.
        offset = 1.0 - min(acts)
        lens = sorted({len(s) for s in seqs})
        # the degeneracy bar is IMPORTED, not restated -- computed here so the kernel can read it
        from collections import Counter
        c = Counter(acts)
        mode_share = c.most_common(1)[0][1] / len(acts)
        anchor = json.loads(ANCHORS[cell].read_text(encoding="utf-8"))
        out["cells"][cell] = {
            "n_rows": len(rows),
            "seq_lengths": lens,
            "fold_counts": {str(f): folds.count(f) for f in sorted(set(folds))},
            "activity_mode_share": round(mode_share, 6),
            "activity_distinct_levels": len(c),
            "join_rate": round(float(st.n_measured and len(rows) / st.n_measured), 6),
            "seqs": seqs,
            "activity": acts,
            "fold": folds,
            "activity_offset": offset,
            "reconcile_anchor": {
                "conv_median": anchor["medians"]["conv"],
                "gc_median": anchor["medians"]["gc"],
                "conv_per_fold": {str(p["fold"]): p["conv_spearman"] for p in anchor["per_fold"]},
                "gc_per_fold": {str(p["fold"]): p["gc_spearman"] for p in anchor["per_fold"]},
                "widths": anchor["per_fold"][0]["conv_protocol"]["widths"],
                "device": anchor["per_fold"][0]["conv_protocol"]["device"],
                "source": ANCHORS[cell].name,
            },
            "seconds": round(time.time() - t0, 1),
        }
        d = out["cells"][cell]
        print("%-6s rows=%-7d lens=%s folds=%d mode_share=%.4f distinct=%d join=%.4f anchor_conv=%.4f (%.1fs)"
              % (cell, d["n_rows"], lens, len(d["fold_counts"]), d["activity_mode_share"],
                 d["activity_distinct_levels"], d["join_rate"],
                 d["reconcile_anchor"]["conv_median"], d["seconds"]))

    p = Path(a.out)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(out), encoding="utf-8")
    tmp.replace(p)
    print("wrote %s (%.1f MB)" % (p, p.stat().st_size / 1e6))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
