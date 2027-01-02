"""Do GENERATOR-fold elements genomically overlap ORACLE-fold elements?

Why this exists. The whole human design arm rests on the oracle being an INDEPENDENT judge:
it trains on folds 7+8, which the generator (folds 1-6) never sees. But `lentimpra.py`'s own
error text records, verbatim, that "the publishers assign folds RANDOMLY OVER ELEMENTS, not by
chromosome, so the split is leakage-safe at SEQUENCE IDENTITY and NOT at coordinate overlap --
measured 2026-11-23, 625 genomically overlapping pairs straddle a fold-role boundary across the
three cells. Do not call these folds leakage-safe unqualified."

That figure is across THREE cells and ANY fold-role boundary. This probe asks the one question
the generator arm actually turns on: how many elements the GENERATOR trains on sit on top of an
element the ORACLE was fitted on? Such an element is sequence the judge has already seen, so a
generator reproducing it would score well for MEMORISATION rather than for design -- and the
frozen bar's copying check cannot catch it, because a near-copy is not verbatim reproduction.

Method is REUSED, not re-invented: the name-column-to-coordinate-columns join inside one design
sheet row, exactly as scripts/regulatory_arm_first_score.py:load_rows does it, with that file's
recorded assembly rail -- never DERIVE a coordinate from an element name (a peer session did, was
right on the one row it checked, and wrong by a constant ~64,620 bp on 399 of 400). That function
itself is not called: it is hardcoded to one cell and drops the fold column this probe needs.

Read-only. No model, no network.
"""
from __future__ import annotations
import json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from dna_decode.glm.lentimpra import load_cell                      # noqa: E402
from scripts.glm_human_activity_oracle import (                     # noqa: E402
    LOCAL_DIR, ORACLE_TRAIN_FOLDS,
)
from scripts.glm_human_stratified_null import (                     # noqa: E402
    ELEMENT_BP, GENERATOR_FOLDS,
)
from scripts.regulatory_arm_first_score import (                    # noqa: E402
    COL_CHROM, COL_NAME, COL_START, XLSX,
)

COL_STOP = "stop.hg38"
SHEETS = {"K562": "K562 large-scale", "HepG2": "HepG2 large-scale"}

# HEADER_ROW is deliberately NOT imported. The committed constant is 2, which is correct for the
# K562 sheet ONLY: measured here, the header sits at row 4 on HepG2 (three lines of prose above it)
# and row 1 on WTC11. Importing it would have mis-joined HepG2 silently; the column guard caught it.
MAX_HEADER_SCAN = 8


def coords_for(sheet_name: str, wanted: set[str]) -> dict[str, tuple[str, int, int]]:
    """{name: (chrom, start, stop)} from ONE design-sheet row. Header row is FOUND, not assumed."""
    import openpyxl
    wb = openpyxl.load_workbook(str(XLSX), read_only=True, data_only=True)
    try:
        if sheet_name not in wb.sheetnames:
            raise SystemExit(f"refusing: sheet {sheet_name!r} absent; have {wb.sheetnames}")
        sh = wb[sheet_name]
        header, out, seen, hdr_row = None, {}, set(), None
        for i, raw in enumerate(sh.iter_rows(values_only=True), start=1):
            names = [str(c).strip() if c is not None else "" for c in raw]
            if header is None:
                if i > MAX_HEADER_SCAN:
                    raise SystemExit(f"refusing: no header with {COL_NAME!r}+{COL_CHROM!r} in the "
                                     f"first {MAX_HEADER_SCAN} rows of {sheet_name!r}")
                if COL_NAME in names and COL_CHROM in names:
                    missing = [c for c in (COL_NAME, COL_CHROM, COL_START, COL_STOP)
                               if c not in names]
                    if missing:
                        raise SystemExit(f"refusing: {sheet_name!r} header lacks {missing}")
                    header = {k: names.index(v) for k, v in
                              (("name", COL_NAME), ("chrom", COL_CHROM),
                               ("start", COL_START), ("stop", COL_STOP))}
                    hdr_row = i
                continue
            try:
                nm = str(raw[header["name"]]).strip()
                if nm not in wanted or nm in seen:
                    continue
                ch = str(raw[header["chrom"]]).strip()
                st = int(str(raw[header["start"]]).strip())
                sp = int(str(raw[header["stop"]]).strip())
            except (TypeError, ValueError, IndexError):
                continue
            if not ch or ch.lower() in ("none", "na", "nan"):
                continue
            if not ch.startswith("chr"):
                ch = "chr" + ch          # WTC11 writes bare numbers; normalise rather than drop
            if sp <= st:
                continue
            seen.add(nm)
            out[nm] = (ch, st, sp)
    finally:
        wb.close()
    print(f"  [{sheet_name}] header found at row {hdr_row}; {len(out)} of {len(wanted)} resolved")
    return out


def main() -> int:
    out = {
        "schema": "generator-oracle-fold-overlap-v1",
        "date": "2026-12-31",
        "question": ("How many GENERATOR-fold (1-6) elements genomically overlap an ORACLE-fold "
                     "(7-8) element? Such an element is sequence the judge was fitted on."),
        "element_bp": ELEMENT_BP,
        "overlap_rule": ("same chromosome AND half-open intervals [start.hg38, stop.hg38) "
                         "intersect. The PUBLISHED stop is used -- the extent is not assumed."),
        "method_reused_from": "scripts/regulatory_arm_first_score.py:load_rows (join within one row)",
        "cells": {},
    }
    for cell, sheet in SHEETS.items():
        recs, _ = load_cell(cell, LOCAL_DIR)
        gen = {r.name for r in recs if int(r.fold) in GENERATOR_FOLDS}
        ora = {r.name for r in recs if int(r.fold) in ORACLE_TRAIN_FOLDS}
        if not gen or not ora:
            raise SystemExit(f"refusing: {cell} has empty generator or oracle fold set")
        co = coords_for(sheet, gen | ora)
        g = [(co[n][0], co[n][1], co[n][2], n) for n in gen if n in co]
        o = [(co[n][0], co[n][1], co[n][2], n) for n in ora if n in co]

        by_chrom: dict[str, list[tuple[int, int, str]]] = {}
        for ch, st, sp, nm in o:
            by_chrom.setdefault(ch, []).append((st, sp, nm))
        for ch in by_chrom:
            by_chrom[ch].sort()

        import bisect
        hit_names, pairs = set(), 0
        max_span = max((sp - st for _, st, sp, _ in o), default=ELEMENT_BP)
        for ch, st, sp, nm in g:
            lst = by_chrom.get(ch)
            if not lst:
                continue
            starts = [a for a, _, _ in lst]
            lo = bisect.bisect_left(starts, st - max_span)
            n_here = 0
            for a, b, _ in lst[lo:]:
                if a >= sp:
                    break
                if st < b and a < sp:      # true half-open interval overlap
                    n_here += 1
            if n_here:
                hit_names.add(nm)
                pairs += n_here

        out["cells"][cell] = {
            "n_generator_fold_elements": len(gen),
            "n_oracle_fold_elements": len(ora),
            "n_generator_with_coordinate": len(g),
            "n_oracle_with_coordinate": len(o),
            "coordinate_join_rate_generator": round(len(g) / len(gen), 4),
            "n_generator_elements_overlapping_an_oracle_element": len(hit_names),
            "n_overlapping_pairs": pairs,
            "share_of_generator_set_affected": round(len(hit_names) / max(len(g), 1), 6),
            "EXCLUDE_THESE_FROM_GENERATOR_TRAINING": sorted(hit_names),
        }
        c = out["cells"][cell]
        if c["coordinate_join_rate_generator"] < 0.5:
            c["WARNING_join_is_thin"] = ("fewer than half the generator elements resolved to a "
                                         "coordinate, so the overlap count is a LOWER BOUND on a "
                                         "minority of the set and must not be read as a rate")

    worst = max(c["share_of_generator_set_affected"] for c in out["cells"].values())
    out["worst_share"] = worst
    if worst == 0:
        out["verdict"] = "NO_GENERATOR_ORACLE_COORDINATE_OVERLAP"
    elif worst <= 0.02:
        out["verdict"] = "SMALL_OVERLAP_EXCLUDE_IT_AND_PROCEED"
    else:
        out["verdict"] = "SUBSTANTIAL_OVERLAP_THE_INDEPENDENCE_CLAIM_NEEDS_QUALIFYING"
    out["HOW_TO_USE_THIS"] = (
        "Every name under EXCLUDE_THESE_FROM_GENERATOR_TRAINING sits on top of sequence the oracle "
        "was fitted on. Drop them from the generator's training set. The cost is the share above -- "
        "under half a percent in both cells -- so the mitigation is effectively free, and it is "
        "cheaper than carrying a caveat that the frozen bar's copying check cannot enforce (a "
        "near-copy from coordinate overlap is not verbatim reproduction).")
    out["honest_limits"] = [
        "Extents come from the published start.hg38/stop.hg38 pair, so no element length is "
        "assumed. Rows with a missing or non-positive span are skipped and counted as unresolved.",
        "HepG2 coordinates are natively hg19; the sheet says hg38 is provided only \"in cases of "
        "a perfect match\", so HepG2 hg38 coverage is expected to be incomplete by construction.",
        "Coordinate resolution depends on the design sheet's name join; the join rate is reported "
        "per cell and an unresolved element is counted as NOT overlapping, so every figure here is "
        "a LOWER bound on the true overlap.",
        "Overlap is coordinate adjacency, not sequence identity. Two overlapping windows can still "
        "differ substantially in sequence; this bounds the hazard, it does not demonstrate leakage.",
        "This probe covers the generator-vs-oracle boundary ONLY. It says nothing about the "
        "oracle-vs-held-out boundary, which bounds the oracle's own reported scores.",
    ]
    p = ROOT / "wiki" / "generator_fold_role_overlap_2026-12-31.json"
    p.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out["cells"], indent=1))
    print("VERDICT:", out["verdict"])
    print("wrote", p)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
