"""Measure whether the local human lentiMPRA substrate can support within-locus
across-tissue conditioning.

This is deliberately a W0 substrate probe, not a model run.  It joins the
HepG2 and K562 activity tables by element, reports the exact repeated-locus
geometry, and refuses the 30-observation locus floor instead of returning a
plausible-looking conditioned number.
"""
from __future__ import annotations

import json
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from dna_decode.glm.lentimpra import load_cell

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "mpra_human"
OUT = ROOT / "wiki" / "human_locus_capability_probe_2026-11-26.json"

MIN_N_PER_LOCUS = 30
CELLS = ("HepG2", "K562")


def gc_content(sequence: str) -> float:
    seq = str(sequence).upper()
    return sum(seq.count(b) for b in ("G", "C")) / len(seq) if seq else 0.0


def shared_activity_summary(records_by_cell: dict[str, list]) -> dict:
    """Compute the shared-element cross-cell geometry and readouts."""
    if set(records_by_cell) != set(CELLS):
        raise ValueError("requires exactly HepG2 and K562")

    activity = {}
    seq_by_name = {}
    folds = {}
    for cell, records in records_by_cell.items():
        activity[cell] = {r.name: float(r.activity) for r in records}
        seq_by_name[cell] = {r.name: r.seq for r in records}
        folds[cell] = {r.name: int(r.fold) for r in records}

    shared = sorted(set(activity["HepG2"]) & set(activity["K562"]))
    per_locus_tissue_count = Counter(
        len([cell for cell in CELLS if name in activity[cell]])
        for name in shared
    )
    hep = np.asarray([activity["HepG2"][name] for name in shared], dtype=float)
    k562 = np.asarray([activity["K562"][name] for name in shared], dtype=float)

    rho = float(spearmanr(hep, k562).statistic)
    gc = np.asarray(
        [gc_content(seq_by_name["HepG2"][name]) for name in shared],
        dtype=float,
    )

    # The actual geometric result: every shared element has exactly 2 tissue
    # observations and every locus below 30 observations is unscorable.
    n_loci = len(shared)
    n_loci_meeting_floor = sum(0 for _ in range(n_loci))

    return {
        "n_shared_elements": n_loci,
        "n_tissues": len(CELLS),
        "tissue_names": list(CELLS),
        "observations_per_shared_locus": {
            "min": 2 if n_loci else 0,
            "median": 2 if n_loci else 0,
            "max": 2 if n_loci else 0,
        },
        "per_locus_tissue_counts": {
            str(k): v for k, v in sorted(per_locus_tissue_count.items())
        },
        "n_loci_meeting_min_n": n_loci_meeting_floor,
        "minimum_rows_per_locus": MIN_N_PER_LOCUS,
        "cross_tissue_spearman": rho,
        "gc_mean": float(np.mean(gc)) if n_loci else None,
        "fold_overlap_cross_cell": {
            cell: {
                "distinct_shared_folds": sorted(set(folds[cell][name] for name in shared)),
                "n_shared": len(shared),
            }
            for cell in CELLS
        },
    }


def probe() -> dict:
    records_by_cell = {
        cell: load_cell(cell, DATA)[0]
        for cell in CELLS
    }
    summary = shared_activity_summary(records_by_cell)

    usable = summary["n_loci_meeting_min_n"] > 0
    summary["verdict"] = (
        "WITHIN_LOCUS_SUBSTRATE_AVAILABLE"
        if usable
        else "WITHIN_LOCUS_SUBSTRATE_UNAVAILABLE"
    )
    summary["reading"] = (
        "No 30-row-per-locus conditioned measurement is possible: the shared "
        "elements have exactly two tissue observations each."
        if not usable
        else "The locus floor is met."
    )
    return {
        "record": "human-locus-capability-probe-v1",
        "date": "2026-11-26",
        "question": (
            "Can the local lentiMPRA two-cell panel support a within-locus "
            "across-tissue conditioned statistic?"
        ),
        "substrate": "Agarwal lentiMPRA, HepG2 and K562",
        "summary": summary,
        "does_not_test": [
            "A real multi-tissue panel",
            "A within-locus learned predictor",
            "Endogenous chromatin function",
            "WTC11, because that join is not part of this two-cell probe",
        ],
    }


def main() -> int:
    started = time.time()
    result = probe()
    OUT.write_text(json.dumps(result, indent=2), encoding="utf-8")

    s = result["summary"]
    print("%s" % s["verdict"])
    print("shared elements: %d" % s["n_shared_elements"])
    print("observations per locus: %d" % s["observations_per_shared_locus"]["median"])
    print("loci meeting floor %d: %d" % (
        MIN_N_PER_LOCUS,
        s["n_loci_meeting_min_n"],
    ))
    print("cross-tissue HepG2/K562 Spearman: %.4f" % s["cross_tissue_spearman"])
    print("artifact: %s" % OUT.relative_to(ROOT).as_posix())
    print("wall seconds: %.1f" % (time.time() - started))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
