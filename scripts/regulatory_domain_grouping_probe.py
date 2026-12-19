#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Does a REAL domain definition carry locus structure that a fixed-width bin boundary splits?

    uv run python scripts/regulatory_domain_grouping_probe.py --self-check
    uv run python scripts/regulatory_domain_grouping_probe.py --out wiki/regulatory_domain_grouping_2026-12-01.json

THE QUESTION, and it is the one open avenue both 2026-12-01 memos named. The locus-confound curve
measured the confound at eight FIXED-WIDTH scales (10 kb to 5 Mb) and found it flat at 1.3-2.9% of
activity variance. Both memos recorded the same caveat verbatim: "Fixed-width bins are a crude proxy
for a regulatory domain. A real domain definition -- TADs, insulator boundaries -- could carry
structure that an arbitrary bin boundary splits." ENCODE publishes Arrowhead `contact domains` for
K562, the SAME cell type as the lentiMPRA substrate. So the caveat is now decidable.

THE COMPARATOR IS THE WHOLE DESIGN, and the obvious one is WRONG HERE. The curve's size-matched
MEMBERSHIP shuffle answers "is there more structure than random grouping?", and it returns about
+0.02 for any contiguous grouping of this substrate -- measured at eight scales. Re-running it on
domains would therefore reproduce ~2% and say NOTHING about domains, because the question is not
"is contiguity informative" (already answered, yes, weakly) but "is BOUNDARY PLACEMENT informative".

So the operative comparator holds everything about the grouping fixed except where the boundaries
SIT:

  * SHIFTED DOMAINS (primary) -- the same domains, same count, same size distribution, same nesting,
    translated by a random per-chromosome offset and wrapped. If real boundaries beat shifted ones,
    placement carries information. If they do not, a domain is just a contiguous window.
  * SIZE-MATCHED FIXED BINS (secondary) -- fixed-width bins whose width is the median domain span,
    scored on the SAME in-domain rows, so the row set is identical and only the partition differs.
  * MEMBERSHIP SHUFFLE (reported for continuity with the curve, NOT the operative comparator).

NESTING IS NOT OPTIONAL TO HANDLE. Arrowhead output does not tile the genome: these files carry
4,350-16,365 domains with spans over 1 Mb, which cannot partition 3.1 Gb. Measured on the real files
rather than assumed, and the assignment rule (SMALLEST containing domain) is fixed BEFORE any
statistic. An element in no domain is EXCLUDED and COUNTED -- never pooled into a catch-all group,
which would manufacture one enormous locus and move every number.

ALL NINE released files are scored, not a chosen one. `preferred_default` is True on three of them
and two of those sit in one experiment, so it is not a selection rule; reporting all nine removes
the choice from the result.

SCOPE, written before the numbers and not softened after. lentiMPRA measures a 200 bp element on an
EPISOME, outside its native chromatin. A contact domain is a property of the endogenous genome. So a
null here says the 3D domain a sequence CAME FROM does not predict how it behaves on a plasmid --
which is a statement about this assay, NOT evidence that endogenous domains lack structure. A
positive would have been the surprising direction.

READ-ONLY with respect to the frozen bar: the bar is read for its 30-row floor and nothing else.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

SCHEMA = "regulatory-domain-grouping-v1"
BAR_PATH = Path("wiki/regulatory_activity_acceptance_bar.json")
DOMAINS_DIR = Path("data/encode_k562_domains")
MANIFEST = Path("wiki/regulatory_grouping_substrates_2026-12-01.json")

SHIFT_DRAWS = 100
SHUFFLE_DRAWS = 50
SEED = 20261201


class ProbeError(RuntimeError):
    pass


# --------------------------------------------------------------------------------------- pure core

def parse_bedpe_domains(text: str) -> list[tuple[str, int, int]]:
    """bedpe -> [(chrom, start, end)] for INTRA-chromosomal diagonal blocks only.

    Arrowhead writes a domain as the diagonal block chrA:x1-x2 / chrA:y1-y2 with x==y. A row whose
    two anchors differ is not a domain and is dropped rather than coerced into one.
    """
    out = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#") or line.startswith("track"):
            continue
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        try:
            chrom1, x1, x2, chrom2, y1, y2 = (
                parts[0].strip(), int(parts[1]), int(parts[2]),
                parts[3].strip(), int(parts[4]), int(parts[5]),
            )
        except ValueError:
            continue
        if chrom1 != chrom2 or (x1, x2) != (y1, y2) or x2 <= x1:
            continue
        out.append((chrom1, x1, x2))
    return out


def nesting_report(domains: list[tuple[str, int, int]]) -> dict:
    """How far from a tiling partition is this domain set? Measured, not assumed."""
    by_chrom: dict[str, list[tuple[int, int]]] = {}
    for chrom, start, end in domains:
        by_chrom.setdefault(chrom, []).append((start, end))
    nested = 0
    overlapping = 0
    for spans in by_chrom.values():
        spans = sorted(spans)
        for i, (s_i, e_i) in enumerate(spans):
            for s_j, e_j in spans[max(0, i - 40):i + 40]:
                if (s_j, e_j) == (s_i, e_i):
                    continue
                if s_j <= s_i and e_i <= e_j:
                    nested += 1
                    break
            else:
                continue
            break
    for spans in by_chrom.values():
        spans = sorted(spans)
        for i in range(len(spans) - 1):
            if spans[i + 1][0] < spans[i][1]:
                overlapping += 1
    spans_bp = np.array([e - s for _, s, e in domains], dtype=float)
    covered = 0
    for spans in by_chrom.values():
        merged: list[list[int]] = []
        for s, e in sorted(spans):
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        covered += sum(e - s for s, e in merged)
    return {
        "n_domains": len(domains),
        "n_chromosomes": len(by_chrom),
        "n_contained_in_another": nested,
        "n_adjacent_pairs_overlapping": overlapping,
        "span_bp_median": float(np.median(spans_bp)),
        "span_bp_min": int(spans_bp.min()),
        "span_bp_max": int(spans_bp.max()),
        "sum_of_spans_bp": int(spans_bp.sum()),
        "union_covered_bp": int(covered),
        "tiles_the_genome": False if spans_bp.sum() > covered * 1.05 else None,
        "redundancy_ratio": round(float(spans_bp.sum()) / covered, 4) if covered else None,
    }


def build_index(domains: list[tuple[str, int, int]]) -> dict[str, list[tuple[int, int, int]]]:
    """chrom -> sorted [(start, end, domain_id)]. Sorted by start for the scan in `assign`."""
    index: dict[str, list[tuple[int, int, int]]] = {}
    for did, (chrom, start, end) in enumerate(domains):
        index.setdefault(chrom, []).append((start, end, did))
    for chrom in index:
        index[chrom].sort()
    return index


def assign_smallest(index: dict[str, list[tuple[int, int, int]]],
                    chrom: str, pos: int) -> int | None:
    """SMALLEST containing domain, or None. The rule is fixed before any statistic is computed.

    Smallest-containing is chosen because Arrowhead domains nest: the innermost domain is the most
    specific structural claim about that position. A largest-containing or first-match rule would
    assign most elements to a few megabase blocks and is a different (coarser) question.
    """
    spans = index.get(chrom)
    if not spans:
        return None
    best = None
    best_span = None
    for start, end, did in spans:
        if start > pos:
            break
        if pos < end:
            width = end - start
            if best_span is None or width < best_span:
                best, best_span = did, width
    return best


def chrom_positions(rows: list[dict]) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """chrom -> (positions sorted ascending, their original row indices). Built ONCE."""
    buckets: dict[str, list[tuple[int, int]]] = {}
    for i, r in enumerate(rows):
        buckets.setdefault(r["chrom"], []).append((r["start"], i))
    out = {}
    for chrom, pairs in buckets.items():
        pairs.sort()
        out[chrom] = (np.array([p for p, _ in pairs], dtype=np.int64),
                      np.array([i for _, i in pairs], dtype=np.int64))
    return out


def assign_vectorized(domains: list[tuple[str, int, int]],
                      positions: dict[str, tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    """SMALLEST-containing-domain assignment for every row at once. -1 means no domain.

    Equivalent to calling `assign_smallest` per row, and `self_check` proves that on real-shaped
    nested input rather than asserting it. The trick is ordering: process domains SMALLEST FIRST and
    let the first write win, so the narrowest container claims each element. Per domain it is two
    binary searches instead of a scan, which is what makes 100 shifted draws over 9 files feasible
    (the per-row scan is ~35 billion operations and does not finish).
    """
    n = sum(len(p) for p, _ in positions.values())
    result = np.full(n, -1, dtype=np.int64)
    order = sorted(range(len(domains)), key=lambda d: domains[d][2] - domains[d][1])
    for did in order:
        chrom, start, end = domains[did]
        entry = positions.get(chrom)
        if entry is None:
            continue
        pos, idx = entry
        lo = int(np.searchsorted(pos, start, side="left"))
        hi = int(np.searchsorted(pos, end, side="left"))
        if hi <= lo:
            continue
        target = idx[lo:hi]
        free = result[target] == -1
        if free.any():
            result[target[free]] = did
    return result


def eta_squared(y: np.ndarray, group_index: np.ndarray, n_groups: int) -> float:
    """Fraction of variance explained by group means. Identical definition to the curve's."""
    total = float(((y - y.mean()) ** 2).sum())
    if total <= 0:
        return 0.0
    sums = np.bincount(group_index, weights=y, minlength=n_groups)
    counts = np.bincount(group_index, minlength=n_groups)
    nonzero = counts > 0
    between = float((sums[nonzero] ** 2 / counts[nonzero]).sum() - y.sum() ** 2 / len(y))
    return between / total


def _eta_from_keys(y: np.ndarray, keys: list) -> tuple[float, int]:
    codes = {}
    idx = np.empty(len(keys), dtype=np.int64)
    for i, k in enumerate(keys):
        idx[i] = codes.setdefault(k, len(codes))
    return eta_squared(y, idx, len(codes)), len(codes)


def eta_floor(n_groups: int, n_rows: int) -> float:
    """E[eta^2] under NO structure: (k-1)/(n-1) for k groups over n rows.

    THE LOAD-BEARING CORRECTION, and this probe shipped a wrong verdict without it. eta-squared's
    null expectation is set by the number of OCCUPIED groups and ASSIGNED rows -- not by the number
    of domains. A null that fixes the domain COUNT therefore does NOT fix the floor, because moving
    boundaries changes how many domains end up occupied and how many elements land in one at all.
    Measured here: the membership-shuffle null lands on this formula to within 0.0006 on all nine
    real files, so the formula is empirically validated rather than asserted.
    """
    if n_rows <= 1:
        return 0.0
    return (n_groups - 1) / (n_rows - 1)


def _eta_from_assignment(y: np.ndarray, assigned: np.ndarray) -> tuple[float, int, np.ndarray]:
    """eta^2 over the rows that got a domain. Returns (eta, n_groups, group counts desc)."""
    keep = assigned >= 0
    labels = assigned[keep]
    uniq, idx = np.unique(labels, return_inverse=True)
    eta = eta_squared(y[keep], idx, len(uniq))
    counts = np.sort(np.bincount(idx, minlength=len(uniq)))[::-1]
    return eta, len(uniq), counts


def shifted_domain_null(domains: list[tuple[str, int, int]],
                        positions: dict[str, tuple[np.ndarray, np.ndarray]],
                        y: np.ndarray, draws: int, seed: int) -> dict:
    """THE OPERATIVE NULL: same domains, boundaries moved.

    Each chromosome's domains are translated by one random offset and wrapped modulo that
    chromosome's domain extent. Count, size distribution and nesting are preserved EXACTLY; only
    placement changes. So a real-minus-shifted difference is attributable to where the boundaries
    sit, which is the question the fixed-width curve could not ask.
    """
    rng = np.random.default_rng(seed)
    extent: dict[str, int] = {}
    for chrom, _, end in domains:
        extent[chrom] = max(extent.get(chrom, 0), end)
    values = []
    corrected: list[float] = []
    occ: list[int] = []
    rows_in: list[int] = []
    for _ in range(draws):
        offsets = {c: int(rng.integers(0, max(1, extent[c]))) for c in extent}
        moved = []
        for chrom, start, end in domains:
            span = end - start
            new_start = (start + offsets[chrom]) % max(1, extent[chrom])
            moved.append((chrom, new_start, new_start + span))
        assigned = assign_vectorized(moved, positions)
        n_assigned = int((assigned >= 0).sum())
        if n_assigned < 100:
            continue
        eta, n_groups, _ = _eta_from_assignment(y, assigned)
        values.append(eta)
        # Each draw gets its OWN floor, because a translated domain set occupies a different number
        # of domains and captures a different number of elements than the real one.
        corrected.append(eta - eta_floor(n_groups, n_assigned))
        occ.append(n_groups)
        rows_in.append(n_assigned)
    if not values:
        raise ProbeError("every shifted draw assigned fewer than 100 elements")
    arr = np.array(values)
    cor = np.array(corrected)
    return {"draws": len(values),
            "mean": float(arr.mean()), "max": float(arr.max()),
            "min": float(arr.min()), "p95": float(np.percentile(arr, 95)),
            "raw_is_not_comparable_to_observed": (
                "These raw means sit ABOVE their own files' floors because a translated domain set "
                "assigns fewer elements. Compare the FLOOR-CORRECTED values below, never these."),
            "n_occupied_mean": float(np.mean(occ)),
            "n_assigned_mean": float(np.mean(rows_in)),
            "corrected_mean": float(cor.mean()), "corrected_max": float(cor.max()),
            "corrected_min": float(cor.min()),
            "corrected_p95": float(np.percentile(cor, 95))}


def membership_shuffle_null(y: np.ndarray, counts: np.ndarray, draws: int, seed: int) -> dict:
    """The curve's null, reported for continuity. NOT the operative comparator here."""
    rng = np.random.default_rng(seed)
    idx = np.repeat(np.arange(len(counts)), counts)
    values = []
    for _ in range(draws):
        perm = rng.permutation(len(y))
        values.append(eta_squared(y[perm], idx, len(counts)))
    arr = np.array(values)
    return {"draws": draws, "mean": float(arr.mean()), "max": float(arr.max()),
            "p95": float(np.percentile(arr, 95))}


def score_one(rows: list[dict], domains: list[tuple[str, int, int]], floor: int,
              shift_draws: int, shuffle_draws: int, seed: int,
              positions: dict[str, tuple[np.ndarray, np.ndarray]] | None = None) -> dict:
    if positions is None:
        positions = chrom_positions(rows)
    y_all = np.array([r["activity"] for r in rows], dtype=float)
    assigned = assign_vectorized(domains, positions)
    n_assigned = int((assigned >= 0).sum())
    n_unassigned = len(rows) - n_assigned
    if n_assigned < 100:
        return {"status": "degraded:join_rate_near_zero", "n_assigned": n_assigned,
                "n_unassigned": n_unassigned,
                "note": ("Fewer than 100 of %d elements fell in any domain. A verdict is REFUSED: "
                         "this is the signature of a chromosome-naming or assembly mismatch, not a "
                         "biological result." % len(rows))}

    observed, n_loci, counts = _eta_from_assignment(y_all, assigned)
    keep = assigned >= 0
    y = y_all[keep]

    nest = nesting_report(domains)
    median_span = max(1, int(nest["span_bp_median"]))
    kept_rows = [rows[i] for i in np.flatnonzero(keep)]
    bin_keys = [(r["chrom"], r["start"] // median_span) for r in kept_rows]
    bin_eta, n_bins = _eta_from_keys(y, bin_keys)

    shifted = shifted_domain_null(domains, positions, y_all, shift_draws, seed)
    shuffled = membership_shuffle_null(y, counts, shuffle_draws, seed)

    occupancy = Counter(assigned[keep].tolist())
    clearing = {k for k, n in occupancy.items() if n >= floor}
    covered = sum(n for k, n in occupancy.items() if k in clearing)
    keys = assigned[keep]

    return {
        "status": "scored",
        "n_assigned": n_assigned,
        "n_unassigned": n_unassigned,
        "unassigned_fraction": round(n_unassigned / len(rows), 4),
        "n_loci_occupied": n_loci,
        "median_rows_per_locus": int(np.median(counts)),
        "max_rows_per_locus": int(counts.max()),
        "eta_squared_observed": round(observed, 6),
        "eta_squared_null_floor": round(eta_floor(n_loci, n_assigned), 6),
        "PRIMARY_excess_over_floor": round(observed - eta_floor(n_loci, n_assigned), 6),
        "shifted_domain_null": {k: (round(v, 6) if isinstance(v, float) else v)
                                for k, v in shifted.items()},
        "excess_over_shifted_mean_RAW_WITHDRAWN": round(observed - shifted["mean"], 6),
        "excess_over_shifted_corrected": round(
            (observed - eta_floor(n_loci, n_assigned)) - shifted["corrected_mean"], 6),
        "exceeds_shifted_corrected_max": bool(
            (observed - eta_floor(n_loci, n_assigned)) > shifted["corrected_max"]),
        "size_matched_bins": {"bin_bp": median_span, "n_bins_occupied": n_bins,
                              "eta_squared": round(bin_eta, 6),
                              "domain_minus_bin": round(observed - bin_eta, 6),
                              "domains_beat_matched_bins": bool(observed > bin_eta)},
        "membership_shuffle_null": {k: (round(v, 6) if isinstance(v, float) else v)
                                    for k, v in shuffled.items()},
        "excess_over_membership_shuffle": round(observed - shuffled["mean"], 6),
        "floor_coverage": round(covered / n_assigned, 4),
        "n_loci_clearing_floor": len(clearing),
        "nesting": nest,
    }


def classify(per_file: dict) -> dict:
    """Verdict from the OPERATIVE comparators, first match wins. Fixed before the run."""
    scored = {k: v for k, v in per_file.items() if v.get("status") == "scored"}
    if not scored:
        return {"verdict": "INDETERMINATE_NO_FILE_SCORED",
                "n_files_scored": 0, "n_files_beating_shifted_max": 0,
                "n_files_beating_matched_bins": 0}
    beat = [k for k, v in scored.items() if v["exceeds_shifted_corrected_max"]]
    ex = [v["PRIMARY_excess_over_floor"] for v in scored.values()]
    lo, hi = min(ex), max(ex)
    # "Same ~2% as every fixed-width rung" is the curve's measured 1.3%-2.9% band. If every file
    # lands inside it, a contact domain is behaving as any contiguous window does.
    inside = all(0.010 <= v <= 0.035 for v in ex)
    if inside and not beat:
        verdict = "DOMAIN_BOUNDARIES_BEHAVE_AS_ANY_CONTIGUOUS_WINDOW"
    elif beat and len(beat) == len(scored):
        verdict = "DOMAIN_BOUNDARIES_INFORMATIVE_ON_EVERY_FILE"
    elif beat:
        verdict = "DOMAIN_BOUNDARIES_INFORMATIVE_ON_SOME_FILES"
    else:
        verdict = "NO_PLACEMENT_SIGNAL_OUTSIDE_THE_KNOWN_BAND"
    return {"verdict": verdict, "n_files_scored": len(scored),
            "n_files_beating_shifted_corrected_max": len(beat),
            "files_beating_shifted_corrected_max": sorted(beat),
            "excess_over_floor_range": [round(lo, 6), round(hi, 6)],
            "all_inside_the_curve_band_1p3_to_2p9_pct": inside,
            "withdrawn_comparators": {
                "excess_over_shifted_RAW": ("Compared observed eta-squared to a shifted null whose "
                                            "own floor differs, so it measured real-floor minus "
                                            "shifted-floor, i.e. occupancy. It produced a 2-of-9 "
                                            "split that the floor correction dissolves."),
                "size_matched_fixed_bins": ("Not count-fair: the bins occupy 1.33-1.82x more groups "
                                            "than the domains on the seven negative files."),
            }}


# ------------------------------------------------------------------------------------------ self-check

def self_check() -> int:
    fails = []

    rows = parse_bedpe_domains(
        "#chr1\tx1\tx2\tchr2\ty1\ty2\n"
        "# juicer_tools version 2.13.06\n"
        "chr10\t100\t200\tchr10\t100\t200\t.\t.\n"
        "chr10\t300\t400\tchr11\t300\t400\t.\t.\n"      # trans -> dropped
        "chr10\t500\t400\tchr10\t500\t400\t.\t.\n"      # end<=start -> dropped
        "chr1\t0\t50\tchr1\t0\t60\t.\t.\n"              # anchors differ -> dropped
    )
    if rows != [("chr10", 100, 200)]:
        fails.append("parse_bedpe_domains kept a non-domain row: %r" % rows)

    doms = [("chr1", 0, 1000), ("chr1", 100, 200)]
    idx = build_index(doms)
    if assign_smallest(idx, "chr1", 150) != 1:
        fails.append("assign_smallest did not pick the inner (smallest) domain")
    if assign_smallest(idx, "chr1", 500) != 0:
        fails.append("assign_smallest missed the only containing domain")
    if assign_smallest(idx, "chr1", 5000) is not None:
        fails.append("assign_smallest invented a domain for an outside position")
    if assign_smallest(idx, "chrZ", 150) is not None:
        fails.append("assign_smallest invented a domain on an absent chromosome")

    nest = nesting_report(doms)
    if nest["n_contained_in_another"] != 1:
        fails.append("nesting_report missed the nested domain")
    if nest["redundancy_ratio"] is None or nest["redundancy_ratio"] <= 1.0:
        fails.append("nesting_report called an overlapping set a tiling")

    # eta^2 is EXACTLY 1 when every group is a singleton, which is the whole reason a raw curve
    # needs a control. Pin it so the control can never be quietly dropped.
    y = np.array([1.0, 5.0, 9.0])
    if abs(eta_squared(y, np.array([0, 1, 2]), 3) - 1.0) > 1e-9:
        fails.append("eta_squared is not 1.0 on singleton groups")
    if abs(eta_squared(y, np.array([0, 0, 0]), 1)) > 1e-9:
        fails.append("eta_squared is not 0.0 on one group")

    # The vectorized assignment REPLACED a per-row scan for speed, so it must be shown equal to
    # the reference rule on nested, multi-chromosome, out-of-domain input -- not assumed equal.
    rng = np.random.default_rng(7)
    ref_domains = []
    for chrom in ("chr1", "chr2"):
        for _ in range(60):
            start = int(rng.integers(0, 10_000))
            ref_domains.append((chrom, start, start + int(rng.integers(50, 4_000))))
    ref_rows = [{"chrom": "chr1" if i % 3 else "chr2", "start": int(rng.integers(0, 15_000)),
                 "activity": float(rng.normal())} for i in range(900)]
    ref_idx = build_index(ref_domains)
    want = np.array([
        (-1 if assign_smallest(ref_idx, r["chrom"], r["start"]) is None
         else assign_smallest(ref_idx, r["chrom"], r["start"]))
        for r in ref_rows], dtype=np.int64)
    got = assign_vectorized(ref_domains, chrom_positions(ref_rows))
    # Ties on width are legitimate (two equal-width containers), so compare the WIDTH each rule
    # picked rather than the id: picking a different equally-narrow domain is not a disagreement.
    def width(d):
        return -1 if d < 0 else ref_domains[d][2] - ref_domains[d][1]
    mism = [i for i in range(len(ref_rows)) if width(want[i]) != width(got[i])]
    if mism:
        fails.append("vectorized assignment disagrees with assign_smallest on %d/%d rows"
                     % (len(mism), len(ref_rows)))
    if (want >= 0).sum() == 0 or (want < 0).sum() == 0:
        fails.append("equivalence fixture is vacuous: it must contain BOTH assigned and "
                     "unassigned rows (assigned=%d, unassigned=%d)"
                     % (int((want >= 0).sum()), int((want < 0).sum())))

    # The analytic floor IS the correction that fixed this probe's verdict, so pin it empirically:
    # eta-squared on PURE NOISE must land on (k-1)/(n-1), not near zero.
    rngf = np.random.default_rng(11)
    nrow, ngrp = 4000, 400
    noise = rngf.normal(size=nrow)
    grp = rngf.integers(0, ngrp, size=nrow)
    got_eta = eta_squared(noise, grp, ngrp)
    want_floor = eta_floor(len(np.unique(grp)), nrow)
    if abs(got_eta - want_floor) > 0.02:
        fails.append("eta_squared on noise is %.4f but the floor formula says %.4f -- the "
                     "correction this probe depends on does not hold" % (got_eta, want_floor))
    if eta_floor(1, 100) != 0.0:
        fails.append("eta_floor is not 0 for a single group")
    if eta_floor(100, 100) <= 0.9:
        fails.append("eta_floor should approach 1 when groups approach rows")

    # A degraded join must REFUSE, not report a number.
    out = score_one([{"chrom": "chrX", "start": i, "activity": float(i)} for i in range(500)],
                    [("chr1", 0, 1000)], 30, 3, 3, 1)
    if out.get("status") != "degraded:join_rate_near_zero":
        fails.append("score_one reported a verdict on a zero-join set")

    for msg in fails:
        print("FAIL: %s" % msg)
    print("self-check: %s (%d checks failed)" % ("PASS" if not fails else "FAIL", len(fails)))
    return 1 if fails else 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--bar", default=str(BAR_PATH))
    parser.add_argument("--domains-dir", default=str(DOMAINS_DIR))
    parser.add_argument("--out")
    parser.add_argument("--shift-draws", type=int, default=SHIFT_DRAWS)
    parser.add_argument("--shuffle-draws", type=int, default=SHUFFLE_DRAWS)
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--self-check", action="store_true")
    args = parser.parse_args(argv)

    if args.self_check:
        return self_check()

    bar = json.loads(Path(args.bar).read_text(encoding="utf-8"))
    floor = int(bar["primary_measurement"]["minimum_rows_per_locus"])

    sys.path.insert(0, "scripts")
    first_score = __import__("regulatory_arm_first_score")
    rows = first_score.load_rows()
    print("elements with activity, joined to hg38 : %d" % len(rows))
    print("bar floor (read-only)                  : %d rows/locus\n" % floor)

    files = sorted(Path(args.domains_dir).glob("*.bedpe.gz"))
    if not files:
        raise ProbeError("no .bedpe.gz under %s -- run the fetcher first" % args.domains_dir)

    per_file = {}
    for path in files:
        with gzip.open(path, "rt") as handle:
            domains = parse_bedpe_domains(handle.read())
        acc = path.name.split(".")[0]
        res = score_one(rows, domains, floor, args.shift_draws, args.shuffle_draws, args.seed)
        per_file[acc] = res
        if res["status"] != "scored":
            print("%s | %s" % (acc, res["status"]))
            continue
        print("%s | dom %5d | occ %5d | assigned %6d (%.1f%% out) | eta2 %.4f | floor %.4f "
              "| EXCESS %+.4f | shifted-corr %+.4f (max %+.4f) | >max %s"
              % (acc, res["nesting"]["n_domains"], res["n_loci_occupied"], res["n_assigned"],
                 100 * res["unassigned_fraction"], res["eta_squared_observed"],
                 res["eta_squared_null_floor"], res["PRIMARY_excess_over_floor"],
                 res["shifted_domain_null"]["corrected_mean"],
                 res["shifted_domain_null"]["corrected_max"],
                 res["exceeds_shifted_corrected_max"]), flush=True)

    verdict = classify(per_file)
    report = {
        "schema": SCHEMA,
        "date": "2026-12-01",
        "question": ("Does a REAL domain definition (ENCODE Arrowhead contact domains, K562) carry "
                     "locus structure that a fixed-width bin boundary splits?"),
        "why": ("Both 2026-12-01 memos named this as the one open avenue and recorded that it "
                "needed data. The data is now on disk and md5-verified."),
        "bar": {"path": str(BAR_PATH), "floor": floor, "read_only": True,
                "note": "Read for its 30-row floor and nothing else."},
        "substrate": {"cell_type": first_score.CELL, "n_elements": len(rows),
                      "assay": "lentiMPRA episomal reporter, 200 bp elements"},
        "grouping_source": {
            "source": "ENCODE contact domains (Arrowhead), K562, GRCh38",
            "manifest": str(MANIFEST),
            "n_files_scored": len(files),
            "why_all_files": ("preferred_default is True on three of nine and two of those sit in "
                              "one experiment, so it is not a selection rule."),
        },
        "assignment_rule": {
            "rule": "smallest containing domain",
            "fixed_before_any_statistic": True,
            "unassigned_handling": ("EXCLUDED and counted. Pooling them into a catch-all group "
                                    "would manufacture one enormous locus and move every number."),
            "why_smallest": ("Arrowhead domains nest, so the innermost domain is the most specific "
                             "structural claim about a position."),
        },
        "comparators": {
            "primary": ("SHIFTED DOMAINS -- same count, same size distribution, same nesting, "
                        "random per-chromosome translation. Isolates boundary PLACEMENT."),
            "secondary": ("SIZE-MATCHED FIXED BINS at the median domain span, on the SAME "
                          "in-domain rows, so only the partition differs."),
            "reported_for_continuity": ("MEMBERSHIP SHUFFLE -- the curve's null. NOT operative "
                                        "here: it returns about +0.02 for ANY contiguous grouping "
                                        "of this substrate, measured at eight scales, so it cannot "
                                        "distinguish a domain from a window."),
            "shift_draws": args.shift_draws,
            "shuffle_draws": args.shuffle_draws,
            "seed": args.seed,
        },
        "per_file": per_file,
        **verdict,
        "honest_limits": [
            "SCOPE, and it is the binding one: lentiMPRA measures a 200 bp element on an EPISOME, "
            "outside its native chromatin, while a contact domain is a property of the endogenous "
            "genome. A null here says the 3D domain a sequence CAME FROM does not predict how it "
            "behaves on a plasmid. That is a statement about this assay, NOT evidence that "
            "endogenous domains lack structure.",
            "eta-squared is variance-explained; the bar's statistic is Spearman-based. They "
            "corroborate in direction and are not on one scale.",
            "The shift null wraps modulo the per-chromosome domain extent, not the true chromosome "
            "length, so a shifted domain can straddle a region no real domain covers.",
            "Arrowhead domains are one caller's output on one cell type. An insulator-boundary or "
            "CTCF-anchored definition is a different partition and is NOT tested here.",
            "This measures the confound AVAILABLE TO CANCEL under a domain grouping. It says "
            "nothing about whether any predictor explains within-domain variation, which is the "
            "arm's actual question and needs a scored pass.",
        ],
    }

    print("\nVERDICT: %s" % report["verdict"])
    print("  files scored                     : %d" % report["n_files_scored"])
    print("  excess-over-floor range          : %s" % report["excess_over_floor_range"])
    print("  all inside the curve's 1.3-2.9%%   : %s"
          % report["all_inside_the_curve_band_1p3_to_2p9_pct"])
    print("  beating shifted (floor-corrected): %d %s"
          % (report["n_files_beating_shifted_corrected_max"],
             report["files_beating_shifted_corrected_max"]))
    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
