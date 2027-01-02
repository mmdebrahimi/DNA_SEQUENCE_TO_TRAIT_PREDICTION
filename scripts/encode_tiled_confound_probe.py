"""Does the ENCODE tiled-in-locus design have a real locus confound? lentiMPRA has ~2% at any scale.

WHY THIS IS THE DECIDING MEASUREMENT. Two results set it up:

  * 2026-11-30: on region-grouped lentiMPRA the arm's conditioning was nearly INERT -- de-confounding
    moved the best baseline's Spearman by -0.0074 and the locus-label-shuffled null landed ABOVE it.
  * 2026-12-01: the genuine locus confound there is +0.0294 of variance at 10 kb falling to +0.0132
    at 5 Mb -- 1.3% to 2.9% EVERYWHERE, so no re-binning of lentiMPRA rescues it.

That closes lentiMPRA by measurement and leaves exactly one design in which both of the arm's axes
vary INSIDE a locus: tile an ENCODE region into bins and let a row be (bin, tissue). Sequence varies
across bins, tissue varies across tracks. The open question is whether that substrate has a locus
main effect worth cancelling. If it does, the arm has somewhere to go; if it does not, the bar's
conditioning premise fails on both available substrates and that is a finding about the bar.

WHAT THIS CANNOT DO, stated up front. There is NO hg38 FASTA on this host, so no sequence feature
(GC, k-mer) can be computed on these bins and NO predictor is scored here. This measures SUBSTRATE
STRUCTURE only: how much variance the region mean explains, against a null that holds the design
fixed. A positive result says the substrate could support the arm's statistic, never that a model
would pass it.

THE DECOMPOSITION, because one number would hide the thing that matters. Every row carries two
groupings: its REGION and its TRACK. The bar conditions on locus (region) alone. If the TRACK main
effect dominates -- some tissues simply have more signal everywhere -- then a region-conditioned
statistic is cancelling the smaller of two confounds, which is worth knowing before anyone builds on
it. Both are reported, each against its own size-matched null.

COST DISCIPLINE. A naive implementation queries each bin separately and re-walks the R-tree every
time: 40 regions x 500 bins x 30 tracks is 600,000 queries. Instead each (track, region) pair is
fetched ONCE -- one R-tree walk, the overlapping blocks decoded once -- and binned LOCALLY from the
same interval list. That is 1,200 fetches rather than 600,000 for identical numbers.

CHECKPOINTED, because two runs died tonight and both losses were avoidable. Each (track, region)
result is appended to a JSONL as it completes, so a reap or a crash costs the current pair and
nothing else; a rerun resumes from what is already on disk.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "kaggle"))

from dna_decode.eval.bigwig_reader import (  # noqa: E402
    BigWigError,
    RemoteBigWig,
    decode_section,
    find_blocks,
    interval_stats,
)

SCHEMA = "encode-tiled-confound-probe-v1"

#: Bin width. 200 bp matches the lentiMPRA element length, so the two substrates are compared at the
#: same unit of sequence rather than at two different ones.
BIN_BP = 200
#: Region = the candidate "locus". 100 kb is the finest scale at which lentiMPRA had ANY floor
#: coverage, so it is the like-for-like comparison point rather than a free parameter.
REGION_BP = 100_000
#: Regions per chromosome, evenly spaced from the file's own chromosome sizes -- coordinate-free,
#: the same rule the first ENCODE probe used, so no genomic constant is restated here.
REGIONS_PER_CHROM = 5
CHROMOSOMES = ("chr1", "chr2", "chr7")
NULL_DRAWS = 50
#: A bin with fewer usable tracks than this is dropped and counted; it cannot carry a tissue axis.
MIN_TRACKS_PER_BIN = 25


class ProbeError(RuntimeError):
    pass


def derive_regions(chrom_sizes: dict, chromosomes=CHROMOSOMES,
                   per_chromosome: int = REGIONS_PER_CHROM, region_bp: int = REGION_BP) -> list:
    """Evenly spaced interior regions from the file's OWN chromosome sizes. No hardcoded coordinate."""
    out = []
    for chrom in chromosomes:
        if chrom not in chrom_sizes:
            continue
        length = int(chrom_sizes[chrom])
        for i in range(per_chromosome):
            start = length * (i + 1) // (per_chromosome + 1)
            start -= start % BIN_BP
            if start + region_bp > length:
                continue
            out.append({"region_id": "%s:%d-%d" % (chrom, start, start + region_bp),
                        "chrom": chrom, "start": start, "end": start + region_bp})
    if not out:
        raise ProbeError("no region derived; chromosome sizes were %r" % list(chrom_sizes)[:5])
    return out


def bin_region(reader, bigwig, region: dict, bin_bp: int = BIN_BP) -> dict:
    """Per-bin means for ONE (track, region), from a SINGLE set of block fetches.

    Walks the R-tree once for the whole region, decodes the overlapping blocks once, then slices
    that interval list per bin. `interval_stats` returns `mean: None` where nothing overlaps, and
    that stays None here -- "no data in this bin" and "zero signal in this bin" are different facts
    and conflating them is the failure mode the whole arm exists to avoid.
    """
    chrom = region["chrom"]
    if chrom not in bigwig.chroms:
        raise ProbeError("chromosome %r absent from this file" % chrom)
    chrom_id = bigwig.chroms[chrom]["id"]
    endian = bigwig.header["endian"]
    blocks = find_blocks(reader, bigwig.header["full_index_offset"], endian,
                         chrom_id, region["start"], region["end"])
    intervals = []
    for b in blocks:
        raw = reader(b["offset"], b["size"])
        intervals.extend(decode_section(raw, endian, bigwig.header["uncompress_buf_size"]))

    means = {}
    for start in range(region["start"], region["end"], bin_bp):
        stats = interval_stats(intervals, start, start + bin_bp)
        if stats["mean"] is not None:
            means[start] = float(stats["mean"])
    return {"region_id": region["id"] if "id" in region else region["region_id"],
            "n_blocks": len(blocks), "n_bins_with_data": len(means), "means": means}


def eta_squared(y: np.ndarray, index: np.ndarray, n_groups: int) -> float:
    total = float(np.sum((y - y.mean()) ** 2))
    if total <= 0.0:
        raise ProbeError("zero total variance; eta-squared is undefined")
    sums = np.bincount(index, weights=y, minlength=n_groups)
    counts = np.bincount(index, minlength=n_groups)
    nz = counts > 0
    means = np.zeros(n_groups, dtype=float)
    means[nz] = sums[nz] / counts[nz]
    return float(np.sum(counts[nz] * (means[nz] - y.mean()) ** 2)) / total


def size_matched_null(y: np.ndarray, counts: np.ndarray, draws: int, seed: int) -> dict:
    """Same group count AND group-size distribution, membership randomized.

    The control that separates data from design: eta-squared rises mechanically with group count, so
    without this a finer grouping always looks like more confound. Measured on lentiMPRA, 96% of the
    raw value at 10 kb was this null.
    """
    rng = np.random.default_rng(seed)
    n_groups = len(counts)
    index = np.repeat(np.arange(n_groups), counts)
    if len(index) != len(y):
        raise ProbeError("null index has %d slots for %d values" % (len(index), len(y)))
    vals = [eta_squared(rng.permutation(y), index, n_groups) for _ in range(draws)]
    return {"draws": draws, "mean": float(np.mean(vals)), "max": float(np.max(vals))}


def grouped(values: list, keys: list, draws: int, seed: int, label: str) -> dict:
    """eta-squared for one grouping of the same rows, with its own size-matched null."""
    order = {k: i for i, k in enumerate(sorted(set(keys)))}
    index = np.fromiter((order[k] for k in keys), dtype=np.int64, count=len(keys))
    y = np.asarray(values, dtype=float)
    n_groups = len(order)
    counts = np.bincount(index, minlength=n_groups)
    observed = eta_squared(y, index, n_groups)
    null = size_matched_null(y, counts, draws, seed)
    return {"grouping": label, "n_groups": n_groups,
            "eta_squared_observed": round(observed, 6),
            "eta_squared_null_mean": round(null["mean"], 6),
            "eta_squared_null_max": round(null["max"], 6),
            "excess_over_null": round(observed - null["mean"], 6),
            "exceeds_null_max": bool(observed > null["max"])}


def classify(region_block: dict, track_block: dict,
             lentimpra_excess_at_100kb: float = 0.0208) -> dict:
    """Vocabulary frozen before any ENCODE number is read.

    The comparison point is lentiMPRA's own measured excess at the SAME 100 kb scale, so the verdict
    is a like-for-like contrast rather than a judgement against an invented threshold. The bands are
    stated as MATERIALITY, not detectability -- the flaw named in the 2026-12-01 curve, where a
    frozen vocabulary certified that a +0.018 excess was detectable at n=98,332 when the decision
    turned on whether it was large enough to be worth conditioning on.
    """
    excess = region_block["excess_over_null"]
    detectable = region_block["exceeds_null_max"]
    ratio = (excess / lentimpra_excess_at_100kb) if lentimpra_excess_at_100kb else None
    if not detectable:
        verdict = "NO_REGION_CONFOUND"
    elif ratio is not None and ratio >= 3.0:
        verdict = "REGION_CONFOUND_MATERIALLY_LARGER_THAN_LENTIMPRA"
    elif ratio is not None and ratio >= 1.5:
        verdict = "REGION_CONFOUND_MODESTLY_LARGER_THAN_LENTIMPRA"
    else:
        verdict = "REGION_CONFOUND_COMPARABLE_TO_LENTIMPRA"
    return {
        "verdict": verdict,
        "vocabulary_frozen_before_any_encode_number": [
            "NO_REGION_CONFOUND",
            "REGION_CONFOUND_COMPARABLE_TO_LENTIMPRA",
            "REGION_CONFOUND_MODESTLY_LARGER_THAN_LENTIMPRA",
            "REGION_CONFOUND_MATERIALLY_LARGER_THAN_LENTIMPRA",
        ],
        "bands_are_materiality_not_detectability": (
            "detectability is near-automatic at this n, so the bands compare the EXCESS against "
            "lentiMPRA's measured excess at the same 100 kb scale; >=3x materially larger, "
            ">=1.5x modestly larger, below that comparable"
        ),
        "lentimpra_excess_at_100kb": lentimpra_excess_at_100kb,
        "encode_region_excess": excess,
        "ratio_to_lentimpra": (round(ratio, 3) if ratio is not None else None),
        "track_effect_dominates_region_effect": bool(
            track_block["excess_over_null"] > region_block["excess_over_null"]),
        "why_that_matters": (
            "the bar conditions on LOCUS alone. If the TRACK main effect is the larger confound, a "
            "region-conditioned statistic cancels the smaller of two and the larger one survives "
            "into the result."
        ),
    }


def self_check() -> int:
    sizes = {"chr1": 1_000_000, "chr2": 400_000, "chrZ": 10}
    regions = derive_regions(sizes, chromosomes=("chr1", "chr2", "chrZ"), per_chromosome=2,
                             region_bp=100_000)
    # Assert the STRUCTURAL properties, not a hand-predicted list. The first version of this test
    # expected chr2 to yield one region; it yields two, because 400 kb fits both 100 kb windows
    # (ending at 233,200 and 366,600). The code was right and the expectation was wrong, so the
    # expectation is now derived from the rule rather than guessed at.
    from collections import Counter as _C
    per_chrom = _C(r["chrom"] for r in regions)
    assert per_chrom == {"chr1": 2, "chr2": 2}, per_chrom
    assert "chrZ" not in per_chrom, "a chromosome shorter than one region must contribute none"
    assert all(r["start"] % BIN_BP == 0 for r in regions), "regions must align to the bin grid"
    assert all(r["end"] <= sizes[r["chrom"]] for r in regions), "a region ran past its chromosome"
    assert all(r["end"] - r["start"] == 100_000 for r in regions), "every region must be one width"
    try:
        derive_regions({}, chromosomes=("chr1",))
    except ProbeError:
        pass
    else:
        raise AssertionError("no derivable region must refuse, not return empty")

    # Real region structure must beat its null; structureless must not; and the group-count
    # inflation the null exists to absorb must be visible on the SAME structureless data.
    rng = np.random.default_rng(5)
    vals, regs, trks = [], [], []
    for r in range(8):
        for b in range(25):
            for t in range(6):
                vals.append(float(r) * 10.0 + rng.normal(0, 0.3))
                regs.append("r%d" % r)
                trks.append("t%d" % t)
    got = grouped(vals, regs, draws=20, seed=1, label="region")
    assert got["exceeds_null_max"] and got["eta_squared_observed"] > 0.9, got
    flat = grouped(vals, trks, draws=20, seed=2, label="track")
    assert not flat["exceeds_null_max"], "track labels carry no structure here, got %r" % flat

    noise = list(rng.normal(0, 1, 1200))
    coarse = grouped(noise, ["g%d" % (i // 30) for i in range(1200)], 20, 3, "coarse")
    fine = grouped(noise, ["g%d" % (i // 2) for i in range(1200)], 20, 4, "fine")
    assert fine["eta_squared_observed"] > coarse["eta_squared_observed"] * 2, (
        "raw eta-squared must inflate with group count on noise, else the control is pointless")
    assert not fine["exceeds_null_max"], "the null must absorb that inflation, got %r" % fine

    region_block = {"excess_over_null": 0.0208, "exceeds_null_max": True}
    track_block = {"excess_over_null": 0.001}
    assert classify(region_block, track_block)["verdict"] == \
        "REGION_CONFOUND_COMPARABLE_TO_LENTIMPRA"
    assert classify({"excess_over_null": 0.09, "exceeds_null_max": True},
                    track_block)["verdict"] == \
        "REGION_CONFOUND_MATERIALLY_LARGER_THAN_LENTIMPRA"
    assert classify({"excess_over_null": 0.5, "exceeds_null_max": False},
                    track_block)["verdict"] == "NO_REGION_CONFOUND", \
        "an undetectable excess must never be graded as large"
    assert classify(region_block, {"excess_over_null": 0.9})[
        "track_effect_dominates_region_effect"] is True
    print("self-check OK: region derivation, both nulls, inflation absorbed, materiality bands")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out")
    p.add_argument("--checkpoint", default="wiki/.encode_tiled_checkpoint.jsonl")
    p.add_argument("--regions-per-chrom", type=int, default=REGIONS_PER_CHROM)
    p.add_argument("--limit-tracks", type=int, default=None)
    p.add_argument("--draws", type=int, default=NULL_DRAWS)
    p.add_argument("--seed", type=int, default=20261201)
    p.add_argument("--self-check", action="store_true")
    a = p.parse_args(argv)

    if a.self_check:
        return self_check()

    base = __import__("encode_rows_per_locus_probe")
    manifest = __import__("encode_h3k27ac_signal_probe")
    tracks = manifest.TRACKS if a.limit_tracks is None else manifest.TRACKS[: a.limit_tracks]

    ckpt = Path(a.checkpoint)
    done = set()
    if ckpt.exists():
        for line in ckpt.read_text(encoding="utf-8").splitlines():
            if line.strip():
                rec = json.loads(line)
                done.add((rec["file_accession"], rec["region_id"]))
        print("resuming: %d (track, region) pairs already on disk" % len(done), flush=True)

    regions = None
    started = time.monotonic()
    n_requests = 0
    with open(ckpt, "a", encoding="utf-8") as fh:
        for ti, track in enumerate(tracks, 1):
            try:
                reader = base.RangeReader(manifest.track_url(track))
                bw = RemoteBigWig(reader)
                if regions is None:
                    sizes = {c: int(v["size"]) for c, v in bw.chroms.items()}
                    regions = derive_regions(sizes, per_chromosome=a.regions_per_chrom)
                    print("regions derived: %d of %d bp" % (len(regions), REGION_BP), flush=True)
                for region in regions:
                    key = (track["file_accession"], region["region_id"])
                    if key in done:
                        continue
                    binned = bin_region(reader, bw, region)
                    fh.write(json.dumps({
                        "file_accession": track["file_accession"],
                        "tissue_term": track["tissue_term"],
                        "region_id": region["region_id"],
                        "n_bins_with_data": binned["n_bins_with_data"],
                        "means": binned["means"],
                    }) + "\n")
                    fh.flush()
                n_requests += reader.requests
                print("[%2d/%2d] %s  %s  cumulative requests %d  %.0fs"
                      % (ti, len(tracks), track["file_accession"], track["tissue_term"][:28],
                         n_requests, time.monotonic() - started), flush=True)
            except (ProbeError, BigWigError, OSError, ValueError) as exc:
                print("[%2d/%2d] FAILED %s: %s: %s"
                      % (ti, len(tracks), track["file_accession"], type(exc).__name__, exc),
                      flush=True)

    # --- assemble from the checkpoint, so this half is identical on a fresh run or a resume -------
    values, region_keys, track_keys = [], [], []
    per_bin_tracks = {}
    for line in ckpt.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        rec = json.loads(line)
        for start, mean in rec["means"].items():
            per_bin_tracks.setdefault((rec["region_id"], start), []).append(
                (rec["file_accession"], float(mean)))
    dropped_thin = 0
    for (region_id, start), entries in sorted(per_bin_tracks.items()):
        if len(entries) < MIN_TRACKS_PER_BIN:
            dropped_thin += 1
            continue
        for acc, mean in entries:
            values.append(mean)
            region_keys.append(region_id)
            track_keys.append(acc)
    if not values:
        raise ProbeError("no bin reached %d tracks; nothing to score" % MIN_TRACKS_PER_BIN)

    region_block = grouped(values, region_keys, a.draws, a.seed, "region (the bar's locus)")
    track_block = grouped(values, track_keys, a.draws, a.seed + 1, "track (tissue)")
    verdict = classify(region_block, track_block)

    report = {
        "schema": SCHEMA,
        "date": "2026-12-01",
        "question": ("Does the ENCODE tiled-in-locus design have a locus main effect worth "
                     "cancelling, where region-grouped lentiMPRA has 1.3-2.9% at every scale?"),
        "design": {"bin_bp": BIN_BP, "region_bp": REGION_BP,
                   "row": "(bin, track) -- sequence varies across bins, tissue across tracks",
                   "n_rows": len(values),
                   "n_regions": region_block["n_groups"],
                   "n_tracks": track_block["n_groups"],
                   "n_bins_dropped_below_%d_tracks" % MIN_TRACKS_PER_BIN: dropped_thin},
        "region_grouping": region_block,
        "track_grouping": track_block,
        **verdict,
        "cost": {"n_range_requests": n_requests,
                 "elapsed_s": round(time.monotonic() - started, 1),
                 "checkpoint": str(ckpt)},
        "honest_limits": [
            "NO SEQUENCE. There is no hg38 FASTA on this host, so no GC or k-mer feature was "
            "computed and NO predictor was scored. This measures substrate STRUCTURE only; a "
            "positive result says the substrate could support the arm's statistic, never that a "
            "model would pass it.",
            "H3K27ac signal in a 200 bp bin is a correlative chromatin mark, not the causal "
            "reporter activity lentiMPRA measures. The two substrates are not interchangeable and "
            "the comparison is of STRUCTURE, not of biology.",
            "Most bins in a 100 kb window are inactive background, so within-region variation here "
            "is substantially 'is this bin in a peak', an easier question than ranking elements.",
            "Regions are evenly spaced interior windows derived from each file's own chromosome "
            "sizes -- a coverage sample, NOT regulatory elements.",
            "eta-squared is variance-explained and the bar uses Spearman; they move together in "
            "direction but are not on one scale.",
        ],
    }
    print("\nregion grouping : eta2 %.4f | null %.4f (max %.4f) | excess %+.4f | >null_max %s"
          % (region_block["eta_squared_observed"], region_block["eta_squared_null_mean"],
             region_block["eta_squared_null_max"], region_block["excess_over_null"],
             region_block["exceeds_null_max"]))
    print("track grouping  : eta2 %.4f | null %.4f (max %.4f) | excess %+.4f | >null_max %s"
          % (track_block["eta_squared_observed"], track_block["eta_squared_null_mean"],
             track_block["eta_squared_null_max"], track_block["excess_over_null"],
             track_block["exceeds_null_max"]))
    print("rows %d | regions %d | tracks %d | thin bins dropped %d"
          % (len(values), region_block["n_groups"], track_block["n_groups"], dropped_thin))
    print("lentiMPRA excess at 100 kb %.4f -> ratio %s"
          % (verdict["lentimpra_excess_at_100kb"], verdict["ratio_to_lentimpra"]))
    print("track effect dominates region effect: %s"
          % verdict["track_effect_dominates_region_effect"])
    print("VERDICT: %s" % verdict["verdict"])
    if a.out:
        Path(a.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
