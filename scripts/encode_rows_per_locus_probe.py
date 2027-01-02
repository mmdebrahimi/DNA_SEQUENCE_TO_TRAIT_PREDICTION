"""How many independent observations does a locus carry on the real ENCODE substrate? Measured.

WHY THIS EXISTS. `wiki/regulatory_activity_acceptance_bar.json` freezes
`primary_measurement.minimum_rows_per_locus`, and the only substrate ever measured against it --
the local lentiMPRA two-cell panel -- returned **0 loci meeting that floor**
(`wiki/human_locus_capability_probe_2026-11-26.json`: every shared element has exactly 2 tissue
observations). That probe's own verdict is `WITHIN_LOCUS_SUBSTRATE_UNAVAILABLE`.

The ENCODE lane was the other candidate and its cohort probe
(`wiki/encode_regulatory_cohort_probe_2026-11-27.json`) stops at **metadata**: it records
`signal_coverage_status: "UNMEASURED"`. So the single fact that decides whether this arm has a
gradable substrate at all had never been measured on either side. This probe measures it.

WHAT A ROW IS HERE. In the ENCODE multi-biosample design a locus is a genomic window and a row is
one biosample's signal in that window, so `rows per locus` = how many biosamples carry a usable
value there. That is also the design in which the bar's `tissue_label_shuffled` null is meaningful:
shuffling tissue labels across rows is only a null if rows ARE tissues.

THE MARGIN IS ZERO AND THAT IS A FINDING, NOT A FOOTNOTE. The curated manifest this reuses holds
exactly 30 donor-distinct tracks, and the bar's floor is 30, so a locus clears only if ALL 30 tracks
carry a usable value. The ceiling is not 30 in principle -- the metadata census found 4,087 distinct
biosamples for DNase-seq -- but 30 is what has been curated, so a single unusable track fails a
locus. Reported explicitly as `margin_above_floor`.

BOTH FLOOR SEMANTICS ARE COMPUTED, because they disagree on this substrate and the disagreement is
a live decision. `regulatory_metric.regulatory_association` refuses the ENTIRE measurement if ANY
locus falls below the floor (`below = {...}; if below: return UNSCORABLE_GROUP_FLOOR`), whereas the
bar's own `honest_limits_fixed_in_advance` says the floor "may reduce usable loci" -- which
describes a FILTER that drops thin loci and scores the rest. On a heterogeneous substrate those
return different verdicts from identical data, so this probe reports each.

NO HARDCODED COORDINATES. Loci are derived from each file's OWN chromosome sizes, read out of its
B+ tree, so nothing here asserts an hg38 coordinate from memory.

Read-only: issues HTTP range reads against public ENCODE files and writes nothing but its own
report to --out. It never downloads a track (the manifest is 25.2 GB).
"""

from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts" / "kaggle"))

from dna_decode.eval.bigwig_reader import BigWigError, RemoteBigWig  # noqa: E402

BAR_PATH = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"

HEAD_PREFETCH = 64 * 1024
MIN_REQUEST_INTERVAL = 0.2
REQUEST_TIMEOUT = 60
USER_AGENT = "dna-decode-research-signal-probe"

# The chromosomes the existing ENCODE signal probe already uses, kept for continuity.
CHROMOSOMES = ("chr1", "chr2", "chr7")
WINDOW_BASES = 1000


class ProbeError(RuntimeError):
    """The probe cannot support a reliable result."""


_last_request = [0.0]


def _throttle() -> None:
    gap = time.monotonic() - _last_request[0]
    if gap < MIN_REQUEST_INTERVAL:
        time.sleep(MIN_REQUEST_INTERVAL - gap)
    _last_request[0] = time.monotonic()


def http_range(url: str, offset: int, size: int) -> tuple[bytes, str]:
    """One ranged GET. Returns (body, resolved_url)."""
    if size <= 0:
        return b"", url
    _throttle()
    request = urllib.request.Request(
        url,
        headers={
            "Range": "bytes=%d-%d" % (offset, offset + size - 1),
            "Accept-Encoding": "identity",
            "User-Agent": USER_AGENT,
        },
    )
    try:
        with urllib.request.urlopen(request, timeout=REQUEST_TIMEOUT) as response:
            return response.read(size), response.geturl()
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        raise ProbeError("range request failed for %s [%d:+%d]: %s" % (url, offset, size, exc))


class RangeReader:
    """A `read(offset, size)` seam over HTTP, with a prefetched head and a block cache.

    The head prefetch is what keeps this bounded: the bigWig header, zoom table, total summary and
    (for these files) the whole chromosome B+ tree all live in the first 64 KiB, so a track's setup
    costs ONE request instead of one per structure. The cache then stops the R-tree root from being
    re-fetched once per locus.
    """

    def __init__(self, url: str):
        head, resolved = http_range(url, 0, HEAD_PREFETCH)
        if len(head) != HEAD_PREFETCH:
            raise ProbeError("head prefetch returned %d bytes, expected %d" % (len(head), HEAD_PREFETCH))
        if head[:4].hex() != "26fc8f88":
            raise ProbeError("not a little-endian bigWig: magic %s" % head[:4].hex())
        self.url = resolved
        self.resolved_host = urlsplit(resolved).hostname or ""
        self._head = head
        self._cache: dict[tuple[int, int], bytes] = {}
        self.requests = 1
        self.bytes_read = len(head)

    def __call__(self, offset: int, size: int) -> bytes:
        if size <= 0:
            return b""
        if offset + size <= HEAD_PREFETCH:
            return self._head[offset : offset + size]
        key = (offset, size)
        hit = self._cache.get(key)
        if hit is not None:
            return hit
        body, _ = http_range(self.url, offset, size)
        if len(self._cache) < 4096:
            self._cache[key] = body
        self.requests += 1
        self.bytes_read += len(body)
        return body


def derive_loci(chrom_sizes: dict, chromosomes=CHROMOSOMES, per_chromosome: int = 3,
                window: int = WINDOW_BASES) -> list[dict]:
    """Evenly spaced windows derived from the file's own chromosome sizes.

    Deterministic and coordinate-free: the i-th of n windows on a chromosome of length L starts at
    L * (i + 1) / (n + 1), so nothing is hardcoded and the set is reproducible from the file alone.
    The interior spacing deliberately avoids both telomeres, where mappability collapses and a
    no-data window would be mistaken for a substrate limit.
    """
    if per_chromosome <= 0:
        raise ValueError("per_chromosome must be positive")
    if window <= 0:
        raise ValueError("window must be positive")
    loci = []
    for chrom in chromosomes:
        if chrom not in chrom_sizes:
            continue
        length = int(chrom_sizes[chrom]["size"])
        for i in range(per_chromosome):
            start = (length * (i + 1)) // (per_chromosome + 1)
            if start + window > length:
                continue
            loci.append(
                {"locus_id": "%s:%d-%d" % (chrom, start, start + window),
                 "chrom": chrom, "start": start, "end": start + window}
            )
    if not loci:
        raise ProbeError("no loci could be derived; none of %s is in this file" % (chromosomes,))
    return loci


def classify_floor(rows_per_locus: dict, floor: int) -> dict:
    """Both floor semantics over the same per-locus row counts.

    `global_refusal` mirrors the DEPLOYED `regulatory_association` rule (any locus below the floor
    refuses the whole measurement). `filter` mirrors what the bar's own honest-limit describes
    (thin loci are dropped, the rest are scored). They are reported side by side because on a
    heterogeneous substrate they return different verdicts from identical data.
    """
    if floor <= 0:
        raise ValueError("floor must be positive, got %d" % floor)
    clearing = sorted(k for k, v in rows_per_locus.items() if v >= floor)
    below = sorted(k for k, v in rows_per_locus.items() if v < floor)
    return {
        "floor": floor,
        "n_loci_probed": len(rows_per_locus),
        "n_loci_clearing_floor": len(clearing),
        "n_loci_below_floor": len(below),
        "loci_clearing_floor": clearing,
        "loci_below_floor": below,
        "global_refusal_semantics": {
            "rule": "any locus below the floor refuses the entire measurement",
            "implemented_by": "dna_decode.eval.regulatory_metric.regulatory_association",
            "verdict": "UNSCORABLE_GROUP_FLOOR" if below else "SCORED",
        },
        "filter_semantics": {
            "rule": "loci below the floor are dropped; the remainder is scored",
            "described_by": "the bar's honest_limits_fixed_in_advance: 'may reduce usable loci'",
            "verdict": "SCORED" if clearing else "UNSCORABLE_GROUP_FLOOR",
            "n_loci_scored": len(clearing),
        },
    }


def measure(tracks, loci_per_chromosome: int = 3, window: int = WINDOW_BASES,
            limit_tracks: int | None = None) -> dict:
    """Query every track at every derived locus and return the per-locus row counts."""
    import importlib

    probe_mod = importlib.import_module("encode_h3k27ac_signal_probe")
    track_url = probe_mod.track_url

    selected = list(tracks)[: limit_tracks] if limit_tracks else list(tracks)
    per_track: list[dict] = []
    # locus_id -> {track_accession: mean}
    values: dict[str, dict[str, float]] = {}
    loci: list[dict] = []

    for track in selected:
        acc = track["file_accession"]
        row = {
            "file_accession": acc,
            "biosample_accession": track["biosample_accession"],
            "donor_accession": track["donor_accession"],
            "tissue_term": track["tissue_term"],
        }
        try:
            reader = RangeReader(track_url(track))
            bw = RemoteBigWig(reader)
            if not loci:
                loci = derive_loci(bw.chroms, per_chromosome=loci_per_chromosome, window=window)
                for locus in loci:
                    values[locus["locus_id"]] = {}
            row["resolved_host"] = reader.resolved_host
            row["n_chroms"] = len(bw.chroms)
            row["total_summary_valid_count"] = (
                bw.total_summary["valid_count"] if bw.total_summary else None
            )
            per_locus = {}
            for locus in loci:
                stats = bw.query(locus["chrom"], locus["start"], locus["end"])
                per_locus[locus["locus_id"]] = {
                    "mean": stats["mean"],
                    "covered_bases": stats["covered_bases"],
                    "sd_within_window": stats["sd"],
                }
                if stats["mean"] is not None:
                    values[locus["locus_id"]][acc] = stats["mean"]
            row["status"] = "OK"
            row["per_locus"] = per_locus
            row["http_requests"] = reader.requests
            row["bytes_read"] = reader.bytes_read
        except (ProbeError, BigWigError) as exc:
            row["status"] = "FAILED"
            row["error"] = "%s: %s" % (type(exc).__name__, exc)
        per_track.append(row)

    rows_per_locus = {lid: len(v) for lid, v in values.items()}
    across_track = {}
    for lid, v in values.items():
        vals = list(v.values())
        across_track[lid] = {
            "n_values": len(vals),
            "mean_of_means": statistics.fmean(vals) if vals else None,
            "sd_across_tracks": statistics.stdev(vals) if len(vals) > 1 else (0.0 if vals else None),
            "min": min(vals) if vals else None,
            "max": max(vals) if vals else None,
        }
    return {
        "loci": loci,
        "tracks": per_track,
        "rows_per_locus": rows_per_locus,
        "across_track": across_track,
        "n_tracks_attempted": len(selected),
        "n_tracks_ok": sum(1 for r in per_track if r["status"] == "OK"),
    }


def build_report(bar: dict, measured: dict) -> dict:
    floor = int(bar["primary_measurement"]["minimum_rows_per_locus"])
    rows = measured["rows_per_locus"]
    floor_block = classify_floor(rows, floor)
    across = measured["across_track"]

    # A locus with rows but no across-track spread is gradable in COUNT and degenerate in
    # SUBSTANCE: the within-locus statistic needs variation among the rows, so this is tracked
    # separately rather than folded into the row count.
    degenerate = sorted(
        lid for lid, a in across.items()
        if a["n_values"] > 1 and (a["sd_across_tracks"] or 0.0) == 0.0
    )
    max_rows = max(rows.values()) if rows else 0
    return {
        "record": "encode-rows-per-locus-v1",
        "date": "2026-11-29",
        "question": (
            "On the real ENCODE multi-biosample substrate, how many usable rows does a locus "
            "carry, and does that reach the frozen minimum_rows_per_locus?"
        ),
        "substrate": "ENCODE H3K27ac signal-p-value bigWigs, 30 donor-distinct tissue tracks",
        "manifest_source": "scripts/kaggle/encode_h3k27ac_signal_probe.py::TRACK_ROWS",
        "bar_floor": floor,
        "n_tracks_attempted": measured["n_tracks_attempted"],
        "n_tracks_ok": measured["n_tracks_ok"],
        "margin_above_floor": measured["n_tracks_ok"] - floor,
        "max_rows_observed": max_rows,
        "rows_per_locus": rows,
        "across_track": across,
        "floor_semantics": floor_block,
        "degenerate_loci_zero_across_track_sd": degenerate,
        "floor_reachable": max_rows >= floor,
        "verdict": (
            "FLOOR_REACHABLE" if max_rows >= floor
            else "FLOOR_UNREACHABLE_ON_THIS_MANIFEST"
        ),
        "loci": measured["loci"],
        "tracks": measured["tracks"],
        "honest_limits": [
            "This measures ROW AVAILABILITY per locus, not that the arm would produce a signal "
            "verdict. A locus can carry 30 usable rows and still yield no conditioned "
            "association.",
            "The curated manifest holds exactly 30 tracks against a floor of 30, so the margin is "
            "ZERO by construction and a single unusable track fails a locus. The substrate ceiling "
            "is not 30 -- the metadata census found 4,087 distinct DNase-seq biosamples -- but "
            "expanding the manifest is curation work this probe does not do.",
            "Loci are evenly spaced interior windows derived from each file's own chromosome "
            "sizes, NOT regulatory elements. They are a coverage sample, so a per-locus mean here "
            "is not an activity measurement and the across-track spread is not an effect size.",
            "One assay (H3K27ac signal p-value) on three chromosomes. Nothing here generalises to "
            "DNase-seq or ATAC-seq, whose file shapes and coverage differ.",
            "Rows are biosamples, which makes this the across-tissue reading of 'within-locus "
            "variation'. The MPRA reading (rows are elements within a region) is a different "
            "design and is not tested here.",
        ],
    }


def self_check() -> int:
    """Offline validation of the pure logic; no network."""
    sizes = {"chr1": {"id": 0, "size": 248_956_422}, "chr7": {"id": 6, "size": 159_345_973}}
    loci = derive_loci(sizes, chromosomes=("chr1", "chr7"), per_chromosome=3, window=1000)
    assert len(loci) == 6, loci
    assert loci[0]["start"] == 248_956_422 // 4, loci[0]
    assert all(l["end"] - l["start"] == 1000 for l in loci)
    assert derive_loci(sizes, chromosomes=("chrZ", "chr1"), per_chromosome=1) [0]["chrom"] == "chr1"

    # global refusal vs filter disagree exactly when the substrate is heterogeneous
    het = classify_floor({"a": 30, "b": 2}, 30)
    assert het["global_refusal_semantics"]["verdict"] == "UNSCORABLE_GROUP_FLOOR"
    assert het["filter_semantics"]["verdict"] == "SCORED"
    assert het["filter_semantics"]["n_loci_scored"] == 1
    uniform = classify_floor({"a": 30, "b": 31}, 30)
    assert uniform["global_refusal_semantics"]["verdict"] == "SCORED"
    assert uniform["filter_semantics"]["verdict"] == "SCORED"
    none_clear = classify_floor({"a": 2, "b": 2}, 30)
    assert none_clear["filter_semantics"]["verdict"] == "UNSCORABLE_GROUP_FLOOR"
    try:
        classify_floor({"a": 1}, 0)
    except ValueError:
        pass
    else:
        raise AssertionError("a non-positive floor must be refused")
    print("self-check OK: locus derivation + both floor semantics")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bar", default=str(BAR_PATH))
    ap.add_argument("--out", help="write the report here; omitted means print only")
    ap.add_argument("--loci-per-chromosome", type=int, default=3)
    ap.add_argument("--window", type=int, default=WINDOW_BASES)
    ap.add_argument("--limit-tracks", type=int, default=None,
                    help="probe only the first N tracks (smoke runs)")
    ap.add_argument("--self-check", action="store_true", help="offline logic check, no network")
    args = ap.parse_args(argv)

    if args.self_check:
        return self_check()

    import importlib
    probe_mod = importlib.import_module("encode_h3k27ac_signal_probe")

    bar = json.loads(Path(args.bar).read_text(encoding="utf-8"))
    measured = measure(
        probe_mod.TRACKS,
        loci_per_chromosome=args.loci_per_chromosome,
        window=args.window,
        limit_tracks=args.limit_tracks,
    )
    report = build_report(bar, measured)

    print("bar floor (rows/locus) : %d" % report["bar_floor"])
    print("tracks ok / attempted  : %d / %d" % (report["n_tracks_ok"], report["n_tracks_attempted"]))
    print("margin above floor     : %+d" % report["margin_above_floor"])
    print("loci probed            : %d" % len(report["loci"]))
    print("max rows at any locus  : %d" % report["max_rows_observed"])
    print("loci clearing floor    : %d of %d"
          % (report["floor_semantics"]["n_loci_clearing_floor"],
             report["floor_semantics"]["n_loci_probed"]))
    print("global-refusal verdict : %s"
          % report["floor_semantics"]["global_refusal_semantics"]["verdict"])
    print("filter verdict         : %s"
          % report["floor_semantics"]["filter_semantics"]["verdict"])
    print("degenerate loci (sd=0) : %d" % len(report["degenerate_loci_zero_across_track_sd"]))
    print("VERDICT                : %s" % report["verdict"])
    failed = [t for t in report["tracks"] if t["status"] != "OK"]
    if failed:
        print("failed tracks          : %d" % len(failed))
        for t in failed[:5]:
            print("   %s %s" % (t["file_accession"], t.get("error", "")[:120]))
    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
