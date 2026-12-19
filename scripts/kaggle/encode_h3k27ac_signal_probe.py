"""Bounded remote bigWig read probe for 30 donor-distinct ENCODE H3K27ac tracks.

Run on Kaggle as a private CPU script kernel with Internet enabled. It reads a 64 KiB HTTP range
from each track, then queries coarse zoom-summary bins on chr1/chr2/chr7 via pyBigWig. It does not
download or save full tracks and is an access smoke test, not model validation.

Push only after authorization:
  uv run python scripts/kaggle_push_poll.py push \
    scripts/kaggle/encode_h3k27ac_signal_probe.py encode-h3k27ac-30donor-coverage-20261127
"""

from __future__ import annotations

import json
import math
import re
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from urllib.parse import urlsplit

ENCODE = "https://www.encodeproject.org"
RANGE_BYTES = 64 * 1024
CHROMOSOMES = ("chr1", "chr2", "chr7")
BINS_PER_CHROMOSOME = 8
OUT = Path("/kaggle/working/encode_h3k27ac_30donor_coverage.json")

# One public, released signal-p-value bigWig per tissue-classified donor.
# Greedy selection maximized newly covered organ-slim terms, then preferred
# fewer terms and the lexically first biosample accession for stable ties.
TRACK_ROWS = (
    (
        "ENCBS984LMH",
        "ENCDO271OUW",
        "coronary artery",
        ("arterial blood vessel", "blood vessel", "heart", "vasculature"),
        "ENCFF450ZHL",
        958883473,
    ),
    (
        "ENCBS990XOM",
        "ENCDO845WKR",
        "transverse colon",
        ("colon", "intestine", "large intestine"),
        "ENCFF421AWA",
        1663666403,
    ),
    (
        "ENCBS972VPQ",
        "ENCDO711IWZ",
        "thymus",
        ("endocrine gland", "immune organ", "thymus"),
        "ENCFF106CEF",
        688093952,
    ),
    (
        "ENCBS706YBS",
        "ENCDO150YZC",
        "chorionic villus",
        ("embryo", "extraembryonic component", "placenta"),
        "ENCFF794BTN",
        868587119,
    ),
    ("ENCBS952IFF", "ENCDO451RUA", "tibial nerve", ("limb", "nerve"), "ENCFF461WRX", 1479803845),
    (
        "ENCBS832JNE",
        "ENCDO724KBU",
        "stomach smooth muscle",
        ("musculature of body", "stomach"),
        "ENCFF674ECS",
        442608455,
    ),
    (
        "ENCBS826CAW",
        "ENCDO017WNO",
        "skin epidermis",
        ("epithelium", "skin of body"),
        "ENCFF116SYZ",
        671129542,
    ),
    (
        "ENCBS628VEX",
        "ENCDO058AAA",
        "adipose tissue",
        ("adipose tissue", "connective tissue"),
        "ENCFF746SPP",
        507872073,
    ),
    ("ENCBS341OKA", "ENCDO424HVB", "ovary", ("gonad", "ovary"), "ENCFF650ZIC", 434602627),
    (
        "ENCBS971GGI",
        "ENCDO575WHY",
        "right lobe of liver",
        ("endocrine gland", "exocrine gland", "liver"),
        "ENCFF914YXU",
        1084464339,
    ),
    (
        "ENCBS995IIS",
        "ENCDO070VNS",
        "dorsolateral prefrontal cortex",
        ("brain",),
        "ENCFF775NLA",
        740779080,
    ),
    ("ENCBS892NYC", "ENCDO575EGL", "left lung", ("lung",), "ENCFF416LBI", 1857898447),
    (
        "ENCBS842IQY",
        "ENCDO371NVV",
        "parathyroid adenoma",
        ("paraythroid gland",),
        "ENCFF403GQN",
        832119902,
    ),
    ("ENCBS769QYN", "ENCDO267ZBN", "endocrine pancreas", ("pancreas",), "ENCFF931BVK", 47473199),
    ("ENCBS754FVJ", "ENCDO793LXB", "uterus", ("uterus",), "ENCFF028RHD", 1746623178),
    ("ENCBS741NCL", "ENCDO176AAI", "spinal cord", ("spinal cord",), "ENCFF230XCC", 350034227),
    ("ENCBS570IQU", "ENCDO646IOH", "kidney", ("kidney",), "ENCFF839HMN", 653413456),
    (
        "ENCBS731WAW",
        "ENCDO874DHL",
        "duodenal mucosa",
        ("intestine", "small intestine"),
        "ENCFF619USE",
        576467861,
    ),
    ("ENCBS647ATB", "ENCDO478OMA", "spleen", ("immune organ", "spleen"), "ENCFF522NPC", 181780682),
    (
        "ENCBS056PYD",
        "ENCDO826VAK",
        "adrenal gland",
        ("adrenal gland", "endocrine gland"),
        "ENCFF798RPA",
        433538916,
    ),
    ("ENCBS987PRB", "ENCDO477WED", "heart left ventricle", ("heart",), "ENCFF178APV", 738723339),
    (
        "ENCBS967JLM",
        "ENCDO830KFO",
        "dorsolateral prefrontal cortex",
        ("brain",),
        "ENCFF309ARG",
        786025880,
    ),
    ("ENCBS966SZA", "ENCDO926KEV", "heart left ventricle", ("heart",), "ENCFF783QPA", 988378172),
    (
        "ENCBS965OCN",
        "ENCDO470GFA",
        "dorsolateral prefrontal cortex",
        ("brain",),
        "ENCFF053LPE",
        993758186,
    ),
    (
        "ENCBS959TDJ",
        "ENCDO592ZWW",
        "dorsolateral prefrontal cortex",
        ("brain",),
        "ENCFF242SBC",
        944175386,
    ),
    (
        "ENCBS940YCN",
        "ENCDO666UNK",
        "dorsolateral prefrontal cortex",
        ("brain",),
        "ENCFF219VUF",
        1253312273,
    ),
    ("ENCBS938UCH", "ENCDO980BZD", "caudate nucleus", ("brain",), "ENCFF153BNC", 572611999),
    ("ENCBS919GVI", "ENCDO804CLC", "heart left ventricle", ("heart",), "ENCFF407YHG", 922839322),
    ("ENCBS906ICM", "ENCDO907YUG", "heart left ventricle", ("heart",), "ENCFF998ZHI", 1282337725),
    ("ENCBS901JNB", "ENCDO871IWW", "temporal lobe", ("brain",), "ENCFF853GMX", 449611808),
)
TRACKS = tuple(
    {
        "biosample_accession": biosample,
        "donor_accession": donor,
        "tissue_term": tissue,
        "biosample_classification": "tissue",
        "organ_slims": organ_slims,
        "file_accession": file_accession,
        "file_size_bytes": file_size_bytes,
    }
    for biosample, donor, tissue, organ_slims, file_accession, file_size_bytes in TRACK_ROWS
)


class ProbeError(RuntimeError):
    """The probe cannot support a reliable access result."""


def build_bin_intervals(chromosome: str, length: int, n_bins: int) -> list[tuple[int, int]]:
    if not chromosome:
        raise ValueError("chromosome must be non-empty")
    if length <= 0 or n_bins <= 0 or n_bins > length:
        raise ValueError("length and n_bins must be positive, with n_bins <= length")
    intervals = [(length * i // n_bins, length * (i + 1) // n_bins) for i in range(n_bins)]
    if intervals[0][0] != 0 or intervals[-1][1] != length:
        raise ProbeError("bin intervals do not cover the chromosome")
    if any(left[1] != right[0] for left, right in zip(intervals[:-1], intervals[1:], strict=True)):
        raise ProbeError("bin intervals are not contiguous")
    return intervals


def parse_content_range(status: int, header: str | None, *, start: int, end: int) -> dict[str, int]:
    if status != 206:
        raise ProbeError(f"range request returned HTTP {status}, expected 206")
    match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", header or "")
    if not match:
        raise ProbeError(f"invalid or missing Content-Range: {header!r}")
    actual_start, actual_end, total = map(int, match.groups())
    if actual_start != start or actual_end != end or total <= end:
        raise ProbeError(
            f"unexpected Content-Range {header!r}; expected bytes {start}-{end}/<total>"
        )
    return {"start": actual_start, "end": actual_end, "file_size_bytes": total}


def summarize_values(values: list[float | None]) -> dict[str, int]:
    finite = [float(value) for value in values if value is not None and math.isfinite(float(value))]
    return {
        "n_bins": len(values),
        "n_finite_values": len(finite),
        "n_nonzero_means": sum(value != 0.0 for value in finite),
    }


def normalized_value(value: float | None) -> float | None:
    if value is None:
        return None
    numeric = float(value)
    return numeric if math.isfinite(numeric) else None


def validate_manifest(tracks: tuple[dict, ...] = TRACKS) -> None:
    if len(tracks) != 30:
        raise ProbeError(f"expected exactly 30 donor tracks, got {len(tracks)}")
    for key in ("biosample_accession", "donor_accession", "file_accession"):
        values = [track.get(key) for track in tracks]
        if any(not isinstance(value, str) or not value for value in values):
            raise ProbeError(f"track manifest has a missing {key}")
        if len(set(values)) != len(values):
            raise ProbeError(f"track manifest repeats {key}")
    if any(track.get("biosample_classification") != "tissue" for track in tracks):
        raise ProbeError("track manifest includes a non-tissue biosample")
    if any(not track.get("organ_slims") for track in tracks):
        raise ProbeError("track manifest has a sample with no organ-slim metadata")
    if any(
        isinstance(track.get("file_size_bytes"), bool)
        or not isinstance(track.get("file_size_bytes"), int)
        or track["file_size_bytes"] <= RANGE_BYTES
        for track in tracks
    ):
        raise ProbeError("each selected file must be larger than the requested range")


def track_url(track: dict) -> str:
    return f"{ENCODE}/files/{track['file_accession']}/@@download/{track['file_accession']}.bigWig"


def probe_http_range(url: str) -> dict[str, int | str]:
    request = urllib.request.Request(
        url,
        headers={
            "Range": f"bytes=0-{RANGE_BYTES - 1}",
            "Accept-Encoding": "identity",
            "User-Agent": "dna-decode-research-signal-probe",
        },
    )
    try:
        with urllib.request.urlopen(request, timeout=45) as response:
            resolved_url = response.geturl()
            range_info = parse_content_range(
                response.status,
                response.headers.get("Content-Range"),
                start=0,
                end=RANGE_BYTES - 1,
            )
            body = response.read(RANGE_BYTES + 1)
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        raise ProbeError(f"HTTP range request failed: {exc}") from exc
    if len(body) != RANGE_BYTES:
        raise ProbeError(f"range body had {len(body)} bytes, expected {RANGE_BYTES}")
    magic = body[:4].hex()
    if magic != "26fc8f88":
        raise ProbeError(f"unexpected bigWig magic bytes: {magic}")
    return {
        **range_info,
        "bytes_received": len(body),
        "bigwig_magic_hex": magic,
        "resolved_url": resolved_url,
        "resolved_host": urlsplit(resolved_url).hostname or "",
    }


def query_track(pybigwig, track: dict, *, url: str | None = None) -> dict:
    url = url or track_url(track)
    started = time.monotonic()
    handle = pybigwig.open(url)
    if handle is None:
        raise ProbeError(f"pyBigWig could not open {track['file_accession']}")
    try:
        chrom_sizes = handle.chroms()
        missing = [chrom for chrom in CHROMOSOMES if chrom not in chrom_sizes]
        if missing:
            raise ProbeError(
                f"{track['file_accession']} lacks expected GRCh38 chromosomes: {missing}"
            )
        chromosome_results = []
        for chromosome in CHROMOSOMES:
            length = int(chrom_sizes[chromosome])
            intervals = build_bin_intervals(chromosome, length, BINS_PER_CHROMOSOME)
            values = handle.stats(chromosome, 0, length, nBins=BINS_PER_CHROMOSOME, type="mean")
            if not isinstance(values, list) or len(values) != BINS_PER_CHROMOSOME:
                raise ProbeError(
                    f"{track['file_accession']} returned an invalid summary for {chromosome}"
                )
            values = [normalized_value(value) for value in values]
            bins = [
                {"start": start, "end": end, "mean": value}
                for (start, end), value in zip(intervals, values, strict=True)
            ]
            chromosome_results.append(
                {
                    "chromosome": chromosome,
                    "length": length,
                    "summary": summarize_values(values),
                    "bins": bins,
                }
            )
        return {
            "status": "ok",
            "elapsed_seconds": round(time.monotonic() - started, 3),
            "chromosomes": chromosome_results,
        }
    finally:
        handle.close()


def main() -> int:
    started = time.monotonic()
    validate_manifest()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            sys.executable,
            "-m",
            "pip",
            "install",
            "--no-cache-dir",
            "--no-deps",
            "--force-reinstall",
            "--no-binary=pyBigWig",
            "pyBigWig==0.3.24",
        ],
        check=True,
        timeout=240,
    )
    import pyBigWig

    if not getattr(pyBigWig, "remote", False):
        raise ProbeError("installed pyBigWig lacks remote libcurl support")

    results = []
    for track in TRACKS:
        row = {**track, "url": track_url(track)}
        try:
            range_result = probe_http_range(row["url"])
            resolved_url = str(range_result.pop("resolved_url"))
            row["range_final_host"] = str(range_result.pop("resolved_host"))
            row["http_range"] = range_result
            if row["http_range"]["file_size_bytes"] != track["file_size_bytes"]:
                raise ProbeError(
                    f"metadata size {track['file_size_bytes']} != HTTP size "
                    f"{row['http_range']['file_size_bytes']}"
                )
            row["pybigwig"] = query_track(pyBigWig, track, url=resolved_url)
        except (ProbeError, urllib.error.URLError, TimeoutError, OSError, RuntimeError) as exc:
            row["status"] = "failed"
            row["error"] = f"{type(exc).__name__}: {exc}"
        else:
            row["status"] = "ok"
        results.append(row)
        print(
            f"{row['file_accession']}: {row['status']}"
            + (f" — {row['error']}" if row.get("error") else ""),
            flush=True,
        )

    failed = sum(row["status"] != "ok" for row in results)
    record = {
        "record": "encode-h3k27ac-30donor-coverage-probe-v1",
        "scope": "30 donor-distinct tissue tracks; coarse common-bin access test; not model validation",
        "metadata_source": "wiki/encode_regulatory_cohort_probe_2026-11-27.json",
        "metadata_retrieved_at_utc": "2026-11-27T01:01:06Z",
        "assay": "Histone ChIP-seq",
        "target": "H3K27ac",
        "output_type": "signal p-value",
        "assembly": "GRCh38",
        "sample_selection": {
            "rule": "one released tissue-classified track per donor; greedily maximize new organ-slim coverage",
            "n_tracks": len(TRACKS),
            "n_distinct_donors": len({track["donor_accession"] for track in TRACKS}),
            "n_distinct_biosamples": len({track["biosample_accession"] for track in TRACKS}),
            "n_distinct_tissue_terms": len({track["tissue_term"] for track in TRACKS}),
            "n_distinct_organ_slims": len(
                {slim for track in TRACKS for slim in track["organ_slims"]}
            ),
        },
        "pybigwig_version": getattr(pyBigWig, "__version__", "unknown"),
        "pybigwig_remote_support": bool(pyBigWig.remote),
        "summary_method": "pyBigWig.stats mean using its default zoom-summary behavior",
        "requested_range_bytes_per_track": RANGE_BYTES,
        "pybigwig_transfer_bytes_observed": None,
        "full_track_download_requested": False,
        "wall_seconds": round(time.monotonic() - started, 3),
        "overall_status": "ok" if not failed else "partial_failure",
        "tracks": results,
        "honest_limits": [
            "Thirty purposively selected donor-distinct tissues do not establish "
            "cohort-wide availability or biological independence.",
            "The coarse zoom summaries test remote value access only; they are not locus-level "
            "measurements, a regulatory predictor, or evidence of endogenous function.",
            "The script counts its explicit 64 KiB range responses; pyBigWig's additional "
            "remote transfer volume is not instrumented.",
            "The temporary signed redirect URL is used only in memory and is not written "
            "to the result artifact.",
            "A missing summary value means no value was returned for that bin; it is not "
            "interpreted as a failed track or a biological zero.",
        ],
    }
    OUT.write_text(json.dumps(record, indent=2, allow_nan=False), encoding="utf-8")
    print(f"wrote {OUT}; status={record['overall_status']}", flush=True)
    return 0 if not failed else 1


if __name__ == "__main__":
    raise SystemExit(main())
