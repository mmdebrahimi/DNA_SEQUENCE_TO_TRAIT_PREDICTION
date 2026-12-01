#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Acquire the two substrates the regulatory arm's own memos named as needing DATA.

    uv run python scripts/fetch_regulatory_grouping_substrates.py --self-check
    uv run python scripts/fetch_regulatory_grouping_substrates.py --select domains
    uv run python scripts/fetch_regulatory_grouping_substrates.py --select satmut
    uv run python scripts/fetch_regulatory_grouping_substrates.py --select all

TWO ACQUISITIONS, both named in `wiki/regulatory_locus_confound_curve_2026-12-01.md` and
`wiki/encode_tiled_confound_2026-12-01.md` as the open avenues that "need data":

(1) DOMAINS -- ENCODE `contact domains` (Arrowhead) for K562 GRCh38. The curve measured the locus
    confound at eight FIXED-WIDTH scales and found it flat at 1.3-2.9%; both memos record that "a
    real domain definition (TADs, insulator boundaries) could carry structure that an arbitrary bin
    boundary splits". These are that definition, for the SAME cell type as the lentiMPRA substrate.
    ALL NINE released files are fetched, not a chosen one: `preferred_default` is True on three of
    them and two of those sit in one experiment, so it is not a selection rule, and reporting every
    file removes the choice from the result.

(2) SATMUT -- GEO GSE126550 (Kircher 2019), saturation mutagenesis of disease-associated regulatory
    elements. Each element is its own GEO sample with its own `.variants.txt.gz`, so this is the
    within-element variant series BY CONSTRUCTION: locus = one element, rows = that element's own
    single-base variants. That is the geometry the project has validated elsewhere and the one the
    lentiMPRA joint library does NOT have (checked: Table S7 is one row per element).

THE 12.5 GB TRAP, named so nobody re-finds it the hard way. `GSE126550_RAW.tar` is
12,457,369,600 bytes and is the ONLY thing the series-level `suppl/` directory lists, so the obvious
route downloads 12.5 GB to reach 66 MB of tables. The per-SAMPLE `suppl/` directories expose each
file individually (verified by listing two of them), which is the route this script takes.

VERIFICATION IS THE POINT, not a nicety -- this repo has paid for the lesson twice. The cached GPS
assembly cohort was 100% unusable (HTTP 403 pages and truncated gzips under genome filenames), and a
hand-rolled Zenodo curl wrote an "application-unavailable" page under a genuine `.xlsx` name. Fed to
a parser either gives an error indistinguishable from "this table has no usable rows".

A HEAD request or an opening-bytes sniff is the WRONG guard and that is measured, not feared: a
truncated gzip decompresses its opening blocks perfectly and only raises at the END, so reading the
first 2 KB passes exactly the files that later fail. So every file here is checked three ways --
whole-file digest, exact byte size, and a FULL gunzip to EOF -- and anything that fails is DELETED
rather than left on disk to be found later and trusted.

The two sources publish different integrity material, and this script does not pretend otherwise:
ENCODE publishes an md5 per file (checked against the portal's own metadata), GEO publishes a SIZE
per file and no hash (so size is the check and a sha256 is RECORDED for future drift detection, not
verified against anything). `verified_against` says which, per file, so a reader is never left to
assume a hash was authoritative when it was ours.

Lands under `data/<name>/`, which `.gitignore` covers (`/data/*`), so the manifest is ALSO written
to a tracked `wiki/` path -- a digest that lives only on an ignored path is not provenance.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

SCHEMA = "regulatory-grouping-substrate-manifest-v1"

ENCODE_API = "https://www.encodeproject.org"
ENCODE_QUERY = (
    "/search/?type=File&assay_term_name=HiC&biosample_ontology.term_name=K562"
    "&assembly=GRCh38&output_type=contact+domains&format=json&limit=all"
    "&field=accession&field=md5sum&field=file_size&field=href&field=dataset"
    "&field=assay_title&field=biological_replicates&field=preferred_default&field=status"
)

GEO_SERIES = "GSE126550"
GEO_FILELIST = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/%s/suppl/filelist.txt" % GEO_SERIES
)
#: Per-SAMPLE suppl dir. The series-level dir lists only the 12.5 GB RAW.tar (see module docstring).
GEO_SAMPLE_URL = "https://ftp.ncbi.nlm.nih.gov/geo/samples/%s/%s/suppl/%s"

DOMAINS_DIR = Path("data/encode_k562_domains")
SATMUT_DIR = Path("data/satmut_gse126550")
WIKI_DIR = Path("wiki")

RETRIES = 5
BACKOFF_BASE = 3
TIMEOUT = 180


class FetchError(RuntimeError):
    """A fetch or a verification failed. Never recoverable by retry at the caller."""


# --------------------------------------------------------------------------------------- pure core

def digest_file(path: Path, algo: str) -> str:
    """Hash over the WHOLE file. The only sufficient integrity check (see module docstring)."""
    h = hashlib.new(algo)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def gunzip_to_eof(path: Path) -> tuple[int, int]:
    """Decompress the ENTIRE member and return (uncompressed_bytes, n_lines).

    This is the check a HEAD request and an opening-bytes sniff both miss: a truncated gzip
    decompresses its opening blocks perfectly and raises only at the end.
    """
    total = 0
    lines = 0
    with gzip.open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            total += len(chunk)
            lines += chunk.count(b"\n")
    return total, lines


def parse_geo_filelist(text: str) -> dict[str, int]:
    """`filelist.txt` -> {filename: size}. Rows typed `Archive` are the tar, and are EXCLUDED.

    Keeping an Archive row would put the 12.5 GB tar in the fetch set, which is the one outcome the
    per-sample route exists to avoid.
    """
    sizes: dict[str, int] = {}
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 4 or parts[0].strip() != "File":
            continue
        try:
            sizes[parts[1].strip()] = int(parts[3].strip())
        except ValueError:
            continue
    return sizes


def gsm_of(filename: str) -> str:
    """`GSM3604138_HBB.variants.txt.gz` -> `GSM3604138`."""
    head = filename.split("_", 1)[0]
    if not head.startswith("GSM") or not head[3:].isdigit():
        raise FetchError("not a GSM-prefixed supplementary filename: %r" % filename)
    return head


def gsm_bucket(gsm: str) -> str:
    """GEO buckets samples by thousand: `GSM3604138` -> `GSM3604nnn`."""
    return gsm[:-3] + "nnn"


def element_of(filename: str) -> str:
    """`GSM3604138_HBB.variants.txt.gz` -> `HBB`. The element name IS the locus id."""
    rest = filename.split("_", 1)[1]
    for suffix in (".variants.txt.gz", ".fa.gz"):
        if rest.endswith(suffix):
            return rest[: -len(suffix)]
    return rest


# ------------------------------------------------------------------------------------------ network

def _curl(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(
        ["curl", "-sS", "-L", "--fail", "--max-time", str(TIMEOUT), "-o", str(dest), url],
        capture_output=True, text=True,
    )
    if proc.returncode != 0:
        raise FetchError("curl failed (%d) on %s: %s" % (proc.returncode, url, proc.stderr.strip()))


def _curl_text(url: str) -> str:
    proc = subprocess.run(
        ["curl", "-sS", "-L", "--fail", "--max-time", str(TIMEOUT), url],
        capture_output=True, text=True,
    )
    if proc.returncode != 0:
        raise FetchError("curl failed (%d) on %s: %s" % (proc.returncode, url, proc.stderr.strip()))
    return proc.stdout


def fetch_verified(url: str, dest: Path, *, expect_size: int | None,
                   expect_md5: str | None, gzipped: bool) -> dict:
    """Fetch with retry, then verify three ways. DELETE anything that fails.

    A failed file is removed rather than left on disk, because a corrupt table under a genuine
    filename is worse than an absent one: it reads downstream as a biological result.
    """
    last = None
    for attempt in range(1, RETRIES + 1):
        try:
            _curl(url, dest)
            size = dest.stat().st_size
            if expect_size is not None and size != expect_size:
                raise FetchError("size %d != published %d" % (size, expect_size))
            md5 = digest_file(dest, "md5")
            if expect_md5 is not None and md5 != expect_md5:
                raise FetchError("md5 %s != published %s" % (md5, expect_md5))
            record = {
                "url": url,
                "path": dest.as_posix(),
                "size_bytes": size,
                "md5": md5,
                "sha256": digest_file(dest, "sha256"),
            }
            if gzipped:
                raw, lines = gunzip_to_eof(dest)
                record["uncompressed_bytes"] = raw
                record["n_lines"] = lines
                record["gunzip_to_eof"] = True
            record["verified_against"] = (
                "publisher md5 (ENCODE portal metadata)" if expect_md5 is not None
                else "publisher byte size (GEO filelist.txt); sha256 RECORDED, not verified"
            )
            record["verified"] = True
            return record
        except FetchError as exc:
            last = exc
        except (OSError, EOFError, gzip.BadGzipFile) as exc:
            last = FetchError("decompression failed to EOF: %s" % exc)
        if dest.exists():
            dest.unlink()
        if attempt < RETRIES:
            time.sleep(BACKOFF_BASE * attempt)
    raise FetchError("%s: gave up after %d attempts (%s)" % (url, RETRIES, last))


# -------------------------------------------------------------------------------------- acquisitions

def acquire_domains() -> dict:
    meta = json.loads(_curl_text(ENCODE_API + ENCODE_QUERY))
    graph = sorted(meta.get("@graph", []), key=lambda g: g["accession"])
    if not graph:
        raise FetchError("ENCODE returned no contact-domain files; the query or facet changed")
    files = []
    for entry in graph:
        if entry.get("status") != "released":
            continue
        acc = entry["accession"]
        dest = DOMAINS_DIR / ("%s.bedpe.gz" % acc)
        rec = fetch_verified(ENCODE_API + entry["href"], dest,
                             expect_size=entry.get("file_size"),
                             expect_md5=entry.get("md5sum"), gzipped=True)
        rec.update({
            "accession": acc,
            "dataset": entry.get("dataset"),
            "assay_title": entry.get("assay_title"),
            "biological_replicates": entry.get("biological_replicates"),
            "preferred_default": bool(entry.get("preferred_default")),
        })
        files.append(rec)
        print("  %s  %7d B  %5d domains  pref=%s"
              % (acc, rec["size_bytes"], rec["n_lines"], rec["preferred_default"]), flush=True)
    return {
        "source": "ENCODE portal",
        "query": ENCODE_QUERY,
        "output_type": "contact domains",
        "caller": "Arrowhead (ENCODE intact/in-situ Hi-C pipeline)",
        "assembly": "GRCh38",
        "biosample": "K562",
        "why_all_files": (
            "preferred_default is True on three of the nine and two of those sit in ONE experiment, "
            "so it is not a selection rule. Every released file is fetched and reported, which "
            "removes the choice from any result computed on them."
        ),
        "n_files": len(files),
        "files": files,
    }


def acquire_satmut(include_fasta: bool = True) -> dict:
    sizes = parse_geo_filelist(_curl_text(GEO_FILELIST))
    if not sizes:
        raise FetchError("GEO filelist.txt parsed to zero File rows")
    wanted = sorted(
        name for name in sizes
        if name.endswith(".variants.txt.gz") or (include_fasta and name.endswith(".fa.gz"))
    )
    files = []
    for name in wanted:
        gsm = gsm_of(name)
        url = GEO_SAMPLE_URL % (gsm_bucket(gsm), gsm, name)
        dest = SATMUT_DIR / name
        rec = fetch_verified(url, dest, expect_size=sizes[name], expect_md5=None, gzipped=True)
        rec.update({"gsm": gsm, "element": element_of(name),
                    "kind": "variants" if name.endswith(".variants.txt.gz") else "reference_fasta"})
        files.append(rec)
        print("  %-42s %9d B  %7d lines  (%s)"
              % (name, rec["size_bytes"], rec["n_lines"], rec["element"]), flush=True)
    return {
        "source": "NCBI GEO",
        "series": GEO_SERIES,
        "citation": "Kircher et al. 2019, saturation mutagenesis of regulatory elements",
        "filelist": GEO_FILELIST,
        "route": "per-SAMPLE suppl/ directories",
        "trap_avoided": (
            "The series-level suppl/ directory lists ONLY GSE126550_RAW.tar at 12,457,369,600 "
            "bytes, so the obvious route downloads 12.5 GB to reach 66 MB of tables."
        ),
        "geometry": (
            "locus = one element (one GEO sample, one library); rows = that element's own "
            "single-base variants. The within-element variant series, by construction."
        ),
        "integrity_note": (
            "GEO publishes a SIZE per file and no hash, so size is the check; the sha256 is "
            "recorded for future drift detection and is not verified against a publisher value."
        ),
        "n_files": len(files),
        "n_elements": len({f["element"] for f in files if f["kind"] == "variants"}),
        "files": files,
    }


# ------------------------------------------------------------------------------------------ self-check

def self_check() -> int:
    """Offline. Pins the parsers that decide WHICH bytes get fetched."""
    fails = []

    sizes = parse_geo_filelist(
        "#Archive/File\tName\tTime\tSize\tType\n"
        "Archive\tGSE126550_RAW.tar\t02/15/2019\t12457369600\tTAR\n"
        "File\tGSM3604138_HBB.variants.txt.gz\t02/13/2019\t11337357\tTXT\n"
        "File\tGSM3604148_PKLR.fa.gz\t02/14/2019\t241\tFA\n"
    )
    if "GSE126550_RAW.tar" in sizes:
        fails.append("the 12.5 GB Archive row leaked into the fetch set")
    if sizes.get("GSM3604138_HBB.variants.txt.gz") != 11337357:
        fails.append("File row size not parsed")
    if len(sizes) != 2:
        fails.append("expected exactly 2 File rows, got %d" % len(sizes))

    if gsm_of("GSM3604138_HBB.variants.txt.gz") != "GSM3604138":
        fails.append("gsm_of")
    if gsm_bucket("GSM3604138") != "GSM3604nnn":
        fails.append("gsm_bucket")
    if element_of("GSM3604138_HBB.variants.txt.gz") != "HBB":
        fails.append("element_of variants")
    if element_of("GSM3604151_SORT1-flip.fa.gz") != "SORT1-flip":
        fails.append("element_of hyphenated fasta")
    if element_of("GSM3604143_LDLR.2.variants.txt.gz") != "LDLR.2":
        fails.append("element_of dotted replicate")
    try:
        gsm_of("random_file.txt.gz")
        fails.append("gsm_of accepted a non-GSM filename")
    except FetchError:
        pass

    for msg in fails:
        print("FAIL: %s" % msg)
    print("self-check: %s (%d checks failed)" % ("PASS" if not fails else "FAIL", len(fails)))
    return 1 if fails else 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--select", choices=("domains", "satmut", "all"), default="all")
    parser.add_argument("--no-fasta", action="store_true",
                        help="skip the per-element reference FASTA files")
    parser.add_argument("--self-check", action="store_true")
    args = parser.parse_args(argv)

    if args.self_check:
        return self_check()

    manifest = {"schema": SCHEMA, "date": "2026-12-01",
                "why": ("The two substrates the regulatory arm's own 2026-12-01 memos named as "
                        "needing DATA: a domain-aware grouping, and a within-element variant "
                        "series."),
                "acquisitions": {}}

    if args.select in ("domains", "all"):
        print("ENCODE K562 contact domains (GRCh38):", flush=True)
        manifest["acquisitions"]["domains"] = acquire_domains()
    if args.select in ("satmut", "all"):
        print("\nGEO %s saturation-mutagenesis variant series:" % GEO_SERIES, flush=True)
        manifest["acquisitions"]["satmut"] = acquire_satmut(include_fasta=not args.no_fasta)

    WIKI_DIR.mkdir(parents=True, exist_ok=True)
    out = WIKI_DIR / "regulatory_grouping_substrates_2026-12-01.json"
    out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("\nwrote %s  (tracked -- data/ is gitignored, so the digests live here)" % out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
