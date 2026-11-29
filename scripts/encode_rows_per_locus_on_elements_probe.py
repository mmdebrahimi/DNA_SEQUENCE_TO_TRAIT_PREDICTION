"""Rows per locus on REAL regulatory elements, not on evenly spaced coverage windows.

WHY THIS EXISTS, and it is not a tidier version of the 2026-11-29 probe.
`wiki/encode_rows_per_locus_2026-11-29.json` returned FLOOR_REACHABLE from NINE loci that its own
honest limits call "a coverage sample, NOT regulatory elements", with `margin_above_floor` exactly
+0. The deployed floor rule is GLOBAL REFUSAL -- `regulatory_association` refuses the whole
measurement if ANY locus falls below `minimum_rows_per_locus` -- so on a heterogeneous substrate a
single thin locus flips the verdict. Nine arbitrary windows cannot tell you whether that happens on
the loci the arm would actually score, and the parked authority call about `panel_order` sits
downstream of the answer: amending the panel would only move "indeterminate forever" from the first
check to the second if the floor check refuses anyway.

WHERE THE LOCI COME FROM. The bar's own substrate. `data/mpra_human/Table S3 - large-scale lib
design.xlsx` is the lentiMPRA large-scale library design, and its per-cell sheets carry hg38
coordinates for the 200 nt candidate elements the arm was first pointed at. Those are real
regulatory elements with real coordinates, already on disk, and their coordinate schema was pinned
by measurement in `wiki/oracle_locus_w0_probe_2026-11-23.json` rather than assumed.

THE ASSEMBLY RAIL, inherited from that probe and extended.
  * Coordinates are read from NAMED ASSEMBLY COLUMNS only (`chr.hg38` / `start.hg38` /
    `stop.hg38`). No coordinate is derived from, or cross-checked against, an element name. A peer
    session derived windows from element IDs, confirmed the rule on the one row where it happened
    to hold, and was wrong by a constant ~64,620 bp on 399 of 400.
  * K562 is the sheet used because the W0 probe MEASURED it as hg38-native with chr-prefixed names.
    HepG2 is hg19-native and WTC11 uses bare chromosome names; both would need a conversion this
    probe deliberately does not perform.
  * Every element interval must lie inside the TRACK'S OWN declared chromosome length, read from
    that file's B+ tree. hg19 chr1 is longer than hg38 chr1, so an hg19 coordinate in the tail is
    caught here. This is a necessary condition and NOT a sufficient one: it is blind to a wrong
    assembly in the body of a chromosome, which is why the matched control below exists.
  * Declared chromosome lengths must be IDENTICAL across all probed tracks. A manifest that mixed
    assemblies would otherwise average two coordinate systems into one number.

THE MATCHED RANDOM CONTROL is the only real power this probe has against a body-of-chromosome
coordinate error, and it is reported as a DIAGNOSTIC, never as a gate. For every element a random
window of the SAME WIDTH on the SAME CHROMOSOME is drawn from the track's own chromosome length
(seeded, so it reproduces, and coordinate-free, so no genomic constant is restated here). Real K562
candidate enhancers should carry more H3K27ac than matched random genome across a tissue panel. If
they do not, that is consistent with a coordinate error AND with K562 elements simply being
inactive in these 30 tissues -- so a null contrast is NOT evidence of a defect, and is not allowed
to set the verdict.

WHAT A ROW IS. One track's usable signal at one locus. `interval_stats` returns `mean: None` when
nothing overlaps, never 0.0, so "this track has no data here" and "the signal here is zero" stay
different facts -- which is the whole failure mode the regulatory arm exists to avoid.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "kaggle"))

from dna_decode.eval.bigwig_reader import BigWigError, RemoteBigWig  # noqa: E402

SCHEMA = "encode-rows-per-locus-on-elements-v1"

#: The sheet the W0 probe measured as hg38-native with chr-prefixed names.
SHEET = "K562 large-scale"
#: 1-based, as that probe reported it. Re-verified here against the column names, not trusted.
HEADER_ROW = 2
#: Read BY NAME. A rename upstream must refuse, never silently shift a column index.
COL_CHROM = "chr.hg38"
COL_START = "start.hg38"
COL_STOP = "stop.hg38"

#: The chromosomes the curated ENCODE manifest's own access test already covers.
CHROMOSOMES = ("chr1", "chr2", "chr7")

BAR_PATH = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"
XLSX_PATH = ROOT / "data" / "mpra_human" / "Table S3 - large-scale lib design.xlsx"
LOCI_PATH = ROOT / "wiki" / "k562_element_loci_2026-11-29.json"

#: Frozen here, before any count is read, so the mapping from data to verdict is not chosen later.
VERDICTS = (
    "FLOOR_REACHABLE_ON_ELEMENTS",      # no probed element falls below the floor
    "FLOOR_PARTIAL_ON_ELEMENTS",        # some clear it, some do not -- the two semantics split
    "FLOOR_UNREACHABLE_ON_ELEMENTS",    # no probed element clears the floor
    "REFUSED_TRACK_ATTRITION",          # too few tracks opened to interpret a row count
    "REFUSED_ASSEMBLY_INCONSISTENT",    # tracks disagree on declared chromosome lengths
    "REFUSED_ELEMENT_OUT_OF_BOUNDS",    # an element exceeds its chromosome's declared length
)

#: Below this many usable tracks a per-locus row count says more about attrition than substrate.
MIN_TRACKS_OK = 25


class ProbeError(RuntimeError):
    pass


def sha256_of(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


# --- stage A: element coordinates out of the workbook -------------------------------------------


def _locate_columns(header) -> dict:
    """Column indices BY NAME. Refuses rather than falling back to a position."""
    names = [("" if c is None else str(c).strip()) for c in header]
    out = {}
    for key, wanted in (("chrom", COL_CHROM), ("start", COL_START), ("stop", COL_STOP)):
        if wanted not in names:
            raise ProbeError(
                "column %r not in the header row; found %r"
                % (wanted, [n for n in names if n][:12])
            )
        out[key] = names.index(wanted)
    return out


def stratified_sample(by_chrom: dict, per_chromosome: int, seed: int) -> list:
    """A seeded, chromosome-stratified sample over a DEDUPLICATED, sorted candidate pool.

    Sorting before sampling is what makes this reproducible: row order out of a workbook is not a
    contract, and a sample drawn from an unordered pool is not the same sample twice.
    """
    if per_chromosome <= 0:
        raise ValueError("per_chromosome must be positive, got %d" % per_chromosome)
    picked = []
    for chrom in sorted(by_chrom):
        pool = sorted(by_chrom[chrom], key=lambda e: (e["start"], e["end"]))
        rng = random.Random("%d:%s" % (seed, chrom))
        take = pool if len(pool) <= per_chromosome else rng.sample(pool, per_chromosome)
        picked.extend(sorted(take, key=lambda e: (e["start"], e["end"])))
    return picked


def extract_element_loci(xlsx_path: Path, per_chromosome: int, seed: int,
                         chromosomes=CHROMOSOMES) -> dict:
    import openpyxl

    if not xlsx_path.exists():
        raise ProbeError("element workbook absent at %s" % xlsx_path)
    workbook = openpyxl.load_workbook(str(xlsx_path), read_only=True, data_only=True)
    try:
        if SHEET not in workbook.sheetnames:
            raise ProbeError("sheet %r not in %r" % (SHEET, workbook.sheetnames))
        sheet = workbook[SHEET]
        header = None
        provenance = ""
        by_chrom = {c: [] for c in chromosomes}
        seen = set()
        n_rows = 0
        n_off_chrom = 0
        n_duplicate_interval = 0
        n_unparseable = 0
        widths = []
        for i, row in enumerate(sheet.iter_rows(values_only=True), start=1):
            if i < HEADER_ROW:
                if provenance == "" and row and row[0] is not None:
                    provenance = str(row[0]).strip()
                continue
            if i == HEADER_ROW:
                header = _locate_columns(row)
                continue
            n_rows += 1
            try:
                chrom = str(row[header["chrom"]]).strip()
                start = int(str(row[header["start"]]).strip())
                end = int(str(row[header["stop"]]).strip())
            except (TypeError, ValueError, IndexError):
                n_unparseable += 1
                continue
            if end <= start:
                n_unparseable += 1
                continue
            if chrom not in by_chrom:
                n_off_chrom += 1
                continue
            widths.append(end - start)
            key = (chrom, start, end)
            if key in seen:
                # The library carries a forward and a reversed construct per element, and the two
                # share one interval. Counting both would sample ONE genomic locus twice and
                # inflate every per-locus figure that follows.
                n_duplicate_interval += 1
                continue
            seen.add(key)
            by_chrom[chrom].append(
                {"locus_id": "%s:%d-%d" % (chrom, start, end),
                 "chrom": chrom, "start": start, "end": end}
            )
    finally:
        workbook.close()

    if header is None:
        raise ProbeError("header row %d never reached" % HEADER_ROW)
    if not widths:
        raise ProbeError("no parseable element interval on %r" % (tuple(chromosomes),))

    loci = stratified_sample(by_chrom, per_chromosome, seed)
    if not loci:
        raise ProbeError("stratified sample is empty")
    return {
        "schema": "k562-element-loci-v1",
        "source": {
            "path": str(xlsx_path.relative_to(ROOT)).replace("\\", "/"),
            "sha256": sha256_of(xlsx_path),
            "sheet": SHEET,
            "header_row_1based": HEADER_ROW,
            "columns_read_by_name": [COL_CHROM, COL_START, COL_STOP],
            "sheet_note_row_1": provenance,
            "coordinate_schema_pinned_by": "wiki/oracle_locus_w0_probe_2026-11-23.json",
        },
        "sampling": {
            "chromosomes": list(chromosomes),
            "per_chromosome": per_chromosome,
            "seed": seed,
            "rule": "dedupe by (chrom,start,end), sort, then seeded sample per chromosome",
        },
        "accounting": {
            "n_data_rows": n_rows,
            "n_off_probed_chromosomes": n_off_chrom,
            "n_duplicate_intervals_dropped": n_duplicate_interval,
            "n_unparseable_rows": n_unparseable,
            "n_distinct_intervals_available": {c: len(v) for c, v in by_chrom.items()},
            "width_bp": {
                "modal": statistics.mode(widths),
                "min": min(widths),
                "max": max(widths),
                "mean": round(statistics.fmean(widths), 3),
            },
        },
        "loci": loci,
    }


# --- the matched random control ------------------------------------------------------------------


def matched_random_loci(chrom_sizes: dict, loci: list, seed: int) -> list:
    """One random window per element: same chromosome, same width, drawn from the FILE'S OWN length.

    Coordinate-free by construction, exactly as `derive_loci` is -- no genomic constant is restated,
    so a control window cannot be wrong in a way the track itself is not already wrong in.
    """
    out = []
    for locus in loci:
        chrom = locus["chrom"]
        if chrom not in chrom_sizes:
            raise ProbeError("control for %s: chromosome absent from the file" % locus["locus_id"])
        length = int(chrom_sizes[chrom])
        width = locus["end"] - locus["start"]
        if width >= length:
            raise ProbeError("control for %s: width %d >= chromosome length %d"
                             % (locus["locus_id"], width, length))
        rng = random.Random("%d:%s" % (seed, locus["locus_id"]))
        start = rng.randrange(0, length - width)
        out.append(
            {"locus_id": "ctrl:%s:%d-%d" % (chrom, start, start + width),
             "chrom": chrom, "start": start, "end": start + width,
             "matched_to": locus["locus_id"]}
        )
    return out


# --- stage B: the measurement --------------------------------------------------------------------


def measure(tracks, loci: list, control_seed: int, limit_tracks=None) -> dict:
    # `RangeReader` is the HTTP seam built for the window probe; `track_url` belongs to the curated
    # manifest module. Both are imported rather than re-implemented so one URL rule and one
    # prefetch/cache policy serve both probes -- a second copy of either would drift.
    base = __import__("encode_rows_per_locus_probe")
    manifest = __import__("encode_h3k27ac_signal_probe")
    track_url = manifest.track_url
    rows = []
    element_values = {locus["locus_id"]: {} for locus in loci}
    control_values = {}
    controls = []
    chrom_len_by_track = {}
    total_requests = 0
    total_bytes = 0
    started = time.monotonic()

    probed = tracks if limit_tracks is None else tracks[:limit_tracks]
    for track in probed:
        row = {"file_accession": track["file_accession"],
               "biosample_accession": track["biosample_accession"],
               "donor_accession": track["donor_accession"],
               "tissue_term": track["tissue_term"],
               "status": "OK"}
        try:
            reader = base.RangeReader(track_url(track))
            bigwig = RemoteBigWig(reader)
            sizes = {c: int(v["size"]) for c, v in bigwig.chroms.items() if c in CHROMOSOMES}

            for locus in loci:
                length = sizes.get(locus["chrom"])
                if length is None:
                    raise ProbeError("%s absent from %s"
                                     % (locus["chrom"], track["file_accession"]))
                if locus["end"] > length:
                    raise ProbeError(
                        "element %s exceeds the file's own %s length %d -- assembly mismatch"
                        % (locus["locus_id"], locus["chrom"], length))

            if not controls:
                controls = matched_random_loci(sizes, loci, control_seed)
                for control in controls:
                    control_values[control["locus_id"]] = {}

            for locus in loci + controls:
                stats = bigwig.query(locus["chrom"], locus["start"], locus["end"])
                if stats["mean"] is None:
                    continue
                bucket = (element_values if locus["locus_id"] in element_values
                          else control_values)
                bucket[locus["locus_id"]][track["file_accession"]] = float(stats["mean"])

            chrom_len_by_track[track["file_accession"]] = sizes
            row["requests"] = reader.requests
            row["bytes_read"] = reader.bytes_read
            row["chrom_lengths"] = sizes
            total_requests += reader.requests
            total_bytes += reader.bytes_read
        except (ProbeError, BigWigError, OSError, ValueError) as exc:
            row["status"] = "FAILED"
            row["error"] = "%s: %s" % (type(exc).__name__, exc)
        rows.append(row)

    return {
        "tracks": rows,
        "controls": controls,
        "element_values": element_values,
        "control_values": control_values,
        "chrom_len_by_track": chrom_len_by_track,
        "n_requests": total_requests,
        "bytes_read": total_bytes,
        "elapsed_s": round(time.monotonic() - started, 1),
    }


def assembly_consistency(chrom_len_by_track: dict) -> dict:
    """Every probed track must declare the SAME chromosome lengths, or two assemblies got averaged."""
    distinct = {}
    for sizes in chrom_len_by_track.values():
        for chrom, length in sizes.items():
            distinct.setdefault(chrom, set()).add(length)
    disagreeing = {c: sorted(v) for c, v in distinct.items() if len(v) > 1}
    return {
        "n_tracks_compared": len(chrom_len_by_track),
        "declared_lengths": {c: sorted(v)[0] for c, v in distinct.items() if len(v) == 1},
        "chromosomes_with_disagreeing_lengths": disagreeing,
        "consistent": not disagreeing,
        "what_this_does_not_prove": (
            "identical lengths across tracks, and every element inside its chromosome, are "
            "NECESSARY for a single assembly and not SUFFICIENT: both are blind to an hg19 "
            "coordinate in the body of a chromosome. The matched-control contrast is the only "
            "check here with power against that, and it is a diagnostic, not a gate."
        ),
    }


def contrast(element_values: dict, control_values: dict, controls: list) -> dict:
    """Element-vs-matched-control signal, per matched pair. Diagnostic only, never a gate."""
    pairs = []
    for control in controls:
        element = element_values.get(control["matched_to"], {})
        ctrl = control_values.get(control["locus_id"], {})
        shared = sorted(set(element) & set(ctrl))
        if not shared:
            continue
        element_median = statistics.median(element[t] for t in shared)
        control_median = statistics.median(ctrl[t] for t in shared)
        pairs.append({"locus_id": control["matched_to"], "control_id": control["locus_id"],
                      "n_tracks_shared": len(shared),
                      "element_median": round(element_median, 4),
                      "control_median": round(control_median, 4),
                      "element_higher": element_median > control_median})
    n_higher = sum(1 for p in pairs if p["element_higher"])
    return {
        "n_matched_pairs_scored": len(pairs),
        "n_pairs_element_above_control": n_higher,
        "fraction_element_above_control": (round(n_higher / len(pairs), 4) if pairs else None),
        "element_median_of_medians": (
            round(statistics.median(p["element_median"] for p in pairs), 4) if pairs else None),
        "control_median_of_medians": (
            round(statistics.median(p["control_median"] for p in pairs), 4) if pairs else None),
        "pairs": pairs,
        "status": "DIAGNOSTIC_NEVER_A_GATE",
        "how_to_read_a_null": (
            "a fraction near 0.5 is consistent with a coordinate error AND with K562-defined "
            "elements being inactive across these tissues. It establishes neither."
        ),
    }


def build_report(bar: dict, loci_record: dict, measured: dict) -> dict:
    base = __import__("encode_rows_per_locus_probe")
    floor = int(bar["primary_measurement"]["minimum_rows_per_locus"])
    loci = loci_record["loci"]
    ok = [t for t in measured["tracks"] if t["status"] == "OK"]
    failed = [t for t in measured["tracks"] if t["status"] != "OK"]

    rows_per_locus = {locus["locus_id"]: len(measured["element_values"].get(locus["locus_id"], {}))
                      for locus in loci}
    semantics = base.classify_floor(rows_per_locus, floor)
    assembly = assembly_consistency(measured["chrom_len_by_track"])
    out_of_bounds = [t["error"] for t in failed if "assembly mismatch" in t.get("error", "")]

    degenerate = []
    for locus in loci:
        values = list(measured["element_values"].get(locus["locus_id"], {}).values())
        if len(values) >= 2 and statistics.pstdev(values) == 0.0:
            degenerate.append(locus["locus_id"])

    if out_of_bounds:
        verdict = "REFUSED_ELEMENT_OUT_OF_BOUNDS"
    elif not assembly["consistent"]:
        verdict = "REFUSED_ASSEMBLY_INCONSISTENT"
    elif len(ok) < MIN_TRACKS_OK:
        verdict = "REFUSED_TRACK_ATTRITION"
    elif semantics["n_loci_clearing_floor"] == 0:
        verdict = "FLOOR_UNREACHABLE_ON_ELEMENTS"
    elif semantics["n_loci_below_floor"] == 0:
        verdict = "FLOOR_REACHABLE_ON_ELEMENTS"
    else:
        verdict = "FLOOR_PARTIAL_ON_ELEMENTS"

    per_locus = []
    for locus in loci:
        numbers = list(measured["element_values"].get(locus["locus_id"], {}).values())
        per_locus.append({
            "locus_id": locus["locus_id"], "chrom": locus["chrom"],
            "start": locus["start"], "end": locus["end"],
            "n_rows": len(numbers),
            "clears_floor": len(numbers) >= floor,
            "across_track_sd": (round(statistics.pstdev(numbers), 4) if len(numbers) >= 2 else None),
            "across_track_median": (round(statistics.median(numbers), 4) if numbers else None),
        })

    return {
        "schema": SCHEMA,
        "date": "2026-11-29",
        "question": (
            "On REAL regulatory elements rather than evenly spaced coverage windows, does every "
            "locus still reach the bar's frozen rows-per-locus floor -- and therefore does the "
            "deployed global-refusal rule still return SCORED?"
        ),
        "bar": {
            "path": "wiki/regulatory_activity_acceptance_bar.json",
            "sha256": sha256_of(BAR_PATH),
            "floor": floor,
            "read_only": True,
        },
        "locus_source": loci_record["source"],
        "locus_sampling": loci_record["sampling"],
        "locus_accounting": loci_record["accounting"],
        "n_loci_probed": len(loci),
        "n_tracks_attempted": len(measured["tracks"]),
        "n_tracks_ok": len(ok),
        "min_tracks_ok_required": MIN_TRACKS_OK,
        "margin_above_floor": len(ok) - floor,
        "assembly_rail": assembly,
        "floor_semantics": semantics,
        "loci": per_locus,
        "degenerate_loci_zero_across_track_sd": degenerate,
        "matched_random_control": contrast(
            measured["element_values"], measured["control_values"], measured["controls"]),
        "cost": {"n_range_requests": measured["n_requests"],
                 "bytes_read": measured["bytes_read"],
                 "elapsed_s": measured["elapsed_s"],
                 "note": "nothing downloaded whole; byte-range reads only"},
        "tracks": measured["tracks"],
        "verdict": verdict,
        "verdict_vocabulary_frozen_before_any_count": list(VERDICTS),
        "honest_limits": [
            "Elements are K562 lentiMPRA candidate regions. They are real regulatory elements with "
            "real hg38 coordinates, but they were chosen for a K562 library and are not a "
            "tissue-matched element set for these 30 donors.",
            "Three chromosomes, a seeded stratified sample. A floor failure elsewhere in the "
            "genome is not excluded by a pass here; the sample size is in `n_loci_probed`.",
            "Identical declared chromosome lengths plus in-bounds elements are NECESSARY for a "
            "single assembly, not sufficient. See assembly_rail.what_this_does_not_prove.",
            "Rows are counted as tracks returning a non-None mean. A track that failed to open "
            "contributes no row anywhere and is counted in n_tracks_attempted, never imputed.",
            "The matched-control contrast is a coordinate-plausibility diagnostic and never sets "
            "the verdict.",
            "This measures SUBSTRATE CAPABILITY. It is not a model score and grades nothing "
            "against the bar.",
        ],
    }


# --- self-check -----------------------------------------------------------------------------------


def self_check() -> int:
    pool = {
        "chr1": [{"locus_id": "chr1:%d-%d" % (i, i + 200), "chrom": "chr1",
                  "start": i, "end": i + 200} for i in range(1000, 1000 + 200 * 10, 200)],
        "chr2": [{"locus_id": "chr2:%d-%d" % (i, i + 200), "chrom": "chr2",
                  "start": i, "end": i + 200} for i in range(500, 500 + 200 * 4, 200)],
    }
    first = stratified_sample(pool, 3, seed=7)
    again = stratified_sample(pool, 3, seed=7)
    assert [x["locus_id"] for x in first] == [x["locus_id"] for x in again], \
        "sampling must be deterministic"
    assert len(first) == 6, "3 per chromosome over 2 chromosomes, got %d" % len(first)
    moved = stratified_sample(pool, 3, seed=8)
    assert [x["locus_id"] for x in first] != [x["locus_id"] for x in moved], \
        "a new seed must move the sample, or the seed is not being used"
    assert len(stratified_sample({"chr2": pool["chr2"]}, 99, seed=7)) == 4, \
        "a pool smaller than the request must return the whole pool, not fail"
    try:
        stratified_sample(pool, 0, seed=1)
    except ValueError:
        pass
    else:
        raise AssertionError("a non-positive per_chromosome must be refused")

    sizes = {"chr1": 20000, "chr2": 9000}
    controls = matched_random_loci(sizes, first, seed=3)
    assert len(controls) == len(first)
    for element, control in zip(first, controls):
        assert control["end"] - control["start"] == element["end"] - element["start"], \
            "a control must match its element's width or the contrast compares two things"
        assert 0 <= control["start"] and control["end"] <= sizes[control["chrom"]], \
            "a control must lie inside the chromosome it was drawn from"
    assert [x["locus_id"] for x in matched_random_loci(sizes, first, seed=3)] == \
        [x["locus_id"] for x in controls], "controls must be deterministic"
    try:
        matched_random_loci({"chr1": 10, "chr2": 10}, first, seed=3)
    except ProbeError:
        pass
    else:
        raise AssertionError("a width wider than the chromosome must be refused")

    assert assembly_consistency({"a": {"chr1": 5}, "b": {"chr1": 5}})["consistent"] is True
    mixed = assembly_consistency({"a": {"chr1": 5}, "b": {"chr1": 6}})
    assert mixed["consistent"] is False
    assert mixed["chromosomes_with_disagreeing_lengths"]["chr1"] == [5, 6]

    try:
        _locate_columns(("name", "category", "chr.hg19", "start.hg19", "stop.hg19"))
    except ProbeError:
        pass
    else:
        raise AssertionError("an hg19-only header must be refused, never positionally guessed")
    assert _locate_columns(("name", "category", COL_CHROM, COL_START, COL_STOP)) == \
        {"chrom": 2, "start": 3, "stop": 4}

    base = __import__("encode_rows_per_locus_probe")
    split = base.classify_floor({"a": 30, "b": 29}, 30)
    assert split["global_refusal_semantics"]["verdict"] == "UNSCORABLE_GROUP_FLOOR", \
        "one thin locus must refuse the whole measurement under the deployed rule"
    assert split["filter_semantics"]["verdict"] == "SCORED", \
        "the same data must stay scorable under the filter semantics the bar's limits describe"

    scored = contrast({"L1": {"t1": 5.0, "t2": 4.0}},
                      {"ctrl:x": {"t1": 1.0, "t2": 0.5}},
                      [{"locus_id": "ctrl:x", "matched_to": "L1",
                        "chrom": "chr1", "start": 0, "end": 200}])
    assert scored["n_pairs_element_above_control"] == 1
    assert scored["fraction_element_above_control"] == 1.0
    assert contrast({}, {}, [])["fraction_element_above_control"] is None, \
        "an empty contrast must report None, never 0.0"
    print("self-check OK: sampling, matched controls, assembly rail, column naming, both semantics")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--extract-loci", action="store_true",
                        help="read the workbook and write the sampled element coordinates")
    parser.add_argument("--loci", default=str(LOCI_PATH))
    parser.add_argument("--xlsx", default=str(XLSX_PATH))
    parser.add_argument("--bar", default=str(BAR_PATH))
    parser.add_argument("--per-chromosome", type=int, default=10)
    parser.add_argument("--seed", type=int, default=20261129)
    parser.add_argument("--control-seed", type=int, default=971129)
    parser.add_argument("--limit-tracks", type=int, default=None)
    parser.add_argument("--limit-loci", type=int, default=None,
                        help="probe only the first N sampled elements (pilot runs)")
    parser.add_argument("--out")
    parser.add_argument("--self-check", action="store_true")
    args = parser.parse_args(argv)

    if args.self_check:
        return self_check()

    if args.extract_loci:
        record = extract_element_loci(Path(args.xlsx), args.per_chromosome, args.seed)
        Path(args.loci).write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        accounting = record["accounting"]
        print("workbook sha256        : %s" % record["source"]["sha256"][:16])
        print("sheet note (row 1)     : %s" % record["source"]["sheet_note_row_1"][:110])
        print("data rows              : %d" % accounting["n_data_rows"])
        print("duplicate intervals    : %d (a forward/reverse pair shares one locus)"
              % accounting["n_duplicate_intervals_dropped"])
        print("distinct intervals     : %s" % accounting["n_distinct_intervals_available"])
        print("element width (bp)     : modal %d, range %d-%d"
              % (accounting["width_bp"]["modal"], accounting["width_bp"]["min"],
                 accounting["width_bp"]["max"]))
        print("sampled loci           : %d" % len(record["loci"]))
        print("wrote %s" % args.loci)
        return 0

    loci_record = json.loads(Path(args.loci).read_text(encoding="utf-8"))
    if args.limit_loci is not None:
        loci_record["loci"] = loci_record["loci"][: args.limit_loci]
        loci_record["sampling"]["limited_to_first_n_for_pilot"] = args.limit_loci
    bar = json.loads(Path(args.bar).read_text(encoding="utf-8"))
    probe_mod = __import__("encode_h3k27ac_signal_probe")
    measured = measure(probe_mod.TRACKS, loci_record["loci"], args.control_seed,
                       limit_tracks=args.limit_tracks)
    report = build_report(bar, loci_record, measured)

    print("bar floor (rows/locus)   : %d" % report["bar"]["floor"])
    print("elements probed          : %d" % report["n_loci_probed"])
    print("tracks ok / attempted    : %d / %d"
          % (report["n_tracks_ok"], report["n_tracks_attempted"]))
    print("margin above floor       : %+d" % report["margin_above_floor"])
    print("assembly consistent      : %s" % report["assembly_rail"]["consistent"])
    print("declared chrom lengths   : %s" % report["assembly_rail"]["declared_lengths"])
    print("elements clearing floor  : %d of %d"
          % (report["floor_semantics"]["n_loci_clearing_floor"], report["n_loci_probed"]))
    print("global-refusal verdict   : %s"
          % report["floor_semantics"]["global_refusal_semantics"]["verdict"])
    print("filter verdict           : %s (%d loci scored)"
          % (report["floor_semantics"]["filter_semantics"]["verdict"],
             report["floor_semantics"]["filter_semantics"]["n_loci_scored"]))
    print("degenerate loci (sd=0)   : %d" % len(report["degenerate_loci_zero_across_track_sd"]))
    control = report["matched_random_control"]
    print("element > matched control: %s of %s pairs (%s)"
          % (control["n_pairs_element_above_control"], control["n_matched_pairs_scored"],
             control["fraction_element_above_control"]))
    print("cost                     : %d requests, %.1f MB, %.0fs"
          % (report["cost"]["n_range_requests"], report["cost"]["bytes_read"] / 1e6,
             report["cost"]["elapsed_s"]))
    print("VERDICT                  : %s" % report["verdict"])
    for track in [t for t in report["tracks"] if t["status"] != "OK"][:5]:
        print("   FAILED %s %s" % (track["file_accession"], track.get("error", "")[:140]))
    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
