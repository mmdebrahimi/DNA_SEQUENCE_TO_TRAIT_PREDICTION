#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""What did the GSE126550 acquisition actually put on disk, and what can it support?

    uv run python scripts/satmut_schema_probe.py --self-check
    uv run python scripts/satmut_schema_probe.py --out wiki/satmut_gse126550_schema_2026-12-01.json

WHY THIS EXISTS AS A SEPARATE STEP. The fetch succeeded and verified, and the obvious next move is
to compute something. That move would be wrong, because the files are NOT what the filename
suggests: `*.variants.txt.gz` is a BARCODE-TO-VARIANT MAP, not a measured-effect table. It carries
two whitespace-separated fields -- a 15 bp barcode, and optionally one `ELEMENT:POS:REF>ALT` spec --
and NO activity column anywhere. So the acquisition delivered the library DESIGN plus the reference
sequence, and the measured activity is a separate artifact.

WHERE THE ACTIVITY ACTUALLY LIVES, measured not guessed, so nobody re-derives this:

  * The authors' PROCESSED per-variant table (Chromosome, Position, Ref, Alt, Tags, DNA, RNA,
    `Value`, `P-Value`) is served only by the `satMutMPRA` Shiny app at kircherlab.bihealth.org.
    Shiny downloads are session-bound over a websocket, so there is no static URL to fetch.
  * The paper's Nature supplementary carries TWO PDFs and no data table (checked).
  * GEO's remaining 174 `.tsv.gz` files are per-barcode DNA and RNA COUNTS (DNA/RNA x 3 replicates
    x 24 elements). They are the 12.5 GB that `GSE126550_RAW.tar` holds. Activity is recoverable
    from them, but only by reimplementing the authors' linear-model fit.

AND THE DECISIVE DESIGN FACT, from the authors' own column documentation: `Value` is the "log2
variant expression effect derived from the fit of the linear model (coefficient)" -- i.e. ALREADY
EXPRESSED RELATIVE TO THE REFERENCE ALLELE. So an element-level eta-squared on `Value` is
approximately ZERO BY CONSTRUCTION: each element's variant effects are centred on its own
reference, which removes exactly the between-element main effect that eta-squared measures. This
substrate therefore CANNOT produce a third row for the "locus confound is ~2%" table, and quoting
one would be an artifact of the column's definition rather than a property of the biology.

CORRECTION TO AN EARLIER CLAIM IN THIS FILE: these are NOT "single-base variants". Measured on the
real specs, the ref>alt shapes include (1,1) substitutions but ALSO (2,1), (3,2), (4,3), (5,4),
(6,5), (2,3) and (3,4) -- i.e. deletions and insertions of several lengths -- which is why distinct
variants per position run to 8.9 on BCL11A where four would be the single-base ceiling.

AND THE SHAPE FACT THAT MATTERS MOST, because it explains why the activity table is hard to
reconstruct: a barcode commonly carries MORE THAN ONE variant. On BCL11A 261,223 of 263,000 barcode
rows (99.3%) are multi-variant. So a barcode is not a clean single-variant measurement, and a
per-variant effect has to be DECONVOLVED across barcodes carrying overlapping mutation sets. That is
precisely what the authors' linear model does, and it is why "just recompute RNA/DNA per variant"
from the 174 count tables is not a small job.

What it CAN support is the arm's actual question -- does a predictor explain WITHIN-element
variation -- because locus is one element and the rows are that element's own variants, which is the
constructed-variation geometry this project has validated elsewhere. That needs a scored pass, which
is a separate decision.

Read-only. Touches no frozen file and no acceptance bar.
"""
from __future__ import annotations

import argparse
import collections
import gzip
import json
import re
from pathlib import Path

SCHEMA = "satmut-gse126550-schema-v1"
SATMUT_DIR = Path("data/satmut_gse126550")
MANIFEST = Path("wiki/regulatory_grouping_substrates_2026-12-01.json")

VARIANT_RE = re.compile(r"^(?P<element>[^:]+):(?P<pos>\d+):(?P<ref>[ACGTacgt-]+)>(?P<alt>[ACGTacgt-]+)$")


def parse_variants_line(line: str) -> tuple[str, list[str]]:
    """`BARCODE` or `BARCODE SPEC[,SPEC...]` -> (barcode, [specs]).

    A barcode with NO spec is a REFERENCE (wild-type) barcode, which is the thing every variant
    effect is measured against -- so those rows are counted, never dropped as malformed.
    """
    parts = line.split()
    if not parts:
        return "", []
    barcode = parts[0]
    specs: list[str] = []
    for chunk in parts[1:]:
        specs.extend(s for s in chunk.split(",") if s)
    return barcode, specs


def summarize_element(path: Path) -> dict:
    n_lines = 0
    n_reference_barcodes = 0
    n_barcodes_multi = 0
    unparsed = 0
    variant_barcodes: collections.Counter = collections.Counter()
    positions: set[int] = set()
    subs: collections.Counter = collections.Counter()
    elements_named: collections.Counter = collections.Counter()
    with gzip.open(path, "rt") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            n_lines += 1
            _, specs = parse_variants_line(line)
            if not specs:
                n_reference_barcodes += 1
                continue
            if len(specs) > 1:
                n_barcodes_multi += 1
            for spec in specs:
                m = VARIANT_RE.match(spec)
                if not m:
                    unparsed += 1
                    continue
                elements_named[m.group("element")] += 1
                positions.add(int(m.group("pos")))
                variant_barcodes[(int(m.group("pos")), m.group("ref"), m.group("alt"))] += 1
                subs["%s>%s" % (m.group("ref").upper(), m.group("alt").upper())] += 1
    tags = sorted(variant_barcodes.values())
    n = len(tags)
    return {
        "n_barcode_rows": n_lines,
        "n_reference_barcodes": n_reference_barcodes,
        "n_barcodes_with_multiple_variants": n_barcodes_multi,
        "n_unparsed_specs": unparsed,
        "n_distinct_variants": n,
        "n_distinct_positions": len(positions),
        "position_min": min(positions) if positions else None,
        "position_max": max(positions) if positions else None,
        "element_names_in_specs": sorted(elements_named),
        "tags_per_variant_median": tags[n // 2] if n else None,
        "tags_per_variant_min": tags[0] if n else None,
        "tags_per_variant_max": tags[-1] if n else None,
        "n_variants_with_one_tag": sum(1 for t in tags if t == 1),
        "substitution_classes": len(subs),
        "has_deletions": any("-" in k for k in subs),
    }


def reference_length(path: Path) -> int | None:
    if not path.exists():
        return None
    seq = []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                continue
            seq.append(line.strip())
    return len("".join(seq))


def self_check() -> int:
    fails = []
    bc, specs = parse_variants_line("AAAAAAAAAAAATCG")
    if bc != "AAAAAAAAAAAATCG" or specs:
        fails.append("a reference (no-spec) barcode did not parse as reference")
    bc, specs = parse_variants_line("AAAAAAAAAAACCCG HBB:26:C>T")
    if specs != ["HBB:26:C>T"]:
        fails.append("single-variant line did not parse")
    bc, specs = parse_variants_line("AAAC HBB:26:C>T,HBB:30:G>A")
    if specs != ["HBB:26:C>T", "HBB:30:G>A"]:
        fails.append("comma-joined multi-variant line did not split")
    if not VARIANT_RE.match("SORT1-flip:12:A>-"):
        fails.append("regex rejected a one-bp deletion spec")
    if not VARIANT_RE.match("LDLR.2:9:G>C"):
        fails.append("regex rejected a dotted element name")
    if VARIANT_RE.match("HBB:26:C"):
        fails.append("regex accepted a spec with no alt allele")
    for msg in fails:
        print("FAIL: %s" % msg)
    print("self-check: %s (%d checks failed)" % ("PASS" if not fails else "FAIL", len(fails)))
    return 1 if fails else 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--dir", default=str(SATMUT_DIR))
    parser.add_argument("--out")
    parser.add_argument("--self-check", action="store_true")
    args = parser.parse_args(argv)

    if args.self_check:
        return self_check()

    root = Path(args.dir)
    files = sorted(root.glob("*.variants.txt.gz"))
    if not files:
        raise SystemExit("no *.variants.txt.gz under %s -- run the fetcher first" % root)

    per_element = {}
    print("%-16s %10s %9s %8s %7s %7s %6s %7s %7s" % (
        "element", "barcodes", "variants", "pos", "ref_len", "tag_med", "1tag", "multiBC", "unpars"))
    for path in files:
        element = path.name.split("_", 1)[1][: -len(".variants.txt.gz")]
        summary = summarize_element(path)
        fa = root / (path.name.split("_", 1)[0] + "_" + element + ".fa.gz")
        summary["reference_length_bp"] = reference_length(fa)
        summary["reference_fasta_present"] = fa.exists()
        per_element[element] = summary
        print("%-16s %10d %9d %8d %7s %7s %6d %6.1f%% %7d" % (
            element, summary["n_barcode_rows"],
            summary["n_distinct_variants"], summary["n_distinct_positions"],
            summary["reference_length_bp"], summary["tags_per_variant_median"],
            summary["n_variants_with_one_tag"],
            100.0 * summary["n_barcodes_with_multiple_variants"]
            / max(1, summary["n_barcode_rows"]),
            summary["n_unparsed_specs"]), flush=True)

    # Replicate detection is NAME-BASED and therefore a HYPOTHESIS, not a fact: `LDLR`/`LDLR.2` and
    # `SORT1`/`SORT1.2`/`SORT1-flip` share a stem, which is consistent with repeat libraries of one
    # element but is not confirmed by anything in these files.
    stems: dict[str, list[str]] = {}
    for element in per_element:
        stems.setdefault(re.split(r"[.-]", element)[0], []).append(element)
    candidate_replicates = {k: sorted(v) for k, v in stems.items() if len(v) > 1}

    report = {
        "schema": SCHEMA, "date": "2026-12-01",
        "source": {"series": "GSE126550", "manifest": str(MANIFEST),
                   "citation": "Kircher et al. 2019, saturation mutagenesis of regulatory elements"},
        "what_is_on_disk": (
            "The library DESIGN plus the reference sequence. `*.variants.txt.gz` is a "
            "barcode-to-variant MAP with two whitespace-separated fields and NO activity column; "
            "`*.fa.gz` is the reference element."
        ),
        "activity_is_not_here": {
            "status": "NOT ACQUIRED",
            "processed_table": (
                "Served only by the satMutMPRA Shiny app (kircherlab.bihealth.org). Shiny "
                "downloads are session-bound over a websocket, so there is no static URL."
            ),
            "paper_supplementary": "Two PDFs, no data table (checked).",
            "raw_counts": (
                "GEO's other 174 .tsv.gz files are per-barcode DNA and RNA counts (DNA/RNA x 3 "
                "replicates x 24 elements) -- the 12.5 GB inside GSE126550_RAW.tar. Activity is "
                "recoverable from them only by reimplementing the authors' linear-model fit."
            ),
            "wall_class": "external-for-a-scripted-fetch; code-closable only by reimplementation",
            "routes_tried": [
                "satMutMPRA Shiny app (kircherlab.bihealth.org) -- session-bound websocket, no "
                "static file URL found",
                "Nature Communications supplementary -- two PDFs, no data table",
                "MaveDB API -- experiment search for 'saturation mutagenesis regulatory element' "
                "returns [], and a score-set search for 'Kircher' returns unrelated protein assays",
            ],
            "claim_scope": ("Three routes were tried and failed. That is evidence about three "
                            "routes, NOT proof that no static URL exists."),
        },
        "decisive_design_fact": (
            "The authors document `Value` as the log2 variant expression effect from the linear "
            "model COEFFICIENT, i.e. already relative to the reference allele. An element-level "
            "eta-squared on `Value` is therefore ~0 BY CONSTRUCTION, because each element's "
            "effects are centred on its own reference. This substrate CANNOT yield a third row "
            "for the '~2% locus confound' table, and quoting one would measure the column's "
            "definition rather than the biology."
        ),
        "what_it_can_support": (
            "The arm's ACTUAL question -- whether a predictor explains WITHIN-element variation. "
            "Locus is one element and the rows are that element's own single-base variants, which "
            "is the constructed-variation geometry validated elsewhere in this project. Needs a "
            "scored pass, which is a separate decision."
        ),
        "data_usage_clause": (
            "The satMutMPRA site states the data is released under the Fort Lauderdale principle: "
            "the producers reserve first presentation and first global-analysis publication, and "
            "specifically reserve first analysis of the TERT knock-down and alternative-cell-type "
            "experiments. Non-overlapping studies may be published at any time but must cite the "
            "data source. Recorded here because it bears on PUBLISHING a result from this "
            "substrate, not on using it."),
        "cell_line": {
            "trap": ("The 24 library GSMs carry `cell line: Saturation mutagenesis MPRA library` "
                     "and `cell type: 10-beta Electrocompetent E. coli` -- that is the plasmid "
                     "CLONING HOST, not the assay cell type. Reading it as the assay cell line "
                     "would be wrong."),
            "assay_cell_line_lives_on": "the DNA/RNA count GSMs (GSM3604158 onward)",
            "checked": {"BCL11A": "HEL 92.1.7", "HBB": "HEL 92.1.7", "GP1BB": "HEL 92.1.7"},
            "coverage": "3 of 24 elements checked; the remaining 21 are NOT checked",
            "why_it_matters": ("The paper assays element-appropriate cell types, so elements may "
                               "differ. Where they do, element equals batch and absolute "
                               "between-element comparisons are not identifiable."),
        },
        "n_elements": len(per_element),
        "per_element": per_element,
        "candidate_replicate_groups": candidate_replicates,
        "honest_limits": [
            "Variant counts here are DISTINCT (position, ref, alt) specs observed in the barcode "
            "map. They are the designed/observed library, NOT the set that survived the authors' "
            "fitting thresholds, which is smaller. They are MAP KEYS, not usable measured rows, so "
            "they establish that the bar's 30-row floor is cleared and should NOT be quoted as a "
            "multiple of it.",
            "Specs are NOT all single-base: measured shapes include (2,1), (3,2), (4,3), (5,4), "
            "(6,5), (2,3) and (3,4), i.e. indels of several lengths.",
            "A barcode commonly carries MULTIPLE variants (99.3% of BCL11A rows), so per-variant "
            "effects require deconvolution across barcodes rather than a direct RNA/DNA ratio.",
            "n_unparsed_specs is non-trivial on some elements (83,715 spec occurrences on BCL11A) "
            "because the regex admits only ACGT/- alleles. Those occurrences are counted and "
            "excluded, never silently coerced.",
            "Replicate grouping is inferred from NAME STEMS only and is a hypothesis: LDLR/LDLR.2 "
            "and SORT1/SORT1.2/SORT1-flip share a stem, which is consistent with repeat libraries "
            "but is not confirmed by these files. SORT1-flip's name suggests a reversed-orientation "
            "construct, which would make it a different condition rather than a replicate.",
            "Cell line per element is NOT in these files; it is in the GEO sample metadata, which "
            "this probe does not fetch. If elements differ in cell line then element equals batch, "
            "and absolute between-element comparisons are not identifiable.",
            "Tags-per-variant is a DEPTH proxy from the barcode map, not a count of reads.",
        ],
    }

    print("\nelements                      : %d" % len(per_element))
    print("candidate replicate groups    : %s" % (candidate_replicates or "none"))
    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
