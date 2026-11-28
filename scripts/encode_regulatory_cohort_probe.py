"""Metadata-only shortlist of ENCODE multi-biosample regulatory signal cohorts.

This probe counts released GRCh38 bigWigs by assay/target and biosample. It does not fetch signal
payloads, measure common-locus coverage, or establish that a metadata candidate is usable.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from datetime import date, datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = "https://www.encodeproject.org/search/"
OUT = ROOT / "wiki" / f"encode_regulatory_cohort_probe_{date.today().isoformat()}.json"
ASSAYS = ("DNase-seq", "ATAC-seq", "Histone ChIP-seq", "total RNA-seq")
PAGE_SIZE = 1000
MIN_REQUEST_INTERVAL_SECONDS = 0.25
TIMEOUT = 45
MIN_BIOSAMPLES = 30
MIN_BIOSAMPLE_TERMS = 2
RNA_ASSAY = "total RNA-seq"
HISTONE_ASSAY = "Histone ChIP-seq"

FIELDS = (
    "accession",
    "assay_title",
    "assembly",
    "lab",
    "biosample_ontology.term_name",
    "target.label",
    "replicates.biological_replicate_number",
    "replicates.technical_replicate_number",
    "replicates.library.biosample.accession",
    "replicates.library.biosample.biosample_ontology.term_name",
    "replicates.library.biosample.biosample_ontology.classification",
    "replicates.library.biosample.biosample_ontology.organ_slims",
    "replicates.library.biosample.donor.accession",
    "replicates.library.biosample.organism.scientific_name",
    "files.accession",
    "files.file_format",
    "files.file_size",
    "files.output_type",
    "files.status",
    "files.href",
    "files.md5sum",
    "files.assembly",
    "files.biological_replicates",
    "files.technical_replicates",
)


class ProbeError(Exception):
    """A condition under which no complete shortlist may be reported."""


def _as_list(value):
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def _distinct_strings(values):
    return sorted({v.strip() for v in values if isinstance(v, str) and v.strip()})


def _required_string(record, key, *, context):
    value = record.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ProbeError(f"{context}: missing required string field {key!r}")
    return value.strip()


def _read_total(payload, *, context):
    total = payload.get("total")
    if isinstance(total, bool) or not isinstance(total, int) or total < 0:
        raise ProbeError(f"{context}: response has invalid or missing integer `total`")
    return total


def _replicate_rows(experiment):
    rows = experiment.get("replicates")
    if not isinstance(rows, list) or not rows:
        raise ProbeError(f"{experiment.get('accession', 'experiment')}: missing replicates")
    result = []
    for row in rows:
        if not isinstance(row, dict):
            raise ProbeError("experiment contains a malformed replicate row")
        library = row.get("library")
        biosample = library.get("biosample") if isinstance(library, dict) else None
        if not isinstance(biosample, dict):
            raise ProbeError(f"{experiment.get('accession')}: replicate missing library biosample")
        accession = biosample.get("accession")
        organism = biosample.get("organism")
        organism_name = organism.get("scientific_name") if isinstance(organism, dict) else None
        ontology = biosample.get("biosample_ontology")
        tissue = ontology.get("term_name") if isinstance(ontology, dict) else None
        classification = ontology.get("classification") if isinstance(ontology, dict) else None
        organ_slims = ontology.get("organ_slims") if isinstance(ontology, dict) else None
        if not isinstance(accession, str) or not accession.strip():
            raise ProbeError(f"{experiment.get('accession')}: replicate missing biosample accession")
        if not isinstance(organism_name, str) or not organism_name.strip():
            raise ProbeError(f"{experiment.get('accession')}: replicate missing organism")
        result.append({
            "biosample_accession": accession.strip(),
            "organism": organism_name.strip(),
            "biosample_ontology_term": (
                tissue.strip() if isinstance(tissue, str) and tissue.strip() else None
            ),
            "biosample_classification": (
                classification.strip()
                if isinstance(classification, str) and classification.strip() else None
            ),
            "organ_slims": _distinct_strings(_as_list(organ_slims)),
            "donor_accession": (
                biosample.get("donor", {}).get("accession")
                if isinstance(biosample.get("donor"), dict) else None
            ),
            "biological_replicate_number": row.get("biological_replicate_number"),
            "technical_replicate_number": row.get("technical_replicate_number"),
        })
    return result


def _experiment_assemblies(experiment):
    assemblies = _distinct_strings(_as_list(experiment.get("assembly")))
    if "GRCh38" not in assemblies:
        raise ProbeError(
            f"{experiment.get('accession')}: query returned no GRCh38 experiment assembly, "
            f"got {assemblies!r}"
        )
    return assemblies


def _matched_biosamples(file_record, replicate_rows, experiment_accession):
    """Resolve a file to one biosample; pooled tracks are not independent sample observations."""
    numbers = file_record.get("biological_replicates")
    if isinstance(numbers, list) and numbers:
        requested = {str(number) for number in numbers if number is not None}
        selected = [
            row for row in replicate_rows
            if row["biological_replicate_number"] is not None
            and str(row["biological_replicate_number"]) in requested
        ]
        matched = {
            str(row["biological_replicate_number"])
            for row in selected
        }
        if matched != requested:
            return [], "unmatched_biological_replicates"
    else:
        selected = replicate_rows if len(replicate_rows) else []
        if len({r["biosample_accession"] for r in selected}) > 1:
            return [], "missing_file_replicate_mapping"

    biosamples = {row["biosample_accession"] for row in selected}
    if len(biosamples) != 1:
        return [], "pooled_or_unresolved_biosamples"
    rows = [row for row in selected if row["biosample_accession"] in biosamples]
    donors = _distinct_strings([row["donor_accession"] for row in rows])
    ontology_terms = _distinct_strings([
        row["biosample_ontology_term"] for row in rows
    ])
    classifications = _distinct_strings([row["biosample_classification"] for row in rows])
    organ_slims = _distinct_strings(
        organ_slim for row in rows for organ_slim in row["organ_slims"]
    )
    return [{
        "biosample_accession": next(iter(biosamples)),
        "organism": rows[0]["organism"],
        "biosample_ontology_term": (
            ontology_terms[0] if len(ontology_terms) == 1 else None
        ),
        "biosample_classification": (
            classifications[0] if len(classifications) == 1 else None
        ),
        "organ_slims": organ_slims,
        "donor_accession": donors[0] if len(donors) == 1 else None,
        "biological_replicate_numbers": sorted({
            str(row["biological_replicate_number"]) for row in rows
            if row["biological_replicate_number"] is not None
        }),
        "technical_replicate_numbers": sorted({
            str(row["technical_replicate_number"]) for row in rows
            if row["technical_replicate_number"] is not None
        }),
    }], None


def _sample_entry(sample, experiment_accession, file_record, lab_title, lab_id, institute_name):
    return {
        "biosample_accession": sample["biosample_accession"],
        "donor_accession": sample["donor_accession"],
        "biosample_ontology_term": sample["biosample_ontology_term"],
        "biosample_classification": sample["biosample_classification"],
        "organ_slims": sample["organ_slims"],
        "organism": sample["organism"],
        "biological_replicate_numbers": sample["biological_replicate_numbers"],
        "technical_replicate_numbers": sample["technical_replicate_numbers"],
        "experiment_accessions": [experiment_accession],
        "files": [{
            "accession": file_record["accession"],
            "output_type": file_record["output_type"],
            "file_size": file_record.get("file_size"),
            "status": file_record["status"],
            "source_lab_title": lab_title,
            "source_lab_id": lab_id,
            "source_institute_name": institute_name,
            "href": file_record.get("href"),
            "md5sum": file_record.get("md5sum"),
            "biological_replicates": file_record.get("biological_replicates"),
            "technical_replicates": file_record.get("technical_replicates"),
        }],
    }


def _merge_sample(existing, new):
    existing["experiment_accessions"] = sorted(set(
        existing["experiment_accessions"] + new["experiment_accessions"]
    ))
    existing["files"].extend(new["files"])
    existing["biological_replicate_numbers"] = sorted(set(
        existing.get("biological_replicate_numbers", [])
        + new["biological_replicate_numbers"]
    ))
    existing["technical_replicate_numbers"] = sorted(set(
        existing.get("technical_replicate_numbers", [])
        + new["technical_replicate_numbers"]
    ))
    if existing.get("donor_accession") != new["donor_accession"]:
        existing["donor_accession"] = None
        existing["donor_conflict"] = True
    if existing.get("biosample_ontology_term") != new["biosample_ontology_term"]:
        existing["biosample_ontology_term"] = None
        existing["ontology_term_conflict"] = True
    if existing.get("biosample_classification") != new["biosample_classification"]:
        existing["biosample_classification"] = None
        existing["classification_conflict"] = True
    existing["organ_slims"] = sorted(set(
        existing.get("organ_slims", []) + new["organ_slims"]
    ))
    return existing


def _group_key(assay, target, output_type):
    return (assay, target, "GRCh38", output_type)


def summarize_experiments(experiments, *, expected_assay):
    """Validate metadata and aggregate counts without treating files or replicates as samples."""
    groups = {}
    seen_experiments = set()
    seen_files = set()
    missing = defaultdict(int)
    n_released_bigwig_files = 0

    for experiment in experiments:
        if not isinstance(experiment, dict):
            raise ProbeError("response contains a malformed experiment record")
        accession = _required_string(experiment, "accession", context="experiment")
        if accession in seen_experiments:
            raise ProbeError(f"duplicate experiment accession: {accession}")
        seen_experiments.add(accession)
        assay = _required_string(experiment, "assay_title", context=accession)
        if assay != expected_assay:
            raise ProbeError(f"{accession}: expected assay {expected_assay!r}, got {assay!r}")
        _experiment_assemblies(experiment)
        replicates = _replicate_rows(experiment)
        if any(r["organism"] != "Homo sapiens" for r in replicates):
            raise ProbeError(f"{accession}: query returned non-human biosample metadata")

        experiment_ontology = experiment.get("biosample_ontology")
        experiment_ontology_term = (
            experiment_ontology.get("term_name")
            if isinstance(experiment_ontology, dict) else None
        )
        lab = experiment.get("lab")
        lab_title = lab.get("title") if isinstance(lab, dict) else None
        lab_id = lab.get("@id") if isinstance(lab, dict) else None
        institute_name = lab.get("institute_name") if isinstance(lab, dict) else None
        files = experiment.get("files")
        if not isinstance(files, list):
            raise ProbeError(f"{accession}: missing files list")

        target_obj = experiment.get("target")
        target = target_obj.get("label") if isinstance(target_obj, dict) else None
        target_missing = assay == HISTONE_ASSAY and (
            not isinstance(target, str) or not target.strip()
        )
        if target_missing:
            missing["histone_target"] += 1
        if assay != HISTONE_ASSAY:
            target = None

        for file_record in files:
            if not isinstance(file_record, dict):
                raise ProbeError(f"{accession}: malformed file record")
            file_format = file_record.get("file_format")
            if not isinstance(file_format, str):
                missing["file_format"] += 1
                continue
            if file_format != "bigWig" or file_record.get("status") != "released":
                continue
            file_assembly = file_record.get("assembly")
            file_assemblies = _distinct_strings(_as_list(file_assembly))
            if file_assemblies != ["GRCh38"]:
                missing[
                    "missing_file_assembly" if not file_assemblies
                    else "non_grch38_or_ambiguous_bigwig"
                ] += 1
                continue
            file_accession = _required_string(file_record, "accession", context=accession)
            if file_accession in seen_files:
                raise ProbeError(f"duplicate bigWig file accession: {file_accession}")
            seen_files.add(file_accession)
            n_released_bigwig_files += 1
            if target_missing:
                missing["histone_target_bigwigs"] += 1
                continue
            output_type = file_record.get("output_type")
            if not isinstance(output_type, str) or not output_type.strip():
                missing["output_type"] += 1
                continue

            mapped, mapping_issue = _matched_biosamples(file_record, replicates, accession)
            if mapping_issue:
                missing[mapping_issue] += 1
                continue
            group_target = target.strip() if isinstance(target, str) else None
            key = _group_key(assay, group_target, output_type.strip())
            group = groups.setdefault(key, {
                "assay_title": assay,
                "target": group_target,
                "assembly": "GRCh38",
                "output_type": output_type.strip(),
                "n_experiment_accessions": 0,
                "experiment_accessions": set(),
                "n_bigwig_files": 0,
                "total_file_bytes": 0,
                "n_missing_file_size": 0,
                "n_missing_source_lab": 0,
                "n_missing_donor_accession": 0,
                "n_missing_biosample_ontology_term": 0,
                "n_missing_biosample_classification": 0,
                "n_biosample_conflicts": 0,
                "samples": {},
            })
            group["experiment_accessions"].add(accession)
            group["n_bigwig_files"] += 1
            size = file_record.get("file_size")
            if isinstance(size, int) and not isinstance(size, bool) and size >= 0:
                group["total_file_bytes"] += size
            else:
                group["n_missing_file_size"] += 1
            if (
                not isinstance(lab_title, str) or not lab_title.strip()
                or not isinstance(lab_id, str) or not lab_id.strip()
            ):
                group["n_missing_source_lab"] += 1

            for sample in mapped:
                if (
                    sample["biosample_ontology_term"] is None
                    and isinstance(experiment_ontology_term, str)
                ):
                    sample = {
                        **sample,
                        "biosample_ontology_term": experiment_ontology_term,
                    }
                current = group["samples"].get(sample["biosample_accession"])
                new_sample = _sample_entry(
                    sample, accession, file_record,
                    lab_title.strip() if isinstance(lab_title, str) else None,
                    lab_id.strip() if isinstance(lab_id, str) else None,
                    institute_name.strip() if isinstance(institute_name, str) else None,
                )
                if current is None:
                    group["samples"][sample["biosample_accession"]] = new_sample
                else:
                    _merge_sample(current, new_sample)

    rows = []
    n_grouped_bigwig_files = 0
    for key, group in sorted(groups.items(), key=lambda item: tuple(str(v) for v in item[0])):
        samples = list(group.pop("samples").values())
        for sample in samples:
            if sample.get("donor_accession") is None:
                group["n_missing_donor_accession"] += 1
            if (
                sample.get("biosample_ontology_term") is None
                or sample.get("ontology_term_conflict")
            ):
                group["n_missing_biosample_ontology_term"] += 1
            if sample.get("biosample_classification") is None or sample.get("classification_conflict"):
                group["n_missing_biosample_classification"] += 1
            if (
                sample.get("donor_conflict")
                or sample.get("ontology_term_conflict")
                or sample.get("classification_conflict")
            ):
                group["n_biosample_conflicts"] += 1
            sample["n_files"] = len(sample["files"])
            sample["n_experiments"] = len(sample["experiment_accessions"])
            sample.pop("organism", None)
        ontology_terms = sorted({
            sample["biosample_ontology_term"]
            for sample in samples if sample.get("biosample_ontology_term")
        })
        classification_counts = defaultdict(int)
        for sample in samples:
            if sample.get("biosample_classification"):
                classification_counts[sample["biosample_classification"]] += 1
        organ_slims = sorted({
            organ_slim for sample in samples for organ_slim in sample.get("organ_slims", [])
        })
        donor_accessions = sorted({
            sample["donor_accession"] for sample in samples if sample.get("donor_accession")
        })
        source_labs = sorted({
            (
                file["source_lab_title"],
                file["source_lab_id"],
                file["source_institute_name"] or "",
            )
            for sample in samples for file in sample["files"]
            if file.get("source_lab_title") and file.get("source_lab_id")
        })
        group.update({
            "n_experiment_accessions": len(group["experiment_accessions"]),
            "experiment_accessions": sorted(group["experiment_accessions"]),
            "n_distinct_biosample_accessions": len(samples),
            "n_distinct_donor_accessions": len(donor_accessions),
            "n_distinct_biosample_ontology_terms": len(ontology_terms),
            "biosample_ontology_terms": ontology_terms,
            "biosample_classification_counts": dict(sorted(classification_counts.items())),
            "n_distinct_organ_slims": len(organ_slims),
            "organ_slims": organ_slims,
            "n_distinct_source_labs": len(source_labs),
            "source_labs": [
                {"title": title, "id": lab_id, "institute_name": institute}
                for title, lab_id, institute in source_labs
            ],
            "samples": sorted(samples, key=lambda s: s["biosample_accession"]),
            "candidate_status": (
                "METADATA_CANDIDATE"
                if assay != RNA_ASSAY
                and len(samples) >= MIN_BIOSAMPLES
                and len(ontology_terms) >= MIN_BIOSAMPLE_TERMS
                and group["n_missing_biosample_ontology_term"] == 0
                and group["n_missing_biosample_classification"] == 0
                and group["n_biosample_conflicts"] == 0
                else "INCOMPLETE_METADATA"
                if (
                    group["n_missing_biosample_ontology_term"]
                    or group["n_missing_biosample_classification"]
                    or group["n_biosample_conflicts"]
                )
                else "CONTEXT_ONLY" if assay == RNA_ASSAY
                else "BELOW_METADATA_PREFILTER"
            ),
            "n_biological_replicate_observations": sum(
                len(sample["biological_replicate_numbers"]) for sample in samples
            ),
            "n_technical_replicate_observations": sum(
                len(sample["technical_replicate_numbers"]) for sample in samples
            ),
        })
        n_grouped_bigwig_files += group["n_bigwig_files"]
        for sample in samples:
            sample["n_biological_replicate_numbers"] = len(
                sample["biological_replicate_numbers"]
            )
            sample["n_technical_replicate_numbers"] = len(
                sample["technical_replicate_numbers"]
            )
        rows.append(group)

    n_accounted_exclusions = sum(
        count for key, count in missing.items()
        if key in {
            "output_type",
            "histone_target_bigwigs",
            "unmatched_biological_replicates",
            "missing_file_replicate_mapping",
            "pooled_or_unresolved_biosamples",
        }
    )
    if n_grouped_bigwig_files + n_accounted_exclusions != n_released_bigwig_files:
        raise ProbeError(
            f"{expected_assay}: grouped files ({n_grouped_bigwig_files}) plus exclusions "
            f"({n_accounted_exclusions}) do not reconcile to released GRCh38 bigWigs "
            f"({n_released_bigwig_files})"
        )

    return {
        "n_experiments": len(seen_experiments),
        "n_released_grch38_bigwig_files": n_released_bigwig_files,
        "n_unique_bigwig_files": len(seen_files),
        "n_grouped_bigwig_files": n_grouped_bigwig_files,
        "missing_or_excluded_metadata": dict(sorted(missing.items())),
        "groups": rows,
    }


def _get_json(params, *, last_request_time=None):
    if last_request_time is not None:
        remaining = MIN_REQUEST_INTERVAL_SECONDS - (time.monotonic() - last_request_time)
        if remaining > 0:
            time.sleep(remaining)
    url = BASE + "?" + urllib.parse.urlencode(params, doseq=True)
    request = urllib.request.Request(
        url, headers={"Accept": "application/json", "User-Agent": "curl"}
    )
    try:
        with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
            payload = json.loads(response.read().decode("utf-8"))
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, json.JSONDecodeError) as exc:
        raise ProbeError(f"ENCODE metadata request failed for {url}: {exc}") from exc
    if not isinstance(payload, dict):
        raise ProbeError(f"ENCODE response for {url} is not a JSON object")
    return payload, time.monotonic()


def fetch_assay(assay, *, page_size=PAGE_SIZE, get_json=_get_json):
    """Fetch complete assay records via disjoint-enough tissue partitions.

    The ENCODE endpoint's offset parameter is denied by its load balancer (HTTP 403). Instead,
    retrieve each biosample-term partition and reconcile the unique accession union to the base
    query's total. If any partition is too large for one response, refuse rather than truncate.
    """
    params = {
        "type": "Experiment",
        "assay_title": assay,
        "status": "released",
        "assembly": "GRCh38",
        "files.file_format": "bigWig",
        "files.status": "released",
        "files.assembly": "GRCh38",
        "format": "json",
    }
    last_request_time = None
    base_payload, last_request_time = get_json(
        {**params, "limit": 0}, last_request_time=last_request_time
    )
    expected_total = _read_total(base_payload, context=f"{assay} base query")
    facets = base_payload.get("facets")
    if not isinstance(facets, list):
        raise ProbeError(f"{assay}: base query has no facets list for complete partitioning")
    tissue_facet = next(
        (facet for facet in facets
         if isinstance(facet, dict)
         and facet.get("field") == "biosample_ontology.term_name"),
        None,
    )
    terms = tissue_facet.get("terms") if isinstance(tissue_facet, dict) else None
    if not isinstance(terms, list):
        raise ProbeError(f"{assay}: base query has no biosample tissue-term facet")
    term_counts = {}
    for term in terms:
        if not isinstance(term, dict):
            raise ProbeError(f"{assay}: malformed tissue facet term")
        key = term.get("key")
        count = term.get("doc_count")
        if not isinstance(key, str) or not key or not isinstance(count, int) or count < 0:
            raise ProbeError(f"{assay}: malformed tissue facet key/count")
        if key in term_counts:
            raise ProbeError(f"{assay}: duplicate tissue facet term {key!r}")
        if count:
            term_counts[key] = count
    if expected_total and not term_counts:
        raise ProbeError(f"{assay}: no tissue-term partitions for {expected_total} experiments")

    records_by_accession = {}
    for term, facet_count in term_counts.items():
        query = {
            **params,
            "biosample_ontology.term_name": term,
            "limit": page_size,
            "field": list(FIELDS),
        }
        payload, last_request_time = get_json(query, last_request_time=last_request_time)
        total = _read_total(payload, context=f"{assay} tissue partition {term!r}")
        if total != facet_count:
            raise ProbeError(
                f"{assay}: tissue facet {term!r} count {facet_count} != query total {total}"
            )
        if total > page_size:
            raise ProbeError(
                f"{assay}: tissue partition {term!r} has {total} records, over page size "
                f"{page_size}; refusing incomplete results"
            )
        graph = payload.get("@graph")
        if not isinstance(graph, list) or len(graph) != total:
            actual = len(graph) if isinstance(graph, list) else "not a list"
            raise ProbeError(
                f"{assay}: incomplete tissue partition {term!r}; expected {total}, got {actual}"
            )
        for record in graph:
            if not isinstance(record, dict):
                raise ProbeError(f"{assay}: malformed experiment in tissue partition {term!r}")
            accession = record.get("accession")
            if not isinstance(accession, str) or not accession:
                raise ProbeError(f"{assay}: experiment partition record has no accession")
            previous = records_by_accession.get(accession)
            if previous is not None and json.dumps(previous, sort_keys=True) != json.dumps(
                record, sort_keys=True
            ):
                raise ProbeError(f"{assay}: inconsistent duplicate experiment {accession}")
            records_by_accession[accession] = record

    if len(records_by_accession) != expected_total:
        raise ProbeError(
            f"{assay}: tissue partitions yielded {len(records_by_accession)} unique "
            f"experiments, but base query total is {expected_total}"
        )
    return expected_total, list(records_by_accession.values())


def build_artifact(per_assay, *, retrieved_at):
    groups = [group for assay_result in per_assay.values() for group in assay_result["groups"]]
    candidates = [g for g in groups if g["candidate_status"] == "METADATA_CANDIDATE"]
    contextual = [g for g in groups if g["candidate_status"] == "CONTEXT_ONLY"]
    return {
        "record": "encode-regulatory-cohort-probe-v1",
        "date": date.today().isoformat(),
        "retrieved_at_utc": retrieved_at,
        "question": (
            "metadata-only screen for same-assay, same-target, same-assembly biosamples that "
            "could support a later common-locus signal-coverage probe"
        ),
        "api": {
            "base": BASE,
            "query_type": "Experiment",
            "pagination": (
                "tissue-term partitions; every partition total and row count checked, and the "
                "unique accession union reconciled to the base query total"
            ),
            "minimum_request_interval_seconds": MIN_REQUEST_INTERVAL_SECONDS,
        },
        "filters": {
            "assays": list(ASSAYS),
            "experiment_status": "released",
            "experiment_assembly_contains": "GRCh38",
            "file_assembly": "GRCh38",
            "file_format": "bigWig",
            "file_status": "released",
            "histone_grouping": "target.label kept separate",
            "grouping": ["assay_title", "target", "assembly", "output_type"],
            "candidate_prefilter": {
                "minimum_distinct_biosample_accessions": MIN_BIOSAMPLES,
                "minimum_distinct_biosample_ontology_terms": MIN_BIOSAMPLE_TERMS,
            },
        },
        "per_assay": per_assay,
        "rollup": {
            "n_metadata_candidates": len(candidates),
            "metadata_candidates": [
                {
                    "assay_title": g["assay_title"],
                    "target": g["target"],
                    "assembly": g["assembly"],
                    "output_type": g["output_type"],
                    "n_distinct_biosample_accessions": g["n_distinct_biosample_accessions"],
                    "n_distinct_donor_accessions": g["n_distinct_donor_accessions"],
                    "n_distinct_biosample_ontology_terms":
                        g["n_distinct_biosample_ontology_terms"],
                    "biosample_classification_counts": g["biosample_classification_counts"],
                    "n_distinct_organ_slims": g["n_distinct_organ_slims"],
                    "n_distinct_source_labs": g["n_distinct_source_labs"],
                    "total_file_bytes": g["total_file_bytes"],
                    "n_bigwig_files": g["n_bigwig_files"],
                }
                for g in candidates
            ],
            "n_rna_context_groups": len(contextual),
            "overall_status": (
                "METADATA_CANDIDATE" if candidates
                else "INCOMPLETE_METADATA"
                if (
                    any(g["candidate_status"] == "INCOMPLETE_METADATA" for g in groups)
                    or any(
                        per_assay[assay]["missing_or_excluded_metadata"]
                        for assay in per_assay
                    )
                )
                else "NO_METADATA_CANDIDATE"
            ),
            "signal_coverage_status": "UNMEASURED",
        },
        "honest_limits": [
            "METADATA_CANDIDATE is a necessary metadata prefilter only; common-locus signal "
            "coverage, data quality, biological independence, and predictive utility are unmeasured.",
            "A distinct biosample accession is not assumed to be a distinct donor. Donor accessions "
            "and missing donor metadata are counted separately.",
            "Biosample ontology terms can describe cell lines or cell types, not only anatomical "
            "tissues. Classification and organ-slim metadata are shown separately; the term-count "
            "prefilter is not evidence of tissue diversity.",
            "RNA-seq is contextual and cannot qualify as an interchangeable regulatory-region signal.",
            "No bigWig payload was downloaded, no model was trained, and no acceptance bar was changed.",
        ],
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args(argv)
    per_assay = {}
    try:
        for assay in ASSAYS:
            total, experiments = fetch_assay(assay)
            summary = summarize_experiments(experiments, expected_assay=assay)
            if summary["n_experiments"] != total:
                raise ProbeError(
                    f"{assay}: summary count {summary['n_experiments']} != API total {total}"
                )
            summary["api_total_experiments"] = total
            per_assay[assay] = summary
            print(
                f"{assay:22s} experiments={total:>6,} "
                f"released_grch38_bigwigs={summary['n_released_grch38_bigwig_files']:>6,} "
                f"groups={len(summary['groups']):>4}",
                flush=True,
            )
    except ProbeError as exc:
        print(f"REFUSING: {exc}", file=sys.stderr)
        return 3

    artifact = build_artifact(
        per_assay, retrieved_at=datetime.now(timezone.utc).isoformat()
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(artifact, indent=2), encoding="utf-8")
    print(f"\nstatus: {artifact['rollup']['overall_status']}")
    print(f"-> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
