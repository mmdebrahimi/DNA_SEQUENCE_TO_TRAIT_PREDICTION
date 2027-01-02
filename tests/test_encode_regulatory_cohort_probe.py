"""Offline tests for the metadata-only ENCODE regulatory cohort probe."""
from __future__ import annotations

import pytest

from scripts import encode_regulatory_cohort_probe as probe


def _replicate(biosample, tissue, donor, *, bio=1, tech=1, organism="Homo sapiens",
               classification="primary cell", organ_slims=None):
    if organ_slims is None:
        organ_slims = [tissue] if tissue else []
    return {
        "biological_replicate_number": bio,
        "technical_replicate_number": tech,
        "library": {
            "biosample": {
                "accession": biosample,
                "organism": {"scientific_name": organism},
                "biosample_ontology": {
                    "term_name": tissue,
                    "classification": classification,
                    "organ_slims": organ_slims,
                } if tissue else {},
                "donor": {"accession": donor} if donor else {},
            }
        },
    }


def _file(accession, *, bio_reps=None, fmt="bigWig", status="released",
          output_type="signal p-value", size=100, assembly="GRCh38"):
    row = {
        "accession": accession,
        "file_format": fmt,
        "status": status,
        "assembly": assembly,
        "output_type": output_type,
        "file_size": size,
        "href": f"/files/{accession}/@@download/{accession}.bigWig",
        "md5sum": "abc",
        "technical_replicates": ["1"],
    }
    if bio_reps is not None:
        row["biological_replicates"] = bio_reps
    return row


def _experiment(accession, biosample, tissue="liver", donor="D1", *, assay="DNase-seq",
                target=None, reps=None, files=None, assembly="GRCh38",
                organism="Homo sapiens", lab_title="Lab A", lab_id="/labs/LA/"):
    if reps is None:
        reps = [_replicate(biosample, tissue, donor, organism=organism)]
    return {
        "accession": accession,
        "assay_title": assay,
        "assembly": [assembly],
        "biosample_ontology": {"term_name": tissue},
        "target": {"label": target} if target else None,
        "lab": {"title": lab_title, "@id": lab_id, "institute_name": "Institute A"},
        "replicates": reps,
        "files": files if files is not None else [_file(f"F-{accession}", bio_reps=[1])],
    }


def test_candidate_counts_distinct_biosamples_and_keeps_donors_replicates_and_sizes():
    experiments = []
    for i in range(30):
        tissue = "liver" if i < 15 else "lung"
        donor = f"D-{i // 2}"  # 30 biosamples, only 15 donors
        experiments.append(_experiment(
            f"E-{i}", f"BS-{i}", tissue, donor,
            lab_title=f"Lab {i % 2}",
            lab_id=f"/labs/L{i % 2}/",
            files=[
                _file(f"F-{i}-1", bio_reps=[1], size=100),
                _file(f"F-{i}-2", bio_reps=[1], size=200),
            ],
        ))

    summary = probe.summarize_experiments(experiments, expected_assay="DNase-seq")
    group = summary["groups"][0]
    assert group["candidate_status"] == "METADATA_CANDIDATE"
    assert group["n_distinct_biosample_accessions"] == 30
    assert group["n_distinct_donor_accessions"] == 15
    assert group["n_distinct_biosample_ontology_terms"] == 2
    assert group["biosample_classification_counts"] == {"primary cell": 30}
    assert group["n_distinct_organ_slims"] == 2
    assert group["n_distinct_source_labs"] == 2
    assert group["n_bigwig_files"] == 60
    assert group["total_file_bytes"] == 9000
    assert group["samples"][0]["n_files"] == 2
    assert group["samples"][0]["files"][0]["source_lab_title"] in {"Lab 0", "Lab 1"}
    assert group["samples"][0]["files"][0]["source_lab_id"] in {
        "/labs/L0/", "/labs/L1/"
    }
    assert group["samples"][0]["biological_replicate_numbers"] == ["1"]


def test_fewer_than_thirty_biosamples_cannot_qualify():
    experiments = [
        _experiment(f"E-{i}", f"BS-{i}", "liver" if i < 15 else "lung", f"D-{i}")
        for i in range(29)
    ]
    group = probe.summarize_experiments(
        experiments, expected_assay="DNase-seq"
    )["groups"][0]
    assert group["n_distinct_biosample_accessions"] == 29
    assert group["candidate_status"] == "BELOW_METADATA_PREFILTER"


def test_technical_replicate_rows_do_not_duplicate_one_biosample_or_file():
    replicates = [
        _replicate("BS-1", "liver", "D-1", bio=1, tech=1),
        _replicate("BS-1", "liver", "D-1", bio=1, tech=2),
    ]
    experiment = _experiment(
        "E-1", "BS-1", reps=replicates,
        files=[_file("F-1", bio_reps=["1"])],
    )
    group = probe.summarize_experiments(
        [experiment], expected_assay="DNase-seq"
    )["groups"][0]

    assert group["n_bigwig_files"] == 1
    assert group["n_distinct_biosample_accessions"] == 1
    sample = group["samples"][0]
    assert sample["n_files"] == 1
    assert sample["technical_replicate_numbers"] == ["1", "2"]


def test_histone_targets_and_output_types_are_separate_groups():
    experiments = [
        _experiment("E-1", "BS-1", assay="Histone ChIP-seq", target="H3K27ac",
                    files=[_file("F-1", bio_reps=[1], output_type="signal p-value")]),
        _experiment("E-2", "BS-2", assay="Histone ChIP-seq", target="H3K4me3",
                    files=[_file("F-2", bio_reps=[1], output_type="fold change over control")]),
    ]
    groups = probe.summarize_experiments(
        experiments, expected_assay="Histone ChIP-seq"
    )["groups"]

    assert {(g["target"], g["output_type"]) for g in groups} == {
        ("H3K27ac", "signal p-value"),
        ("H3K4me3", "fold change over control"),
    }


def test_missing_histone_target_files_are_reported_and_file_counts_reconcile():
    experiment = _experiment(
        "E-1", "BS-1", assay="Histone ChIP-seq",
        files=[_file("F-1", bio_reps=[1])],
    )
    summary = probe.summarize_experiments(
        [experiment], expected_assay="Histone ChIP-seq"
    )
    assert summary["n_released_grch38_bigwig_files"] == 1
    assert summary["n_grouped_bigwig_files"] == 0
    assert summary["missing_or_excluded_metadata"] == {
        "histone_target": 1,
        "histone_target_bigwigs": 1,
    }


def test_pooled_file_is_not_counted_as_independent_biosample_tracks():
    experiment = _experiment(
        "E-1", "BS-1", reps=[
            _replicate("BS-1", "liver", "D-1", bio=1),
            _replicate("BS-2", "lung", "D-2", bio=2),
        ],
        files=[_file("F-pool", bio_reps=[1, 2])],
    )
    summary = probe.summarize_experiments([experiment], expected_assay="DNase-seq")

    assert summary["groups"] == []
    assert summary["missing_or_excluded_metadata"]["pooled_or_unresolved_biosamples"] == 1


def test_released_bigwigs_only_and_missing_donors_are_explicit():
    experiment = _experiment(
        "E-1", "BS-1", donor=None,
        files=[
            _file("F-good", bio_reps=[1]),
            _file("F-unreleased", bio_reps=[1], status="in progress"),
            _file("F-bam", bio_reps=[1], fmt="bam"),
        ],
    )
    group = probe.summarize_experiments(
        [experiment], expected_assay="DNase-seq"
    )["groups"][0]

    assert group["n_bigwig_files"] == 1
    assert group["n_missing_donor_accession"] == 1
    assert group["n_distinct_donor_accessions"] == 0


def test_missing_source_lab_is_counted():
    experiment = _experiment("E-1", "BS-1")
    experiment["lab"] = None
    group = probe.summarize_experiments(
        [experiment], expected_assay="DNase-seq"
    )["groups"][0]
    assert group["n_missing_source_lab"] == 1
    assert group["n_distinct_source_labs"] == 0


def test_mixed_experiment_assemblies_are_filtered_at_the_file_level():
    experiment = _experiment(
        "E-1", "BS-1",
        files=[
            _file("F-grch38", bio_reps=[1], assembly="GRCh38", size=120),
            _file("F-hg19", bio_reps=[1], assembly="hg19", size=300),
        ],
    )
    experiment["assembly"] = ["hg19", "GRCh38"]
    group = probe.summarize_experiments(
        [experiment], expected_assay="DNase-seq"
    )["groups"][0]

    assert group["n_bigwig_files"] == 1
    assert group["total_file_bytes"] == 120
    assert group["assembly"] == "GRCh38"


def test_missing_biosample_classification_prevents_candidate_claim():
    experiments = [
        _experiment(
            f"E-{i}", f"BS-{i}", "liver" if i < 15 else "lung", f"D-{i}",
            reps=[_replicate(
                f"BS-{i}", "liver" if i < 15 else "lung", f"D-{i}",
                classification=None,
            )],
        )
        for i in range(30)
    ]
    group = probe.summarize_experiments(
        experiments, expected_assay="DNase-seq"
    )["groups"][0]
    assert group["candidate_status"] == "INCOMPLETE_METADATA"
    assert group["n_missing_biosample_classification"] == 30


def test_rna_is_context_only_even_when_it_meets_the_count_prefilter():
    experiments = [
        _experiment(f"E-{i}", f"BS-{i}", "liver" if i < 15 else "lung",
                    f"D-{i}", assay="total RNA-seq")
        for i in range(30)
    ]
    group = probe.summarize_experiments(
        experiments, expected_assay="total RNA-seq"
    )["groups"][0]
    assert group["n_distinct_biosample_accessions"] == 30
    assert group["candidate_status"] == "CONTEXT_ONLY"


def test_incomplete_or_wrong_experiment_metadata_refuses():
    experiment = _experiment("E-1", "BS-1")
    experiment["assembly"] = ["hg19"]
    with pytest.raises(probe.ProbeError, match="query returned no GRCh38"):
        probe.summarize_experiments([experiment], expected_assay="DNase-seq")


def test_duplicate_bigwig_accession_refuses():
    experiment = _experiment(
        "E-1", "BS-1",
        files=[
            _file("F-duplicate", bio_reps=[1]),
            _file("F-duplicate", bio_reps=[1]),
        ],
    )
    with pytest.raises(probe.ProbeError, match="duplicate bigWig file accession"):
        probe.summarize_experiments([experiment], expected_assay="DNase-seq")


def test_fetch_assay_reconciles_tissue_partitions_to_base_total():
    calls = []

    def fake_get(params, *, last_request_time=None):
        if params["limit"] == 0:
            calls.append("base")
            return {
                "total": 3,
                "@graph": [],
                "facets": [{
                    "field": "biosample_ontology.term_name",
                    "terms": [
                        {"key": "liver", "doc_count": 2},
                        {"key": "lung", "doc_count": 1},
                    ],
                }],
            }, 0.0
        term = params["biosample_ontology.term_name"]
        calls.append(term)
        records = {
            "liver": [{"accession": "E-1"}, {"accession": "E-2"}],
            "lung": [{"accession": "E-3"}],
        }[term]
        return {"total": len(records), "@graph": records}, 0.0

    total, records = probe.fetch_assay("DNase-seq", page_size=2, get_json=fake_get)
    assert total == 3
    assert [r["accession"] for r in records] == ["E-1", "E-2", "E-3"]
    assert calls == ["base", "liver", "lung"]


def test_fetch_assay_refuses_incomplete_partition_and_oversized_partition():
    def fake_get(params, *, last_request_time=None):
        if params["limit"] == 0:
            return {
                "total": 2,
                "facets": [{
                    "field": "biosample_ontology.term_name",
                    "terms": [{"key": "liver", "doc_count": 2}],
                }],
            }, 0.0
        return {"total": 2, "@graph": [{"accession": "E-1"}]}, 0.0

    with pytest.raises(probe.ProbeError, match="incomplete tissue partition"):
        probe.fetch_assay("DNase-seq", page_size=2, get_json=fake_get)

    def too_large(params, *, last_request_time=None):
        if params["limit"] == 0:
            return {
                "total": 3,
                "facets": [{
                    "field": "biosample_ontology.term_name",
                    "terms": [{"key": "liver", "doc_count": 3}],
                }],
            }, 0.0
        return {"total": 3, "@graph": []}, 0.0

    with pytest.raises(probe.ProbeError, match="over page size"):
        probe.fetch_assay("DNase-seq", page_size=2, get_json=too_large)


def test_fetch_assay_refuses_partition_count_mismatch_and_inconsistent_duplicates():
    def count_mismatch(params, *, last_request_time=None):
        if params["limit"] == 0:
            return {
                "total": 1,
                "facets": [{
                    "field": "biosample_ontology.term_name",
                    "terms": [{"key": "liver", "doc_count": 1}],
                }],
            }, 0.0
        return {"total": 2, "@graph": [{"accession": "E-1"}, {"accession": "E-2"}]}, 0.0

    with pytest.raises(probe.ProbeError, match="facet .* count .* != query total"):
        probe.fetch_assay("DNase-seq", get_json=count_mismatch)

    def inconsistent_duplicate(params, *, last_request_time=None):
        if params["limit"] == 0:
            return {
                "total": 1,
                "facets": [{
                    "field": "biosample_ontology.term_name",
                    "terms": [
                        {"key": "liver", "doc_count": 1},
                        {"key": "liver culture", "doc_count": 1},
                    ],
                }],
            }, 0.0
        term = params["biosample_ontology.term_name"]
        return {
            "total": 1,
            "@graph": [{"accession": "E-1", "term": term}],
        }, 0.0

    with pytest.raises(probe.ProbeError, match="inconsistent duplicate"):
        probe.fetch_assay("DNase-seq", get_json=inconsistent_duplicate)


def test_artifact_labels_candidate_as_metadata_only_and_signal_coverage_unmeasured():
    artifact = probe.build_artifact(
        {"DNase-seq": {"groups": [{
            "assay_title": "DNase-seq",
            "target": None,
            "assembly": "GRCh38",
            "output_type": "signal p-value",
            "candidate_status": "METADATA_CANDIDATE",
            "n_distinct_biosample_accessions": 30,
            "n_distinct_donor_accessions": 20,
            "n_distinct_tissue_terms": 2,
            "n_distinct_biosample_ontology_terms": 2,
            "biosample_classification_counts": {"primary cell": 30},
            "n_distinct_organ_slims": 2,
            "n_distinct_source_labs": 1,
            "total_file_bytes": 1000,
            "n_bigwig_files": 30,
        }]}},
        retrieved_at="2026-11-27T00:00:00+00:00",
    )
    assert artifact["rollup"]["overall_status"] == "METADATA_CANDIDATE"
    assert artifact["rollup"]["signal_coverage_status"] == "UNMEASURED"
    assert "biological independence" in artifact["honest_limits"][0]
