"""Offline tests for the bounded ENCODE H3K27ac remote-read kernel."""

from __future__ import annotations

import pytest

from scripts.kaggle import encode_h3k27ac_signal_probe as probe


def test_manifest_has_30_unique_donor_biosample_and_file_accessions():
    probe.validate_manifest()
    assert len(probe.TRACKS) == 30
    assert len({track["donor_accession"] for track in probe.TRACKS}) == 30
    assert len({track["biosample_accession"] for track in probe.TRACKS}) == 30
    assert len({track["file_accession"] for track in probe.TRACKS}) == 30
    assert len({slim for track in probe.TRACKS for slim in track["organ_slims"]}) == 35
    assert len({track["tissue_term"] for track in probe.TRACKS}) == 23


def test_bins_cover_a_chromosome_without_gaps_or_overlap():
    bins = probe.build_bin_intervals("chr1", 101, 8)
    assert bins[0][0] == 0
    assert bins[-1][1] == 101
    assert all(left[1] == right[0] for left, right in zip(bins[:-1], bins[1:], strict=True))
    assert all(start < end for start, end in bins)


@pytest.mark.parametrize(
    ("status", "header", "expected"),
    [
        (206, "bytes 0-65535/875835758", 875835758),
        (200, "bytes 0-65535/875835758", None),
        (206, "bytes 0-65534/875835758", None),
        (206, None, None),
    ],
)
def test_content_range_must_match_requested_range(status, header, expected):
    if expected is None:
        with pytest.raises(probe.ProbeError):
            probe.parse_content_range(status, header, start=0, end=65535)
    else:
        result = probe.parse_content_range(status, header, start=0, end=65535)
        assert result["file_size_bytes"] == expected


def test_summary_distinguishes_nonzero_values_from_absent_bins():
    summary = probe.summarize_values([None, 0.0, 0.5, float("nan")])
    assert summary == {
        "n_bins": 4,
        "n_finite_values": 2,
        "n_nonzero_means": 1,
    }
    assert probe.normalized_value(float("nan")) is None


def test_manifest_rejects_duplicate_donor():
    tracks = list(probe.TRACKS)
    tracks[-1] = {
        **tracks[-1],
        "donor_accession": tracks[0]["donor_accession"],
    }
    with pytest.raises(probe.ProbeError, match="repeats donor_accession"):
        probe.validate_manifest(tuple(tracks))
