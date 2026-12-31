"""Pins for the oracle-independent conditioning probe."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.conditioning_reaches_output_probe import (  # noqa: E402
    gc, generated_gc_by_band, kmer_profile, profile_distance,
)


def _samples(tmp_path, rows):
    p = tmp_path / "s.tsv"
    p.write_text("target_bin\tsequence\n" + "".join("%d\t%s\n" % r for r in rows), encoding="utf-8")
    return p


def test_gc_counts_both_strands_letters_and_is_case_insensitive():
    assert gc("GGCC") == 1.0
    assert gc("ATAT") == 0.0
    assert gc("ggccatat") == 0.5


def test_generated_gc_by_band_refuses_a_wrong_length_sequence(tmp_path):
    """The 200 bp geometry is the bar's primary geometry; a 198 bp framed shard reaching this
    probe would silently compare a different object."""
    p = _samples(tmp_path, [(0, "ACGT" * 49 + "AC")])      # 198 bp
    with pytest.raises(SystemExit, match="198 bp"):
        generated_gc_by_band(p)


def test_generated_gc_by_band_refuses_a_wrong_header(tmp_path):
    p = tmp_path / "s.tsv"
    p.write_text("bin\tseq\n0\t%s\n" % ("ACGT" * 50), encoding="utf-8")
    with pytest.raises(SystemExit, match="header"):
        generated_gc_by_band(p)


def test_the_span_is_top_band_minus_bottom_band(tmp_path):
    p = _samples(tmp_path, [(0, "AT" * 100), (0, "AT" * 100),
                            (4, "GC" * 100), (4, "GC" * 100)])
    g = generated_gc_by_band(p)
    assert g["span"] == pytest.approx(1.0)
    assert g["by_band"][0]["mean_gc"] == pytest.approx(0.0)


def test_an_INVERTED_gradient_reports_a_negative_span(tmp_path):
    """The sign is the whole point of one of the pre-registered readings, so it must survive."""
    p = _samples(tmp_path, [(0, "GC" * 100), (4, "AT" * 100)])
    assert generated_gc_by_band(p)["span"] == pytest.approx(-1.0)


def test_kmer_profile_skips_windows_with_non_ACGT():
    prof = kmer_profile(["ACGTN"], 2)
    assert set(prof) == {"AC", "CG", "GT"}        # GN and the N window are dropped
    assert sum(prof.values()) == pytest.approx(1.0)


def test_profile_distance_is_zero_for_identical_and_one_for_disjoint():
    a = kmer_profile(["ACACAC"], 2)
    assert profile_distance(a, a) == pytest.approx(0.0)
    b = kmer_profile(["GTGTGT"], 2)
    assert profile_distance(a, b) == pytest.approx(1.0)


def test_profile_distance_is_symmetric_and_bounded():
    a, b = kmer_profile(["ACGTACGT"], 2), kmer_profile(["AAAACCCC"], 2)
    d = profile_distance(a, b)
    assert d == pytest.approx(profile_distance(b, a))
    assert 0.0 <= d <= 1.0
