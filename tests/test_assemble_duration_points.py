"""The duration-curve assembler: anchor provenance and the geometry gate."""
from __future__ import annotations

import pytest

from scripts.assemble_duration_points import (
    ANCHOR_STEP, ORACLE_K, AssemblyRefused, check_geometry, median_distance_at_k, read_anchor,
    se_from_sd,
)


def test_se_is_the_sd_divided_by_root_n_not_the_sd():
    """The spread artifacts publish the SD ACROSS draws; the curve compares MEANS. Quoting the
    SD as the error bar would inflate every interval by sqrt(8) = 2.83x and could make a real
    difference look like noise."""
    assert se_from_sd(0.0308, 8) == pytest.approx(0.010889, abs=1e-6)
    assert se_from_sd(0.0308, 8) < 0.0308


def test_se_refuses_zero_draws_rather_than_dividing_by_zero():
    with pytest.raises(AssemblyRefused):
        se_from_sd(0.03, 0)


def test_the_anchor_reproduces_its_committed_numbers():
    """Read from the artifacts, never retyped. If this drifts, the anchor's provenance broke."""
    a = read_anchor()
    assert a["rho"] == 0.0631
    assert a["sd"] == 0.0308
    assert a["n_draws"] == 8
    assert a["se"] == 0.0109
    assert a["n_per_band_each_side"] == 1920


def test_the_anchor_distance_is_the_n1920_one_not_the_n600_one():
    """Run A has TWO published distances -- 2.021 at n=1920 and 1.40 at n=600. The checkpoints
    are scored by the script that derives n=1920, so the n=600 figure would put an
    incommensurable point on the trend."""
    a = read_anchor()
    assert a["ratio"] == 2.021
    assert a["ratio"] != 1.40
    assert a["distance"] == pytest.approx(0.11378, abs=1e-5)


def test_distance_is_read_at_the_oracles_own_order():
    """k=1 and k=4 rows exist in the same record; reading the wrong one answers a different
    question than the oracle asks."""
    assert ORACLE_K == 6
    rec = {"n_per_band_each_side": 100, "by_order": [
        {"k": 1, "median_ratio": 6.2, "by_band": [{"distance": 0.9}]},
        {"k": 6, "median_ratio": 2.0, "by_band": [{"distance": 0.1}, {"distance": 0.3}]},
    ]}
    d, r, n = median_distance_at_k(rec)
    assert (d, r, n) == (pytest.approx(0.2), 2.0, 100)


def test_a_record_without_its_derived_n_is_REFUSED_not_assumed_to_match():
    """A missing geometry is unknown, not equal. Defaulting would silently admit the exact
    mismatch the gate exists to catch."""
    rec = {"by_order": [{"k": 6, "median_ratio": 2.0, "by_band": [{"distance": 0.1}]}]}
    with pytest.raises(AssemblyRefused):
        median_distance_at_k(rec)


def test_a_record_missing_the_oracle_k_row_is_refused():
    rec = {"n_per_band_each_side": 10, "by_order": [{"k": 4, "median_ratio": 4.0,
                                                    "by_band": [{"distance": 0.5}]}]}
    with pytest.raises(AssemblyRefused):
        median_distance_at_k(rec)


def test_geometry_gate_passes_when_every_n_matches_the_anchor():
    pts = {ANCHOR_STEP: {"n_per_band_each_side": 1920},
           54000: {"n_per_band_each_side": 1920},
           108000: {"n_per_band_each_side": 1920}}
    assert check_geometry(pts) == []


def test_geometry_gate_names_a_seven_draw_checkpoint():
    """The concrete failure: one lost draw makes n 1680, the ratio shifts for a bookkeeping
    reason, and the secondary would report 'distance moved' on a win that did not happen."""
    pts = {ANCHOR_STEP: {"n_per_band_each_side": 1920},
           54000: {"n_per_band_each_side": 1920},
           72000: {"n_per_band_each_side": 1680}}
    assert check_geometry(pts) == [72000]


def test_geometry_gate_is_equality_not_a_tolerance():
    """n is a count. A 'close enough' n is a different measurement, not a noisy one."""
    pts = {ANCHOR_STEP: {"n_per_band_each_side": 1920},
           54000: {"n_per_band_each_side": 1919}}
    assert check_geometry(pts) == [54000]
