"""The CDS-capacity kernel's grading rule, tested on the ground rather than on a GPU.

The verdict is the deliverable. These drive it with synthetic per-seed arms so every branch of the
frozen bar is exercised -- in particular the branch where the gap narrows but the FRAME-SHIFT CONTROL
does not separate, which must read NO_FRAME_CAPACITY because the apparent gain is composition.
"""
from __future__ import annotations

import importlib.util
import sys

import pytest

SPEC = importlib.util.spec_from_file_location(
    "_cds_kernel_tpl", "scripts/kaggle/cds_capacity_kernel_template.py")
K = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = K
SPEC.loader.exec_module(K)


def _arms(real_gaps, ctrl_gaps):
    """Build the kernel's own arm records. `gap` is model minus its OWN seed-matched null."""
    out = []
    for i, g in enumerate(real_gaps):
        out.append({"arm": "finetuned", "natural_set": "cds", "seed": 7 + i,
                    "result": {"model": {K.PRIMARY_MODE: 0.60 + g}, "null": {K.PRIMARY_MODE: 0.60}}})
    for i, g in enumerate(ctrl_gaps):
        out.append({"arm": "finetuned", "natural_set": "cds_frameshift1", "seed": 7 + i,
                    "result": {"model": {K.PRIMARY_MODE: 0.60 + g}, "null": {K.PRIMARY_MODE: 0.60}}})
    return out


def _verdict(real_gaps, ctrl_gaps):
    K.STATE["arms"] = _arms(real_gaps, ctrl_gaps)
    K.STATE.pop("verdict", None)
    K.step7_verdict()
    return K.STATE["verdict"]


def test_fewer_than_five_seeds_is_underpowered_not_negative():
    assert _verdict([-0.1] * 4, [0.3] * 4) == "INDETERMINATE_UNDERPOWERED"


def test_no_arms_at_all_is_underpowered():
    assert _verdict([], []) == "INDETERMINATE_UNDERPOWERED"


def test_beating_the_null_with_a_separating_control_is_the_win():
    assert _verdict([-0.05] * 5, [0.40] * 5) == "FRAME_CAPACITY_DEMONSTRATED"


def test_narrowed_but_not_beaten_with_a_separating_control_is_partial():
    # promoter arm gap is 0.11855; 0.04 is well under half of it, and the control is far worse
    assert _verdict([0.04] * 5, [0.45] * 5) == "PARTIAL_FRAME_SIGNAL"


def test_narrowed_but_the_control_does_not_separate_is_not_frame():
    """THE CONTROL DOING ITS JOB: an equal control means the gain is composition, not frame."""
    assert _verdict([0.04] * 5, [0.04] * 5) == "NO_FRAME_CAPACITY"


def test_beating_the_null_without_a_separating_control_is_still_not_frame():
    assert _verdict([-0.05] * 5, [-0.05] * 5) == "NO_FRAME_CAPACITY"


def test_no_narrowing_is_negative():
    assert _verdict([0.12] * 5, [0.45] * 5) == "NO_FRAME_CAPACITY"


def test_a_control_within_the_per_seed_spread_does_not_count_as_separating():
    """A separation smaller than the arm's own seed spread is not a separation."""
    noisy = [-0.20, -0.10, 0.00, 0.10, 0.20]      # spread 0.40, mean 0.0
    assert _verdict(noisy, [0.10] * 5) == "NO_FRAME_CAPACITY"


def test_the_summary_reports_per_seed_gaps_and_the_seed_matched_framing():
    _verdict([0.01, 0.02, 0.03, 0.04, 0.05], [0.40] * 5)
    s = K.STATE["summary"]["finetuned/cds"]
    assert s["n_seeds"] == 5
    assert s["per_seed_gap"] == [0.01, 0.02, 0.03, 0.04, 0.05]
    assert s["mean_gap"] == pytest.approx(0.03)
    assert s["spread"] == pytest.approx(0.04)
    assert "seed-matched" in s["note"]


def test_the_primary_mode_is_the_frame_sensitive_one():
    """kmer and both cannot see a frame shift; grading on either would be invalid."""
    assert K.PRIMARY_MODE == "codon"
    assert "codon" in K.MODES


def test_the_frozen_geometry_is_codon_aligned():
    assert K.CONTEXT % 3 == 0, "a non-multiple-of-3 prompt starts the continuation mid-codon"
    assert K.LENGTH % 3 == 0
    assert len(K.SEEDS) >= 5, "the bar requires at least five seeds"


def test_honest_limits_survive_into_the_artifact():
    _verdict([0.01] * 5, [0.40] * 5)
    joined = " ".join(K.STATE["honest_limits"]).lower()
    # NOT "frame-blind" -- that claim was measured and refuted (kmer/both score HIGHER on a
    # frame-PRESERVING rotation). What must survive is the CORRECTED limit, so this test keeps
    # asserting that the mode caveat reaches the artifact while no longer demanding the false form.
    assert "frame-insensitive" in joined and "artifact-sensitive" in joined
    # The ASSERTION form must be gone, not the word: retracting a claim requires naming it, and the
    # corrected limit says "NOT frame-blind" on purpose. Banning the substring would forbid the
    # retraction along with the claim.
    assert "frame-blind by construction" not in joined
    assert "mode_audit_2026-12-08" in joined
    assert "not enough data" in joined
    assert "strain level" in joined
