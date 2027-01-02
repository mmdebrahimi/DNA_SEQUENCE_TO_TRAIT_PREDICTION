"""The local multi-mode re-grader, driven on synthetic stored arms.

The load-bearing test is the band-disagreement one. The kernel compares a BETWEEN-ARM difference
against a ONE-ARM spread, which is the first entry in the frozen bar's own anti_patterns list. A test
that merely ran the recomputation would pass whether or not the two bands could ever differ, so one
case is constructed where they DO differ -- and it is the realistic positively-correlated case.
"""
from __future__ import annotations

import pytest

from scripts.glm_cds_capacity_regrade import (
    base_anchor,
    RATIFIED_PRIMARY_MODE, load_kernel, modes_present, paired_control_band, regrade,
)

NULL = 0.60


def _arm(natural_set, seed, gap, modes=("codon",), arm="finetuned"):
    return {"arm": arm, "natural_set": natural_set, "seed": seed,
            "result": {"model": {m: NULL + gap for m in modes},
                       "null": {m: NULL for m in modes}}}


def _run(real_gaps, ctrl_gaps, modes=("codon",), seeds=(7, 11, 13, 17, 19)):
    arms = [_arm("cds", seeds[i], g, modes) for i, g in enumerate(real_gaps)]
    arms += [_arm("cds_frameshift1", seeds[i], g, modes) for i, g in enumerate(ctrl_gaps)]
    return {"arms": arms, "verdict": "IGNORED", "verdict_inputs": {"primary_mode": "codon"}}


def test_refuses_with_no_arms():
    rep = regrade({"arms": []})
    assert rep["refused"]
    assert not rep["by_mode"]


def test_refuses_when_no_mode_carries_both_model_and_null():
    arms = [{"arm": "finetuned", "natural_set": "cds", "seed": 7,
             "result": {"model": {"codon": 0.7}}}]          # null absent
    rep = regrade({"arms": arms})
    assert rep["refused"]


def test_modes_present_does_not_invent_absent_modes():
    arms = _run([0.0] * 5, [0.3] * 5, modes=("codon", "both"))["arms"]
    assert modes_present(arms) == ["both", "codon"]
    assert "kmer" not in modes_present(arms)


def test_grades_every_present_mode_independently():
    res = _run([-0.05] * 5, [0.40] * 5, modes=("kmer", "both", "codon"))
    rep = regrade(res)
    assert set(rep["by_mode"]) == {"kmer", "both", "codon"}
    for mode in ("kmer", "both", "codon"):
        assert rep["by_mode"][mode]["verdict_admissible"] == "FRAME_CAPACITY_DEMONSTRATED"


def test_a_mode_can_disagree_with_another_mode():
    """Different per-mode numbers must be able to produce different verdicts."""
    arms = []
    for i, s in enumerate((7, 11, 13, 17, 19)):
        arms.append({"arm": "finetuned", "natural_set": "cds", "seed": s,
                     "result": {"model": {"codon": NULL - 0.05, "both": NULL + 0.30},
                                "null": {"codon": NULL, "both": NULL}}})
        arms.append({"arm": "finetuned", "natural_set": "cds_frameshift1", "seed": s,
                     "result": {"model": {"codon": NULL + 0.40, "both": NULL + 0.30},
                                "null": {"codon": NULL, "both": NULL}}})
    rep = regrade({"arms": arms})
    assert rep["by_mode"]["codon"]["verdict_admissible"] == "FRAME_CAPACITY_DEMONSTRATED"
    assert rep["by_mode"]["both"]["verdict_admissible"] == "NO_FRAME_CAPACITY"


def test_paired_band_is_zero_spread_when_the_control_tracks_the_real_arm():
    arms = _run([0.00, 0.10, 0.20, 0.30, 0.40], [0.10, 0.20, 0.30, 0.40, 0.50])["arms"]
    band = paired_control_band(arms, "codon")
    assert band["n_paired"] == 5
    assert band["mean"] == pytest.approx(0.10, abs=1e-9)
    assert band["spread"] == pytest.approx(0.0, abs=1e-9)
    assert band["separates_paired"] is True


def test_paired_band_refuses_rather_than_fabricating_when_no_seed_is_shared():
    arms = [_arm("cds", 7, 0.1), _arm("cds_frameshift1", 99, 0.4)]
    band = paired_control_band(arms, "codon")
    assert band["n_paired"] == 0
    assert "separates_paired" not in band


def test_BAND_DISAGREEMENT_FIRES_on_the_correlated_case():
    """NON-VACUITY: the kernel's one-arm band and the bar-compliant paired band must be able to differ.

    Arms rise together across seeds, so each arm's own spread is 0.40 while the PAIRED difference is a
    constant 0.10. The kernel demands 0.10 > 0.40 and says the control does not separate; the paired
    rule sees a perfectly consistent 0.10 separation. With seed-matched arms the kernel is therefore
    CONSERVATIVE here -- it under-reports separation, biasing toward NO_FRAME_CAPACITY.
    """
    res = _run([0.00, 0.10, 0.20, 0.30, 0.40], [0.10, 0.20, 0.30, 0.40, 0.50])
    rep = regrade(res)
    d = rep["by_mode"]["codon"]
    assert d["control_separates_one_arm_band"] is False
    assert d["paired_control_band"]["separates_paired"] is True
    assert rep["band_disagreements"], "the disagreement check must fire on this case"
    assert rep["band_disagreements"][0]["mode"] == "codon"


def test_regrade_restores_the_kernels_global_primary_mode():
    K = load_kernel()
    before = K.PRIMARY_MODE
    regrade(_run([0.0] * 5, [0.3] * 5, modes=("kmer", "both", "codon")))
    assert load_kernel().PRIMARY_MODE == before


def test_underpowered_propagates_per_mode():
    rep = regrade(_run([-0.1] * 4, [0.3] * 4))
    assert rep["by_mode"]["codon"]["verdict_admissible"] == "INDETERMINATE_UNDERPOWERED"


def test_reports_the_absent_noise_ceiling_and_the_overstated_honest_limit():
    rep = regrade(_run([0.0] * 5, [0.3] * 5))
    assert "CANNOT be computed" in rep["no_in_run_noise_ceiling"]
    assert "not blind" in rep["emitted_honest_limit_overstates"]


def test_codon_is_the_ratified_primary_and_is_flagged_as_such():
    rep = regrade(_run([0.0] * 5, [0.3] * 5, modes=("kmer", "both", "codon")))
    assert RATIFIED_PRIMARY_MODE == "codon"
    assert rep["ratified_primary_mode"] == "codon"
    assert rep["by_mode"]["codon"]["is_ratified_primary"] is True
    assert rep["by_mode"]["both"]["is_ratified_primary"] is False


def test_PARTIAL_FRAME_SIGNAL_IS_WITHHELD_in_codon_but_reported_in_both():
    """NON-VACUITY for the amendment: the withholding must actually fire, and only off-incumbent.

    PROMOTER_ARM_GAP is a 'both' number, so a PARTIAL_FRAME_SIGNAL in codon rests on a
    cross-instrument narrowing threshold and must be withheld; the identical numbers in 'both'
    stay reportable. A gap of 0.04 is under half of 0.11855 and the control separates widely.
    """
    arms = []
    for s_ in (7, 11, 13, 17, 19):
        arms.append({"arm": "finetuned", "natural_set": "cds", "seed": s_,
                     "result": {"model": {"codon": NULL + 0.04, "both": NULL + 0.04},
                                "null": {"codon": NULL, "both": NULL}}})
        arms.append({"arm": "finetuned", "natural_set": "cds_frameshift1", "seed": s_,
                     "result": {"model": {"codon": NULL + 0.45, "both": NULL + 0.45},
                                "null": {"codon": NULL, "both": NULL}}})
    rep = regrade({"arms": arms})
    codon, both = rep["by_mode"]["codon"], rep["by_mode"]["both"]
    assert codon["verdict_raw"] == "PARTIAL_FRAME_SIGNAL"
    assert codon["verdict_admissible"] == "WITHHELD_CROSS_MODE_NARROWING"
    assert "measured in 'both'" in codon["withheld_why"]
    # identical numbers, but 'both' IS the incumbent's mode, so it stays reportable
    assert both["verdict_raw"] == "PARTIAL_FRAME_SIGNAL"
    assert both["verdict_admissible"] == "PARTIAL_FRAME_SIGNAL"


def test_a_non_partial_verdict_is_never_withheld():
    rep = regrade(_run([-0.05] * 5, [0.40] * 5, modes=("codon",)))
    d = rep["by_mode"]["codon"]
    assert d["verdict_raw"] == "FRAME_CAPACITY_DEMONSTRATED"
    assert d["verdict_admissible"] == d["verdict_raw"]


# --- the in-run base anchor (the frozen readout spec's anchor) -----------------------------


def test_base_anchor_computes_the_paired_finetuned_minus_base_delta():
    """The anchor is the per-seed (finetuned - base) real-CDS gap, not a cross-run comparison."""
    arms = ([_arm("cds", s, +0.10, arm="base") for s in (7, 11, 13)]
            + [_arm("cds", s, -0.20, arm="finetuned") for s in (7, 11, 13)])
    a = base_anchor(arms, "codon")
    assert a["n_paired"] == 3
    assert a["base_real_gap_mean"] == 0.10
    assert a["finetuned_real_gap_mean"] == -0.20
    assert a["mean"] == -0.30                      # fine-tuning moved it TOWARD natural CDS
    assert a["spread"] == 0.0
    assert a["improves_paired"] is True


def test_base_anchor_does_not_claim_improvement_when_finetuning_made_it_worse():
    arms = ([_arm("cds", s, -0.20, arm="base") for s in (7, 11, 13)]
            + [_arm("cds", s, +0.10, arm="finetuned") for s in (7, 11, 13)])
    a = base_anchor(arms, "codon")
    assert a["mean"] == 0.30
    assert a["improves_paired"] is False


def test_base_anchor_VERIFIES_null_identity_rather_than_assuming_it():
    """The spec claims the delta is null-free. That is a claim about the data, so it is checked.

    Non-vacuity: identical nulls report True, and perturbing ONE seed's null flips it to False.
    """
    same = ([_arm("cds", s, +0.10, arm="base") for s in (7, 11, 13)]
            + [_arm("cds", s, -0.20, arm="finetuned") for s in (7, 11, 13)])
    assert base_anchor(same, "codon")["null_identical_across_arms"] is True

    drifted = [dict(a) for a in same]
    drifted[0] = {**drifted[0], "result": {"model": {"codon": NULL + 0.10},
                                           "null": {"codon": NULL + 0.03}}}   # this arm's null moved
    out = base_anchor(drifted, "codon")
    assert out["null_identical_across_arms"] is False
    assert out["n_paired"] == 3          # still graded, never silently dropped


def test_base_anchor_refuses_rather_than_fabricating_when_no_seed_is_shared():
    arms = ([_arm("cds", s, +0.10, arm="base") for s in (7, 11)]
            + [_arm("cds", s, -0.20, arm="finetuned") for s in (13, 17)])
    a = base_anchor(arms, "codon")
    assert a["n_paired"] == 0
    assert "improves_paired" not in a
    assert "mean" not in a
