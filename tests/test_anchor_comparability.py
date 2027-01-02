"""The 36,000-step anchors must stay parameter-identical to the curve points they anchor.

Both arms' 36k points come from the seed-spread runs rather than the draws_step<N> folders, so
the difference-in-differences rests on the two anchors being drawn the same way as everything
else. These pin the measured answer and the two traps the measurement walked into.
"""
import json
import io
import pathlib

ART = pathlib.Path("wiki/anchor_comparability_2027-01-02.json")


def _load():
    return json.load(io.open(ART, encoding="utf-8"))


def test_the_sampling_parameters_are_pinned_not_merely_asserted():
    d = _load()
    c = d["constant_across_all_80"]
    assert c == {"n_bins": 5, "per_bin": 240, "sample_steps": 64,
                 "total": 1200, "distinct": 1200}
    assert d["measured_over"].startswith("80 run manifests")


def test_both_arms_carry_all_five_checkpoint_steps_including_the_anchor():
    steps = d_steps = _load()["checkpoint_steps_present_per_arm"]
    for arm in ("conditioned", "shuffled"):
        assert d_steps[arm] == [36000, 54000, 72000, 90000, 108000], arm
    assert steps["conditioned"] == steps["shuffled"]


def test_the_identity_field_trap_is_recorded_with_its_direction():
    """A naive signature count returns 80 distinct and reads as total mismatch -- the opposite of
    the truth. Recording it without the direction would lose why it is dangerous."""
    t = _load()["THE_TRAP_THIS_RUN_WALKED_INTO_AND_THEN_FOUND"]
    assert "EIGHTY DISTINCT" in t and "opposite" in t
    assert "toward alarm" in t


def test_the_wrong_question_answered_first_is_recorded():
    """config holds architecture and no sampling parameter, so the first comparison looked like an
    answer and was not one."""
    t = _load()["the_other_thing_I_got_wrong_first"]
    assert "MODEL ARCHITECTURE" in t and "NO sampling parameter" in t


def test_it_does_not_claim_to_close_the_run_to_run_rival():
    t = _load()["what_this_does_NOT_establish"]
    assert "run-to-run" in t and "ONE rival" in t


def test_the_mislabelled_anchor_manifests_are_still_disclosed():
    t = _load()["the_self_declared_arm_field_is_still_wrong_on_the_control_anchors"]
    assert "arm=conditioned" in t and "shuffled" in t
