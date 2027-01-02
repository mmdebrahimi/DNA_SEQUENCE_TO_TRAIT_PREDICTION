"""The duration-curve assembler: anchor provenance and the geometry gate."""
from __future__ import annotations

import json

import pytest

from scripts import assemble_duration_points as adp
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
    a = read_anchor("conditioned")
    assert a["rho"] == 0.0631
    assert a["sd"] == 0.0308
    assert a["n_draws"] == 8
    assert a["se"] == 0.0109
    assert a["n_per_band_each_side"] == 1920


def test_the_anchor_distance_is_the_n1920_one_not_the_n600_one():
    """Run A has TWO published distances -- 2.021 at n=1920 and 1.40 at n=600. The checkpoints
    are scored by the script that derives n=1920, so the n=600 figure would put an
    incommensurable point on the trend."""
    a = read_anchor("conditioned")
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


# --- arm-aware anchor selection (added 2026-12-31) -------------------------------------
# The defect these pin: the anchor used to be ONE hardcoded pair of conditioned-arm files, so
# pointing the assembler at the shuffled-label control draws would have spliced a conditioned
# 36k rung (+0.0631) onto four shuffled rungs. Neither existing guard could see it -- both arms
# have n_per_band_each_side 1920 (so check_geometry passes) and both spread artifacts carry the
# same `record` string (so a name check passes too).

def _manifest(tmp, step, seed, arm):
    d = tmp / ("draws_step%d" % step)
    d.mkdir(parents=True, exist_ok=True)
    body = {"record": "glm-human-diffusion-server1-sample-only-v1", "seed": seed,
            "checkpoint_step": step}
    if arm is not None:
        body["arm"] = arm
    (d / ("run_manifest_K562_l_seed%d_step%d.json" % (seed, step))).write_text(
        json.dumps(body), encoding="utf-8")
    return d


def test_arm_is_read_from_the_manifests_not_assumed(tmp_path):
    for s in (54000, 72000):
        _manifest(tmp_path, s, 101, "no_information_shuffled_labels")
    assert adp.detect_arm(tmp_path, [54000, 72000]) == "no_information_shuffled_labels"


def test_each_arm_selects_its_OWN_committed_36k_anchor():
    """The whole point: the two arms must not share an anchor."""
    cond = adp.read_anchor("conditioned")
    ctrl = adp.read_anchor("no_information_shuffled_labels")
    assert cond["rho"] == 0.0631 and ctrl["rho"] == -0.0008
    assert cond["provenance"]["rho_and_sd"] != ctrl["provenance"]["rho_and_sd"]


def test_the_two_arms_are_indistinguishable_to_every_OTHER_guard():
    """Non-vacuity for the whole fix: shows why arm had to be read from the manifests.
    If this ever fails, some cheaper signal has appeared and the design can be revisited."""
    cond = adp.read_anchor("conditioned")
    ctrl = adp.read_anchor("no_information_shuffled_labels")
    assert cond["n_per_band_each_side"] == ctrl["n_per_band_each_side"] == 1920


def test_mixed_arms_are_REFUSED_not_resolved_by_majority(tmp_path):
    _manifest(tmp_path, 54000, 101, "conditioned")
    _manifest(tmp_path, 54000, 102, "no_information_shuffled_labels")
    _manifest(tmp_path, 54000, 103, "conditioned")
    with pytest.raises(adp.AssemblyRefused, match="MORE THAN ONE ARM"):
        adp.detect_arm(tmp_path, [54000])


def test_a_manifest_with_no_arm_field_is_refused(tmp_path):
    _manifest(tmp_path, 54000, 101, None)
    with pytest.raises(adp.AssemblyRefused, match="states no arm"):
        adp.detect_arm(tmp_path, [54000])


def test_an_unknown_arm_does_not_borrow_another_arms_anchor(tmp_path):
    _manifest(tmp_path, 54000, 101, "some_future_arm")
    with pytest.raises(adp.AssemblyRefused, match="no committed 36k anchor"):
        adp.detect_arm(tmp_path, [54000])


def test_absent_manifests_refuse_rather_than_default_an_arm(tmp_path):
    (tmp_path / "draws_step54000").mkdir(parents=True)
    with pytest.raises(adp.AssemblyRefused, match="cannot be read"):
        adp.detect_arm(tmp_path, [54000])


def test_arm_is_cross_checked_against_the_checkpoint_it_was_drawn_from(tmp_path):
    """Real instance, 2026-12-31: eight control draws recorded arm="conditioned" while sampling
    ckpt_K562_l_seed0_shuffled.pt, because the draw was launched without the --shuffle-labels
    flag the training used. The arm string and the checkpoint name are written from different
    places, so they are two witnesses and a disagreement is a defect in one of them."""
    d = _manifest(tmp_path, 36000, 201, "conditioned")
    m = d / "run_manifest_K562_l_seed201_step36000.json"
    body = json.loads(m.read_text(encoding="utf-8"))
    body["sampled_from_checkpoint"] = "ckpt_K562_l_seed0_shuffled.pt"
    m.write_text(json.dumps(body), encoding="utf-8")
    with pytest.raises(adp.AssemblyRefused, match="CONTRADICTS ITSELF"):
        adp.detect_arm(tmp_path, [36000])


def test_the_cross_check_catches_a_wrong_flag_in_EITHER_direction(tmp_path):
    """A shuffled label on a conditioned checkpoint is equally a contradiction."""
    d = _manifest(tmp_path, 36000, 201, "no_information_shuffled_labels")
    m = d / "run_manifest_K562_l_seed201_step36000.json"
    body = json.loads(m.read_text(encoding="utf-8"))
    body["sampled_from_checkpoint"] = "ckpt_K562_l_seed0_step36000.pt"
    m.write_text(json.dumps(body), encoding="utf-8")
    with pytest.raises(adp.AssemblyRefused, match="CONTRADICTS ITSELF"):
        adp.detect_arm(tmp_path, [36000])


def test_agreeing_arm_and_checkpoint_pass(tmp_path):
    for arm, ck in (("conditioned", "ckpt_K562_l_seed0_step54000.pt"),
                    ("no_information_shuffled_labels", "ckpt_K562_l_seed0_shuffled.pt")):
        t = tmp_path / arm
        d = _manifest(t, 54000, 201, arm)
        m = d / "run_manifest_K562_l_seed201_step54000.json"
        body = json.loads(m.read_text(encoding="utf-8"))
        body["sampled_from_checkpoint"] = ck
        m.write_text(json.dumps(body), encoding="utf-8")
        assert adp.detect_arm(t, [54000]) == arm


def test_a_manifest_stating_no_checkpoint_is_passed_through_not_guessed_at(tmp_path):
    _manifest(tmp_path, 54000, 201, "conditioned")
    assert adp.detect_arm(tmp_path, [54000]) == "conditioned"


# --- reuse-provenance guard (2027-01-02): work-dir names key on the step alone ---

def _prov(tmp_path, step, draws_name, reuse):
    work = tmp_path / "work"
    d = tmp_path / draws_name
    d.mkdir(parents=True, exist_ok=True)
    return adp._assert_reuse_provenance(work, step, d, reuse=reuse)


def test_reuse_refuses_a_work_artifact_from_different_draws(tmp_path):
    """The failure this prevents is SILENT: --reuse would splice a synthetic or other-arm
    artifact into a real curve and every downstream check would pass."""
    _prov(tmp_path, 126000, "draws_real", reuse=False)          # record real provenance
    with pytest.raises(adp.AssemblyRefused) as e:
        _prov(tmp_path, 126000, "draws_synthetic", reuse=True)  # different draws, reusing
    msg = str(e.value)
    assert "DIFFERENT draws dir" in msg
    assert "every downstream check" in msg
    assert "separate --work" in msg


def test_reuse_from_the_SAME_draws_is_allowed(tmp_path):
    """The guard must not break the legitimate resume it exists to protect."""
    _prov(tmp_path, 126000, "draws_real", reuse=False)
    _prov(tmp_path, 126000, "draws_real", reuse=True)   # must not raise


def test_without_reuse_a_mismatch_is_NOT_refused(tmp_path):
    """Without --reuse everything is rescored, so a stale artifact is harmless and refusing
    would be a false block. Scope the guard to the path where the hazard is real."""
    _prov(tmp_path, 126000, "draws_real", reuse=False)
    _prov(tmp_path, 126000, "draws_synthetic", reuse=False)   # must not raise


def test_the_guard_records_provenance_per_step_not_globally(tmp_path):
    """Two different steps legitimately come from two different directories in a resumed run."""
    _prov(tmp_path, 126000, "draws_a", reuse=False)
    _prov(tmp_path, 144000, "draws_b", reuse=True)   # different STEP -> no collision, no raise


# --- artifact-names-these-draws: catches CROSS-ARM adoption (2027-01-02) ---

def _spread(files):
    return {"draws": [{"seed": i, "samples_file": f} for i, f in enumerate(files)]}


def test_cross_arm_adoption_is_refused(tmp_path):
    """A control artifact adopted by a conditioned run names _shuffled_ files that are simply
    not present among conditioned draws. The two real arms avoided this by CONVENTION only."""
    d = tmp_path / "draws_step54000"
    d.mkdir()
    (d / "samples_K562_l_seed101_step54000.tsv").write_text("x", encoding="utf-8")
    art = _spread(["samples_K562_l_seed201_shuffled_step54000.tsv"])
    with pytest.raises(adp.AssemblyRefused) as e:
        adp._assert_artifact_names_these_draws(tmp_path / "spread_54000.json", art, d)
    assert "shuffled" in str(e.value) and "another arm" in str(e.value)


def test_matching_names_pass(tmp_path):
    d = tmp_path / "draws_step54000"
    d.mkdir()
    (d / "samples_K562_l_seed101_step54000.tsv").write_text("x", encoding="utf-8")
    adp._assert_artifact_names_these_draws(
        tmp_path / "spread_54000.json", _spread(["samples_K562_l_seed101_step54000.tsv"]), d)


def test_an_artifact_with_no_per_draw_filenames_is_not_refused(tmp_path):
    """Older artifacts carry no samples_file. Absence of evidence is not a mismatch, and
    refusing on it would false-block every pre-existing work dir."""
    d = tmp_path / "draws_step54000"
    d.mkdir()
    (d / "samples_K562_l_seed101_step54000.tsv").write_text("x", encoding="utf-8")
    adp._assert_artifact_names_these_draws(
        tmp_path / "spread_54000.json", {"draws": [{"seed": 1}]}, d)


def test_an_empty_draws_dir_does_not_manufacture_a_mismatch(tmp_path):
    """With nothing to compare against, refusing would be inventing a finding."""
    d = tmp_path / "draws_step54000"
    d.mkdir()
    adp._assert_artifact_names_these_draws(
        tmp_path / "spread_54000.json", _spread(["samples_anything.tsv"]), d)
