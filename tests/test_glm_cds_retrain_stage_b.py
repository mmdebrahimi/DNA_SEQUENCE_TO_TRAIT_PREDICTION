"""Pin Stage B's two load-bearing properties, because both look like removable friction.

A later reader sees `MIN_REPLICATES = 3` refusing a usable-looking pair, and sees a script that
computes three means and prints none of them, and both read as over-caution. They are not: n=2 yields
the pair's half-difference dressed as a noise floor (the state this arm exists to leave), and the
per-replicate means ARE the values the blind window protects.
"""
from __future__ import annotations

import importlib.util
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SEEDS = (37, 41, 43, 47, 53, 59, 61, 67, 71, 73)


def _mod():
    s = importlib.util.spec_from_file_location("sb", ROOT / "scripts" / "glm_cds_retrain_stage_b.py")
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def _grid(tmp_path: Path, name: str, pc: float) -> Path:
    """null=1.0, ceiling=0.5 -> denom 0.5, so model = 1.0 - 0.005*pc gives exactly `pc`."""
    g = {"finetuned|cds|%d" % s: {"codon": {"null": 1.0, "ceiling": 0.5, "model": 1.0 - 0.005 * pc}}
         for s in SEEDS}
    p = tmp_path / (name + ".json")
    p.write_text(json.dumps({"record": "synthetic-for-test", "grid": g}), encoding="utf-8")
    return p


def test_the_quantity_reproduces_both_published_figures():
    """The self-check is the whole provenance of the measured quantity -- run it, don't trust it."""
    assert _mod().self_check() == 0


def test_the_sd_is_over_trajectories_with_df_n_minus_1(tmp_path):
    m = _mod()
    vals = [m.trajectory_value(m.load_grid(_grid(tmp_path, n, pc)))
            for n, pc in (("a", 4.0), ("b", 7.0), ("c", 10.0))]
    assert vals == pytest.approx([4.0, 7.0, 10.0])
    out = m.between_replicate_sd(vals)
    assert out["sd"] == pytest.approx(3.0)          # sample sd of 4/7/10, NOT the population sd
    assert out["df"] == 2 and out["n_replicates"] == 3


def test_two_replicates_are_refused(tmp_path):
    m = _mod()
    with pytest.raises(SystemExit) as e:
        m.between_replicate_sd([4.0, 7.0])
    assert "at least 3" in str(e.value)


def test_a_zero_sd_is_refused_rather_than_reported(tmp_path):
    """Training is unseeded, so identical trajectory means mean NON-INDEPENDENCE, not quiet news."""
    m = _mod()
    with pytest.raises(SystemExit) as e:
        m.between_replicate_sd([4.0, 4.0, 4.0])
    assert "EXACTLY 0" in str(e.value)


def test_a_missing_primary_seed_is_refused_not_averaged_over_what_landed(tmp_path):
    m = _mod()
    p = _grid(tmp_path, "short", 4.0)
    d = json.loads(p.read_text(encoding="utf-8"))
    d["grid"].pop("finetuned|cds|73")
    p.write_text(json.dumps(d), encoding="utf-8")
    with pytest.raises(SystemExit) as e:
        m.trajectory_value(m.load_grid(p))
    assert "finetuned|cds|73" in str(e.value)


def test_the_pin_seed_is_not_in_the_primary_set():
    m = _mod()
    assert m.PIN_SEED == 11 and m.PIN_SEED not in m.PRIMARY_SEEDS, (
        "seed 11 is the reconcile PIN. Including it in the primary mean lets the instrument check "
        "and the measurement share a cell, which is the thing the spec names and forbids.")


def test_the_reported_output_does_NOT_carry_the_per_replicate_means(tmp_path, capsys, monkeypatch):
    """The blind property, checked on the REAL printed output rather than on intent."""
    m = _mod()
    paths = [_grid(tmp_path, n, pc) for n, pc in (("a", 4.0), ("b", 7.0), ("c", 10.0))]
    monkeypatch.setattr("sys.argv", ["x", "--skip-preconditions"]
                        + [arg for p in paths for arg in ("--replicate", str(p))])
    assert m.main() == 0
    printed = capsys.readouterr().out
    assert "3.0000" in printed                      # the sd IS reported
    for mean in ("4.0", "7.0", "10.0"):
        assert mean not in printed, (
            "a per-replicate mean (%s) reached the output. Those are the values Stage A/B is "
            "specified to keep from the operator; printing them while calling the run value-blind "
            "is the failure this test exists for." % mean)


def _state(digest: str | None) -> dict:
    """Minimal state that CLEARS every precondition, so a test isolates one variable."""
    steps = [{"step": "trained", "arm": "cond", "steps_done": 6792},
             {"step": "reconcile_passed", "arm": "cond"}]
    if digest is not None:
        steps.append({"step": "chain_checkpoint_written", "at_step": 6792, "arm": "cond",
                      "trainable_digest": digest, "contract": "cds-chain-resume-v1"})
    return {"status": "COMPLETE", "steps": steps}


def _replicate(parent: Path, name: str, digest: str | None) -> Path:
    d = parent / name
    d.mkdir(parents=True)
    (d / "cds_cond_results.json").write_text(json.dumps(_state(digest)), encoding="utf-8")
    return d


def _run(m, dirs, monkeypatch) -> int:
    """main() parses sys.argv rather than taking a list, so drive it the way the CLI does."""
    argv = ["glm_cds_retrain_stage_b.py"]
    for d in dirs:
        argv += ["--replicate", str(d)]
    monkeypatch.setattr("sys.argv", argv)
    return m.main()


def test_shared_digest_is_caught_even_when_the_dirs_share_a_BASENAME(tmp_path, capsys, monkeypatch):
    """Measured hole, 2026-12-24: keying by d.name collapsed same-basename paths into ONE dict
    entry, so three identical digests produced NO dupe and the guard stayed silent -- only the
    zero-sd refusal caught it. Keying by resolved path is what makes this fire."""
    m = _mod()
    dirs = [_replicate(tmp_path / ("p%d" % i), "a1", "deadbeefdeadbeef") for i in range(3)]
    rc = _run(m, dirs, monkeypatch)
    out = capsys.readouterr().out
    assert rc == 1, "three identical digests must REFUSE"
    assert "share a trainable_digest" in out, (
        "the DIGEST guard itself must fire -- falling through to the zero-sd refusal means a "
        "non-independence that did NOT happen to zero the sd would pass")
    assert "3 of 3 readable" in out


def test_a_MISSING_digest_is_a_failure_not_a_silent_exemption(tmp_path, capsys, monkeypatch):
    """`if dig:` skipped a digest-less replicate entirely, so the uniqueness check could pass over
    an empty set -- a universal quantifier over nothing is a pass."""
    m = _mod()
    a = _replicate(tmp_path / "pa", "a1", None)
    b = _replicate(tmp_path / "pb", "a2", None)
    c = _replicate(tmp_path / "pc", "a3", None)
    rc = _run(m, [a, b, c], monkeypatch)
    out = capsys.readouterr().out
    assert rc == 1, "no digest anywhere means independence is unshowable -- must REFUSE"
    assert "no trainable_digest" in out
    assert "0 of 3 readable" in out, "the count makes a vacuous comparison visible"


def test_three_DISTINCT_digests_clear_the_uniqueness_guard(tmp_path, capsys, monkeypatch):
    """Non-vacuity in the other direction: the guard must not refuse a legitimate run."""
    m = _mod()
    dirs = [_replicate(tmp_path / ("p%d" % i), "a%d" % i, "digest%014d" % i) for i in range(3)]
    # It then REFUSES at the grid load, because this fixture carries no arm_*.json. That refusal
    # is the proof: reaching the grid stage means it got PAST the uniqueness guard rather than
    # being stopped by it.
    with pytest.raises(SystemExit) as e:
        _run(m, dirs, monkeypatch)
    out = capsys.readouterr().out
    assert "share a trainable_digest" not in out, "distinct digests must NOT trip the guard"
    assert "3 of 3 readable" in out
    assert "arm_" in str(e.value), "expected the grid-load refusal, got %r" % str(e.value)


def _arm_file(d: Path, seed: int, model: float, null: float = 0.9, ceiling: float = 0.5) -> None:
    """percent_closed = (null-model)/(null-ceiling)*100, so model alone sets the cell's value."""
    rows = []
    for cand, auroc in (("markov-k3", null), ("uniform", 0.7), ("model-ckpt-synthetic", model)):
        rows.append({"feature_mode": "codon", "candidate": cand,
                     "distinguishability_auroc_LOWER_IS_BETTER": auroc,
                     "control_self_natural_vs_natural_max": ceiling,
                     "control_self_values": [ceiling, ceiling - 0.1],
                     "control_uniform_vs_natural": 0.7})
    (d / ("arm_finetuned_cds_s%d.json" % seed)).write_text(
        json.dumps({"natural_set_arg": "cds", "seeds": {"master": seed}, "results": rows}),
        encoding="utf-8")


def _full_replicate(parent: Path, name: str, digest: str, model: float) -> Path:
    d = _replicate(parent, name, digest)
    for s in SEEDS:
        _arm_file(d, s, model)
    return d


def test_the_sd_sidecar_carries_full_precision_and_NO_per_replicate_means(tmp_path, capsys,
                                                                          monkeypatch):
    """The Stage B -> Stage C handoff was two numbers retyped by hand, one of them a 4-dp print.
    That is exactly how 4.41539644 became 4.4151 earlier the same day."""
    m = _mod()
    # models 0.88 / 0.86 / 0.84 -> percent_closed 5.0 / 10.0 / 15.0 -> sd EXACTLY 5.0
    dirs = [_full_replicate(tmp_path / ("p%d" % i), "a%d" % i, "digest%014d" % i, mdl)
            for i, mdl in enumerate((0.88, 0.86, 0.84))]
    out_json = tmp_path / "sd.json"
    argv = ["x"] + sum([["--replicate", str(d)] for d in dirs], []) + ["--emit", str(out_json)]
    monkeypatch.setattr("sys.argv", argv)
    assert m.main() == 0
    side = json.loads(out_json.read_text(encoding="utf-8"))
    assert side["sd"] == pytest.approx(5.0), side["sd"]
    assert side["n_replicates"] == 3 and side["df"] == 2
    assert side["skipped_preconditions"] is False
    assert len(side["trainable_digests"]) == 3
    # EXACT key set, not a banned-substring scan: a new field must be a deliberate edit here,
    # because the sidecar is precisely where a per-replicate mean would leak unnoticed.
    assert set(side) == {"record", "sd", "n_replicates", "df", "seeds_per_replicate",
                         "pin_seed_excluded", "skipped_preconditions", "replicates",
                         "trainable_digests", "why"}, sorted(side)


def test_stage_c_reads_the_sidecar_and_needs_no_retyped_number(tmp_path, monkeypatch, capsys):
    sc = importlib.util.spec_from_file_location(
        "sc", ROOT / "scripts" / "glm_cds_retrain_stage_c.py")
    c = importlib.util.module_from_spec(sc)
    sc.loader.exec_module(c)
    side = tmp_path / "sd.json"
    side.write_text(json.dumps({"sd": 2.5082, "n_replicates": 3, "df": 2,
                                "skipped_preconditions": False}), encoding="utf-8")
    monkeypatch.setattr("sys.argv", ["x", "--from-stage-b", str(side)])
    c.main()
    out = capsys.readouterr().out
    assert "2.5082" in out or "2.508" in out, out


def test_stage_c_REFUSES_a_sidecar_whose_sd_was_not_reportable(tmp_path, monkeypatch):
    sc = importlib.util.spec_from_file_location(
        "sc", ROOT / "scripts" / "glm_cds_retrain_stage_c.py")
    c = importlib.util.module_from_spec(sc)
    sc.loader.exec_module(c)
    side = tmp_path / "sd.json"
    side.write_text(json.dumps({"sd": 2.5, "n_replicates": 3,
                                "skipped_preconditions": True}), encoding="utf-8")
    monkeypatch.setattr("sys.argv", ["x", "--from-stage-b", str(side)])
    with pytest.raises(SystemExit) as e:
        c.main()
    assert "NOT reportable" in str(e.value)


def test_stage_c_REFUSES_when_a_retyped_sd_disagrees_with_the_sidecar(tmp_path, monkeypatch):
    sc = importlib.util.spec_from_file_location(
        "sc", ROOT / "scripts" / "glm_cds_retrain_stage_c.py")
    c = importlib.util.module_from_spec(sc)
    sc.loader.exec_module(c)
    side = tmp_path / "sd.json"
    side.write_text(json.dumps({"sd": 2.5082, "n_replicates": 3,
                                "skipped_preconditions": False}), encoding="utf-8")
    monkeypatch.setattr("sys.argv", ["x", "--from-stage-b", str(side), "--sd", "2.5081"])
    with pytest.raises(SystemExit) as e:
        c.main()
    assert "disagrees" in str(e.value)


def test_stage_c_REFUSES_a_missing_sidecar_by_naming_stage_bs_refusal(tmp_path, monkeypatch):
    """An absent sidecar is not a generic missing file: Stage B writes none on a FAILED run, so the
    message must point at Stage B's output rather than tracebacking like a broken tool."""
    sc = importlib.util.spec_from_file_location(
        "sc", ROOT / "scripts" / "glm_cds_retrain_stage_c.py")
    c = importlib.util.module_from_spec(sc)
    sc.loader.exec_module(c)
    monkeypatch.setattr("sys.argv", ["x", "--from-stage-b", str(tmp_path / "absent.json")])
    with pytest.raises(SystemExit) as e:
        c.main()
    msg = str(e.value)
    assert "REFUSE" in msg and "Stage B REFUSED" in msg, msg


def test_stage_c_headline_NAMES_the_arm_count_and_prints_the_two_arm_contrast(capsys):
    """half_width() is t(N-1)/sqrt(N)*sd_upper -- the half-width of ONE arm's mean.

    A bare "REACHABLE at N" was read as sizing the CONTRAST by its own author one tick after
    writing it, even though the closing sentence already said a contrast carries BOTH arms.
    A prose disclaimer under an unqualified verdict does not travel. The verdict must carry
    its own scope, and the two-arm figure must be shown beside it -- at the real measured sd
    they differ by 8 replicates (11 vs 19), which is the difference between 4.4 and 7.8 weeks
    of a 30 h weekly quota.
    """
    sc = importlib.util.spec_from_file_location(
        "sc", ROOT / "scripts" / "glm_cds_retrain_stage_c.py")
    m = importlib.util.module_from_spec(sc)
    sc.loader.exec_module(m)
    # the REAL measured sd from wiki/glm_cds_retrain_sd_2026-12-24.json, full precision
    r = m.size(0.6911001075655343, 3)
    assert m.render(r) == 0
    out = capsys.readouterr().out

    assert "ONE ARM'S MEAN" in out, "the headline must name what it sizes"
    assert "TWO-ARM contrast" in out, "the contrast figure must be shown beside the arm figure"
    # the two-arm N must be STRICTLY larger -- sqrt(2) > 1, so a run where they matched would
    # mean the sqrt(2) was not applied at all.
    two = int(re.search(r"TWO-ARM contrast reachable at N = (\d+)", out).group(1))
    assert two > r["N_required"], (two, r["N_required"])
    # and the component mismatch must be named, not left to the reader
    assert "CHANGE sd" in out and "NOT measured" in out
