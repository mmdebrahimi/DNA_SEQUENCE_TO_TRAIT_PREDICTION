"""Rails on the run-set driver: the control is found from data, and the set must differ only by seed."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.score_run_set import (  # noqa: E402
    HELD_FIXED, RunSetError, assert_held_fixed, load_run_set, partition,
)

SEQ = "ACGT" * 50


def _run(d: Path, tag: str, *, arm="conditioned", seed=0, per_bin=240, size="l",
         steps=36000, md5="abc", batch=16, lr=3e-4, sample_steps=64, val_seed=12345,
         write_samples=True, samples_name=None):
    sname = samples_name if samples_name is not None else "samples_%s.tsv" % tag
    man = {
        "tag": tag, "cell": "K562", "size": size, "seed": seed, "arm": arm,
        "data": {"shard_md5": md5, "val_split_seed": val_seed},
        "training": {"steps_target": steps, "batch": batch, "lr": lr},
        "samples": {"file": sname, "per_bin": per_bin, "sample_steps": sample_steps,
                    "distinct_fraction": 1.0},
        "final_losses": {"eval_loss": 1.0},
    }
    (d / ("run_manifest_%s.json" % tag)).write_text(json.dumps(man), encoding="utf-8")
    if write_samples:
        (d / sname).write_text("target_bin\tsequence\n0\t%s\n" % SEQ, encoding="utf-8")
    return man


def test_a_clean_four_run_set_partitions_and_holds_fixed(tmp_path):
    for s in (0, 1, 2):
        _run(tmp_path, "real%d" % s, seed=s)
    _run(tmp_path, "shuf", arm="no_information_shuffled_labels", seed=0)
    runs = load_run_set(tmp_path)
    assert len(runs) == 4
    real, ctrl = partition(runs)
    assert len(real) == 3 and ctrl["manifest"]["tag"] == "shuf"
    fixed = assert_held_fixed(runs)
    assert fixed["size"] == "l" and fixed["sample_per_bin"] == 240


def test_no_control_is_refused_not_graded_on_three_seeds(tmp_path):
    for s in (0, 1, 2):
        _run(tmp_path, "real%d" % s, seed=s)
    with pytest.raises(RunSetError, match="NO shuffled-label control"):
        partition(load_run_set(tmp_path))


def test_two_controls_are_refused_rather_than_one_being_picked(tmp_path):
    for s in (0, 1, 2):
        _run(tmp_path, "real%d" % s, seed=s)
    _run(tmp_path, "shufA", arm="no_information_shuffled_labels")
    _run(tmp_path, "shufB", arm="no_information_shuffled_labels")
    with pytest.raises(RunSetError, match="shuffle-seed sweep"):
        partition(load_run_set(tmp_path))


def test_an_unrecognised_arm_is_refused_as_a_value(tmp_path):
    _run(tmp_path, "weird", arm="something_else")
    with pytest.raises(RunSetError, match="neither"):
        partition(load_run_set(tmp_path))


def test_the_control_is_found_from_the_manifest_not_the_filename(tmp_path):
    """A file NAMED shuffled but recorded as conditioned is a real seed; the data wins."""
    _run(tmp_path, "looks_shuffled_but_isnt", arm="conditioned", seed=7)
    _run(tmp_path, "plain", arm="no_information_shuffled_labels", seed=0)
    real, ctrl = partition(load_run_set(tmp_path))
    assert [r["manifest"]["seed"] for r in real] == [7]
    assert ctrl["manifest"]["tag"] == "plain"


def test_duplicate_real_seeds_are_refused(tmp_path):
    _run(tmp_path, "a", seed=1)
    _run(tmp_path, "b", seed=1)
    _run(tmp_path, "shuf", arm="no_information_shuffled_labels")
    with pytest.raises(RunSetError, match="REPEAT, not a spread"):
        partition(load_run_set(tmp_path))


@pytest.mark.parametrize("field,kw", [
    ("sample_per_bin", {"per_bin": 4}),
    ("size", {"size": "m"}),
    ("steps_target", {"steps": 1000}),
    ("shard_md5", {"md5": "different"}),
    ("batch", {"batch": 8}),
    ("sample_steps", {"sample_steps": 8}),
    ("val_split_seed", {"val_seed": 999}),
    ("lr", {"lr": 1e-5}),
])
def test_any_drift_in_a_held_fixed_field_is_refused_and_named(tmp_path, field, kw):
    _run(tmp_path, "a", seed=0)
    _run(tmp_path, "b", seed=1, **kw)
    with pytest.raises(RunSetError, match=field):
        assert_held_fixed(load_run_set(tmp_path))


def test_the_refusal_says_why_a_drifted_set_cannot_be_graded(tmp_path):
    _run(tmp_path, "a", seed=0)
    _run(tmp_path, "b", seed=1, per_bin=4)
    with pytest.raises(RunSetError, match="measures neither quantity"):
        assert_held_fixed(load_run_set(tmp_path))


def test_an_empty_directory_is_refused(tmp_path):
    with pytest.raises(RunSetError, match="no run_manifest"):
        load_run_set(tmp_path)


def test_a_manifest_naming_a_missing_samples_file_is_refused(tmp_path):
    _run(tmp_path, "a", write_samples=False)
    with pytest.raises(RunSetError, match="not beside it"):
        load_run_set(tmp_path)


def test_a_manifest_with_no_samples_file_field_is_refused(tmp_path):
    _run(tmp_path, "a", samples_name="", write_samples=False)
    with pytest.raises(RunSetError, match="records no samples.file"):
        load_run_set(tmp_path)


def test_runs_are_found_in_nested_per_run_directories(tmp_path):
    """Server1 writes one directory per run, so the search must recurse."""
    for s in (0, 1, 2):
        d = tmp_path / ("real_seed%d" % s)
        d.mkdir()
        _run(d, "real%d" % s, seed=s)
    d = tmp_path / "shuffled_seed0"
    d.mkdir()
    _run(d, "shuf", arm="no_information_shuffled_labels")
    runs = load_run_set(tmp_path)
    assert len(runs) == 4
    real, ctrl = partition(runs)
    assert len(real) == 3


def _loaded(tmp_path, n=3):
    """A real loaded run set, so these tests exercise the shipped loader, not a hand dict."""
    for i in range(n):
        _run(tmp_path, "s%d" % i, seed=i)
    return load_run_set(tmp_path)


def test_a_held_fixed_field_absent_from_every_manifest_is_REFUSED_not_silently_equal(tmp_path):
    """The drift gate compares ACROSS runs, so a field nobody carries is 'identical'.

    That is a guard binding on no data, which reads exactly like a guard that passed.
    Measured against the real Server1 manifest on 2026-12-31: all nine fields carry real
    values, so a None here means the manifest shape moved and the accessor points at nothing.
    """
    runs = _loaded(tmp_path)
    for r in runs:
        del r["manifest"]["training"]["lr"]
    with pytest.raises(RunSetError, match="ABSENT from every manifest"):
        assert_held_fixed(runs)


def test_the_vacuity_refusal_names_the_field_so_the_fix_is_locatable(tmp_path):
    runs = _loaded(tmp_path)
    for r in runs:
        del r["manifest"]["data"]["shard_md5"]
    with pytest.raises(RunSetError) as e:
        assert_held_fixed(runs)
    assert "shard_md5" in str(e.value)


def test_a_field_absent_from_only_SOME_runs_is_DRIFT_not_vacuity(tmp_path):
    """One run missing a field is a genuine difference between runs, so the gate must
    still report DRIFT -- the vacuity branch must not swallow a real disagreement."""
    runs = _loaded(tmp_path)
    del runs[1]["manifest"]["training"]["lr"]
    with pytest.raises(RunSetError, match="differ in more than the seed"):
        assert_held_fixed(runs)


def test_every_held_fixed_accessor_resolves_on_the_fixture_shape(tmp_path):
    """Non-vacuity pin for the guard above: if HELD_FIXED pointed at a shape that no longer
    exists, the new refusal would fire on a genuine run set instead of a broken one."""
    runs = _loaded(tmp_path, n=1)
    unresolved = [name for name, get in HELD_FIXED if get(runs[0]["manifest"]) is None]
    assert unresolved == [], "accessors resolve to None: %s" % unresolved


def test_a_refusal_exits_3_not_1_so_it_is_distinguishable_from_a_crash(tmp_path, monkeypatch):
    """Driven on the real single run 2026-12-31: an uncaught RunSetError exited 1 with a stack
    trace, which is exactly what a genuine fault looks like, and buried the refusal reason.

    This driver runs ONCE on a finished set, so a refusal that reads as a crash sends the next
    reader to debug the script instead of running the missing control.
    """
    import sys
    _run(tmp_path, "a", seed=0)                     # one real run, no control
    m = __import__("scripts.score_run_set", fromlist=["main"])
    monkeypatch.setattr(sys, "argv",
                        ["score_run_set.py", "--run-dir", str(tmp_path), "--cell", "K562"])
    assert m.main() == 3


def test_the_refusal_path_returns_BEFORE_the_oracle_fit(tmp_path, monkeypatch, capsys):
    """The expensive step must not run for a set that was already refused. Proven by making the
    fit explode: if the refusal returns first, the explosion is never reached."""
    import sys
    _run(tmp_path, "a", seed=0)
    m = __import__("scripts.score_run_set", fromlist=["main"])
    def _boom(*args, **kw):
        raise AssertionError("the oracle fit ran despite a refused set")
    monkeypatch.setattr(m, "fit_and_reconcile", _boom)
    monkeypatch.setattr(sys, "argv",
                        ["score_run_set.py", "--run-dir", str(tmp_path), "--cell", "K562"])
    assert m.main() == 3
    assert "REFUSED" in capsys.readouterr().out


# ---- code identity across a set (advisory, 2026-12-31) ------------------------------------

def _set_code(runs, *hashes):
    for r, h in zip(runs, hashes):
        env = r["manifest"].setdefault("environment", {})
        if h is None:
            env.pop("code_sha256", None)
        else:
            env["code_sha256"] = h


def test_a_set_with_no_code_hash_is_LEGACY_not_verified_identical(tmp_path):
    """The in-flight set predates the field. Reporting it as 'identical' would claim a check
    that never ran; reporting it as a refusal would block a legitimate set."""
    from scripts.score_run_set import code_drift
    runs = _loaded(tmp_path)
    _set_code(runs, None, None, None)
    d = code_drift(runs)
    assert d["status"] == "legacy_no_code_hash"
    assert "UNVERIFIED" in d["note"]


def test_identical_hashes_report_identical(tmp_path):
    from scripts.score_run_set import code_drift
    runs = _loaded(tmp_path)
    _set_code(runs, "aa" * 32, "aa" * 32, "aa" * 32)
    d = code_drift(runs)
    assert d["status"] == "identical" and d["distinct"] == 1


def test_differing_hashes_say_the_spread_measures_the_code_change_too(tmp_path):
    from scripts.score_run_set import code_drift
    runs = _loaded(tmp_path)
    _set_code(runs, "aa" * 32, "bb" * 32, "aa" * 32)
    d = code_drift(runs)
    assert d["status"] == "CODE_DIFFERS_ACROSS_RUNS" and d["distinct"] == 2
    assert "seed" in d["note"]


def test_a_set_that_STRADDLES_the_field_is_its_own_state(tmp_path):
    """Some runs with a hash and some without is the signature of a set spanning the commit --
    and it cannot be resolved from the manifests, so it must not collapse into either neighbour."""
    from scripts.score_run_set import code_drift
    runs = _loaded(tmp_path)
    _set_code(runs, "aa" * 32, None, "aa" * 32)
    d = code_drift(runs)
    assert d["status"] == "STRADDLES_THE_CHANGE"
    assert d["without_hash"] and d["with_hash"]


def test_code_drift_is_ADVISORY_and_never_refuses(tmp_path):
    """It must not have been wired into the hard gate: the in-flight set has no hashes, and a
    refusal there would block scoring a legitimate four-run set."""
    from scripts.score_run_set import HELD_FIXED, assert_held_fixed, code_drift
    assert not any("code" in name for name, _ in HELD_FIXED)
    runs = _loaded(tmp_path)
    _set_code(runs, "aa" * 32, "bb" * 32, "cc" * 32)
    assert_held_fixed(runs)                     # differing code does NOT raise
    assert code_drift(runs)["status"] == "CODE_DIFFERS_ACROSS_RUNS"
