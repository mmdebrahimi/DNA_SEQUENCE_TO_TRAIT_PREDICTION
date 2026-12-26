"""The mandatory pre-push dry-run must not fail as a CONNECTION error on an absent cache.

`HF_CACHE_DEFAULT` is "D:/hf_cache" and the child env sets `HF_HUB_OFFLINE=1`. On a host where that
drive is not attached, the tokenizer load failed ~20 s in with a HuggingFace *connection* traceback
and EXIT_HARNESS -- which reads as a broken kernel or a dead network, not a missing cache. That makes
the standing "NEVER PUSH A CDS KERNEL WITHOUT DRIVING IT LOCALLY FIRST" rule un-runnable at its
defaults, and the cheapest way past a mandatory check that always fails is to stop running it.

Measured 2026-12-24 on this host: D:/hf_cache absent, the real snapshot under ~/.cache/huggingface.
The DEFAULT is deliberately unchanged -- it encodes the standing keep-it-off-C: rule and is right
wherever that disk IS attached. Only the diagnosis was added.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _mod():
    spec = importlib.util.spec_from_file_location(
        "dk", ROOT / "scripts" / "kaggle" / "dryrun_kernel.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_default_hf_cache_is_still_the_D_drive_rule(capsys):
    """Do not 'fix' this by repointing the default -- that would break the D: convention."""
    assert _mod().HF_CACHE_DEFAULT == "D:/hf_cache"


def test_an_absent_hf_home_WARNS_and_names_the_cause(tmp_path, capsys, monkeypatch):
    """It WARNS; it must NOT refuse.

    The first version of this guard returned EXIT_HARNESS and broke 11 tests in
    tests/test_dryrun_kernel.py, every one of which drives main() with a SYNTHETIC kernel that never
    loads a tokenizer. Refusing assumed every kernel needs HF; those tests proved it false. The
    diagnosis was the whole value, so it is printed and the run continues.
    """
    m = _mod()
    missing = tmp_path / "definitely-not-here"
    assert not missing.is_dir()
    # stop right after the warning by handing it a path that is not a file, so the pre-existing
    # kernel-not-found branch ends the run -- this test is about the WARNING, not the whole run.
    rc = m.main([str(tmp_path / "not-a-kernel.py"), "--hf-home", str(missing)])
    err = capsys.readouterr().err
    assert "HARNESS WARNING" in err, err
    assert "does NOT exist" in err
    assert "HF_HUB_OFFLINE" in err
    assert "--hf-home" in err
    # and it must have CONTINUED past the cache check into the normal kernel validation
    assert "kernel not found" in err, "the warning must not short-circuit the run"
    assert rc == m.EXIT_HARNESS  # from the kernel-not-found branch, not from the cache check


def test_a_present_hf_home_emits_NO_warning(tmp_path, capsys):
    """Non-vacuity in the other direction: the warning must be conditional, not unconditional."""
    m = _mod()
    present = tmp_path / "cache"
    present.mkdir()
    m.main([str(tmp_path / "not-a-kernel.py"), "--hf-home", str(present)])
    err = capsys.readouterr().err
    assert "HARNESS WARNING" not in err, err
