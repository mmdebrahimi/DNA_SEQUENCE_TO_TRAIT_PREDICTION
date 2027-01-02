"""The Kaggle helper's CLI dispatch, offline.

WHY THIS FILE EXISTS, and it is one failure rather than a general wish for coverage. A kernel's
output is whatever it left in `/kaggle/working`, so a kernel that passes
`cache_dir=/kaggle/working/hf_cache` to `from_pretrained` files its MODEL as "output" -- about
4.8 GB for GENERator-v2-prokaryote-1.2b at fp32. `glm_cds_cond_kernel.py` does exactly that. The
`--pattern` filter is what keeps those weights off a C: drive this project documents as running at
85-99% full, and a dispatch that silently dropped the flag would look *identical* to one that
honoured it right up until several gigabytes arrived. That is the bug worth pinning.

Everything here patches the three network functions, so no call reaches Kaggle and no credential is
touched. This tests the WIRING -- which subcommand runs and with which arguments -- and deliberately
not the API behaviour, which only the real surface can tell us (and did: `files` and `logs` were both
driven against a live RUNNING kernel and correctly reported that Kaggle exposes neither until a
kernel finishes).
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

_MOD_PATH = Path(__file__).resolve().parents[1] / "scripts" / "kaggle_push_poll.py"


def _load():
    """Import the script by path. It is a script, not a package module, so there is no import name."""
    spec = importlib.util.spec_from_file_location("_kaggle_push_poll_under_test", _MOD_PATH)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture()
def mod():
    return _load()


def _run(mod, monkeypatch, argv: list[str]) -> list[tuple]:
    """Dispatch argv through the real parser with every network function replaced by a recorder."""
    calls: list[tuple] = []
    for name in ("push", "status", "pull", "files", "logs"):
        monkeypatch.setattr(
            mod, name,
            lambda *a, _n=name, **k: (calls.append((_n, a, k)), 0)[1],
        )
    monkeypatch.setattr(sys, "argv", ["kaggle_push_poll.py", *argv])
    rc = mod.main()
    assert rc == 0, f"dispatch returned {rc} for {argv}"
    return calls


def test_every_subcommand_dispatches_to_its_own_function(mod, monkeypatch):
    """A subcommand that parses but reaches no function is the shape that ships broken."""
    cases = {
        "push": ["push", "k.py", "slug"],
        "status": ["status", "slug"],
        "pull": ["pull", "slug", "dest"],
        "files": ["files", "slug"],
        "logs": ["logs", "slug"],
    }
    for expected, argv in cases.items():
        calls = _run(mod, monkeypatch, argv)
        assert [c[0] for c in calls] == [expected], f"{argv} dispatched to {calls}"


def test_pull_forwards_the_pattern_filter(mod, monkeypatch):
    """THE LOAD-BEARING ONE. A dropped --pattern downloads the model cache; nothing else notices."""
    calls = _run(mod, monkeypatch, ["pull", "slug", "dest", "--pattern", "*.json"])
    name, args, _ = calls[0]
    assert name == "pull"
    assert "*.json" in args, f"--pattern did not reach pull(); got args={args!r}"


def test_pull_without_pattern_forwards_none_rather_than_a_silent_default(mod, monkeypatch):
    """Absent must mean "everything", explicitly -- a default glob would quietly drop artifacts."""
    calls = _run(mod, monkeypatch, ["pull", "slug", "dest"])
    _, args, _ = calls[0]
    assert args[-1] is None, f"expected an explicit None pattern, got args={args!r}"


def test_push_forwards_gpu_internet_and_dataset(mod, monkeypatch):
    """`enable_gpu` alone provisions a P100 the current Kaggle torch cannot run, so --gpu must land.

    `--no-internet` is INVERTED on the way through (the function takes `internet`), which is the
    kind of transform that silently flips. A HuggingFace download needs internet ON by default.
    """
    calls = _run(mod, monkeypatch,
                 ["push", "k.py", "slug", "--gpu", "--dataset", "owner/ds"])
    _, args, _ = calls[0]
    assert args[0] == "k.py" and args[1] == "slug"
    assert args[2] is True, "--gpu did not reach push()"
    assert args[3] is True, "internet should default to True; a model download needs it"
    assert args[4] == "owner/ds", "--dataset did not reach push()"

    calls = _run(mod, monkeypatch, ["push", "k.py", "slug", "--no-internet"])
    _, args, _ = calls[0]
    assert args[2] is False, "--gpu absent should be False"
    assert args[3] is False, "--no-internet must invert to internet=False"


def test_logs_dest_is_optional(mod, monkeypatch):
    """`logs <slug>` prints; `logs <slug> <dest>` writes. Both must parse."""
    calls = _run(mod, monkeypatch, ["logs", "slug"])
    assert calls[0][1][-1] is None
    calls = _run(mod, monkeypatch, ["logs", "slug", "out.log"])
    assert calls[0][1][-1] == "out.log"


def test_docstring_does_not_restate_an_unresolved_session_cap(mod):
    """CLAUDE.md forbids restating a ~9 h or 12.0 h Kaggle cap; this docstring used to assert one.

    Non-vacuity: the assertion below is only meaningful because the retraction text IS present, so
    the file is checked to carry both the forbidden phrasing's absence and the correction's presence.
    """
    doc = mod.__doc__ or ""
    assert doc, "module docstring is the surface this guards; it must not be empty"

    # A RETRACTION HAS TO QUOTE WHAT IT RETRACTS, and the first version of this test could not tell
    # the two apart -- it failed on the very sentence that does the withdrawing. Every retraction in
    # this repo is written that way ("NOT 'well under the ~9 h GPU cap'"), so the structural rule is
    # that each occurrence of a banned phrase must sit inside quotation marks. A bare, unquoted
    # occurrence is an ASSERTION; a quoted one is a MENTION.
    for banned in ("up to 12 h (CPU)", "up to 12 hours (CPU)"):
        total = doc.count(banned)
        quoted = doc.count('"' + banned + '"')
        assert total == quoted, (
            f"docstring ASSERTS an unresolved cap {banned!r}: {total} occurrence(s), only {quoted} "
            "of them quoted. Quote it to withdraw it, or drop it."
        )

    # Non-vacuity, two ways: the guard above passes trivially on a docstring that never mentions a
    # cap at all, so the retraction itself must be present AND must be the quoting kind.
    assert "UNRESOLVED" in doc, "the retraction text is missing, so the check above would be vacuous"
    assert "30.0 h WEEKLY" in doc, "the verified quota should replace the retracted cap"
    assert '"up to 12 h (CPU)"' in doc, (
        "the retraction should NAME the withdrawn claim verbatim and in quotes -- a reader who only "
        "remembers the old figure needs to find it and see it struck"
    )


def test_pattern_is_documented_as_a_regex_not_a_glob():
    """Measured 2026-12-13: `arm_*.json` returns the LOG ONLY and still exits 0.

    The glob form fails silently -- success line, no files -- so a reader who trusts a GLOB
    docstring concludes there was nothing to fetch. Pinned because the wrong form already cost
    30 one-file-at-a-time calls and an HTTP 429.
    """
    mod = _load()
    doc = mod.__doc__ or ""
    pull_doc = mod.pull.__doc__ or ""
    assert "REGEX" in doc, "the usage block must not advertise a GLOB"
    assert "GLOB]" not in doc, "the pull usage line still says GLOB"
    assert "REGEX, NOT A GLOB" in pull_doc
    # The working form must appear, and the broken one only as the thing being warned against.
    assert r"arm_.*\.json" in pull_doc
    assert "exits 0" in pull_doc, "the silent-success failure mode is the load-bearing half"
