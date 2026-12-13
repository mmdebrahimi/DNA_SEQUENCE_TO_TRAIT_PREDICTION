"""The local dry-run harness: exit-code contract, the real tokenizer, and import provenance.

The harness exists because three of four Kaggle submissions failed on defects detectable locally in
seconds. These tests guard the two properties that make it worth trusting: a fired rail stays
distinguishable from a crash, and the tokenizer is the REAL one rather than a stub that would accept
the BOS mismatch the harness was built to catch.
"""
from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DRIVER = ROOT / "scripts" / "kaggle" / "dryrun_kernel.py"


def _load_driver():
    spec = importlib.util.spec_from_file_location("_dryrun_driver", DRIVER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_driver_exists_and_imports():
    mod = _load_driver()
    assert (mod.EXIT_OK, mod.EXIT_REFUSED, mod.EXIT_HARNESS) == (0, 3, 4)


def test_driver_refuses_a_template():
    """A template carries no payload, so it cannot reproduce a payload defect."""
    mod = _load_driver()
    rc = mod.main([str(ROOT / "scripts" / "kaggle" / "cds_sizing_probe_template.py")])
    assert rc == mod.EXIT_HARNESS


def test_driver_refuses_a_missing_kernel(tmp_path):
    mod = _load_driver()
    assert mod.main([str(tmp_path / "nope.py")]) == mod.EXIT_HARNESS


def _write_fake_kernel(path: Path, body: str) -> Path:
    """A minimal stand-in for an emitted kernel: writes a results JSON, then exits as directed."""
    path.write_text(textwrap.dedent(body), encoding="utf-8")
    return path


def _run_driver(kernel: Path, tmp_path: Path, extra=()):
    """Invoke the driver through `sys.executable` -- `python3` is the MS Store stub on this host."""
    proc = subprocess.run(
        [sys.executable, str(DRIVER), str(kernel), "--genomes", "1",
         "--scratch", str(tmp_path / "scr"), "--json-out", str(tmp_path / "rec.json"), *extra],
        capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=600,
    )
    rec = json.loads((tmp_path / "rec.json").read_text(encoding="utf-8")) \
        if (tmp_path / "rec.json").is_file() else None
    return proc, rec


def test_a_fired_rail_is_exit_3_not_exit_4(tmp_path):
    """THE load-bearing split. Two of four Kaggle runs were correctly stopped by rails; a harness
    that reported a refusal as a crash would train a reader to treat refusals as noise."""
    k = _write_fake_kernel(tmp_path / "fake_refuse_kernel.py", '''
        import json, os, sys
        out = os.environ["CDS_OUT"]
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "fake_results.json"), "w", encoding="utf-8") as fh:
            json.dump({"status": "REFUSED", "refusal": "REFUSE: synthetic rail",
                       "dna_decode_resolved_from": os.path.join(out, "repo", "dna_decode")}, fh)
        raise SystemExit("REFUSE: synthetic rail")
    ''')
    proc, rec = _run_driver(k, tmp_path)
    assert proc.returncode == 3, (proc.returncode, proc.stdout[-2000:], proc.stderr[-2000:])
    assert rec["verdict"] == "REFUSED"
    assert "synthetic rail" in rec["refusal"]


def test_a_clean_kernel_is_exit_0(tmp_path):
    k = _write_fake_kernel(tmp_path / "fake_ok_kernel.py", '''
        import json, os
        out = os.environ["CDS_OUT"]
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "fake_results.json"), "w", encoding="utf-8") as fh:
            json.dump({"status": "COMPLETE",
                       "dna_decode_resolved_from": os.path.join(out, "repo", "dna_decode")}, fh)
    ''')
    proc, rec = _run_driver(k, tmp_path)
    assert proc.returncode == 0, (proc.returncode, proc.stdout[-2000:], proc.stderr[-2000:])
    assert rec["verdict"] == "OK"


def test_a_crash_is_exit_4_not_exit_3(tmp_path):
    """An ordinary exception is a HARNESS-visible error, never a refusal."""
    k = _write_fake_kernel(tmp_path / "fake_crash_kernel.py", '''
        raise RuntimeError("not a refusal")
    ''')
    proc, rec = _run_driver(k, tmp_path)
    assert proc.returncode == 4, (proc.returncode, proc.stderr[-2000:])
    assert rec["verdict"] == "KERNEL_ERROR"


def test_working_tree_import_is_an_invariant_failure(tmp_path):
    """The editable-install trap, measured on this host: from any cwd `import dna_decode` resolves
    to the WORKING TREE. A dry-run that imported it could not reproduce the dropped-`unpack()`
    defect, and would test the developer's corpus.py rather than the embedded payload."""
    k = _write_fake_kernel(tmp_path / "fake_treeimport_kernel.py", f'''
        import json, os
        out = os.environ["CDS_OUT"]
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "fake_results.json"), "w", encoding="utf-8") as fh:
            json.dump({{"status": "COMPLETE",
                       "dna_decode_resolved_from": r"{(ROOT / 'dna_decode' / '__init__.py')}"}}, fh)
    ''')
    proc, rec = _run_driver(k, tmp_path)
    assert proc.returncode == 4, (proc.returncode, proc.stderr[-2000:])
    assert rec["verdict"] == "INVARIANT_FAILED"
    assert any("WORKING TREE" in f for f in rec["invariant_failures"]), rec["invariant_failures"]


def test_a_kernel_that_never_records_its_import_provenance_fails_the_invariant(tmp_path):
    """Silence is not a pass. A missing field means the run cannot SHOW it used the payload."""
    k = _write_fake_kernel(tmp_path / "fake_silent_kernel.py", '''
        import json, os
        out = os.environ["CDS_OUT"]
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "fake_results.json"), "w", encoding="utf-8") as fh:
            json.dump({"status": "COMPLETE"}, fh)
    ''')
    proc, rec = _run_driver(k, tmp_path)
    assert proc.returncode == 4
    assert any("did not record" in f for f in rec["invariant_failures"]), rec["invariant_failures"]


# --------------------------------------------------------------------------------------------- #
# The REAL tokenizer. Measured out-of-process via the `tok_facts` fixture -- see tests/conftest.py
# for why the process boundary is load-bearing on this host. NOT a stub: the probe loads the real
# cached DNAKmerTokenizer.
# --------------------------------------------------------------------------------------------- #


def test_the_harness_tokenizer_is_real_and_reproduces_the_kaggle_geometry(tok_facts):
    """If this SKIPS, Steps 2/4/5 are blocked -- a skip here reads green while proving nothing about
    BOS, which is exactly the blindness the plan's own risk flag names."""
    assert tok_facts["tokenizer_class"] == "DNAKmerTokenizer"
    assert tok_facts["add_bos_token"] is True
    assert tok_facts["len_pair_default"] == 101
    assert tok_facts["halves_concat_equals_whole"] is True


def test_the_local_transformers_version_is_recorded_for_skew(tok_facts):
    """The dry-run bounds LOCAL train/inference agreement, not remote agreement.

    The Kaggle run reported transformers 5.20.2; this host runs its own version. The version is
    RECORDED rather than asserted equal -- pinning it would fail on every upstream bump for a reason
    unrelated to the thing under test, and the point is attributability, not a match.
    """
    ver = tok_facts["transformers_version"]
    assert ver and ver[0].isdigit(), ver
    assert tuple(int(x) for x in ver.split(".")[:2]) >= (4, 0), ver


def test_the_repo_fake_tokenizer_could_not_have_caught_the_bos_mismatch(tok_facts):
    """Non-vacuity for the whole 'real tokenizer' requirement: the existing stub has NO special
    tokens, so a test written against it is blind to BOS by construction."""
    assert tok_facts["faketok_len_for_600bp"] != tok_facts["len_pair_default"]


# --------------------------------------------------------------------------------------------- #
# The env overrides must be INERT remotely. Kaggle's kernel-push API has no env field, so a
# missing variable MUST fall back to the Kaggle default -- otherwise the remote path changed.
# --------------------------------------------------------------------------------------------- #

CDS_TEMPLATES = sorted((ROOT / "scripts" / "kaggle").glob("cds_*_template.py"))


def test_there_are_three_cds_templates_to_check():
    """Guards the two tests below against scoping to zero subjects."""
    assert len(CDS_TEMPLATES) >= 3, [p.name for p in CDS_TEMPLATES]


@pytest.mark.parametrize("tpl", CDS_TEMPLATES, ids=lambda p: p.name)
def test_every_override_falls_back_to_its_kaggle_default(tpl, monkeypatch):
    """Evaluate each override line with the variable UNSET and confirm the Kaggle value."""
    for var in ("CDS_OUT", "CDS_INPUT_ROOT", "CDS_MAX_GENOMES", "CDS_STUB_MODEL"):
        monkeypatch.delenv(var, raising=False)
    src = tpl.read_text(encoding="utf-8")
    ns: dict = {"os": os}
    for line in src.splitlines():
        if line.startswith(("OUT = os.environ", "INPUT_ROOT = os.environ",
                            "MAX_GENOMES = int(os.environ", "STUB_MODEL = os.environ")):
            exec(line, ns)                                     # noqa: S102 - one literal line
    assert ns["OUT"] == "/kaggle/working", tpl.name
    assert ns["INPUT_ROOT"] == "/kaggle/input", tpl.name
    assert ns["MAX_GENOMES"] is None, tpl.name
    assert ns["STUB_MODEL"] is False, tpl.name


@pytest.mark.parametrize("tpl", CDS_TEMPLATES, ids=lambda p: p.name)
def test_every_override_is_actually_read_so_the_fallback_test_is_not_vacuous(tpl, monkeypatch):
    """A fallback that is never overridden is indistinguishable from a hardcoded constant."""
    monkeypatch.setenv("CDS_OUT", "/scratch/x")
    monkeypatch.setenv("CDS_INPUT_ROOT", "/scratch/in")
    monkeypatch.setenv("CDS_MAX_GENOMES", "3")
    monkeypatch.setenv("CDS_STUB_MODEL", "1")
    src = tpl.read_text(encoding="utf-8")
    ns: dict = {"os": os}
    for line in src.splitlines():
        if line.startswith(("OUT = os.environ", "INPUT_ROOT = os.environ",
                            "MAX_GENOMES = int(os.environ", "STUB_MODEL = os.environ")):
            exec(line, ns)                                     # noqa: S102
    assert ns["OUT"] == "/scratch/x"
    assert ns["INPUT_ROOT"] == "/scratch/in"
    assert ns["MAX_GENOMES"] == 3
    assert ns["STUB_MODEL"] is True


@pytest.mark.parametrize("tpl", CDS_TEMPLATES, ids=lambda p: p.name)
def test_pip_is_gated_behind_the_stub_flag(tpl):
    """Locally `sys.executable` is this project's venv; an unstubbed dry-run would uninstall a
    package from the developer's environment as a side effect of running a test."""
    src = tpl.read_text(encoding="utf-8")
    assert "pip uninstall -y -q torchao" in src, tpl.name
    assert "if STUB_MODEL:" in src, tpl.name
    i = src.index("pip uninstall -y -q torchao")
    gate = src.rindex("if STUB_MODEL:", 0, i)
    assert i - gate < 1200, f"{tpl.name}: the pip call is not inside the stub gate"


@pytest.mark.parametrize("tpl", CDS_TEMPLATES, ids=lambda p: p.name)
def test_every_template_records_where_dna_decode_resolved_from(tpl):
    """Without this field the driver cannot show the run used the payload and not the editable tree."""
    src = tpl.read_text(encoding="utf-8")
    assert 'STATE["dna_decode_resolved_from"]' in src, tpl.name
