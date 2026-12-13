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
SNAPSHOT = Path(
    "D:/hf_cache/hub/models--GenerTeam--GENERator-v2-prokaryote-1.2b-base/snapshots/"
    "8b2f768b0d293953518ff91d34600f9322ef1f94"
)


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
# The REAL tokenizer. These are the tests a stub tokenizer could never support.
# --------------------------------------------------------------------------------------------- #

_HAVE_SNAPSHOT = SNAPSHOT.is_dir()
_skip_no_tok = pytest.mark.skipif(
    not _HAVE_SNAPSHOT, reason=f"GENERator tokenizer snapshot absent at {SNAPSHOT}")


@pytest.fixture(scope="module")
def real_tok():
    if not _HAVE_SNAPSHOT:
        pytest.skip(f"GENERator tokenizer snapshot absent at {SNAPSHOT}")
    os.environ.setdefault("HF_HOME", "D:/hf_cache")
    from transformers import AutoTokenizer
    return AutoTokenizer.from_pretrained(str(SNAPSHOT), trust_remote_code=True)


@_skip_no_tok
def test_the_tokenizer_is_the_real_dnakmer_with_bos_enabled(real_tok):
    """If this SKIPS, Steps 2/4/5 are blocked -- a skip here reads green while proving nothing
    about BOS, which is exactly the blindness the plan's own risk flag names."""
    assert type(real_tok).__name__ == "DNAKmerTokenizer"
    assert getattr(real_tok, "add_bos_token") is True
    assert getattr(real_tok, "add_eos_token") is False
    assert real_tok.bos_token_id is not None


@_skip_no_tok
def test_a_600bp_pair_is_101_tokens_and_the_halves_reconcile(real_tok):
    """The geometry Step 4's BOS fix depends on, measured rather than assumed.

    `tok(ctx)` carries BOS; `tok(cds, add_special_tokens=False)` does not; concatenated they equal
    tokenizing the whole 600 bp pair with defaults. That IS the Step 4 contract.
    """
    import random
    rng = random.Random(0)
    ctx = "".join(rng.choice("ACGT") for _ in range(300))
    cds = "ATG" + "".join(rng.choice("ACGT") for _ in range(297))
    whole = real_tok(ctx + cds)["input_ids"]
    ctx_ids = real_tok(ctx)["input_ids"]
    cds_ids = real_tok(cds, add_special_tokens=False)["input_ids"]

    assert len(whole) == 101, len(whole)
    assert len(real_tok(ctx + cds, add_special_tokens=False)["input_ids"]) == 100
    assert ctx_ids + cds_ids == whole, "the two-half encoding must be token-identical to the whole"
    assert len(ctx_ids) + len(cds_ids) == 101
    assert whole[0] == real_tok.bos_token_id
    assert whole.count(real_tok.bos_token_id) == 1, "exactly one BOS, at position 0"


@_skip_no_tok
def test_the_repo_fake_tokenizer_could_not_have_caught_the_bos_mismatch(real_tok):
    """Non-vacuity for the whole 'real tokenizer' requirement: the existing stub has NO special
    tokens, so a test written against it is blind to BOS by construction."""
    import random
    rng = random.Random(1)
    pair = "".join(rng.choice("ACGT") for _ in range(600))
    fake_len = len(pair) // 3                      # the FakeTok convention: 1 token per 3 bases
    real_len = len(real_tok(pair)["input_ids"])    # k=6 plus BOS
    assert fake_len != real_len, (fake_len, real_len)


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
