"""The local dry-run harness: exit-code contract, the real tokenizer, and import provenance.

The harness exists because three of four Kaggle submissions failed on defects detectable locally in
seconds. These tests guard the two properties that make it worth trusting: a fired rail stays
distinguishable from a crash, and the tokenizer is the REAL one rather than a stub that would accept
the BOS mismatch the harness was built to catch.
"""
from __future__ import annotations

import ast
import fnmatch
import importlib.util
import json
import os
import re
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DRIVER = ROOT / "scripts" / "kaggle" / "dryrun_kernel.py"
KAGGLE = ROOT / "scripts" / "kaggle"
CDS_TEMPLATES = sorted(KAGGLE.glob("cds_*_template.py"))
COND_TEMPLATE = KAGGLE / "cds_cond_kernel_template.py"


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


#: Enough of a results file to clear invariant 1, so these tests exercise the VERDICT branch rather
#: than tripping over import provenance on the way to it.
_PROV = 'os.path.join(out, "repo", "dna_decode")'


def test_a_kernel_that_writes_no_results_is_NO_RESULTS_WRITTEN(tmp_path):
    """The one verdict no real run has ever produced, so nothing had shown it fails CLOSED.

    Exit 0 with no `*results*.json` is the shape of a kernel that died between its last flush and
    its first write -- or of a driver whose glob stopped matching. Either way the run proves
    nothing, and 'the process came back 0' is not evidence it ran.
    """
    k = _write_fake_kernel(tmp_path / "fake_silent_exit_kernel.py", '''
        import os
        os.makedirs(os.environ["CDS_OUT"], exist_ok=True)   # exits 0, writes NOTHING
    ''')
    proc, rec = _run_driver(k, tmp_path)
    assert proc.returncode == 4, (proc.returncode, proc.stdout[-2000:], proc.stderr[-2000:])
    assert rec["verdict"] == "NO_RESULTS_WRITTEN"
    assert rec["results_found"] is False


def test_an_unreadable_results_file_is_not_a_pass(tmp_path):
    """`read_results` returns None on a JSONDecodeError, so a truncated flush lands in the same
    fail-closed branch. Pinned separately because the CAUSE differs: here the file exists."""
    k = _write_fake_kernel(tmp_path / "fake_truncated_kernel.py", '''
        import os
        out = os.environ["CDS_OUT"]
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "fake_results.json"), "w", encoding="utf-8") as fh:
            fh.write('{"status": "COMPL')        # a flush cut mid-write
    ''')
    proc, rec = _run_driver(k, tmp_path)
    assert proc.returncode == 4, (proc.returncode, proc.stdout[-2000:])
    assert rec["verdict"] == "NO_RESULTS_WRITTEN"


def test_a_kernel_that_records_ERROR_but_exits_zero_is_not_OK(tmp_path):
    """THE FAIL-OPEN THIS BRANCH WAS ADDED FOR, and no test reached it before now.

    The cond kernel's `main()` CATCHES its exception, records `status=ERROR` and returns, so the
    process exits 0. The existing crash test raises instead, which lands in the `rc != 0` branch --
    so deleting the `status == "ERROR"` branch would not have failed a single test, and a run that
    printed `=== ERROR in 0.0 min ===` would have been graded by its exit code alone.
    """
    k = _write_fake_kernel(tmp_path / "fake_caught_error_kernel.py", f'''
        import json, os
        out = os.environ["CDS_OUT"]
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "fake_results.json"), "w", encoding="utf-8") as fh:
            json.dump({{"status": "ERROR", "error": "caught and recorded, not raised",
                       "dna_decode_resolved_from": {_PROV}}}, fh)
    ''')
    proc, rec = _run_driver(k, tmp_path)
    # NON-VACUITY: the kernel really did exit 0, so the `rc != 0` branch cannot be what fired.
    assert rec["kernel_exit"] == 0, rec
    assert proc.returncode == 4, (proc.returncode, proc.stdout[-2000:])
    assert rec["verdict"] == "KERNEL_ERROR", rec
    assert "caught and recorded" in rec["kernel_error"]


def test_an_incomplete_scoring_grid_is_not_reported_COMPLETE(tmp_path):
    """The kernel-side completeness guard sets `status=INCOMPLETE_SCORING` and returns NORMALLY.

    It was shown firing once, on a temporary template copy with TIME_BUDGET_MIN cut to 0.4 min,
    which was then deleted -- so the driver half of that chain had no standing evidence. Only
    COMPLETE is a pass; an unrecognised status cannot confirm completion.
    """
    k = _write_fake_kernel(tmp_path / "fake_short_grid_kernel.py", f'''
        import json, os
        out = os.environ["CDS_OUT"]
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "fake_results.json"), "w", encoding="utf-8") as fh:
            json.dump({{"status": "INCOMPLETE_SCORING",
                       "scoring_incomplete": {{"n_expected": 30, "n_scored": 6}},
                       "dna_decode_resolved_from": {_PROV}}}, fh)
    ''')
    proc, rec = _run_driver(k, tmp_path)
    assert proc.returncode == 4, (proc.returncode, proc.stdout[-2000:])
    assert rec["verdict"] == "STATUS_NOT_COMPLETE:INCOMPLETE_SCORING", rec["verdict"]


# --------------------------------------------------------------------------------------------- #
# Invariant 2 -- the manifest-vs-corpus check. Reachable only when the run leaves BOTH a
# `*manifest*.json` and a `*corpus*.txt`, which no fake kernel did, so the driver's only use of
# `assert_manifest_matches_corpus` had never executed in a test. The helper's own unit tests live
# in tests/test_glm_cds_cond_corpus.py; these two pin the WIRING, in both directions.
# --------------------------------------------------------------------------------------------- #

_CORPUS_KERNEL = '''
    import json, os
    out = os.environ["CDS_OUT"]
    os.makedirs(out, exist_ok=True)
    n, context, length = 20, 30, 30
    rows = ["A" * context + "ATG" + "C" * (length - 3) for _ in range(n)]
    with open(os.path.join(out, "fake_corpus.txt"), "w", encoding="utf-8", newline="\\n") as fh:
        for r in rows:
            fh.write(r + "\\n")
    with open(os.path.join(out, "fake_manifest.json"), "w", encoding="utf-8") as fh:
        json.dump({"corpus_bp": n * %s,
                   "geometry": {"pair_bp": context + length, "cds_offset": context}}, fh)
    with open(os.path.join(out, "fake_results.json"), "w", encoding="utf-8") as fh:
        json.dump({"status": "COMPLETE",
                   "dna_decode_resolved_from": os.path.join(out, "repo", "dna_decode")}, fh)
'''


def test_the_driver_catches_a_manifest_that_disagrees_with_its_corpus(tmp_path):
    """`corpus_bp = n * length` on rows of `context + length` bases -- the committed defect, which
    reported 17,657,400 bp for a 35,373,658-byte file. Here at tractable size, same arithmetic."""
    k = _write_fake_kernel(tmp_path / "fake_badbp_kernel.py", _CORPUS_KERNEL % "length")
    proc, rec = _run_driver(k, tmp_path)
    assert proc.returncode == 4, (proc.returncode, proc.stdout[-2000:])
    assert rec["verdict"] == "INVARIANT_FAILED", rec["verdict"]
    assert any("manifest-vs-corpus" in f for f in rec["invariant_failures"]), \
        rec["invariant_failures"]


def test_the_same_kernel_with_the_right_corpus_bp_passes(tmp_path):
    """Non-vacuity for the test above: it fails for the ARITHMETIC, not for writing a manifest."""
    k = _write_fake_kernel(tmp_path / "fake_goodbp_kernel.py", _CORPUS_KERNEL % "(context + length)")
    proc, rec = _run_driver(k, tmp_path)
    assert proc.returncode == 0, (proc.returncode, proc.stdout[-2000:], proc.stderr[-2000:])
    assert rec["verdict"] == "OK"
    assert rec["invariant_failures"] == []


def _driver_invariant_globs() -> list[str]:
    """The glob patterns the driver feeds to `_one`, read OUT of the driver rather than restated.

    Restating them is how a test stops describing the code it guards: the driver could change
    `*manifest*.json` and this check would keep passing against the old pattern.
    """
    src = DRIVER.read_text(encoding="utf-8")
    pats = re.findall(r'_one\([^,]+,\s*"([^"]+)"\)', src)
    assert len(pats) == 3, pats          # results, manifest, corpus
    return pats


def _glob_hits(src: str, pattern: str) -> list[str]:
    """Every `OUT + "/<name>"` literal in a template whose basename matches `pattern`."""
    names = re.findall(r'OUT \+ "/([^"]+)"', src)
    assert names, "no OUT-relative paths at all -- the check would be vacuous"
    return [n for n in names if fnmatch.fnmatch(n, pattern)]


@pytest.mark.parametrize("tpl", CDS_TEMPLATES, ids=lambda p: p.name)
def test_each_kernel_writes_exactly_one_file_per_globbed_invariant_input(tpl):
    """`_one()` returns None on zero hits AND on two or more, and invariant 2 is then skipped with
    NOTHING RECORDED -- so a kernel that grew a second `*manifest*.json` would stop being checked
    and the record would look identical to a clean run. That is fail-OPEN, which is why the
    uniqueness the globs assume is pinned here, on the kernel side, where it is a property of a
    handful of literals.

    Matched with `fnmatch` against the driver's OWN patterns, not against a substring: a substring
    test on a list already filtered by that substring is a tautology, which is what this test
    asserted when first committed.
    """
    src = tpl.read_text(encoding="utf-8")
    for pattern in _driver_invariant_globs():
        hits = _glob_hits(src, pattern)
        assert len(hits) == 1, (tpl.name, pattern, hits)


def test_the_uniqueness_check_rejects_a_kernel_that_grew_a_second_manifest():
    """Non-vacuity by mutation: the tautological first version passed this input."""
    src = COND_TEMPLATE.read_text(encoding="utf-8")
    pattern = next(p for p in _driver_invariant_globs() if "manifest" in p)
    assert len(_glob_hits(src, pattern)) == 1
    grown = src + '\nSCORING_MANIFEST = OUT + "/scoring_manifest.json"\n'
    assert len(_glob_hits(grown, pattern)) == 2, "a second manifest literal is not detected"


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

#: THE OVERRIDE TABLE, and it is a table rather than four hand-listed prefixes because the hand
#: listing is exactly how `CDS_MAX_STEPS` slipped: it was added to all three templates on
#: 2026-12-12 and to the driver's `build_env`, and the two tests below -- written before it existed
#: -- kept passing while covering four of five variables. One table now feeds both directions AND
#: the completeness check against the templates' real reads, so a sixth variable cannot be silently
#: uncovered: `test_every_cds_override_a_template_reads_is_in_the_table` fails until it is listed.
#:
#: env var -> (the assignment line's prefix, the module name it binds, the KAGGLE value when unset,
#:             the string to override it with, the value that override must parse to)
OVERRIDES = {
    "CDS_OUT": ("OUT = os.environ", "OUT", "/kaggle/working", "/scratch/x", "/scratch/x"),
    "CDS_INPUT_ROOT": ("INPUT_ROOT = os.environ", "INPUT_ROOT", "/kaggle/input",
                       "/scratch/in", "/scratch/in"),
    "CDS_MAX_GENOMES": ("MAX_GENOMES = int(os.environ", "MAX_GENOMES", None, "3", 3),
    "CDS_STUB_MODEL": ("STUB_MODEL = os.environ", "STUB_MODEL", False, "1", True),
    "CDS_MAX_STEPS": ("MAX_STEPS_DRYRUN = int(os.environ", "MAX_STEPS_DRYRUN", None, "24", 24),
    # THE CHAIN KNOBS. FIVE of these were read by the cond template from 2026-12-13 and never
    # registered here, so this registry -- whose entire job is to catch an unregistered override --
    # was red for the whole of that work and nobody saw it, because the test selection that was run
    # did not include this file. That is the same failure the comment above describes, one layer up:
    # the mechanism existed and the thing that RUNS it did not cover the file.
    "CDS_RESUME_FROM": ("RESUME_FROM = os.environ", "RESUME_FROM", "", "/scratch/ck", "/scratch/ck"),
    "CDS_LINK_TARGET_STEPS": ("LINK_TARGET_STEPS = int(os.environ", "LINK_TARGET_STEPS", None,
                              "24", 24),
    "CDS_CHECKPOINT_OUT": ("CHECKPOINT_OUT = os.environ", "CHECKPOINT_OUT", "", "/scratch/out",
                           "/scratch/out"),
    "CDS_TRAIN_BUDGET_MIN": ("TRAIN_BUDGET_MIN = float(os.environ", "TRAIN_BUDGET_MIN", None,
                             "99", 99.0),
    # NAMES THE INTERMEDIATE, and that is deliberate. This knob's value is produced by TWO lines
    # (`_ds = os.environ.get(...)` then `DRYRUN_SEED = int(_ds) if _ds else None`), and the table
    # evaluates ONE line, so naming DRYRUN_SEED leaves it unbound. `_ds` IS the environment read,
    # which is what this registry is about; that the derived value is None at defaults is asserted
    # separately by test_the_dryrun_seed_cannot_affect_a_real_run in the chain-resume file.
    # Collapsing the template to one line was the alternative and is rejected: `int(...) or None`
    # would silently turn a legitimate seed of 0 into "unset".
    "CDS_DRYRUN_SEED": ("_ds = os.environ", "_ds", "", "7", "7"),
    "CDS_LINK_ARMS": ("LINK_ARMS = os.environ", "LINK_ARMS", "", "cond", "cond"),
    "CDS_LINK_SCORE": ("LINK_SCORE = os.environ", "LINK_SCORE", "", "none", "none"),
    # THE SCORE-ONLY KNOBS. SIX of these were read by the cond template and never registered here,
    # so this registry -- whose entire job is to catch an unregistered override -- was red again,
    # for the SECOND time, through the whole of the score-only and duration-curve work.
    # THE CAUSE WAS NOT THE ONE ABOVE. That one was a test SELECTION that did not reach this file.
    # This file was run every tick; its five failures were read as a count, labelled "pre-existing
    # at HEAD", and carried forward across several sessions without anybody reading the NAMES. A
    # failure count is not a diagnosis: all five named one file and four of them were this single
    # root cause. Re-deriving that took one command, and nothing re-derived it for days.
    # TWO BOUND NAMES DIFFER FROM THEIR VARIABLE -- CDS_SEEDS binds SEED_LIST and CDS_SCORE_SETS
    # binds SET_LIST -- so a reader matching on the variable name alone will not find these lines.
    "CDS_SCORE_ONLY": ("SCORE_ONLY = os.environ", "SCORE_ONLY", False, "1", True),
    "CDS_SCORE_BASE": ("SCORE_BASE = os.environ", "SCORE_BASE", False, "1", True),
    "CDS_SCORE_ADAPTERS": ("SCORE_ADAPTERS = os.environ", "SCORE_ADAPTERS", "",
                           "l3_x:88287:0b8abe1b68981ad2", "l3_x:88287:0b8abe1b68981ad2"),
    "CDS_SCORE_SETS": ("SET_LIST = os.environ", "SET_LIST", "cds,cds_frameshift1", "cds", "cds"),
    "CDS_SEEDS": ("SEED_LIST = os.environ", "SEED_LIST", "7,11,13,17,19", "23,29", "23,29"),
    "CDS_RECONCILE": ("RECONCILE = os.environ", "RECONCILE", "",
                      "l3_x:11:0.92400:0.99770:0.62260", "l3_x:11:0.92400:0.99770:0.62260"),
}

#: The overrides the DRY-RUN DRIVER itself must set. The chain AND score-only knobs are
#: deliberately NOT here: they are per-LINK / per-ARM values a caller supplies (verify_chain_on_real_kernel.py and
#: verify_auto_resume_mount.py both do), and a driver that forced a resume would make every plain
#: dry run a chain link. For these the Kaggle default IS the right local behaviour -- it is Arm A's.
#: The completeness property is unchanged: every CDS_ variable a template reads is still registered
#: in OVERRIDES above, which is what catches an unregistered knob.
DRIVER_SET = ("CDS_OUT", "CDS_INPUT_ROOT", "CDS_MAX_GENOMES", "CDS_STUB_MODEL", "CDS_MAX_STEPS")
CALLER_SET = tuple(k for k in OVERRIDES if k not in DRIVER_SET)

_LINE_PREFIXES = tuple(v[0] for v in OVERRIDES.values())


def _cds_vars_read(tpl) -> set:
    """The `CDS_*` variable names a template actually reads from the environment."""
    return set(re.findall(r'os\.environ\.get\(\s*"(CDS_[A-Z_]+)"',
                          tpl.read_text(encoding="utf-8")))


def _eval_override_lines(tpl) -> dict:
    """Exec every override assignment line present in `tpl` and return the namespace.

    Deliberately NOT a per-template count of 5. `MAX_STEPS_DRYRUN` is DEFINED but never read in
    `cds_sizing_probe_template.py` -- that probe times cells rather than running a training loop --
    so requiring all five lines in every template would pin a dead assignment in place and fail an
    honest cleanup. The variables are asserted over `ns` where present, and completeness is carried
    by the UNION across templates below, which is the property that was actually missing.
    """
    ns: dict = {"os": os}
    for line in tpl.read_text(encoding="utf-8").splitlines():
        if line.startswith(_LINE_PREFIXES):
            exec(line, ns)                                     # noqa: S102 - one literal line
    assert len(ns) > 1, f"{tpl.name}: no override lines matched at all"
    return ns


def test_there_are_three_cds_templates_to_check():
    """Guards the tests below against scoping to zero subjects."""
    assert len(CDS_TEMPLATES) >= 3, [p.name for p in CDS_TEMPLATES]


@pytest.mark.parametrize("tpl", CDS_TEMPLATES, ids=lambda p: p.name)
def test_every_override_falls_back_to_its_kaggle_default(tpl, monkeypatch):
    """Evaluate each override line with the variable UNSET and confirm the Kaggle value."""
    for var in OVERRIDES:
        monkeypatch.delenv(var, raising=False)
    ns = _eval_override_lines(tpl)
    for var in _cds_vars_read(tpl):
        _pfx, name, kaggle_default, _s, _p = OVERRIDES[var]
        # LOUD, not skipped: the template reads this variable, so its assignment line MUST have
        # been evaluated. Skipping a missing binding would turn a reformatted line into a pass.
        assert name in ns, f"{tpl.name} reads {var} but no `{_pfx}...` line was evaluated"
        assert ns[name] is kaggle_default or ns[name] == kaggle_default, (tpl.name, var, ns[name])


@pytest.mark.parametrize("tpl", CDS_TEMPLATES, ids=lambda p: p.name)
def test_every_override_is_actually_read_so_the_fallback_test_is_not_vacuous(tpl, monkeypatch):
    """A fallback that is never overridden is indistinguishable from a hardcoded constant."""
    for var, (_, _n, _k, override, _p) in OVERRIDES.items():
        monkeypatch.setenv(var, override)
    ns = _eval_override_lines(tpl)
    for var in _cds_vars_read(tpl):
        _pfx, name, kaggle_default, _s, parsed = OVERRIDES[var]
        assert name in ns, f"{tpl.name} reads {var} but no `{_pfx}...` line was evaluated"
        assert ns[name] == parsed, (tpl.name, var, ns[name])
        assert ns[name] != kaggle_default, (tpl.name, var)      # the override really moved it


@pytest.mark.parametrize("tpl", CDS_TEMPLATES, ids=lambda p: p.name)
def test_every_cds_override_a_template_reads_is_in_the_table(tpl):
    """The completeness direction the hand-listed prefixes could not hold.

    `CDS_MAX_STEPS` was read by all three templates for a day while the inertness tests covered
    four of five variables and stayed green. This reads the variable names OUT of the template and
    fails until each is in the table, so a new override cannot arrive uncovered.
    """
    read = _cds_vars_read(tpl)
    assert read, tpl.name                                       # not vacuous: it reads some
    assert read <= set(OVERRIDES), (tpl.name, sorted(read - set(OVERRIDES)))


def test_every_table_entry_is_an_override_some_template_really_reads():
    """The other direction, as a UNION so no single template is forced to keep a dead assignment.

    Together with the subset check above this is the completeness property the hand-listed prefix
    tuple could not hold: a variable read anywhere must be in the table, and a table entry read
    nowhere is a stale row.
    """
    union = set().union(*(_cds_vars_read(t) for t in CDS_TEMPLATES))
    assert union == set(OVERRIDES), sorted(union ^ set(OVERRIDES))


def test_the_driver_sets_every_override_the_templates_read(monkeypatch, tmp_path):
    """A variable a template reads but the driver never sets is inert LOCALLY too -- which makes
    the local dry-run quietly take the Kaggle path (for `CDS_MAX_STEPS`, the full 6792-step cap)."""
    for k in [k for k in os.environ if k.startswith("CDS_")]:
        monkeypatch.delenv(k, raising=False)
    mod = _load_driver()
    env = mod.build_env(tmp_path, tmp_path / "in", 3, "D:/hf_cache", 24)
    driver_sets = {k for k in env if k.startswith("CDS_")}
    assert set(DRIVER_SET) <= driver_sets, sorted(set(DRIVER_SET) - driver_sets)
    assert env["CDS_MAX_STEPS"] == "24" and env["CDS_STUB_MODEL"] == "1"
    # The chain knobs must NOT be set by the driver, or every plain dry run becomes a chain link.
    assert not (set(CALLER_SET) & driver_sets), sorted(set(CALLER_SET) & driver_sets)
    # and the split must be exhaustive, so a knob cannot escape both groups
    assert set(DRIVER_SET) | set(CALLER_SET) == set(OVERRIDES)
    assert CALLER_SET, "an empty caller set would make the assertion above vacuous"
    # A developer's exported CDS_MIN_CORPUS must not leak into a dry-run.
    monkeypatch.setenv("CDS_MIN_CORPUS", "999999")
    assert "CDS_MIN_CORPUS" not in mod.build_env(tmp_path, tmp_path / "in", 3, "D:/hf", 24)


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


# --------------------------------------------------------------------------------------------- #
# The `if STUB_MODEL:` branches. The override tests above prove the FLAG parses; these prove what
# the flag GATES. Static first (a stub reachable on Kaggle would replace the 1.2B model with a
# 32-hidden toy on the remote run), then behavioural for the canned scoring result.
# --------------------------------------------------------------------------------------------- #


def _if_stub_model_line_ranges(tree) -> list[tuple[int, int]]:
    """Line spans of every `if STUB_MODEL:` body in `tree` (the gate, not its else-branch)."""
    out = []
    for n in ast.walk(tree):
        if isinstance(n, ast.If) and isinstance(n.test, ast.Name) and n.test.id == "STUB_MODEL":
            body = n.body
            out.append((body[0].lineno, max(getattr(s, "end_lineno", s.lineno) for s in body)))
    return out


def _ungated_stub_calls(src: str) -> list[str]:
    """Calls to a `_stub*` helper that sit OUTSIDE every `if STUB_MODEL:` body.

    Returned rather than asserted so the same predicate grades a real template and a deliberately
    broken copy of one -- a check that has only ever been run on passing input is a check nobody
    has tested.
    """
    tree = ast.parse(src)
    ranges = _if_stub_model_line_ranges(tree)
    stub_names = {n.name for n in ast.walk(tree)
                  if isinstance(n, ast.FunctionDef) and n.name.startswith("_stub")}
    calls = [n for n in ast.walk(tree)
             if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)
             and n.func.id in stub_names]
    assert calls, "no stub call sites at all -- the check would be vacuous"
    return [f"{c.func.id}:{c.lineno}" for c in calls
            if not any(lo <= c.lineno <= hi for lo, hi in ranges)]


def _ungated_peft_handlers(src: str) -> list[str]:
    """peft `except ImportError` handlers that do NOT open with `if not STUB_MODEL: raise`."""
    bad, seen = [], 0
    for node in ast.walk(ast.parse(src)):
        if not isinstance(node, ast.Try) or "peft" not in ast.unparse(node.body):
            continue
        for h in node.handlers:
            if h.type is None or "ImportError" not in ast.unparse(h.type):
                continue
            seen += 1
            first = h.body[0]
            # AN UNCONDITIONAL RAISE SATISFIES THIS MAXIMALLY and must not be reported as a defect.
            # The property being enforced is that a missing peft can never leave the remote run
            # silently fine-tuning all 1.2B parameters through an identity wrapper. `if not
            # STUB_MODEL: raise` permits the stub to continue; a bare `raise` permits nobody to.
            # The resume path is deliberately the stricter kind -- the stub's identity wrapper can
            # stand in for ATTACHING a fresh LoRA but not for LOADING a trained one, which would
            # resume from an untrained module while reporting a resumed run.
            if isinstance(first, ast.Raise):
                continue
            if not (isinstance(first, ast.If) and ast.unparse(first.test) == "not STUB_MODEL"
                    and isinstance(first.body[0], ast.Raise)):
                bad.append(f"line {h.lineno}: {ast.unparse(first)[:60]}")
    assert seen >= 2, f"found {seen} peft ImportError handlers; expected the import guard AND the " \
                      "LoRA wrap, so the check is not scoped to zero subjects"
    return bad


@pytest.mark.parametrize("tpl", CDS_TEMPLATES, ids=lambda p: p.name)
def test_the_stub_substitutes_are_reachable_only_under_the_stub_flag(tpl):
    """Every CALL to a stub substitute sits inside an `if STUB_MODEL:` body.

    The stub's narrowness is the entire basis for trusting the dry-run, and that argument assumes
    the remote run cannot reach it. A call that drifted out of the gate would make a Kaggle run
    train a 32-hidden toy and report numbers for it.
    """
    assert _ungated_stub_calls(tpl.read_text(encoding="utf-8")) == [], tpl.name


@pytest.mark.parametrize("tpl", CDS_TEMPLATES, ids=lambda p: p.name)
def test_a_missing_peft_is_tolerated_only_under_the_stub_flag(tpl):
    """`peft` is deliberately undeclared here (the heavy stack lives in the `ml` extra), so the
    dry-run proceeds without it and records the coverage it costs. REMOTELY the same silence would
    mean `get_peft_model` degenerates to identity and the run fine-tunes all 1.2B parameters
    instead of a LoRA adapter -- so each handler must re-raise unless the stub flag is set."""
    assert _ungated_peft_handlers(tpl.read_text(encoding="utf-8")) == [], tpl.name


def test_both_stub_gate_checks_reject_a_template_whose_gate_is_removed():
    """Non-vacuity, by MUTATION rather than by assertion -- the two checks above pass on every
    template today, which on its own is equally consistent with their checking nothing."""
    src = (ROOT / "scripts" / "kaggle" / "cds_cond_kernel_template.py").read_text(encoding="utf-8")
    # (1) the call is no longer conditional on the flag
    unflagged = src.replace("if STUB_MODEL:", "if True:")
    assert unflagged != src
    assert _ungated_stub_calls(unflagged), "the stub-gate check accepts an ungated stub call"
    # (2) the peft re-raise is dropped, so a remote import failure would be swallowed
    swallowed = re.sub(r"\n(\s+)if not STUB_MODEL:\n\s+raise\n", "\n", src)
    assert swallowed != src
    assert _ungated_peft_handlers(swallowed), "the peft-gate check accepts a swallowed ImportError"


def _load_cond_under_stub(tmp_path, monkeypatch):
    """Load the conditioned template with the stub flag ALREADY SET, so `STUB_MODEL` is True the
    way a dry-run sets it rather than by patching the attribute afterwards.

    Loaded fresh per test: the module's `STATE` is module-level mutable, and a fresh exec is the
    cheapest way to keep these cases independent. Only constants and `def`s run at import.
    `CDS_OUT` is redirected so `note()`'s flush writes into tmp_path, not `/kaggle/working`.
    """
    monkeypatch.setenv("CDS_STUB_MODEL", "1")
    monkeypatch.setenv("CDS_OUT", str(tmp_path))
    spec = importlib.util.spec_from_file_location("_cds_cond_tpl_under_stub", COND_TEMPLATE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.STUB_MODEL is True
    return mod


def test_the_canned_arm_result_is_deterministic_and_stamped_synthetic(tmp_path, monkeypatch):
    """Determinism is what lets a dry-run be re-run and compared; the stamp is what stops any of
    its numbers being read as a measurement."""
    K = _load_cond_under_stub(tmp_path, monkeypatch)
    a = K._stub_arm_result("finetuned", "cds", 7)
    assert a == K._stub_arm_result("finetuned", "cds", 7)
    assert a != K._stub_arm_result("finetuned", "cds", 11)       # the seed really moves it
    assert a["SYNTHETIC_DRYRUN"] is True
    assert set(a["model"]) == set(a["null"]) and K.PRIMARY_MODE in a["model"]


def test_the_canned_result_drives_step7_down_a_real_branch_not_straight_to_indeterminate(
        tmp_path, monkeypatch):
    """The stub's value claim, pinned: steps 6 and 7 were EDITED and had never executed, and
    scoring is the one place a defect costs remote hours instead of local seconds.

    A canned result valued anywhere would make step6 run and step7 return
    INDETERMINATE_UNDERPOWERED without touching the per-seed arithmetic, the control comparison or
    the frozen bar -- a green dry-run covering nothing. The `+0.18` on the control set exists for
    exactly that reason, so the branch it reaches is what gets asserted.
    """
    K = _load_cond_under_stub(tmp_path, monkeypatch)
    merged = {a["score_label"]: "/stub/%s" % a["name"] for a in K.TRAIN_ARMS}
    K.step6_score(None, merged, "cpu")

    n_expected = len(K.SEEDS) * (len(K.TRAIN_ARMS) + 1) * 2      # +1 for the untrained base arm
    assert K.STATE["scoring_expected"]["n_cells"] == n_expected
    assert len(K.STATE["arms"]) == n_expected
    assert "scoring_incomplete" not in K.STATE
    assert K.STATE["scoring_is_SYNTHETIC_DRYRUN"] is True

    K.step7_verdict()
    summary = K.STATE["summary"]
    # The prefix-collision concern, pinned rather than argued: `finetuned` and
    # `finetuned_bare_padmasked` must stay SEPARATE keys, or the control folds into the graded arm.
    assert len(summary) == (len(K.TRAIN_ARMS) + 1) * 2, sorted(summary)
    assert "finetuned/cds" in summary and "finetuned_bare_padmasked/cds" in summary
    assert summary["finetuned/cds"]["n_seeds"] == len(K.SEEDS)
    # Step 7 got past the power gate AND the control separated, so the arithmetic really ran.
    assert K.STATE["verdict"] != "INDETERMINATE_UNDERPOWERED", K.STATE["verdict_why"]
    ctrl = summary["finetuned/cds_frameshift1"]["mean_gap"]
    real = summary["finetuned/cds"]["mean_gap"]
    assert ctrl - real > (summary["finetuned/cds"]["spread"] or 0.0), (real, ctrl)


def test_a_grid_cut_by_budget_costs_SEEDS_not_an_ARM_and_is_refused_as_incomplete(
        tmp_path, monkeypatch):
    """Seed-major order is the load-bearing choice, and it was only ever demonstrated on a
    temporary template copy that was deleted afterwards.

    Arm-major order would score base, then cond, then the control -- so a cut deletes the CONTROL
    ARM ENTIRELY and the run loses its only attribution. Seed-major completes every arm at seed 7
    before any arm reaches seed 11, so a cut costs power evenly. Cut here after exactly one seed
    block by moving the budget below any clock reading, which fires the real guard rather than a
    patched `mins()` whose call count is an implementation detail.
    """
    K = _load_cond_under_stub(tmp_path, monkeypatch)
    cells_per_seed = (len(K.TRAIN_ARMS) + 1) * 2
    seen: list[tuple] = []
    real_run_arm = K.run_arm

    def counting(cli, label, path, device, natural_set, seed):
        seen.append((label, natural_set, seed))
        if len(seen) == cells_per_seed:
            K.TIME_BUDGET_MIN = -1.0                            # cut at the NEXT cell
        return real_run_arm(cli, label, path, device, natural_set, seed)

    monkeypatch.setattr(K, "run_arm", counting)
    merged = {a["score_label"]: "/stub/%s" % a["name"] for a in K.TRAIN_ARMS}
    K.step6_score(None, merged, "cpu")

    cut = K.STATE.get("scoring_incomplete")
    assert cut, "the completeness guard did not fire"
    assert cut["n_scored"] == cells_per_seed
    assert cut["n_missed"] == cut["n_expected"] - cells_per_seed
    # THE PAYOFF: one seed block covers EVERY arm, including the control arm scored last.
    assert {lab for lab, _ns, _sd in seen} == set(K.STATE["scoring_expected"]["arms"])
    assert {ns for _lab, ns, _sd in seen} == {"cds", "cds_frameshift1"}
    assert {sd for *_x, sd in seen} == {K.SEEDS[0]}              # exactly one seed, not one arm


def test_the_seed_major_claim_is_not_vacuous_because_arm_major_would_fail_it(tmp_path, monkeypatch):
    """The test above passes; this shows the assertion it passes is DISCRIMINATING.

    Same cells, same cut point, the other enumeration order. Under arm-major the first block is one
    ARM at every seed, so the control arm -- scored last -- contributes nothing at all, which is
    precisely the failure seed-major order exists to prevent.
    """
    K = _load_cond_under_stub(tmp_path, monkeypatch)
    arms = ["base"] + [a["score_label"] for a in K.TRAIN_ARMS]
    sets = ("cds", "cds_frameshift1")
    cells_per_seed = len(arms) * len(sets)

    seed_major = [(lab, ns, sd) for sd in K.SEEDS for lab in arms for ns in sets]
    arm_major = [(lab, ns, sd) for lab in arms for ns in sets for sd in K.SEEDS]
    assert len(seed_major) == len(arm_major)

    assert {lab for lab, _, _ in seed_major[:cells_per_seed]} == set(arms)
    assert {lab for lab, _, _ in arm_major[:cells_per_seed]} != set(arms)
    assert len({lab for lab, _, _ in arm_major[:cells_per_seed]}) == 1   # one arm, all its seeds
    # And the live kernel really enumerates the seed-major one.
    K.step6_score(None, {a["score_label"]: "/stub" for a in K.TRAIN_ARMS}, "cpu")
    assert [(a["arm"], a["natural_set"], a["seed"]) for a in K.STATE["arms"]] == seed_major


def test_a_directory_is_not_a_genome_so_staging_counts_FILES(tmp_path):
    """`find_genome_pairs` tests for both FILES, never for a directory listing.

    This host's refseq cache holds 680 accession directories of which only ~465 carry a
    `genome.fna`; the rest are empty shells. Counting directories would stage an absent genome
    under a real accession name and the kernel would report a small corpus rather than a fault.
    """
    mod = _load_driver()
    cache = tmp_path / "refseq_cache"
    (cache / "GCF_complete").mkdir(parents=True)
    (cache / "GCF_complete" / "genome.fna").write_text(">c\nACGT\n", encoding="utf-8")
    (cache / "GCF_complete" / "annotations.gff3").write_text("##gff-version 3\n", encoding="utf-8")
    (cache / "GCF_shell").mkdir()                                   # an empty shell
    (cache / "GCF_fasta_only").mkdir()
    (cache / "GCF_fasta_only" / "genome.fna").write_text(">c\nACGT\n", encoding="utf-8")

    assert [p.name for p in mod.find_genome_pairs(cache, 1)] == ["GCF_complete"]
    # Asking for more than exist is a HARNESS fault, not a quietly shorter run.
    with pytest.raises(mod.HarnessError, match="only 1 of the requested 2"):
        mod.find_genome_pairs(cache, 2)
    with pytest.raises(mod.HarnessError, match="refseq cache absent"):
        mod.find_genome_pairs(tmp_path / "nope", 1)


def _ungated_stub_flag_reads(src: str) -> list[int]:
    """Lines where `STUB_MODEL` is READ as something other than the test of an `if`.

    One predicate, used by both the real-template test and the mutation that grades it -- a
    mutation checked by a reimplementation proves the reimplementation works, not the shipped check.
    """
    tree = ast.parse(src)
    gated = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.If):
            t = n.test.operand if (isinstance(n.test, ast.UnaryOp)
                                   and isinstance(n.test.op, ast.Not)) else n.test
            if isinstance(t, ast.Name) and t.id == "STUB_MODEL":
                gated.add(id(t))
    loads = [n for n in ast.walk(tree)
             if isinstance(n, ast.Name) and n.id == "STUB_MODEL"
             and isinstance(n.ctx, ast.Load)]
    assert len(loads) >= 4, f"the flag is read only {len(loads)} times -- check would be vacuous"
    return sorted(n.lineno for n in loads if id(n) not in gated)


@pytest.mark.parametrize("tpl", CDS_TEMPLATES, ids=lambda p: p.name)
def test_every_read_of_the_stub_flag_is_an_if_test(tpl):
    """Closes the gate question for all three templates, not just the one with a canned arm result.

    The call-site test above comes at this from the stub HELPERS; this one from the FLAG. Every load
    of `STUB_MODEL` must be the test of an `if` (bare, or under `not`), so there is no third shape
    -- no truthy value folded into a config, no `note(..., stub=STUB_MODEL)` that reads like a gate
    without being one. The floor in `_ungated_stub_flag_reads` keeps it non-vacuous; an exact
    per-template count is deliberately NOT restated here, because the first version of this
    docstring said "cond 5" when the real figure is 6.
    """
    assert _ungated_stub_flag_reads(tpl.read_text(encoding="utf-8")) == [], tpl.name


def test_the_if_test_check_rejects_a_flag_read_that_is_not_a_gate():
    """Non-vacuity: a read smuggled into a call argument must be detected, not accepted."""
    src = COND_TEMPLATE.read_text(encoding="utf-8")
    smuggled = src.replace('note("pip_skipped_dryrun", reason=',
                           'note("pip_skipped_dryrun", stub=STUB_MODEL, reason=', 1)
    assert smuggled != src
    assert _ungated_stub_flag_reads(smuggled), \
        "a STUB_MODEL read smuggled into a call argument is not detected"


def test_the_override_binding_check_fires_on_a_reformatted_assignment(tmp_path):
    """Non-vacuity for the `name in ns` assertion, which replaced a silent `continue`.

    The prefix match is literal, so wrapping the right-hand side in parentheses still reads the
    variable while no longer starting with the tested prefix. Before this assertion that produced a
    PASS covering one fewer variable.
    """
    src = COND_TEMPLATE.read_text(encoding="utf-8")
    old = 'STUB_MODEL = os.environ.get("CDS_STUB_MODEL", "") == "1"'
    assert old in src
    broken = tmp_path / "cds_reformatted_template.py"
    broken.write_text(src.replace(old, 'STUB_MODEL = (os.environ.get("CDS_STUB_MODEL", "") == "1")'),
                      encoding="utf-8")
    assert "CDS_STUB_MODEL" in _cds_vars_read(broken)        # still read, so still required
    ns = _eval_override_lines(broken)
    assert "STUB_MODEL" not in ns, "the reformatted line was matched after all; pick another mutation"


def test_the_declared_dryrun_coverage_matches_whether_the_stub_path_reaches_scoring():
    """The two templates DIFFER here, and a reader who assumes otherwise is wrong in a costly way.

    The cond kernel runs steps 0-7 under the stub, because `run_arm` returns a canned result. The
    capacity kernel STOPS after step 5 and returns, because its `run_arm` has no stub and would try
    to load the stub's `save_pretrained` MARKER as a model. Both say so in `dryrun_scope` -- so the
    thing worth pinning is that each one's prose agrees with its control flow, which is the same
    class of defect as a `--help` that advertises a retired screen.
    """
    checked = 0
    for tpl in CDS_TEMPLATES:
        tree = ast.parse(tpl.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if not (isinstance(node, ast.If) and isinstance(node.test, ast.Name)
                    and node.test.id == "STUB_MODEL"):
                continue
            block = ast.unparse(node.body)
            if "dryrun_scope" not in block:
                continue
            declares_scoring = "scoring" in block.split("NOT_covered")[0]
            returns_early = any(isinstance(n, ast.Return) for n in ast.walk(node))
            assert declares_scoring != returns_early, (
                f"{tpl.name}: dryrun_scope says scoring is "
                f"{'covered' if declares_scoring else 'not covered'} but the stub branch "
                f"{'returns before it' if returns_early else 'falls through to it'}")
            checked += 1
    assert checked == 2, f"expected the capacity and cond templates to declare a scope; got {checked}"


# --------------------------------------------------------------------------------------------- #
# The driver's exit-code contract is 0 / 3 / 4, and it was reachable OUTSIDE that contract.
#
# `assert_manifest_matches_corpus` did `int(manifest["corpus_bp"])`, which raises TypeError on a
# JSON `"corpus_bp": null` -- an entirely ordinary way for an interrupted kernel to leave the field.
# `check_invariants` caught only ValueError, so the TypeError escaped main() and the process exited
# 1: a code nothing documents, which a caller branching on 3-vs-4 reads as neither a fired rail nor
# a harness fault. Found by the /test-epilogue epilogue agent on 2026-12-12.
#
# Fixed at BOTH levels on purpose. The helper now raises the type its own docstring promises, and
# the driver treats ANY exception from an invariant check as a harness fault -- because the next
# invariant added will have its own error types, and a handler listing types one at a time is a
# handler that goes stale the moment someone adds a check.
# --------------------------------------------------------------------------------------------- #


@pytest.mark.parametrize("corpus_bp,why", [
    (None, "a JSON null, the interrupted-kernel case that caused the escape"),
    ("not-a-number", "a string that cannot be parsed"),
    ([1, 2], "a list"),
    ({"a": 1}, "a dict"),
    (object(), "an arbitrary object"),
])
def test_a_malformed_corpus_bp_raises_the_DOCUMENTED_error_type(tmp_path, corpus_bp, why):
    """Not TypeError, not AttributeError -- ValueError, which is what callers catch."""
    sys.path.insert(0, str(ROOT))
    from dna_decode.glm.corpus import assert_manifest_matches_corpus
    corpus = tmp_path / "glm_cds_cond_corpus.txt"
    corpus.write_text("ACGT\n", encoding="utf-8")
    with pytest.raises(ValueError):
        assert_manifest_matches_corpus({"corpus_bp": corpus_bp}, corpus)


def test_check_invariants_REPORTS_a_malformed_manifest_instead_of_raising(tmp_path):
    """The driver-level half: a malformed manifest must become a FAILURE, never an exception.

    check_invariants returning a list is what keeps the verdict inside 0/3/4. If it raises, main()
    has no handler and the process exits 1.
    """
    mod = _load_driver()
    work = tmp_path / "working"
    work.mkdir()
    (work / "repo").mkdir()
    (work / "glm_cds_cond_manifest.json").write_text(
        json.dumps({"corpus_bp": None}), encoding="utf-8")
    (work / "glm_cds_cond_corpus.txt").write_text("ACGT\n", encoding="utf-8")
    fails = mod.check_invariants(tmp_path, {"dna_decode_resolved_from": str(work / "repo")})
    assert any("corpus_bp" in f for f in fails), fails


def test_the_invariant_handler_catches_MORE_than_ValueError(tmp_path, monkeypatch):
    """Non-vacuity, and it guards the generalisation rather than the one fixed symptom.

    The point of widening the handler is the NEXT invariant, whose error types nobody has seen yet.
    So the check forces an exception type that is not ValueError and requires it to be reported as a
    harness fault rather than propagated.
    """
    mod = _load_driver()
    work = tmp_path / "working"
    work.mkdir()
    (work / "repo").mkdir()
    (work / "glm_cds_cond_manifest.json").write_text(
        json.dumps({"corpus_bp": 4}), encoding="utf-8")
    (work / "glm_cds_cond_corpus.txt").write_text("ACGT\n", encoding="utf-8")

    import dna_decode.glm.corpus as _corpus_mod

    def _boom(*a, **k):
        raise RuntimeError("a future invariant with an unforeseen error type")

    monkeypatch.setattr(_corpus_mod, "assert_manifest_matches_corpus", _boom)
    fails = mod.check_invariants(tmp_path, {"dna_decode_resolved_from": str(work / "repo")})
    assert any("CRASHED" in f and "RuntimeError" in f for f in fails), fails
    assert any("harness fault" in f for f in fails), (
        "a crashing check must be labelled a harness fault, not left to read as a kernel verdict")
