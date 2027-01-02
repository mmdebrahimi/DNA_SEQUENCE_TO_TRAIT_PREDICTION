"""Rails on the generated-sample scorer: geometry, fold-10 reservation, arm formula.

The reconcile gate and the oracle fit need the 56 MB workbooks, so they are exercised by the real
run (recorded in wiki/generated_design_bar_scorer_2026-12-31.json) rather than here. What IS pinned
here is every refusal that must fire BEFORE any expensive work starts, plus the arm formula itself.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

SCRIPT = ROOT / "scripts" / "score_generated_design_bar.py"


def _mod():
    import importlib
    return importlib.import_module("scripts.score_generated_design_bar")


def _write(tmp_path: Path, body: str) -> Path:
    p = tmp_path / "samples.tsv"
    p.write_text(body, encoding="utf-8")
    return p


def test_script_exists_and_parses():
    import ast
    ast.parse(SCRIPT.read_text(encoding="utf-8"))


def test_header_must_be_the_generators_own_columns(tmp_path):
    m = _mod()
    p = _write(tmp_path, "bin\tseq\n0\t%s\n" % ("A" * 200))
    with pytest.raises(SystemExit, match="header"):
        m.read_samples(p)


def test_a_198bp_sample_is_refused_not_scored(tmp_path):
    """The mirror of the refusal that caught a k-mer-framed shard: 198 is a DIFFERENT question."""
    m = _mod()
    p = _write(tmp_path, "target_bin\tsequence\n0\t%s\n" % ("ACGT" * 49 + "AC"))
    with pytest.raises(SystemExit, match="198 bp, expected 200"):
        m.read_samples(p)


def test_a_230bp_row_with_adaptors_is_refused(tmp_path):
    """Feeding an unstripped dataset row here would produce a number, not an error."""
    m = _mod()
    p = _write(tmp_path, "target_bin\tsequence\n0\t%s\n" % ("A" * 230))
    with pytest.raises(SystemExit, match="230 bp, expected 200"):
        m.read_samples(p)


def test_non_acgt_is_refused(tmp_path):
    m = _mod()
    p = _write(tmp_path, "target_bin\tsequence\n0\t%s\n" % ("N" + "A" * 199))
    with pytest.raises(SystemExit, match="non-ACGT"):
        m.read_samples(p)


def test_an_empty_sample_set_is_refused_not_scored_as_zero(tmp_path):
    m = _mod()
    p = _write(tmp_path, "target_bin\tsequence\n")
    with pytest.raises(SystemExit, match="no sample rows"):
        m.read_samples(p)


def test_a_wellformed_set_reads(tmp_path):
    m = _mod()
    body = "target_bin\tsequence\n" + "".join(
        "%d\t%s\n" % (i % 5, ("ACGT" * 50)) for i in range(10))
    rows = m.read_samples(_write(tmp_path, body))
    assert len(rows) == 10
    assert {t for t, _ in rows} == {0, 1, 2, 3, 4}
    assert all(len(s) == 200 for _, s in rows)


def test_fold_10_is_refused_without_the_explicit_flag():
    """FINAL_ONLY reserved. Spending it silently is the failure this guards."""
    r = subprocess.run(
        [sys.executable, str(SCRIPT), "--samples", "nope.tsv", "--cell", "K562",
         "--held-fold", "10"],
        capture_output=True, text=True, cwd=str(ROOT))
    assert r.returncode == 5, r.stdout + r.stderr
    assert "FINAL_ONLY" in r.stdout


def test_arm_formula_is_perfectly_monotonic_on_a_monotonic_oracle():
    m = _mod()
    # an oracle that returns the GC fraction; sequences built so GC rises with the target
    def oracle(seqs):
        return [sum(c in "GC" for c in s) / len(s) for s in seqs]
    by_target = {qi: [("G" * (qi * 40 + 1)).ljust(200, "A")] * 3 for qi in range(5)}
    got = m.score_arm(oracle, by_target)
    assert got["target_monotonicity_spearman"] == 1.0
    assert got["top_minus_bottom_lift"] > 0
    assert got["n_scored"] == 15


def test_arm_formula_inverts_on_an_inverted_oracle():
    m = _mod()
    def oracle(seqs):
        return [-sum(c in "GC" for c in s) / len(s) for s in seqs]
    by_target = {qi: [("G" * (qi * 40 + 1)).ljust(200, "A")] * 3 for qi in range(5)}
    got = m.score_arm(oracle, by_target)
    assert got["target_monotonicity_spearman"] == -1.0
    assert got["top_minus_bottom_lift"] < 0


def test_a_single_target_yields_no_rho_rather_than_a_number():
    """One target carries no ordering, so rho is undefined -- it must not read as 0.0."""
    m = _mod()
    got = m.score_arm(lambda s: [0.5] * len(s), {2: ["ACGT" * 50] * 4})
    assert got["target_monotonicity_spearman"] is None
    assert "undefined" in got["note"]

def test_a_CRLF_samples_file_is_read_correctly_not_refused_as_201bp(tmp_path):
    """The GPU host has autocrlf on, so a checked-out TSV can carry CRLF.

    A trailing carriage return would make a 200 bp sequence measure 201 and be REFUSED as the wrong
    geometry -- a line-ending artefact wearing the costume of a real geometry failure. Written
    against REAL BYTES rather than reasoning about Python's universal-newline translation.
    """
    m = _mod()
    p = tmp_path / "crlf.tsv"
    body = b"target_bin\tsequence\r\n" + b"".join(
        b"%d\t%s\r\n" % (i % 5, b"ACGT" * 50) for i in range(10))
    p.write_bytes(body)
    assert b"\r\n" in p.read_bytes()          # the fixture really is CRLF
    rows = m.read_samples(p)
    assert len(rows) == 10
    assert all(len(seq) == 200 for _, seq in rows)
    assert not any("\r" in seq for _, seq in rows)


def test_a_lone_CR_line_ending_is_also_handled(tmp_path):
    """Old-Mac line endings are the other case universal newlines covers; pinned, not assumed."""
    m = _mod()
    p = tmp_path / "cr.tsv"
    p.write_bytes(b"target_bin\tsequence\r" + b"".join(
        b"%d\t%s\r" % (i % 5, b"ACGT" * 50) for i in range(4)))
    rows = m.read_samples(p)
    assert len(rows) == 4 and all(len(s) == 200 for _, s in rows)


def test_a_genuine_201bp_sequence_is_still_refused(tmp_path):
    """The CRLF tolerance must not have weakened the length assertion it looks like."""
    m = _mod()
    p = _write(tmp_path, "target_bin\tsequence\n0\t%s\n" % ("ACGT" * 50 + "A"))
    with pytest.raises(SystemExit, match="201 bp, expected 200"):
        m.read_samples(p)
