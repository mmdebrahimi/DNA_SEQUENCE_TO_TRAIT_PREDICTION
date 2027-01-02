"""The ledger's slug names are a CLAIM about Kaggle, and 2 of 28 do not resolve.

The ledger exists so no job is run twice, and `--check` keys on SLUGS -- so a recorded slug that
names nothing on Kaggle is a run whose real name is unrecorded and therefore re-pushable, which is
the exact failure the ledger prevents. The network sweep lives behind `--verify-slugs`; what is
tested here is the pure judgement it rests on, because both halves of that judgement are easy to
get wrong in the direction of a FALSE ALARM.
"""
from __future__ import annotations

import importlib.util
import json
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location(
    "_run_ledger", ROOT / "scripts" / "kaggle" / "run_ledger.py")
_rl = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_rl)


def test_failed_and_error_are_one_fact_in_two_vocabularies():
    # measured on 3 real slugs (sizing-probe v1/v2/v3): the ledger says FAILED, Kaggle says ERROR.
    # Reporting that as a mismatch would bury the 2 real findings under 3 false ones.
    assert _rl.classify_status_pair("FAILED", "ERROR") == "agree"
    assert _rl.classify_status_pair("ERROR", "FAILED") == "agree"
    assert _rl.classify_status_pair("COMPLETE", "COMPLETE") == "agree"


def test_a_project_standing_is_not_a_run_outcome():
    # glm-cds-duration-curve-l2: ledger SUPERSEDED (l2b replaced it), Kaggle COMPLETE (it ran).
    # Both true at once. The `status` field is OVERLOADED, and conflating the axes would either
    # invent a contradiction or, worse, invite "fixing" the ledger to say COMPLETE and LOSE the
    # fact that the run is superseded.
    assert _rl.classify_status_pair("SUPERSEDED", "COMPLETE") == "axis"
    for standing in _rl._PROJECT_AXIS_STATUSES:
        assert _rl.classify_status_pair(standing, "COMPLETE") == "axis"
        assert _rl.classify_status_pair(standing, "ERROR") == "axis", (
            "a project standing must stay an axis note whatever the run outcome was")


def test_a_genuine_disagreement_is_still_reported():
    # non-vacuity: if everything classified agree/axis the sweep could never find anything.
    assert _rl.classify_status_pair("COMPLETE", "ERROR") == "disagree"
    assert _rl.classify_status_pair("ERROR", "COMPLETE") == "disagree"


def _fake(mapping):
    """A status_lookup stub. Injecting it is what replaced two assert-on-source-text tests."""
    def lookup(slug):
        return mapping.get(slug, "Cannot access kernel 'x' (Permission 'kernels.get' was denied).")
    return lookup


OK = 'emanueleebrahimi/%s has status "KernelWorkerStatus.COMPLETE"'


def test_a_broken_lookup_is_an_ERROR_not_a_finding_about_the_world(tmp_path):
    """The defect this guards against actually happened: a CRLF slug list made every lookup fail
    and the sweep reported 28 unresolvable slugs -- shaped exactly like a real finding. A timeout
    or an expired login would do the same. Anything that is not an explicit 'Cannot access' is the
    TOOL being broken, and must never be reported as a missing kernel."""
    led = tmp_path / "l.json"
    led.write_text(json.dumps({"schema": _rl.SCHEMA, "runs": [
        {"slug": "a", "date": "x", "kernel": "k.py", "did": "d", "status": "COMPLETE"},
        {"slug": "b", "date": "x", "kernel": "k.py", "did": "d", "status": "COMPLETE"}]}),
        encoding="utf-8")
    rep = _rl.verify_slugs("owner", ledger_path=str(led),
                           status_lookup=_fake({"a": OK % "a", "b": "ReadTimeout: the read timed out"}))
    assert rep["unresolved"] == [], "a timeout was reported as a missing kernel"
    assert [e["slug"] for e in rep["lookup_errors"]] == ["b"]
    assert rep["verdict"] == "LOOKUP_ERRORS"


def test_nothing_resolving_REFUSES_a_verdict(tmp_path):
    """28-of-28 failing is the tool being broken, never 28 simultaneously-deleted kernels."""
    led = tmp_path / "l.json"
    led.write_text(json.dumps({"schema": _rl.SCHEMA, "runs": [
        {"slug": "a", "date": "x", "kernel": "k.py", "did": "d", "status": "COMPLETE"}]}),
        encoding="utf-8")
    rep = _rl.verify_slugs("owner", ledger_path=str(led),
                           status_lookup=_fake({"a": "ReadTimeout"}))
    assert rep["verdict"] == "REFUSED_NOTHING_RESOLVED", rep["verdict"]
    assert rep["n_resolved"] == 0


def test_a_genuinely_missing_kernel_is_still_reported(tmp_path):
    """Non-vacuity for the two above: hardening must not make a real absence invisible."""
    led = tmp_path / "l.json"
    led.write_text(json.dumps({"schema": _rl.SCHEMA, "runs": [
        {"slug": "a", "date": "x", "kernel": "k.py", "did": "d", "status": "COMPLETE"},
        {"slug": "gone", "date": "x", "kernel": "k.py", "did": "d", "status": "COMPLETE"}]}),
        encoding="utf-8")
    rep = _rl.verify_slugs("owner", ledger_path=str(led), status_lookup=_fake({"a": OK % "a"}))
    assert [u["slug"] for u in rep["unresolved"]] == ["gone"]
    assert rep["lookup_errors"] == []
    assert rep["verdict"] == "UNRESOLVABLE_SLUGS"


def test_the_verifier_refuses_to_pass_when_a_slug_does_not_resolve():
    # kept ONLY for the CLI exit-code wiring, which the injected stub cannot reach. The verdict
    # LADDER itself is now tested by behaviour above, not by reading source text.
    # the verdict ladder must not let an unresolvable slug read as clean. Checked on the shape the
    # real sweep returns rather than by re-running it (that needs the network).
    src = (ROOT / "scripts" / "kaggle" / "run_ledger.py").read_text(encoding="utf-8")
    assert 'return 0 if rep["verdict"] == "ALL_SLUGS_RESOLVE" else 1' in src, (
        "--verify-slugs must exit non-zero on anything but a fully clean sweep")


def test_the_sweep_strips_slugs_so_a_crlf_list_cannot_fake_28_failures():
    # MEASURED: a slug list written by Windows print() carries CRLF, every lookup got a trailing
    # \r, and all 28 came back "unresolved" -- indistinguishable from a real finding.
    src = (ROOT / "scripts" / "kaggle" / "run_ledger.py").read_text(encoding="utf-8")
    assert 'slug = (r.get("slug") or "").strip()' in src, "slugs must be stripped at read time"
    assert "stdin=subprocess.DEVNULL" in src, (
        "the CLI must not inherit stdin, or a caller piping it a list has its input eaten")


def test_the_scope_claim_is_true_by_construction_not_just_asserted():
    """The file says it covers the CDS series. Pin that, or the claim rots the first time a
    non-CDS run is appended.

    This replaced a FALSE claim, which is why it is pinned rather than trusted: `what_this_is`
    used to read "One line per Kaggle run" with no qualifier, while covering 26 of this project's
    95 Kaggle kernels. For a file whose entire job is answering "have we run this before", an
    overstated scope is the dangerous direction -- it makes a clean answer mean less than a reader
    thinks it does.
    """
    led = json.loads((ROOT / "wiki" / "kaggle_run_ledger.json").read_text(encoding="utf-8"))
    off_series = [r["slug"] for r in led["runs"]
                  if not (r["slug"].startswith("glm-cds") or r["slug"].startswith("glm-queue"))]
    assert off_series == [], (
        "these runs are outside the declared CDS scope, so `what_this_is` is now wrong: %s. Either "
        "widen the scope statement deliberately or keep them out." % off_series)
    assert "CDS GENERATOR-FINE-TUNE SERIES" in led["what_this_is"], (
        "the scope qualifier was removed; an unqualified 'one line per Kaggle run' is false here")


def test_the_unrecorded_slug_list_carries_names_only():
    """Names are measured; descriptions would be reconstructed, i.e. fabricated.

    Non-vacuity is the point of the count assertion: an EMPTY list would make the scope disclosure
    read as 'nothing is missing', which is the opposite of what was measured.
    """
    led = json.loads((ROOT / "wiki" / "kaggle_run_ledger.json").read_text(encoding="utf-8"))
    block = led["KAGGLE_KERNELS_NOT_IN_THIS_LEDGER_2026_12_25"]
    assert block["n"] == len(block["slugs"]) > 0
    assert all(isinstance(s, str) for s in block["slugs"]), "slugs must be bare names"
    recorded = {r["slug"] for r in led["runs"]}
    assert not (set(block["slugs"]) & recorded), (
        "a slug appears both as a recorded CDS run and as an unrecorded one")


def test_the_push_procedure_can_correct_a_status_it_recorded_early(tmp_path):
    """add_run REFUSES a duplicate slug, so without this the push procedure strands a row.

    The procedure records the slug INSIDE the push commit as RUNNING -- a three-hour gap where it
    lives only in a conversation is how two rows came to be keyed by a record name -- and corrects
    the status after grading. MEASURED on a scratch ledger before the fix: the second add_run
    refused and the row stayed RUNNING permanently.
    """
    led = tmp_path / "l.json"
    led.write_text(json.dumps({"schema": _rl.SCHEMA, "runs": []}), encoding="utf-8")
    _rl.add_run("glm-cds-x", "2026-12-25", "recorded at push time", "RUNNING",
                kernel="k.py", produces="grid", path=str(led))
    with pytest.raises(SystemExit) as exc:
        _rl.add_run("glm-cds-x", "2026-12-25", "again", "COMPLETE", path=str(led))
    assert "used ONCE" in str(exc.value), "add_run must keep refusing a duplicate slug"

    _rl.update_run_status("glm-cds-x", "COMPLETE", did="graded", path=str(led))
    rows = json.loads(led.read_text(encoding="utf-8"))["runs"]
    assert len(rows) == 1, "the update must not add a row: %s" % rows
    assert rows[0]["status"] == "COMPLETE" and rows[0]["did"] == "graded"


def test_updating_an_absent_slug_refuses_rather_than_creating_one(tmp_path):
    """Non-vacuity + the fail-safe: a typo must not quietly add a run that never happened."""
    led = tmp_path / "l.json"
    led.write_text(json.dumps({"schema": _rl.SCHEMA, "runs": []}), encoding="utf-8")
    with pytest.raises(SystemExit) as exc:
        _rl.update_run_status("glm-cds-typo", "COMPLETE", path=str(led))
    assert "not in the ledger" in str(exc.value)
    assert json.loads(led.read_text(encoding="utf-8"))["runs"] == []
