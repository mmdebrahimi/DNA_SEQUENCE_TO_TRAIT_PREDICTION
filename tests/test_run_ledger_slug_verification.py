"""The ledger's slug names are a CLAIM about Kaggle, and 2 of 28 do not resolve.

The ledger exists so no job is run twice, and `--check` keys on SLUGS -- so a recorded slug that
names nothing on Kaggle is a run whose real name is unrecorded and therefore re-pushable, which is
the exact failure the ledger prevents. The network sweep lives behind `--verify-slugs`; what is
tested here is the pure judgement it rests on, because both halves of that judgement are easy to
get wrong in the direction of a FALSE ALARM.
"""
from __future__ import annotations

import importlib.util
import pathlib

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


def test_the_verifier_refuses_to_pass_when_a_slug_does_not_resolve():
    # the verdict ladder must not let an unresolvable slug read as clean. Checked on the shape the
    # real sweep returns rather than by re-running it (that needs the network).
    src = (ROOT / "scripts" / "kaggle" / "run_ledger.py").read_text(encoding="utf-8")
    assert '"verdict": ("ALL_SLUGS_RESOLVE" if not unresolved and not disagree else' in src, (
        "the clean verdict must require BOTH an empty unresolved list AND no disagreements")
    assert 'return 0 if rep["verdict"] == "ALL_SLUGS_RESOLVE" else 1' in src, (
        "--verify-slugs must exit non-zero on anything but a fully clean sweep")


def test_the_sweep_strips_slugs_so_a_crlf_list_cannot_fake_28_failures():
    # MEASURED: a slug list written by Windows print() carries CRLF, every lookup got a trailing
    # \r, and all 28 came back "unresolved" -- indistinguishable from a real finding.
    src = (ROOT / "scripts" / "kaggle" / "run_ledger.py").read_text(encoding="utf-8")
    assert 'slug = (r.get("slug") or "").strip()' in src, "slugs must be stripped at read time"
    assert "stdin=subprocess.DEVNULL" in src, (
        "the CLI must not inherit stdin, or a caller piping it a list has its input eaten")
