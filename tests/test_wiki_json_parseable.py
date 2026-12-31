"""Suite-level mirror of the tier-0 `wiki_json_parses` rule -- it DELEGATES, it does not re-scan.

CORRECTED 2026-12-31, the same day this file was written, and the correction is the point.

The first version of this file re-implemented a `wiki/**/*.json` scan and its docstring claimed it
closed a scope gap: that the project's only guard was
`tests/test_fba_solver_audit.py::test_every_fba_wiki_artifact_is_parseable_json`, whose glob is
`fba_*.json`, and that a non-fba artifact of mine had therefore slipped past it.

THAT WAS WRONG AT THE LAYER THAT MATTERS. `dna_decode/rules/checks.py::check_wiki_json_parses` has
globbed `(root / "wiki").rglob("*.json")` -- every wiki JSON, recursively -- since 2026-12-06, is
registered as rule `committed-json-parses`, and RUNS AT PRE-PUSH through the tracked
`.githooks/pre-push` (core.hooksPath is set in this clone). So the scope gap existed only in the
pytest layer; the enforced gate was repo-wide the whole time, and a fresh scan here duplicated it.

Which means this file is NOT a new guard. It is a second CONSUMER of an existing rule, so it calls
the owner instead of restating it: if the owner's scope ever changes, this test follows, and the two
can never disagree about what "every wiki JSON" means. That is the whole fix.

Keeping a suite-level mirror is still worth it -- tier 0 fires at pre-push, pytest fires in the
suite, and a contributor who runs the suite and not the hook should still see this fail.
"""
from __future__ import annotations

import json
from pathlib import Path

from dna_decode.rules.checks import check_wiki_json_parses

ROOT = Path(__file__).resolve().parents[1]


def test_every_wiki_json_artifact_parses():
    """Delegate to the registry's own check; report its violations verbatim."""
    res = check_wiki_json_parses(ROOT)
    assert res.ok, "unparseable wiki JSON:\n  " + "\n  ".join(res.violations)


def test_the_delegation_is_not_vacuous():
    """A universal quantifier over an empty set is a pass, so pin that the owner saw real files.

    It uses the owner's OWN `vacuous` property rather than a second notion of emptiness -- the
    CheckResult dataclass already defines "passed without examining anything" and calls it "not a
    pass -- an absence of evidence". The corpus floor is deliberately loose on top of that: it
    asserts a corpus was found, not an exact count, so adding artifacts never breaks it while an
    owner that silently narrowed to a handful does.
    """
    res = check_wiki_json_parses(ROOT)
    assert not res.vacuous, "the owner passed while examining nothing"
    assert res.n_examined >= 100, (
        f"the owner examined only {res.n_examined} artifacts; it should see the whole wiki/ tree")


def test_the_owner_really_covers_non_fba_artifacts():
    """The specific scope claim, checked against the owner rather than asserted in prose.

    This is the assertion whose ABSENCE let the original docstring here be wrong for a day: it is
    easy to believe a scan is narrow and never ask it.
    """
    paths = sorted((ROOT / "wiki").rglob("*.json"))
    non_fba = [p for p in paths if not p.name.startswith("fba_")]
    assert non_fba, "no non-fba wiki JSON exists, so this test cannot discriminate"
    nested = [p for p in paths if p.parent != (ROOT / "wiki")]
    res = check_wiki_json_parses(ROOT)
    assert res.n_examined == len(paths), (
        f"the owner examined {res.n_examined} of {len(paths)} wiki JSON files -- its glob is "
        f"narrower than the directory, which is the failure mode this file was written about")
    assert nested, (
        "no wiki JSON sits in a subdirectory, so this cannot show the owner RECURSES -- and a "
        "non-recursive scan is exactly the narrower reading I made of my own check on 2026-12-31 "
        "(1,165 files by glob vs the owner's 1,318 by rglob)")
