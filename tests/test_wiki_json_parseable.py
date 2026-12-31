"""Every wiki/*.json must parse -- not just wiki/fba_*.json.

WHY THIS EXISTS, and it is a scope failure rather than a missing idea. The project already had
`tests/test_fba_solver_audit.py::test_every_fba_wiki_artifact_is_parseable_json`, written after a
hand-edited artifact silently stopped being JSON for a day. Its glob is `fba_*.json`.

On 2026-12-31 I reproduced the SAME defect verbatim in a different file -- a heredoc artifact whose
prose used parenthesised string concatenation across lines, which is valid Python and invalid JSON --
and the existing guard could not see it, because the filename did not start with `fba_`. The idea was
right and already present; only its scope was wrong.

Measured when this was written: 1165 wiki/*.json files, 0 unparseable (the one bad file was fixed in
the same commit). So this guard starts GREEN, which is the point -- it exists to stay green.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WIKI = ROOT / "wiki"


def test_every_wiki_json_artifact_parses():
    broken = []
    for f in sorted(WIKI.rglob("*.json")):
        try:
            json.loads(f.read_text(encoding="utf-8"))
        except json.JSONDecodeError as e:
            broken.append(f"{f.relative_to(ROOT)}: {e}")
        except UnicodeDecodeError as e:
            broken.append(f"{f.relative_to(ROOT)}: not UTF-8 -- {e}")
    assert not broken, (
        "unparseable wiki artifacts (an artifact no consumer can parse is not an artifact): "
        + "; ".join(broken)
    )


def test_the_guard_is_not_vacuous():
    """A universal quantifier over an empty set passes. Pin that it examined a real corpus.

    The project's own lesson: a check that PASSED while examining NOTHING reports clean. The floor is
    deliberately far below the 1165 measured on 2026-12-31 -- this pins that the glob still resolves,
    not the corpus size, which grows every run.
    """
    found = list(WIKI.rglob("*.json"))
    assert len(found) >= 100, (
        f"only {len(found)} wiki/*.json found -- the glob has stopped resolving, so the "
        "parseability test above is passing over an empty or near-empty set"
    )
