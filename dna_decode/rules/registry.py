"""The rule registry: the DENOMINATOR for "all the rules".

The point of a registry here is not bookkeeping. Without one, a green gate reads as "all rules
pass" when it may mean "the two rules someone happened to encode pass". So every row declares
its own enforcement, and a row that is NOT enforced must say why. `none` with a reason is an
honest state and is reported as such; `none` without one is refused.

OWNERSHIP, and it decided the design. The richest source of rules on this machine is the
cross-project memory directory, which this repo does NOT own. [[do_not_pin_a_test_to_a_file_you_do_not_own]]
says a test must not depend on a file outside its own project, so the registry is in-repo and
self-contained, and the memory directory is only ever an ADVISORY cross-check: present, it
reports coverage; absent, it degrades silently and never fails the gate.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

#: Shipped inside the package, so the gate works from an installed wheel and not only a checkout.
REGISTRY_PATH = Path(__file__).resolve().parent / "rules.json"
SCHEMA = "dna-decode-rules-v1"

#: Tier 0 = pure Python, no pytest, seconds -- safe in front of every run.
#: Tier 1 = an explicit pytest node id, run ON DEMAND (`make rules-all`) -- it has NO automatic
#: trigger, because the CI step was blocked by a token scope. A `-k` expression is NOT
#: admissible here: measured 2026-12-06, `-k "test_every or test_no or test_NO"` selects 767
#: tests in 8 minutes (it is a case-insensitive SUBSTRING match, so it catches `test_normalize`
#: and misses `test_..._NON_VACUOUS`). Explicit ids import only their own modules.
TIERS = ("0", "1", "none")


class RegistryError(Exception):
    """The registry is malformed. Raised rather than returned: a gate that cannot read its own
    rule list has no basis for a verdict, and reporting `ok` would be the worst outcome."""


@dataclass(frozen=True)
class Rule:
    id: str
    statement: str
    source: str
    tier: str
    enforcement: str
    reason: str = ""

    @property
    def is_enforced(self) -> bool:
        return self.enforcement != "none"

    @property
    def check_name(self) -> str | None:
        return self.enforcement[len("check:"):] if self.enforcement.startswith("check:") else None

    @property
    def node_id(self) -> str | None:
        return self.enforcement[len("test:"):] if self.enforcement.startswith("test:") else None


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise RegistryError(msg)


def load_registry(path: Path | None = None) -> list[Rule]:
    """Parse and VALIDATE the registry. Validation is not optional -- an unvalidated row is how a
    rule reaches the list while enforcing nothing."""
    p = path or REGISTRY_PATH
    _require(p.exists(), f"registry not found at {p}")
    try:
        raw: Any = json.loads(p.read_text(encoding="utf-8"))
    except json.JSONDecodeError as e:          # a hand-edited artifact that stopped parsing is a
        raise RegistryError(f"{p} is not valid JSON: {e}") from e   # measured failure mode here.
    _require(isinstance(raw, dict), f"{p}: top level must be an object")
    _require(raw.get("schema") == SCHEMA, f"{p}: schema must be {SCHEMA!r}, got {raw.get('schema')!r}")
    rows = raw.get("rules")
    _require(isinstance(rows, list) and rows, f"{p}: 'rules' must be a non-empty list")

    out: list[Rule] = []
    seen: set[str] = set()
    for i, row in enumerate(rows):
        _require(isinstance(row, dict), f"{p}: rules[{i}] must be an object")
        missing = [k for k in ("id", "statement", "source", "tier", "enforcement") if not row.get(k)]
        _require(not missing, f"{p}: rules[{i}] missing {missing}")
        r = Rule(
            id=row["id"], statement=row["statement"], source=row["source"],
            tier=row["tier"], enforcement=row["enforcement"], reason=row.get("reason", ""),
        )
        _require(r.id not in seen, f"{p}: duplicate rule id {r.id!r}")
        seen.add(r.id)
        _require(r.tier in TIERS, f"{r.id}: tier must be one of {TIERS}, got {r.tier!r}")
        _require(
            r.enforcement == "none"
            or r.enforcement.startswith("check:")
            or r.enforcement.startswith("test:"),
            f"{r.id}: enforcement must be 'none', 'check:<name>' or 'test:<nodeid>', "
            f"got {r.enforcement!r}",
        )
        # The asymmetry is the whole mechanism: an unenforced rule has to pay a reason, so
        # "we decided not to" is distinguishable from "nobody got round to it".
        if r.enforcement == "none":
            _require(bool(r.reason.strip()), f"{r.id}: enforcement 'none' requires a reason")
            _require(r.tier == "none", f"{r.id}: unenforced rule must declare tier 'none'")
        else:
            _require(r.tier in ("0", "1"), f"{r.id}: an enforced rule needs tier '0' or '1'")
        out.append(r)
    return out


def answered_questions(path: Path | None = None) -> list[dict]:
    """Questions this project has ANSWERED, each naming the artifact that answers it.

    Separate from `rules` because it is substrate, not a rule: the RULE is "a correction must
    reach every surface that restates the claim", and these are the claims it currently governs.
    """
    p = path or REGISTRY_PATH
    raw = json.loads(p.read_text(encoding="utf-8"))
    qs = raw.get("answered_questions", [])
    _require(isinstance(qs, list), f"{p}: 'answered_questions' must be a list")
    for i, q in enumerate(qs):
        missing = [k for k in ("id", "answered_by", "markers", "pointer") if not q.get(k)]
        _require(not missing, f"{p}: answered_questions[{i}] missing {missing}")
        _require(isinstance(q["markers"], list) and q["markers"],
                 f"{p}: answered_questions[{i}].markers must be a non-empty list")
    return qs
