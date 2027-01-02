#!/usr/bin/env python
"""Derive the literal needle each prose MVP predicate must name -- or REFUSE.

WHY THIS EXISTS
---------------
`mvp_criteria.evaluate` handles a `project-state-row` criterion by

    ledger, _, pattern = criterion.arg.partition(":")
    if not pattern: return False
    return pattern in read_ledger(ledger)

so a predicate written as PROSE ("Action Log row whose outcome names the verdict") has no
colon, yields an empty pattern, and is **permanently False**. It fails closed, which is the
safe direction -- but a bar that can never be satisfied is not an acceptance bar, it is a bar
silently replaced by "never". Measured 2026-12-07: 24 criteria parse across 5 GLM ledgers and
**9 of them are prose**, at least one in every ledger, so no family can reach `mvp-reached`.

The obvious repair is to make each predicate name a literal the ledger can be searched for, and
the literal must be DERIVED rather than hand-picked, because hand-picking a token is how a bar's
MEANING gets changed while the diff looks cosmetic. This module does that derivation.

READ THIS BEFORE USING A DERIVED NEEDLE IN A PREDICATE: THAT REPAIR IS VACUOUS
-----------------------------------------------------------------------------
Measured 2026-12-07, `wiki/mvp_bar_predicate_vacuity_2026-12-07.md`. `evaluate` matches the
pattern against the WHOLE ledger file, and the predicate cell that names the needle lives in that
same file -- so the needle always matches itself and the criterion becomes **unconditionally
true**. All six predicates rewritten this way still evaluated True with every Action Log line
deleted. A fail-CLOSED bar becomes a fail-OPEN one, which is worse than the prose it replaced.
The rewrite was applied, measured, and reverted unpushed.

No choice of needle fixes it: `project-state-row` is a whole-file substring test by construction.
Making criterion 4 non-vacuous needs a SECTION-SCOPED match inside `evaluate` itself, which is the
acceptance-bar surface and a user authority call.

So THIS MODULE IS A DIAGNOSTIC, not a step in a repair. Its derivation and its refusals are sound
and independently useful -- what it reports is what each prose predicate WOULD have to name, and
why. Do not wire its output into a `project-state-row` predicate pointed at its own ledger.

THE DERIVATION RULE (two shapes, and a refusal)
-----------------------------------------------
1. **The prose already names the literal.** `Action Log row recording `null_clean=true` from the
   gate artifact` carries its own needle in backticks. Use it verbatim. No derivation.

2. **The prose names "the verdict".** Read the verdict from the ledger's OWN verdict artifact --
   the `file-exists` criterion in its MVP Criteria table whose argument is a `wiki/*.json`. NOT a
   file-wide grep: these ledgers mention 75+ `wiki/*.json` paths in prose, so a grep would pick an
   arbitrary one. Then disambiguate (below).

3. **No verdict artifact on disk -> REFUSE.** Emit no needle and say why. Inventing a token would
   redefine the bar, which is the exact harm this whole line of work exists to prevent.

AMBIGUITY IS CHECKED, NOT ASSUMED
---------------------------------
`evaluate` does a plain substring test, so a short token can be satisfied by a LONGER word that
merely contains it. Measured: `WEAK` occurs 8 times in `glm-learned-representation`, and 2 of
those are `WEAKEST` -- a ledger that only ever said "WEAKEST" would satisfy a `WEAK` needle
without the verdict ever being named. So candidates are tried in a fixed order:

    1. the bare token          -- accepted only if EVERY occurrence is a standalone word
    2. "VERDICT " + the token  -- this repo's own Action-Log outcome convention, accepted if
                                  it occurs at least once
    3. otherwise               -- REFUSE

Measured outcome: NO_GAIN / SATURATED / C_NO_IMPROVEMENT take candidate 1; WEAK takes candidate 2
(`VERDICT WEAK`, 1 occurrence, and that occurrence is inside an Action Log row).

Candidate 2 is not an arbitrary widening. The criterion asks for "an Action Log row whose outcome
NAMES THE VERDICT", and these ledgers write an outcome's verdict as `**VERDICT <TOKEN>`, so the
`VERDICT <TOKEN>` form is both unambiguous AND a tighter match to what the prose asked than a bare
token appearing anywhere in the file.

EVERY NEEDLE MUST SURVIVE THE PARSER ROUND-TRIP
-----------------------------------------------
This is a hard filter, and it is the reason there is no backticked candidate. A predicate cell is
read by `mvp_criteria` as `cells[i + 1].strip().strip("BACKTICK")`, which strips backticks from BOTH
ENDS of the whole cell. A cell written to hold a backtick-delimited needle therefore loses the
needle's own closing backtick: measured, the cell `BACKTICKproject_state/x.md:BACKTICKWEAKBACKTICKBACKTICK` parses to
the pattern `BACKTICKWEAK`. That pattern happens to still disambiguate WEAK from WEAKEST, so it would
have shipped working -- by accident. A cell whose written form differs from the predicate it
becomes is exactly the "the prose says one thing, the code does another" defect this whole line of
work exists to close, so `is_round_trip_safe` rejects any needle containing a backtick rather than
relying on a lucky parse.

WHAT THIS SCRIPT DOES NOT DO
----------------------------
It is READ-ONLY. It writes no ledger and proposes nothing to any other tool. It reports; a human
or a later plan step applies. Offline, no network, no GPU, seconds.

Usage
-----
    uv run python scripts/mvp_predicate_needles.py            # human table + JSON to stdout
    uv run python scripts/mvp_predicate_needles.py --verify   # exit 1 if a DERIVABLE needle failed
    uv run python scripts/mvp_predicate_needles.py --json     # JSON only
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

# The soraya toolkit lives in a separate repo; override for a non-default checkout.
_SORAYA_SCRIPTS = os.environ.get("SORAYA_SCRIPTS", r"C:\my_skills\skills\soraya\scripts")

#: Keys a verdict artifact may carry, in precedence order. First present key wins.
VERDICT_KEYS = ("verdict", "headline_verdict", "reading")

_BACKTICKED = re.compile(r"`([^`]+)`")
_WORD_CHAR = re.compile(r"[A-Za-z0-9_]")


@dataclass(frozen=True)
class Needle:
    """One proposal (or refusal) for one prose predicate."""

    ledger: str
    criterion_index: int
    criterion_text: str
    predicate_prose: str
    status: str  # "derived" | "refused"
    needle: str | None
    source: str | None  # "prose-literal" | "verdict-artifact"
    candidate_used: str | None  # "bare-token" | "backticked-token" | None
    occurrences: int | None
    verdict_artifact: str | None
    verdict_value: str | None
    reason: str


def backticked_literals(text: str) -> list[str]:
    """Every single-backtick span in `text`, in order."""
    return _BACKTICKED.findall(text)


def standalone_occurrences(text: str, token: str) -> tuple[int, int]:
    """Return (total occurrences of `token`, how many stand alone as a word).

    "Stands alone" means neither neighbouring character is a word character, so the token is
    not a fragment of a longer identifier. This is what separates `WEAK` from `WEAKEST`.
    """
    if not token:
        return (0, 0)
    total = alone = 0
    start = 0
    while (i := text.find(token, start)) != -1:
        total += 1
        before = text[i - 1] if i > 0 else ""
        after_i = i + len(token)
        after = text[after_i] if after_i < len(text) else ""
        if not _WORD_CHAR.match(before or " ") and not _WORD_CHAR.match(after or " "):
            alone += 1
        start = i + 1  # overlapping occurrences still counted
    return (total, alone)


def is_round_trip_safe(needle: str) -> bool:
    """True when `needle` survives being written into a predicate cell and parsed back.

    `mvp_criteria` reads a predicate cell as `cell.strip().strip("`")`, stripping backticks from
    both ends of the WHOLE cell -- so a needle carrying its own backticks loses them and the
    predicate tests something other than what the cell says. Measured: the cell
    ``project_state/x.md:`WEAK``` yields the pattern ``WEAK`.
    """
    return "`" not in needle


#: How this repo writes a verdict inside an Action Log outcome (`**VERDICT NO_GAIN ...`).
VERDICT_PREFIX = "VERDICT "


def choose_candidate(text: str, token: str) -> tuple[str | None, str | None, int]:
    """Pick the shortest unambiguous, round-trip-safe needle for `token` within `text`.

    Returns (needle, candidate_name, occurrences). A `None` needle means REFUSE -- the token
    cannot be named in this ledger without also matching something it does not mean.
    """
    total, alone = standalone_occurrences(text, token)
    if total and total == alone and is_round_trip_safe(token):
        return (token, "bare-token", total)
    # The token is a fragment of some longer word somewhere. Widen using the repo's own
    # Action-Log outcome convention, which is both unambiguous and closer to what the
    # criterion prose asked for than a bare token appearing anywhere in the file.
    widened = VERDICT_PREFIX + token
    w_total, _ = standalone_occurrences(text, widened)
    if w_total and is_round_trip_safe(widened):
        return (widened, "verdict-prefixed", w_total)
    return (None, None, total)


def verdict_artifact_from_criteria(criteria) -> tuple[str | None, str]:
    """The ledger's own verdict artifact, read from its MVP Criteria table.

    Deliberately NOT a file-wide grep. Fail-closed on ambiguity: with several `wiki/*.json`
    file-exists rows, prefer the one whose criterion text says "verdict"; if that does not
    single one out, REFUSE rather than guess which artifact defines the family's terminal.
    """
    cands = []
    for c in criteria:
        if getattr(c, "kind", None) != "file-exists":
            continue
        arg = (getattr(c, "arg", "") or "").strip().strip("`")
        if arg.startswith("wiki/") and arg.endswith(".json"):
            cands.append((arg, getattr(c, "text", "") or ""))
    if not cands:
        return (None, "no file-exists wiki/*.json criterion in the MVP Criteria table")
    if len(cands) == 1:
        return (cands[0][0], "")
    named = [a for a, t in cands if "verdict" in t.lower()]
    if len(named) == 1:
        return (named[0], "")
    return (None, f"{len(cands)} candidate wiki/*.json criteria and none uniquely says 'verdict'")


def read_verdict(root: Path, rel: str) -> tuple[str | None, str]:
    """The verdict token from `rel`, or None plus the reason it could not be read."""
    p = root / rel
    if not p.exists():
        return (None, f"verdict artifact absent: {rel}")
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as e:
        return (None, f"verdict artifact unreadable: {rel}: {e}")
    if not isinstance(data, dict):
        return (None, f"verdict artifact is not an object: {rel}")
    for k in VERDICT_KEYS:
        v = data.get(k)
        if isinstance(v, str) and v.strip():
            return (v.strip(), "")
    return (None, f"no {'/'.join(VERDICT_KEYS)} key in {rel}")


def derive_for_predicate(
    *, ledger_name: str, ledger_text: str, criterion, criteria, root: Path, index: int
) -> Needle:
    """Derive one needle, or refuse. Pure apart from reading the verdict artifact."""
    prose = (getattr(criterion, "arg", "") or "").strip()
    ctext = (getattr(criterion, "text", "") or "").strip()
    base = dict(
        ledger=ledger_name,
        criterion_index=index,
        criterion_text=ctext,
        predicate_prose=prose,
        verdict_artifact=None,
        verdict_value=None,
    )

    lits = backticked_literals(prose)
    if len(lits) == 1:
        token = lits[0]
        total, _ = standalone_occurrences(ledger_text, token)
        if total == 0:
            return Needle(
                **base, status="refused", needle=None, source="prose-literal",
                candidate_used=None, occurrences=0,
                reason=f"the prose names `{token}` but it appears 0 times in the ledger",
            )
        return Needle(
            **base, status="derived", needle=token, source="prose-literal",
            candidate_used="prose-literal", occurrences=total,
            reason="the predicate already names its own literal; used verbatim",
        )
    if len(lits) > 1:
        return Needle(
            **base, status="refused", needle=None, source="prose-literal",
            candidate_used=None, occurrences=None,
            reason=f"prose names {len(lits)} literals ({', '.join(lits)}); which one is the needle is a human call",
        )

    rel, why = verdict_artifact_from_criteria(criteria)
    if rel is None:
        return Needle(
            **base, status="refused", needle=None, source="verdict-artifact",
            candidate_used=None, occurrences=None, reason=why,
        )
    base["verdict_artifact"] = rel
    token, why = read_verdict(root, rel)
    if token is None:
        return Needle(
            **base, status="refused", needle=None, source="verdict-artifact",
            candidate_used=None, occurrences=None, reason=why,
        )
    base["verdict_value"] = token
    needle, cand, occ = choose_candidate(ledger_text, token)
    if needle is None:
        return Needle(
            **base, status="refused", needle=None, source="verdict-artifact",
            candidate_used=None, occurrences=occ,
            reason=(
                f"verdict {token!r} cannot be named unambiguously: {occ} occurrence(s), none standalone, "
                "and no backticked form present"
            ),
        )
    return Needle(
        **base, status="derived", needle=needle, source="verdict-artifact",
        candidate_used=cand, occurrences=occ,
        reason=f"verdict {token!r} from {rel}; {cand} form occurs {occ}x unambiguously",
    )


def scan(root: Path) -> list[Needle]:
    """Every prose `project-state-row` predicate across `root/project_state/*.md`."""
    if _SORAYA_SCRIPTS not in sys.path:
        sys.path.insert(0, _SORAYA_SCRIPTS)
    import mvp_criteria as mc  # noqa: PLC0415 -- optional cross-repo dependency

    out: list[Needle] = []
    for path in sorted((root / "project_state").glob("*.md")):
        text = path.read_text(encoding="utf-8", errors="replace")
        criteria = mc.parse_mvp_criteria(text)
        if not criteria:
            continue
        for i, c in enumerate(criteria, start=1):
            if getattr(c, "kind", None) != "project-state-row":
                continue
            if (getattr(c, "arg", "") or "").partition(":")[2]:
                continue  # already evaluable
            out.append(
                derive_for_predicate(
                    ledger_name=path.name, ledger_text=text, criterion=c,
                    criteria=criteria, root=root, index=i,
                )
            )
    return out


def report(needles: list[Needle]) -> dict:
    derived = [n for n in needles if n.status == "derived"]
    refused = [n for n in needles if n.status == "refused"]
    # A refusal is EXPECTED when no verdict artifact exists; unexpected otherwise.
    expected = [n for n in refused if n.reason.startswith("verdict artifact absent")]
    return {
        "schema": "mvp-predicate-needles-v1",
        "n_prose_predicates": len(needles),
        "n_derived": len(derived),
        "n_refused": len(refused),
        "n_refused_expected": len(expected),
        "n_refused_unexpected": len(refused) - len(expected),
        "needles": [asdict(n) for n in needles],
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", default=".", help="project root (default: cwd)")
    ap.add_argument("--json", action="store_true", help="JSON only")
    ap.add_argument("--verify", action="store_true",
                    help="exit 1 if a DERIVABLE needle failed to derive")
    a = ap.parse_args(argv)

    root = Path(a.root).resolve()
    needles = scan(root)
    rep = report(needles)

    if not a.json:
        print(f"Prose `project-state-row` predicates: {rep['n_prose_predicates']}")
        print(f"  derived {rep['n_derived']} | refused {rep['n_refused']} "
              f"(expected {rep['n_refused_expected']}, unexpected {rep['n_refused_unexpected']})")
        print()
        for n in needles:
            mark = "OK " if n.status == "derived" else "REFUSED"
            shown = n.needle if n.needle is not None else "-"
            print(f"  [{mark:7s}] {n.ledger}  criterion {n.criterion_index}")
            print(f"            predicate: {n.predicate_prose}")
            print(f"            needle:    {shown}   ({n.occurrences} occurrence(s))")
            print(f"            why:       {n.reason}")
        print()
    print(json.dumps(rep, indent=2))

    if a.verify and rep["n_refused_unexpected"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
