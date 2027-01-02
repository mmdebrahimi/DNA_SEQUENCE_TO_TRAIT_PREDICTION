"""Tier 0 rule checks: pure Python, no pytest, seconds. Safe in front of every run.

Each check returns a `CheckResult` carrying `n_examined`, and that field is load-bearing rather
than decorative. [[a_universal_quantifier_over_an_empty_set_is_a_pass]] -- a filter in front of
`all()` turns a strict check into an unconditional pass, and the symptom is a confident green.
So a check that passed while examining NOTHING is reported as VACUOUS and the gate treats it as
a failure. The harness enforces on itself the rule it exists to enforce.
"""

from __future__ import annotations

import ast
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable


@dataclass
class CheckResult:
    name: str
    ok: bool
    n_examined: int
    detail: str = ""
    violations: list[str] = field(default_factory=list)

    @property
    def vacuous(self) -> bool:
        """Passed without examining anything. Not a pass -- an absence of evidence."""
        return self.ok and self.n_examined == 0

    @property
    def verdict(self) -> str:
        if self.vacuous:
            return "VACUOUS"
        return "PASS" if self.ok else "FAIL"


# --------------------------------------------------------------------------------------------
# R1 -- the frozen surface, by HASH and never by path list
# --------------------------------------------------------------------------------------------
def check_frozen_surface(root: Path) -> CheckResult:
    """The five sha256-pinned files must not have drifted, verified through the ACTIVE lock.

    Hash-based on purpose. A path-existence list would repeat the measured `data/amr_rules.py`
    vacuous pass, where ad-hoc frozen-checks named a path that does not exist and so passed
    while verifying nothing. Nothing resolving is a FAILURE, not a skip: retiring a lock IS the
    act of making its manifest stop verifying, so "no lock" and "lock drifted" are the same
    signal here.
    """
    try:
        from dna_decode.eval.prospective_lock import resolve_active_lock, verify_lock
    except Exception as e:
        return CheckResult("frozen_surface", False, 0, f"cannot import the lock module: {e}")

    try:
        resolved = resolve_active_lock()
    except Exception as e:
        return CheckResult("frozen_surface", False, 0, f"no lock resolved: {e}")

    path = Path(resolved[0] if isinstance(resolved, tuple) else resolved)
    if not path.exists():
        return CheckResult("frozen_surface", False, 0, f"active lock manifest absent: {path}")

    manifest = json.loads(path.read_text(encoding="utf-8"))
    v = verify_lock(manifest)
    pinned = list(manifest.get("surface_sha256", {}))
    # Refuse explicitly rather than leaning on the vacuity detector. This is the most important
    # invariant in the repo, and the FIRST version of this check read a key name that does not
    # exist ("frozen_sha256"), so it reported ok=True having verified nothing. The vacuity rule
    # caught it on the first run, which is the argument for that rule.
    if not pinned:
        return CheckResult(
            "frozen_surface", False, 0,
            f"{path.name} carries no 'surface_sha256' map, so nothing was verified")
    bad = list(getattr(v, "drifted", [])) + list(getattr(v, "missing", [])) + \
        list(getattr(v, "incomplete_pin", []))
    return CheckResult(
        "frozen_surface", bool(getattr(v, "ok", False)) and not bad, len(pinned),
        f"active lock {path.name}: ok={getattr(v, 'ok', None)}, {len(pinned)} pinned",
    )


# --------------------------------------------------------------------------------------------
# R2 -- an artifact's currency field must not sit behind its own newest dated record
# --------------------------------------------------------------------------------------------
_RECORD_KEY = re.compile(r"(?:amendment|revision|version|update)_record_(\d{4})[-_](\d{2})[-_](\d{2})$")
_CURRENCY_KEYS = ("amended", "updated", "revised", "last_updated", "last_amended")


def check_artifact_currency(root: Path) -> CheckResult:
    """A dated-record artifact must declare a currency at least as new as its newest record.

    Earned 2026-12-06 by my own defect: the regulatory acceptance bar carried a 12-06 retirement
    and a 12-06 amendment record while its top-level `amended` still read "2026-12-02" -- the one
    field a reader checks to ask whether what they are looking at is current, so it told every
    reader the newest changes were not there. The amendment script that added the record never
    touched it, because I read the prior script's head and tail and not the body holding that line.
    """
    violations: list[str] = []
    n = 0
    for p in sorted((root / "wiki").glob("*.json")):
        try:
            d = json.loads(p.read_text(encoding="utf-8"))
        except Exception:
            continue                      # parse failures are check_wiki_json_parses' business
        if not isinstance(d, dict):
            continue
        records = [m.groups() for k in d if (m := _RECORD_KEY.search(k))]
        currency = [c for c in _CURRENCY_KEYS if isinstance(d.get(c), str)]
        if not records or not currency:
            continue
        n += 1
        newest = "-".join(max(records))
        for c in currency:
            if d[c] < newest:
                violations.append(
                    f"wiki/{p.name}: {c}={d[c]!r} is behind its newest record {newest!r}")
    return CheckResult("artifact_currency", not violations, n,
                       f"{n} dated-record artifact(s) examined", violations)


# --------------------------------------------------------------------------------------------
# R3 -- a correction must reach EVERY surface that restates the claim
# --------------------------------------------------------------------------------------------
_SEARCH_DIRS = ("wiki", "project_state", ".")


def check_answered_questions(root: Path, registry: Path | None = None) -> CheckResult:
    """Every surface that still states an ANSWERED question as open must name the answering artifact.

    Earned 2026-12-06: a question was answered, and four separate surfaces went on calling it
    open or ripe. Running this check as drafted immediately found THREE more, two of them written
    the same day by the person who had just fixed the other four.

    The rule deliberately requires the pointer ONCE PER FILE, not per line. Dated entries in an
    append-only log or ledger were correct when written and must NOT be rewritten; what the
    reader needs is that the file they are holding names where the answer landed. The answering
    artifact is exempt from pointing at itself.
    """
    from dna_decode.rules.registry import answered_questions

    qs = answered_questions(registry)
    violations: list[str] = []
    n = 0
    for q in qs:
        marker = re.compile("|".join(re.escape(m) for m in q["markers"]))
        answering = (root / q["answered_by"]).resolve()
        files: list[Path] = []
        for d in _SEARCH_DIRS:
            files += sorted((root / d).glob("*.md"))
        for p in files:
            if p.resolve() == answering:
                continue                                    # never point at yourself
            text = p.read_text(encoding="utf-8", errors="replace")
            if not marker.search(text):
                continue
            n += 1
            if q["pointer"] not in text:
                violations.append(
                    f"{p.relative_to(root).as_posix()} restates {q['id']!r} as open "
                    f"without naming {q['answered_by']}")
    return CheckResult("answered_questions", not violations, n,
                       f"{len(qs)} answered question(s), {n} restating surface(s)", violations)


# --------------------------------------------------------------------------------------------
# R4 -- a committed JSON artifact must parse
# --------------------------------------------------------------------------------------------
def check_wiki_json_parses(root: Path) -> CheckResult:
    """Every committed `wiki/**.json` must be valid JSON.

    Earned before this session and generalized here: a hand-edited artifact used Python implicit
    string concatenation across lines, was invalid JSON for a day, and was committed and cited as
    evidence -- nothing read it, so nothing complained.
    """
    violations: list[str] = []
    n = 0
    for p in sorted((root / "wiki").rglob("*.json")):
        n += 1
        try:
            json.loads(p.read_text(encoding="utf-8"))
        except Exception as e:
            violations.append(f"{p.relative_to(root).as_posix()}: {str(e)[:90]}")
    return CheckResult("wiki_json_parses", not violations, n, f"{n} JSON artifact(s)", violations)


# --------------------------------------------------------------------------------------------
# R5 -- the registry must describe reality
# --------------------------------------------------------------------------------------------
def _node_id_violations(root: Path, rule_id: str, node: str) -> list[str]:
    """Resolve BOTH halves of a `test:` node id -- the file AND the test name.

    The file half alone was all this validated until 2026-12-27, and that is exactly half of
    what it appeared to validate. `kaggle-run-ledger-checked-before-every-push` carried TWO
    node ids packed into one 161-character string; the file half resolved, so the gate reported
    the row enforced, while pytest matched nothing and exited 4 -- voiding the whole tier-1 run
    (every id shares one pytest call) from the commit that added it until the day this was found.

    Pure Python by design: `ast` reads the file without importing it, so a tier-0 check stays
    pure and cannot be defeated by an import-time side effect in a test module.
    """
    f, sep, name = node.partition("::")
    path = root / f
    if not path.exists():
        return [f"{rule_id}: enforcement names missing test file {f}"]
    if not sep:
        return []                      # file-level enforcement is legitimate; nothing more to resolve
    try:
        tree = ast.parse(path.read_text(encoding="utf-8"))
    except (SyntaxError, UnicodeDecodeError) as exc:
        return [f"{rule_id}: enforcement names {f} which does not parse ({exc.__class__.__name__})"]
    defined = {n.name for n in ast.walk(tree)
               if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))}
    out: list[str] = []
    for seg in name.split("::"):
        bare = seg.split("[", 1)[0]    # a parametrized id carries [params] that is not in the source
        if bare not in defined:
            out.append(f"{rule_id}: enforcement names {bare!r} which is not defined in {f}")
    return out


def check_registry_consistency(root: Path, registry: Path | None = None) -> CheckResult:
    """Every registry row must resolve: a `check:` to a real callable, a `test:` to a real file.

    Without this a rule can name an enforcement that does not exist and the gate will still
    report it as enforced -- the registry's own version of a vacuous guard.
    """
    from dna_decode.rules.registry import load_registry

    rules = load_registry(registry)
    violations: list[str] = []
    for r in rules:
        if (name := r.check_name) and name not in TIER0_CHECKS:
            violations.append(f"{r.id}: enforcement names unknown check {name!r}")
        if node := r.node_id:
            violations.extend(_node_id_violations(root, r.id, node))
    return CheckResult("registry_consistency", not violations, len(rules),
                       f"{len(rules)} rule row(s)", violations)


# --------------------------------------------------------------------------------------------
# ADVISORY -- cross-project memory coverage. Never fails: this repo does not own that directory.
# --------------------------------------------------------------------------------------------
def memory_coverage(root: Path, memory_dir: Path | None = None) -> CheckResult:
    """Report how many cross-project memory rules have an in-repo registry row.

    ADVISORY BY CONSTRUCTION. The memory directory belongs to the agent harness, not to this
    repo, so failing on it would pin a check to a file this project does not own. Absent, it
    degrades silently. It exists to keep the denominator visible, not to gate anything.
    """
    from dna_decode.rules.registry import load_registry

    md = memory_dir or (Path.home() / ".claude" / "projects" /
                        "C--Users-Laptop-Portable-pythonprojects-dna-decode" / "memory")
    if not md.exists():
        return CheckResult("memory_coverage", True, 0,
                           "memory directory not present on this host (advisory, not a failure)")
    slugs = [p.stem for p in md.glob("feedback_*.md")]
    sources = " ".join(r.source for r in load_registry())
    cited = [s for s in slugs if s in sources or s.replace("feedback_", "") in sources]
    return CheckResult("memory_coverage", True, len(slugs),
                       f"{len(cited)} of {len(slugs)} cross-project memory rules cited by a "
                       f"registry row (advisory)")


# --------------------------------------------------------------------------------------------
# R6 -- the orientation files stay under their word ceilings
#
# WHY THIS IS TIER 0 AND NOT TIER 1. It was tier 1 until 2026-12-27, enforced only by
# tests/test_claude_md_growth_ceiling.py, which runs on demand. On that day CLAUDE.md crossed its
# ceiling and the pre-push gate reported RULES CLEAN six times while the same output said
# "tier 1: clean (not run)". The check is a word count on two files -- milliseconds of pure Python --
# so there was never a cost reason for it to sit in the tier that does not fire. The rationale for
# the NUMBERS, and the record of a previous raise-and-revert, stay in that test's comment block.
#
# The ceilings live HERE, in the package, because the package ships on PyPI and tests/ does not;
# the test imports these and asserts agreement, so a drifted constant fails loudly.
# --------------------------------------------------------------------------------------------
CLAUDE_MD_WORD_CEILING = 34_000
NEXT_MD_WORD_CEILING = 9_000


def check_orientation_size(root: Path) -> CheckResult:
    """CLAUDE.md and NEXT.md stay under their word ceilings.

    Counts with str.split(), which is what the test enforces and what the loader pays for. Note that
    `wc -w` DISAGREES on these files -- CLAUDE.md carries several hundred non-breaking spaces, which
    wc joins into their neighbours and split() separates, a measured 738-word gap on 2026-12-27. Do
    not cross-check this number with a shell word count and conclude the file is inside the ceiling.
    """
    pairs = (("CLAUDE.md", CLAUDE_MD_WORD_CEILING), ("NEXT.md", NEXT_MD_WORD_CEILING))
    seen, over = 0, []
    for name, ceiling in pairs:
        f = root / name
        if not f.exists():
            continue
        seen += 1
        words = len(f.read_text(encoding="utf-8").split())
        if words > ceiling:
            over.append(f"{name} {words:,} > {ceiling:,}")
    if not seen:
        return CheckResult("orientation_size", True, 0, "no orientation file present")
    if over:
        return CheckResult(
            "orientation_size", False, seen,
            "OVER CEILING: " + "; ".join(over)
            + " -- do NOT raise the ceiling (a prior raise was reverted); run "
              "scripts/claude_md_weight.py and compress a bullet that is stored elsewhere to a pointer")
    sizes = ", ".join(
        f"{n} {len((root / n).read_text(encoding='utf-8').split()):,}/{c:,}"
        for n, c in pairs if (root / n).exists())
    return CheckResult("orientation_size", True, seen, sizes)


TIER0_CHECKS: dict[str, Callable[[Path], CheckResult]] = {
    "frozen_surface": check_frozen_surface,
    "artifact_currency": check_artifact_currency,
    "answered_questions": check_answered_questions,
    "wiki_json_parses": check_wiki_json_parses,
    "registry_consistency": check_registry_consistency,
    "orientation_size": check_orientation_size,
}


def run_tier0(root: Path, names: list[str] | None = None) -> list[CheckResult]:
    chosen = names or list(TIER0_CHECKS)
    unknown = [c for c in chosen if c not in TIER0_CHECKS]
    if unknown:
        raise KeyError(f"unknown check(s): {unknown}")
    return [TIER0_CHECKS[c](root) for c in chosen]
