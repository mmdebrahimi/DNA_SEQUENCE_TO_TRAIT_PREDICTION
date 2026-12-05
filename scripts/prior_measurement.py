"""Has this question already been MEASURED here? A retrieval check over `wiki/` artifacts.

WHY THIS EXISTS
---------------
2026-12-03: a Kaggle run was being set up to measure the seed spread of a distinguishability
statistic. The measurement already existed -- `wiki/glm_generator_paired_noise_bar_2026-11-20.json`,
ten seeds, properly paired, with a pre-registered bar -- and the run would have reproduced it with a
WORSE design (a one-arm spread standing in for the variance of a difference). It was found only by
accident, while assembling the kernel.

The session had also published a repo-wide absence ("no artifact in this repo gives a seed spread for
this statistic") on the strength of having checked TWO files. That is the defect this targets: not
memory, RETRIEVAL. With ~1,300 files under `wiki/`, "has this been measured?" is answered by grep, and
a grep too narrow produces a confident false negative -- which is strictly worse than no answer,
because it licenses spending.

PRECEDENT, deliberately followed rather than reinvented
-------------------------------------------------------
`soraya/scripts/candidate_replay.py` already asks "has this ACTION been journaled done?" over ledger
Action-Log markers. This asks the sibling question -- "does an ARTIFACT already answer this?" -- over
wiki artifacts. Same advisory posture, same honesty class.

WHY IDF AND NO STOPWORD LIST
----------------------------
A hand-written stopword list is the documented `hardcoded_exclusion_list_undercovers` anti-pattern:
it drifts from the corpus it filters. Inverse document frequency makes the list unnecessary -- a term
in every artifact earns weight ~0 by measurement, and a rare term like `distinguishability` dominates
without anyone deciding it should. Nothing is excluded by hand.

WHOLE-WORD MATCHING IS LOAD-BEARING
-----------------------------------
`contract_number_audit.py` shipped a substring matcher that counted `2.1` inside `72.1` as a match and
inflated every rate 4-10x. Tokenisation here is on word boundaries for the same reason.

WHAT A CLEAN RESULT DOES *NOT* MEAN
-----------------------------------
`nothing-found` means NO PRIOR ARTIFACT WAS FOUND BY THIS SCAN. It never means "no prior art exists".
This indexes a question-shaped projection of each artifact: for JSON, the filename, record id and
the question/verdict/claim fields; for MARKDOWN, the filename, every heading and the opening prose.
An artifact that answers a question WITHOUT naming it in its projection is invisible here.
Two further limits, both measured 2026-12-05: top-5 recall is 8/12 on the COMMITTED benchmark in
`tests/test_prior_measurement.py::RETRIEVAL_BENCHMARK`, so a null here is weak evidence; and scoring
has NO length normalisation, so the longer markdown projections now dominate most result lists. An
earlier 6/12 came from a question set that was never committed and so is not reproducible -- these
are different sets, not two readings of one. Measured coverage ships in every report; read it before trusting a
null. Advisory only: it reports, it never blocks and never skips work.
"""

from __future__ import annotations

import json
import math
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WIKI = ROOT / "wiki"

# The fields that carry what an artifact is ABOUT. Indexing whole bodies would make every query match
# everything; these are the question-shaped ones.
QUESTION_FIELDS = (
    "record", "question", "why", "verdict", "claim_status", "headline", "reading",
    "status", "title", "summary", "finding", "conclusion",
)

_WORD = re.compile(r"[A-Za-z][A-Za-z0-9]{2,}")


def tokenize(s: str) -> list[str]:
    """Lowercased word tokens, >=3 chars, on WORD BOUNDARIES. PURE."""
    return [m.group(0).lower() for m in _WORD.finditer(s or "")]


def _walk_strings(obj, out: list[str], depth: int = 0) -> None:
    """Collect string values under QUESTION_FIELDS at any nesting depth."""
    if depth > 6:
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            if isinstance(v, str) and k in QUESTION_FIELDS:
                out.append(v)
            elif isinstance(v, (dict, list)):
                _walk_strings(v, out, depth + 1)
    elif isinstance(obj, list):
        for v in obj[:40]:
            if isinstance(v, (dict, list)):
                _walk_strings(v, out, depth + 1)


def question_text(path: Path, doc) -> str:
    """The question-shaped projection of one artifact: filename + its question fields. PURE."""
    parts = [path.stem.replace("_", " ").replace("-", " ")]
    if isinstance(doc, (dict, list)):
        _walk_strings(doc, parts)
    return " \n".join(parts)


@dataclass
class Doc:
    path: str
    tokens: set[str]
    indexable: bool          # did it yield ANY question-field text beyond the filename?
    text: str


@dataclass
class Index:
    docs: list[Doc]
    df: dict[str, int] = field(default_factory=dict)

    @property
    def n(self) -> int:
        return len(self.docs)

    @property
    def n_indexable(self) -> int:
        return sum(1 for d in self.docs if d.indexable)


# Markdown carries no question FIELDS, so it needs its own projection. Headings are the
# question-shaped part of a memo ("## What this measures", "## CORRECTED ...") and the opening prose
# carries the verdict. Indexing whole bodies would make every query match everything -- the same
# reason QUESTION_FIELDS exists for JSON.
#
# WHY THIS EXISTS AT ALL (measured 2026-12-05): the first version of this index globbed only *.json,
# so ZERO of wiki/'s 758 markdown memos were reachable and the tool reported "71% coverage" while
# really covering 664/1697 = 39% of the directory. Top-5 recall on 12 questions written WITHOUT
# looking at the index was 2/12. The 14 unit tests could not see this because their queries were
# written after seeing their hits.
_MD_BODY_CHARS = 1500


def markdown_text(path: Path, body: str | None) -> str:
    """Question-shaped projection of a markdown memo. PURE -- body is passed in, not read."""
    stem = path.stem.replace("_", " ").replace("-", " ")
    if body is None:
        return stem
    headings, prose = [], []
    for line in body.splitlines():
        t = line.strip()
        if t.startswith("#"):
            headings.append(t.lstrip("#").strip())
        elif t and not t.startswith(("|", "```", "<!--")):
            prose.append(t)
    head = " ".join(headings)
    opening = " ".join(prose)[:_MD_BODY_CHARS]
    return f"{stem} {head} {opening}".strip()


def build_index(wiki_dir: Path = WIKI) -> Index:
    docs: list[Doc] = []
    for p in sorted(wiki_dir.glob("*.json")):
        try:
            doc = json.loads(p.read_text(encoding="utf-8", errors="replace"))
        except Exception:
            doc = None
        stem_only = question_text(p, None)
        full = question_text(p, doc)
        docs.append(Doc(path=f"wiki/{p.name}", tokens=set(tokenize(full)),
                        indexable=len(full) > len(stem_only), text=full))
    for p in sorted(wiki_dir.glob("*.md")):
        try:
            body = p.read_text(encoding="utf-8", errors="replace")
        except Exception:
            body = None
        stem_only = markdown_text(p, None)
        full = markdown_text(p, body)
        docs.append(Doc(path=f"wiki/{p.name}", tokens=set(tokenize(full)),
                        indexable=len(full) > len(stem_only), text=full))
    df: dict[str, int] = {}
    for d in docs:
        for t in d.tokens:
            df[t] = df.get(t, 0) + 1
    return Index(docs=docs, df=df)


def score(query_tokens: list[str], doc: Doc, idx: Index) -> tuple[float, list[str]]:
    """IDF-weighted overlap. A term in every artifact contributes ~0 BY MEASUREMENT. PURE."""
    hits, total = [], 0.0
    for t in dict.fromkeys(query_tokens):
        if t in doc.tokens:
            w = math.log((idx.n + 1) / (idx.df.get(t, 0) + 1))
            if w > 0:
                total += w
                hits.append(t)
    return total, hits


@dataclass
class Hit:
    path: str
    score: float
    matched: list[str]


def search(idx: Index, query: str, k: int = 5) -> list[Hit]:
    qt = tokenize(query)
    scored = []
    for d in idx.docs:
        s, hits = score(qt, d, idx)
        if s > 0:
            scored.append(Hit(path=d.path, score=round(s, 4), matched=sorted(hits)))
    scored.sort(key=lambda h: (-h.score, h.path))
    return scored[:k]


def report(query: str, idx: Index | None = None, k: int = 5) -> dict:
    idx = idx or build_index()
    hits = search(idx, query, k)
    return {
        "query": query,
        "verdict": "prior-measurement-found" if hits else "nothing-found",
        "hits": [{"path": h.path, "score": h.score, "matched": h.matched} for h in hits],
        "coverage": {
            "artifacts_scanned": idx.n,
            "with_question_fields": idx.n_indexable,
            "fraction_indexable": round(idx.n_indexable / idx.n, 4) if idx.n else 0.0,
            "json_scanned": sum(1 for d in idx.docs if d.path.endswith(".json")),
            "md_scanned": sum(1 for d in idx.docs if d.path.endswith(".md")),
            "json_matchable": sum(1 for d in idx.docs if d.path.endswith(".json") and d.indexable),
            "md_matchable": sum(1 for d in idx.docs if d.path.endswith(".md") and d.indexable),
            "what_fraction_indexable_MEANS": (
                "the share of SCANNED artifacts carrying enough projected text to be matchable. It is "
                "NOT a recall figure and NOT a statement about how much of wiki/ is searchable."
            ),
        },
        "scope_limit": (
            "A 'nothing-found' means no prior artifact was found BY THIS SCAN -- never that none "
            "exists. Only a question-shaped projection is indexed (filename + record/question/"
            "verdict/claim fields), so an artifact that answers this without naming it in those "
            "fields is invisible here. MEASURED RECALL (2026-12-05, 12 questions written without "
            "looking at the index): top-5 2/12 = 0.17 and top-1 0/12 BEFORE markdown was indexed, "
            "when .md was excluded entirely. Re-measure after any change; the unit tests cannot "
            "measure recall because their queries were written after seeing their hits. "
            "Advisory: this never blocks or skips work."
        ),
    }


def main() -> int:
    # Drop BOTH the flag and its value. Filtering only on the "--" prefix left `--k 3`'s value in the
    # query string ("...held-out data 3"), silently changing what was searched.
    argv, args = sys.argv[1:], []
    skip_next = False
    for a in argv:
        if skip_next:
            skip_next = False
            continue
        if a == "--k":
            skip_next = True
            continue
        if a.startswith("--"):
            continue
        args.append(a)
    if not args:
        print(__doc__)
        print("usage: uv run python scripts/prior_measurement.py \"<question>\" [--json] [--k N]")
        return 0
    k = 5
    if "--k" in sys.argv:
        k = int(sys.argv[sys.argv.index("--k") + 1])
    rep = report(" ".join(args), k=k)
    if "--json" in sys.argv:
        print(json.dumps(rep, indent=2))
        return 0
    c = rep["coverage"]
    print(f"query   : {rep['query']}")
    print(f"verdict : {rep['verdict']}")
    print(f"coverage: {c['with_question_fields']}/{c['artifacts_scanned']} artifacts are MATCHABLE "
          f"({c['fraction_indexable']:.0%}) = {c['json_matchable']} of {c['json_scanned']} json "
          f"(question fields) + {c['md_matchable']} of {c['md_scanned']} md (headings). NOT a recall "
          f"figure -- top-5 recall measured 8/12 on the committed 12-question benchmark in "
          f"tests/test_prior_measurement.py (2026-12-05).")
    for h in rep["hits"]:
        print(f"  {h['score']:>8.3f}  {h['path']}")
        print(f"            matched: {', '.join(h['matched'])}")
    if not rep["hits"]:
        print("  (no hit -- see scope_limit; this is not evidence that nothing exists)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
