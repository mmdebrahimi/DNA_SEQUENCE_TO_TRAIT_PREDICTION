"""The Kaggle run ledger, and the pre-push check that reads it.

WHY THIS EXISTS. On 2026-12-24 a base-arm scoring run was one command from being pushed to a FRESH
slug when its configuration had already been measured three days earlier under
glm-cds-base-n45. The near-miss was caught by hand, by remembering to look at a committed grid.
Nothing in the repo would have stopped it: the never-re-push slug list lived only in prose, in a
project ledger row and a resume checkpoint.

THE CHECK IS NOT ABOUT SLUGS. Kaggle already refuses a duplicate slug, so slug-uniqueness is free
and worthless as a guard. The expensive mistake is a NEW slug running an ALREADY-MEASURED
configuration, which is exactly what nearly happened. So the unit of comparison is the CELL --
(arm, set, seed) -- the same unit the grids are keyed by.

TWO SOURCES, AND THE SECOND ONE IS WHY A HAND-KEPT LEDGER ALONE WOULD NOT DO.
  * COVERAGE is derived from the committed results themselves and CANNOT go stale, because it IS
    the result record. Two on-disk shapes carry it and both are scanned: an assembled grid whose
    keys are `arm|set|seed`, and a per-arm directory of `arm_<label>_<set>_s<seed>.json` files.
    Scanning only the first would have reported the whole duration curve as never-run -- a false
    NEGATIVE, the dangerous direction.
  * The LEDGER is hand-written, one line per run, and covers what coverage cannot: runs that
    produced no grid at all (training links, refusals, probes). It is orientation and provenance,
    never the authority on what has been measured.

WHAT IT DOES NOT DO. It does not block a push; nothing here can intercept `kaggle kernels push`.
It is a check someone or something must RUN, and its exit code is the signal. A clean result means
"no overlap was found by this scan", never "this experiment is new" -- a configuration measured in
a grid that was never committed is invisible to it, and it says so rather than implying otherwise.
"""
import argparse
import ast
import datetime as _dt
import glob
import io
import json
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WIKI = os.path.join(ROOT, "wiki")
LEDGER = os.path.join(WIKI, "kaggle_run_ledger.json")
SCHEMA = "kaggle-run-ledger-v1"

CELL_KEY = re.compile(r"^(?P<arm>[A-Za-z0-9_]+)\|(?P<set>[A-Za-z0-9_]+)\|(?P<seed>\d+)$")
ARM_FILE = re.compile(r"^arm_(?P<arm>.+?)_(?P<set>cds(?:_[A-Za-z0-9]+)*)_s(?P<seed>\d+)\.json$")


# ---- coverage: what the COMMITTED RESULTS prove was measured --------------------------------

def scan_coverage(wiki=WIKI):
    """-> {(arm, set, seed): [source, ...]}. Derived from results; cannot go stale."""
    cov = {}

    def add(arm, sset, seed, src):
        cov.setdefault((arm, sset, int(seed)), []).append(src)

    for f in sorted(glob.glob(os.path.join(wiki, "*.json"))):
        try:
            obj = json.load(io.open(f, encoding="utf-8"))
        except Exception:
            continue                      # unreadable is not evidence of absence; see verdict note
        if not isinstance(obj, dict):
            continue
        grid = obj.get("grid", obj)
        if not isinstance(grid, dict):
            continue
        for k in grid:
            m = CELL_KEY.match(str(k))
            if m:
                add(m.group("arm"), m.group("set"), m.group("seed"), os.path.basename(f))

    for d in sorted(glob.glob(os.path.join(wiki, "*", ""))):
        for name in sorted(os.listdir(d)):
            m = ARM_FILE.match(name)
            if m:
                add(m.group("arm"), m.group("set"), m.group("seed"),
                    os.path.basename(os.path.normpath(d)) + "/")
    return cov


# ---- reading a kernel's OWN baked defaults ---------------------------------------------------

def kernel_defaults(path):
    """Pull `NAME = os.environ.get("KEY", "default")` defaults out of a kernel, by AST.

    Reads the file rather than importing it: these kernels pip-install and read /kaggle at import.
    """
    src = io.open(path, encoding="utf-8").read()
    out = {}
    for node in ast.parse(src).body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1:
            continue
        tgt = node.targets[0]
        if not isinstance(tgt, ast.Name):
            continue
        v = node.value
        # NAME = os.environ.get("K", "default")           -- plain
        # NAME = os.environ.get("K", "default") == "1"     -- boolean knob
        if isinstance(v, ast.Compare) and isinstance(v.left, ast.Call):
            v = v.left
        if not isinstance(v, ast.Call):
            continue
        fn = v.func
        if not (isinstance(fn, ast.Attribute) and fn.attr == "get"):
            continue
        if len(v.args) != 2 or not isinstance(v.args[1], ast.Constant):
            continue
        out[tgt.id] = v.args[1].value
    return out


def intended_cells(defaults):
    """-> (set of (arm,set,seed), notes). What a run with these defaults WOULD score."""
    notes = []
    seeds = [int(x) for x in str(defaults.get("SEED_LIST", "")).split(",") if x.strip()]
    sets_ = [x.strip() for x in str(defaults.get("SET_LIST", "")).split(",") if x.strip()]
    arms = []
    spec = str(defaults.get("SCORE_ADAPTERS", "") or "")
    for raw in [x.strip() for x in spec.split(",") if x.strip()]:
        parts = raw.split(":")
        if parts and parts[0].strip():
            arms.append(parts[0].strip())
    if str(defaults.get("SCORE_BASE", "")) == "1":
        arms.append("base")
        notes.append("SCORE_BASE=1 -> the base arm is scored")
    if not arms:
        notes.append("no scoring arms in the defaults: this kernel TRAINS rather than scores, so "
                     "cell coverage cannot speak to it -- check the hand-written ledger instead")
    if not seeds or not sets_:
        notes.append("SEED_LIST or SET_LIST absent from the defaults; cells cannot be enumerated")
    cells = {(a, s, sd) for a in arms for s in sets_ for sd in seeds}
    return cells, notes


# ---- the ledger ------------------------------------------------------------------------------

def load_ledger(path=LEDGER):
    if not os.path.exists(path):
        return {"schema": SCHEMA, "runs": []}
    obj = json.load(io.open(path, encoding="utf-8"))
    if obj.get("schema") != SCHEMA:
        raise SystemExit("REFUSE: %s declares schema %r, not %r. A ledger of a different shape "
                         "must not be appended to as if it were this one."
                         % (path, obj.get("schema"), SCHEMA))
    return obj


def save_ledger(obj, path=LEDGER):
    io.open(path, "w", encoding="utf-8").write(json.dumps(obj, indent=2) + "\n")


# --- status/product consistency audit (NOT part of --check; a push must never fail on bookkeeping) --
#: Every row that NAMES a wiki/ product makes a checkable promise: the product exists iff the status
#: is terminal. A push-time status with no completion-time writer goes stale silently (see this
#: ledger's own STATUS_STALENESS note, which records two instances), and this is the cheap detector
#: for BOTH directions -- a terminal status whose product is missing, and a non-terminal status whose
#: product is already there. Deliberately NOT wired into check(): that gates every push, and a stale
#: bookkeeping row is not a reason to refuse a run.
TERMINAL = ("COMPLETE", "FAILED", "SUPERSEDED", "VERIFIED")


def _is_terminal(status):
    s = str(status or "").strip().upper()
    return any(s.startswith(t) for t in TERMINAL)


def _expand_braces(tok):
    """Expand ONE shell-style `{a,b}` group, e.g. `wiki/x_2026.{json,md}` -> two paths.
    Deterministic, so this is EXPANSION, not guessing. A token with nested or multiple groups
    is returned unexpanded-and-dropped rather than half-expanded: a partially-expanded path
    would be a fabricated absence, which is the one failure direction this must not have."""
    if "{" not in tok and "}" not in tok:
        return [tok]
    if tok.count("{") != 1 or tok.count("}") != 1 or tok.index("{") > tok.index("}"):
        return []
    head, rest = tok.split("{", 1)
    body, tail = rest.split("}", 1)
    if not body:
        return []
    return [head + alt.strip() + tail for alt in body.split(",") if alt.strip()]


def _named_products(row):
    """Product paths a row names unambiguously. Brace-expansion and prose are SKIPPED rather than
    guessed at -- expanding `{json,md}` would invent absences, which is the one failure direction a
    staleness detector must not have."""
    out = []
    # Split on whitespace/semicolon ONLY -- a comma is never a path separator in this field
    # (measured: every comma in it sits inside a `{a,b}` group), and splitting on it first
    # tore brace groups apart so _expand_braces could never see one. A direct unit call on the
    # expander passed while the live count did not move: the test bypassed the tokenizer.
    for tok in re.split(r"[\s;]+", str(row.get("produces", "") or "")):
        tok = tok.strip().strip(",")
        tok = tok.strip().rstrip(".")
        if not (tok.startswith("wiki/") or tok.startswith("project_state/")):
            continue
        if "*" in tok:
            continue
        out.extend(_expand_braces(tok))
    return out


def status_audit(ledger_path=LEDGER, root="."):
    """Returns (violations, checked); a violation is (section, ref, terminal, path, exists)."""
    obj = load_ledger(ledger_path)
    violations, checked = [], 0
    for section in ("runs", "non_kaggle_runs"):
        for row in obj.get(section, []) or []:
            term = _is_terminal(row.get("status"))
            for rel in _named_products(row):
                checked += 1
                exists = os.path.exists(os.path.join(root, rel))
                if term != exists:
                    violations.append((section, row.get("ref") or row.get("slug") or "?",
                                       term, rel, exists))
    return violations, checked


def add_run(slug, date, did, status, kernel="", produces="", path=LEDGER):
    obj = load_ledger(path)
    if any(r["slug"] == slug for r in obj["runs"]):
        raise SystemExit("REFUSE: slug %r is already in the ledger. A slug is used ONCE; Kaggle "
                         "will reject a re-push and the ledger must not pretend otherwise." % slug)
    obj["runs"].append({"slug": slug, "date": date, "kernel": kernel, "did": did,
                        "status": status, "produces": produces})
    save_ledger(obj, path)
    return obj


def update_run_status(slug, status, did=None, path=LEDGER):
    """Correct an EXISTING row's status. The mirror of add_run, and required by it.

    WHY THIS EXISTS. `add_run` REFUSES a slug already in the ledger -- correctly, since a slug is
    used once and Kaggle rejects a re-push. But the push procedure records the slug INSIDE the push
    commit with status RUNNING (a 3-hour gap where the slug lives only in a conversation is how two
    rows came to be keyed by a record name instead of a slug), and then has to correct the status
    after grading. With only `add_run`, that second call exits and the row says RUNNING forever.
    Measured on a scratch copy before this was written: call 1 ok, call 2 REFUSED, status stuck.

    It REFUSES an absent slug rather than creating one -- that is `add_run`'s job, and a typo here
    must not quietly add a 27th run.
    """
    obj = load_ledger(path)
    row = next((r for r in obj["runs"] if r["slug"] == slug), None)
    if row is None:
        raise SystemExit("REFUSE: slug %r is not in the ledger, so there is no status to update. "
                         "Use --add for a new run; this op never creates one." % slug)
    row["status"] = status
    if did:
        row["did"] = did
    save_ledger(obj, path)
    return obj


# ---- the verdict -----------------------------------------------------------------------------

def check(kernel_path, slug=None, wiki=WIKI, ledger_path=LEDGER):
    defaults = kernel_defaults(kernel_path)
    cells, notes = intended_cells(defaults)
    cov = scan_coverage(wiki)
    led = load_ledger(ledger_path)

    covered = sorted(c for c in cells if c in cov)
    novel = sorted(c for c in cells if c not in cov)
    slug_hit = slug and any(r["slug"] == slug for r in led["runs"])

    if slug_hit:
        verdict = "REFUSE_SLUG_ALREADY_USED"
    elif not cells:
        verdict = "INDETERMINATE_NO_CELLS"
    elif not novel:
        verdict = "REFUSE_ALREADY_MEASURED"
    elif covered:
        verdict = "WARN_PARTIAL_OVERLAP"
    else:
        verdict = "OK_NO_OVERLAP_FOUND"

    return {
        "kernel": os.path.basename(kernel_path),
        "slug": slug,
        "verdict": verdict,
        "n_intended": len(cells),
        "n_covered": len(covered),
        "n_novel": len(novel),
        "arms_intended": sorted({c[0] for c in cells}),
        "arms_fully_covered": sorted({a for a in {c[0] for c in cells}
                                      if all(c in cov for c in cells if c[0] == a)}),
        "arms_wholly_novel": sorted({a for a in {c[0] for c in cells}
                                     if not any(c in cov for c in cells if c[0] == a)}),
        "covered_examples": [("%s|%s|%d" % c, sorted(set(cov[c]))[:2]) for c in covered[:5]],
        "notes": notes,
        "coverage_sources_scanned": len({s for v in cov.values() for s in v}),
        "ledger_runs": len(led["runs"]),
        "SCAN_BOUND": ("a clean verdict means no overlap was found by THIS scan of committed "
                       "results; a configuration whose grid was never committed is invisible here"),
    }


EXIT = {"REFUSE_SLUG_ALREADY_USED": 3, "REFUSE_ALREADY_MEASURED": 3,
        "WARN_PARTIAL_OVERLAP": 1, "INDETERMINATE_NO_CELLS": 2, "OK_NO_OVERLAP_FOUND": 0}


# --- slug verification (NETWORK, opt-in only -- never part of --check) -----------------
#
# WHY THIS EXISTS. The ledger's own BACKFILLED note says entries were RECONSTRUCTED, not
# recorded at push time. What it could not say is whether each recorded SLUG actually names a
# kernel on Kaggle -- and `--check` keys on slugs, so a slug that names nothing is a run whose
# REAL name is unrecorded and therefore re-pushable, which is the one failure this ledger exists
# to prevent. Measured 2026-12-25: 26 of 28 resolve, 2 do not.
#
# STATUS VOCABULARY IS NOT A MISMATCH. Kaggle says ERROR where this ledger says FAILED -- same
# fact, different word. And the ledger's `status` is OVERLOADED: SUPERSEDED is a PROJECT standing
# ("l2b replaced it"), while Kaggle's COMPLETE is a RUN outcome. Both are true at once, on
# different axes, so that pair is reported as an axis note and NOT as a contradiction.
_STATUS_SYNONYMS = {"FAILED": "ERROR", "ERROR": "ERROR", "COMPLETE": "COMPLETE"}
#: ledger values that describe PROJECT standing, not a Kaggle run outcome
_PROJECT_AXIS_STATUSES = {"SUPERSEDED", "RETIRED", "ABANDONED"}


def classify_status_pair(ledger_status, kaggle_status):
    """PURE. -> 'agree' | 'axis' | 'disagree'. Offline-testable; verify_slugs is the only caller.

    Extracted so the judgement can be tested without the network -- the two findings it encodes
    are both easy to get wrong, and both were measured on the real ledger:
      - FAILED and ERROR are the SAME fact in two vocabularies (3 slugs);
      - SUPERSEDED is PROJECT standing while COMPLETE is a RUN outcome, so they are not a
        contradiction and must not be reported as one (1 slug).
    """
    rec = (ledger_status or "").strip().upper()
    live = (kaggle_status or "").strip().upper()
    if rec in _PROJECT_AXIS_STATUSES:
        return "axis"
    if _STATUS_SYNONYMS.get(rec, rec) == _STATUS_SYNONYMS.get(live, live):
        return "agree"
    return "disagree"


def _kaggle_cli():
    """Resolve the kaggle CLI. It is NOT on PATH here -- it lives in the venv."""
    import shutil
    for cand in (os.path.join(ROOT, ".venv", "Scripts", "kaggle.exe"),
                 os.path.join(ROOT, ".venv", "bin", "kaggle")):
        if os.path.isfile(cand):
            return cand
    found = shutil.which("kaggle")
    if found:
        return found
    raise RuntimeError("kaggle CLI not found (looked in .venv/Scripts, .venv/bin, PATH)")


def verify_slugs(owner, ledger_path=LEDGER, cli=None, status_lookup=None):
    """Resolve every recorded slug against Kaggle. NETWORK. Returns a pure report dict.

    stdin is DEVNULL: the CLI inherits the caller's stdin otherwise, and a caller feeding it a
    slug list has its own input consumed. (The defect that actually bit was adjacent and worth
    naming: a slug list written by Python's print() on Windows carries CRLF, so every slug got a
    trailing \r and EVERY lookup failed -- 28 identical false "unresolved" verdicts that read
    exactly like a real finding. Slugs are stripped here so no caller can reintroduce it.)
    """
    import subprocess
    if status_lookup is None:
        cli = cli or _kaggle_cli()

        def status_lookup(slug):
            return subprocess.run(
                [cli, "kernels", "status", "%s/%s" % (owner, slug)],
                capture_output=True, text=True, stdin=subprocess.DEVNULL, timeout=180).stdout

    led = load_ledger(ledger_path)
    recorded, order = {}, []
    for r in led["runs"]:
        slug = (r.get("slug") or "").strip()
        if slug and slug not in recorded:
            recorded[slug] = (r.get("status") or "?").strip()
            order.append(slug)

    resolved, unresolved, disagree, axis_notes, errors = {}, [], [], [], []
    for slug in order:
        out = status_lookup(slug)
        if "has status" in out:
            live = out.split("KernelWorkerStatus.", 1)[1].split('"', 1)[0].strip()
            resolved[slug] = live
            rec = recorded[slug]
            verdict = classify_status_pair(rec, live)
            if verdict == "axis":
                axis_notes.append({"slug": slug, "ledger": rec, "kaggle": live,
                                   "note": "ledger records PROJECT standing, Kaggle records RUN "
                                           "outcome -- both true, different axes"})
            elif verdict == "disagree":
                disagree.append({"slug": slug, "ledger": rec, "kaggle": live})
        elif "Cannot access" in out:
            unresolved.append({"slug": slug, "ledger": recorded[slug],
                               "why": "kaggle cannot access it: wrong slug, deleted, or private"})
        else:
            # NOT unresolved -- UNKNOWN. A timeout, an expired login or any other failure would
            # otherwise be reported as "this slug does not exist", which is exactly the false
            # finding this sweep produced on its first run (28 of 28, from a CRLF list). A tool
            # that converts its own breakage into a finding about the world is worse than no tool.
            errors.append({"slug": slug, "ledger": recorded[slug],
                           "stdout_head": out.strip().splitlines()[0][:160] if out.strip() else "<empty>"})

    return {
        "checked_on": _dt.date.today().isoformat(),
        "owner": owner,
        "n_recorded": len(order),
        "n_resolved": len(resolved),
        "unresolved": unresolved,
        "status_disagreements": disagree,
        "axis_notes": axis_notes,
        "lookup_errors": errors,
        # REFUSE a verdict when nothing resolved: that signature is the TOOL being broken (bad
        # login, no network, a malformed slug list), never 28 simultaneously-deleted kernels.
        "verdict": ("REFUSED_NOTHING_RESOLVED" if order and not resolved else
                    "LOOKUP_ERRORS" if errors else
                    "ALL_SLUGS_RESOLVE" if not unresolved and not disagree else
                    "DISAGREEMENTS" if not unresolved else "UNRESOLVABLE_SLUGS"),
        "scope": ("Bounds the SLUG NAMES and run outcomes only. It does NOT verify that a "
                  "recorded description matches what the kernel did, and a resolving slug is not "
                  "evidence the ledger's reconstructed `did` text is right."),
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", metavar="KERNEL.py")
    ap.add_argument("--slug", default=None)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--status-audit", action="store_true",
                    help="report rows whose named wiki/ product and status disagree; NOT part of --check")
    ap.add_argument("--add", nargs=4, metavar=("SLUG", "DATE", "DID", "STATUS"))
    ap.add_argument("--kernel", default="")
    ap.add_argument("--produces", default="")
    ap.add_argument("--update-status", nargs=2, metavar=("SLUG", "STATUS"),
                    help="correct an existing row's status (never creates a row)")
    ap.add_argument("--verify-slugs", metavar="OWNER",
                    help="NETWORK: resolve every recorded slug against Kaggle")
    a = ap.parse_args(argv)

    if a.add:
        add_run(a.add[0], a.add[1], a.add[2], a.add[3], kernel=a.kernel, produces=a.produces)
        print("added %s" % a.add[0])
        return 0
    if a.update_status:
        update_run_status(a.update_status[0], a.update_status[1], did=a.add[2] if a.add else None)
        print("updated %s -> %s" % tuple(a.update_status))
        return 0
    if a.status_audit:
        v, n = status_audit()
        print("status-audit: %d product claim(s) checked, %d violation(s)" % (n, len(v)))
        for sec, ref, term, rel, ex in v:
            print("  %-15s %-40s status_terminal=%-5s product_exists=%-5s %s"
                  % (sec, str(ref)[:40], term, ex, rel))
        return 1 if v else 0
    if a.list:
        led = load_ledger()
        print("%-40s %-10s %-9s %s" % ("SLUG", "DATE", "STATUS", "WHAT IT DID"))
        for r in led["runs"]:
            print("%-40s %-10s %-9s %s" % (r["slug"], r["date"], r["status"], r["did"]))
        print("\n%d run(s) recorded." % len(led["runs"]))
        return 0
    if a.verify_slugs:
        rep = verify_slugs(a.verify_slugs)
        print(json.dumps(rep, indent=2))
        return 0 if rep["verdict"] == "ALL_SLUGS_RESOLVE" else 1
    if a.check:
        rep = check(a.check, slug=a.slug)
        print(json.dumps(rep, indent=2))
        return EXIT[rep["verdict"]]
    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
