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


def add_run(slug, date, did, status, kernel="", produces="", path=LEDGER):
    obj = load_ledger(path)
    if any(r["slug"] == slug for r in obj["runs"]):
        raise SystemExit("REFUSE: slug %r is already in the ledger. A slug is used ONCE; Kaggle "
                         "will reject a re-push and the ledger must not pretend otherwise." % slug)
    obj["runs"].append({"slug": slug, "date": date, "kernel": kernel, "did": did,
                        "status": status, "produces": produces})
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


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", metavar="KERNEL.py")
    ap.add_argument("--slug", default=None)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--add", nargs=4, metavar=("SLUG", "DATE", "DID", "STATUS"))
    ap.add_argument("--kernel", default="")
    ap.add_argument("--produces", default="")
    a = ap.parse_args(argv)

    if a.add:
        add_run(a.add[0], a.add[1], a.add[2], a.add[3], kernel=a.kernel, produces=a.produces)
        print("added %s" % a.add[0])
        return 0
    if a.list:
        led = load_ledger()
        print("%-40s %-10s %-9s %s" % ("SLUG", "DATE", "STATUS", "WHAT IT DID"))
        for r in led["runs"]:
            print("%-40s %-10s %-9s %s" % (r["slug"], r["date"], r["status"], r["did"]))
        print("\n%d run(s) recorded." % len(led["runs"]))
        return 0
    if a.check:
        rep = check(a.check, slug=a.slug)
        print(json.dumps(rep, indent=2))
        return EXIT[rep["verdict"]]
    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
