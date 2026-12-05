"""Kaggle CPU kernel: the FULL pytest suite on a CLEAN CLONE at a pinned SHA.

WHAT THIS MEASURES, AND WHAT IT DOES NOT
----------------------------------------
This is the REPRODUCIBILITY question, not the correctness question. A fresh clone has NO gitignored
data: no refseq cache, no corpora, no embeddings, no D: drive. So data-dependent tests fail or skip
here that pass locally, and the failure count will be HIGHER than the local one BY CONSTRUCTION.
That is the point -- it separates "the code is wrong" from "this host happens to have the data".

RUN 1 (sha 97baebfc, 2026-12-05) ABORTED: 4 collection errors, 16 s, ZERO tests executed. Three test
modules hardcoded a path into the soraya skill and imported a module this repo does not own; a fourth
inherited it transitively. A module-level ImportError is a COLLECTION error and pytest aborts the whole
run on one. Fixed in 25a4a1c4 with a narrow absent-directory-only module skip. This run re-tests that.

DESIGN NOTES, each earned from run 1:
  * The clone lives OUTSIDE /kaggle/working, or the output pull downloads the entire repo.
  * --continue-on-collection-errors, so one bad module cannot hide the other ~10,300 results again.
  * The verdict REFUSES unless junit's test count matches the collected count. Run 1 wrote a
    well-formed 8-testcase junit for a 10,324-test suite; a parseable artifact is not a complete one.
  * Skip REASONS are grouped. On a data-less host skips hide the most, so an ungrouped count is noise.
"""
import json, os, re, subprocess, sys, time
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree

SHA = "25a4a1c4e7a15575e254c38742383c210ffdc3eb"
REPO = "https://github.com/mmdebrahimi/DNA_SEQUENCE_TO_TRAIT_PREDICTION.git"
SRC = Path("/kaggle/temp/repo")          # NOT under /kaggle/working
WORK = Path("/kaggle/working")
OUT, JUNIT = WORK / "results.json", WORK / "junit.xml"

def sh(cmd, cwd=None, timeout=7200):
    t0 = time.time()
    try:
        p = subprocess.run(cmd, shell=True, cwd=cwd, capture_output=True, text=True, timeout=timeout)
        rc, so, se = p.returncode, p.stdout or "", p.stderr or ""
    except subprocess.TimeoutExpired as e:
        rc, so, se = -9, (e.stdout or b"").decode("utf8", "replace"), f"TIMEOUT after {timeout}s"
    return {"cmd": cmd[:200], "rc": rc, "secs": round(time.time() - t0, 1),
            "out": so[-4000:], "err": se[-2000:]}

rep = {"record": "full-suite-clean-clone-v2", "pinned_sha": SHA, "steps": [],
       "prior_run": {"sha": "97baebfc", "outcome": "ABORTED_4_COLLECTION_ERRORS_0_TESTS_RUN"}}

print(f"python {sys.version.split()[0]}", flush=True)
for mod in ("torch", "transformers", "sklearn", "numpy", "Bio", "yaml", "pytest"):
    try:
        m = __import__(mod); print(f"  {mod}: {getattr(m,'__version__','present')}", flush=True)
    except Exception as e:
        print(f"  {mod}: ABSENT ({type(e).__name__})", flush=True)

SRC.parent.mkdir(parents=True, exist_ok=True)
print("\n[1/4] clone at the pinned SHA (outside /kaggle/working)", flush=True)
r = sh(f"git clone --quiet {REPO} {SRC} && cd {SRC} && git fetch --quiet origin {SHA} && git checkout --quiet {SHA}")
rep["steps"].append({"step": "clone", **r}); print(f"  rc={r['rc']} {r['secs']}s", flush=True)
if r["rc"] != 0:
    rep["verdict"] = "CLONE_FAILED"; OUT.write_text(json.dumps(rep, indent=1))
    raise SystemExit(r["err"][:400])
got = sh("git rev-parse HEAD", cwd=SRC)["out"].strip()
rep["sha_verified"] = (got == SHA); print(f"  HEAD={got[:12]} pinned_ok={got==SHA}", flush=True)

print("\n[2/4] install declared deps (image already ships torch; NOT the ml extra)", flush=True)
r = sh(f"pip install -q -e {SRC} 2>&1 | tail -5 && pip install -q pytest", timeout=3600)
rep["steps"].append({"step": "install", **r}); print(f"  rc={r['rc']} {r['secs']}s", flush=True)

print("\n[3/4] collect-only", flush=True)
r = sh(f"cd {SRC} && python -m pytest tests/ -q --collect-only 2>&1 | tail -25", timeout=1800)
rep["steps"].append({"step": "collect", **r})
m = re.search(r"(\d+)\s+tests? collected", r["out"] or "")
rep["collected"] = int(m.group(1)) if m else None
rep["collect_errors"] = len(re.findall(r"^ERROR ", r["out"] or "", re.M))
print(f"  collected={rep['collected']} collect_errors={rep['collect_errors']}", flush=True)

print("\n[4/4] FULL RUN (--continue-on-collection-errors)", flush=True)
r = sh(f"cd {SRC} && python -m pytest tests/ -q --tb=line -rs -p no:cacheprovider "
       f"--continue-on-collection-errors --junitxml={JUNIT} 2>&1 | tail -45", timeout=14400)
rep["steps"].append({"step": "full_run", **r}); print(r["out"][-3000:], flush=True)

if not JUNIT.exists():
    rep["verdict"] = "NO_JUNIT_XML"
else:
    root = ElementTree.parse(JUNIT).getroot()
    suites = [root] if root.tag == "testsuite" else list(root)
    tot = Counter()
    fails, skips = [], Counter()
    for s in suites:
        for k in ("tests", "failures", "errors", "skipped"):
            tot[k] += int(s.get(k, 0) or 0)
        for tc in s.iter("testcase"):
            for sk in tc.findall("skipped"):
                reason = (sk.get("message") or "")[:150]
                skips[re.sub(r"[/\\][^/\\]*$", "", reason) or reason] += 1
            for kind in ("failure", "error"):
                for n in tc.findall(kind):
                    msg = ((n.get("message") or "") + " " + (n.text or "")).strip()
                    fails.append({"file": tc.get("classname", ""), "test": tc.get("name", ""),
                                  "kind": kind, "msg": msg[:400]})
    DATA_ABSENT = re.compile(r"FileNotFoundError|No such file|does not exist|not found|"
                             r"NotADirectoryError|absent|missing (?:file|data|artifact|cohort|genome|cache)", re.I)
    for f in fails:
        f["bucket"] = "data_absent" if DATA_ABSENT.search(f["msg"]) else "candidate_code_defect"
    buckets = Counter(f["bucket"] for f in fails)
    rep["totals"] = dict(tot)
    rep["passed"] = tot["tests"] - tot["failures"] - tot["errors"] - tot["skipped"]
    rep["failure_buckets"] = dict(buckets)
    rep["skip_reasons_grouped"] = dict(skips.most_common(30))
    rep["failures"] = fails[:250]

    # A parseable junit is not a COMPLETE one. Run 1 wrote 8 testcases for a 10,324-test suite.
    coll = rep.get("collected")
    # A module skipped AT COLLECTION gets a junit entry but is NOT counted by --collect-only, so
    # junit legitimately exceeds `collected` by the number of such skips. Measured on run 2: 10,350
    # collected + 8 collection-level skips = 10,358 junit entries. Subtract them BY NAME rather than
    # widening the tolerance, so a genuinely truncated run still refuses.
    coll_skips = sum(1 for tc in root.iter("testcase")
                     for sk in tc.findall("skipped")
                     if "collection skipped" in (sk.get("message") or ""))
    rep["completeness"] = {"collected": coll, "junit_tests": tot["tests"],
                           "collection_level_skips": coll_skips,
                           "counts_agree": (coll is not None
                                            and abs(coll - (tot["tests"] - coll_skips)) <= 1)}
    if not rep["completeness"]["counts_agree"]:
        rep["verdict"] = "REFUSED_INCOMPLETE_RUN__junit_count_disagrees_with_collected"
    elif rep["collect_errors"]:
        rep["verdict"] = f"RAN_BUT_{rep['collect_errors']}_COLLECTION_ERRORS_REMAIN"
    elif not fails:
        rep["verdict"] = "CLEAN"
    elif buckets.get("candidate_code_defect", 0) == 0:
        rep["verdict"] = "FAILURES_ALL_DATA_ABSENT"
    else:
        rep["verdict"] = "CANDIDATE_CODE_DEFECTS_PRESENT"
    print(f"\n  totals={dict(tot)} passed={rep['passed']}", flush=True)
    print(f"  completeness={rep['completeness']}", flush=True)
    print(f"  VERDICT={rep['verdict']}", flush=True)

rep["honest_limits"] = [
    "A clean clone has NO gitignored data, so data-absence failures are EXPECTED and are not code defects. The local host carries ~4 GB of refseq cache and corpora this run does not.",
    "The bucket classifier is a REGEX over the failure message. An oddly-phrased data-absence failure lands in candidate_code_defect and a real defect whose message says 'not found' lands in data_absent. Read every candidate before calling it a defect.",
    "SKIPS are where a data-less host hides the most. The grouped reasons are the honest view of what did not execute; a pass count alone overstates coverage.",
    "This pins ONE commit and says nothing about any other.",
]
OUT.write_text(json.dumps(rep, indent=1), encoding="utf-8")
print(f"\nwrote {OUT}", flush=True)
