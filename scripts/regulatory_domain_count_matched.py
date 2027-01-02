#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Is the two-file domain signal about DATA DEPTH or about DOMAIN COUNT? They are confounded.

    uv run python scripts/regulatory_domain_count_matched.py --self-check
    uv run python scripts/regulatory_domain_count_matched.py --out wiki/regulatory_domain_count_matched_2026-12-01.json

WHAT THE MAIN PROBE FOUND. Scored against a shifted-domain null -- same count, same size
distribution, same nesting, boundaries translated -- real ENCODE contact-domain boundaries beat the
null on 2 of 9 K562 files and LOSE on 7. The 2 winners are ENCFF138SPA (+0.0114) and ENCFF549OBE
(+0.0265), and they are EXACTLY the two `aggregate-series` files rather than single experiments.

WHY THAT IS NOT YET A FINDING. Those same two files also carry the most domains (10,750 and 16,363
against 4,348-9,097 for the seven single experiments), so "deeper data gives truer boundaries" and
"more domains makes placement matter more" predict the identical 2-of-9 split. At n=9 with 2
positives the observed ordering cannot separate them.

The excess is ALREADY count-controlled WITHIN each file, because the shifted null preserves that
file's own domain count exactly -- so this is not the project's usual eta-squared-inflation trap.
The open question is different and narrower: does the SENSITIVITY to boundary placement grow with
domain count? More boundaries mean more placement to get right, so a positive excess could be a
property of fine domain resolution rather than of aggregate data.

THE TEST. Subsample every file's domains down to ONE COMMON COUNT and recompute the excess. Count is
then equal by construction across all nine, so any surviving aggregate-vs-experiment difference is
about the DATA, and any excess that evaporates was about the COUNT. Each subsample gets its own
shifted null drawn from the SAME subsampled domain set, so the comparison stays internally matched.

Reusing the main probe's assignment, eta-squared and shift-null code unchanged (R21: one definition
of how an element reaches a domain), so a difference here cannot come from a second implementation.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, "scripts")

from regulatory_domain_grouping_probe import (  # noqa: E402
    _eta_from_assignment, assign_vectorized, chrom_positions, parse_bedpe_domains,
    shifted_domain_null,
)

SCHEMA = "regulatory-domain-count-matched-v1"
DOMAINS_DIR = Path("data/encode_k562_domains")
MANIFEST = Path("wiki/regulatory_grouping_substrates_2026-12-01.json")

#: The floor of the observed range (ENCFF126GED has 4,348), so every file can reach it by
#: subsampling DOWN. Up-sampling would invent domains.
MATCHED_N = 4000
SUBSAMPLES = 5
SHIFT_DRAWS = 30
SEED = 20261201


def excess_at_count(domains, positions, y, n_keep, subsamples, shift_draws, seed):
    """Excess over the shifted null, with domain count held at `n_keep`.

    Returns per-subsample records plus the aggregate. Each subsample draws its OWN shifted null from
    its OWN domain set, so observed and null always carry the same count and size distribution.
    """
    rng = np.random.default_rng(seed)
    out = []
    for s in range(subsamples):
        pick = rng.choice(len(domains), size=min(n_keep, len(domains)), replace=False)
        sub = [domains[i] for i in sorted(pick.tolist())]
        assigned = assign_vectorized(sub, positions)
        n_assigned = int((assigned >= 0).sum())
        if n_assigned < 100:
            continue
        observed, n_groups, _ = _eta_from_assignment(y, assigned)
        null = shifted_domain_null(sub, positions, y, shift_draws, seed + 1000 * (s + 1))
        out.append({
            "subsample": s,
            "n_domains": len(sub),
            "n_assigned": n_assigned,
            "n_groups_occupied": n_groups,
            "eta_squared_observed": round(observed, 6),
            "shifted_null_mean": round(null["mean"], 6),
            "shifted_null_max": round(null["max"], 6),
            "excess": round(observed - null["mean"], 6),
            "exceeds_shifted_max": bool(observed > null["max"]),
        })
    if not out:
        return {"status": "degraded:no_subsample_assigned"}
    ex = np.array([r["excess"] for r in out])
    return {
        "status": "scored",
        "n_subsamples": len(out),
        "excess_mean": round(float(ex.mean()), 6),
        "excess_min": round(float(ex.min()), 6),
        "excess_max": round(float(ex.max()), 6),
        "n_subsamples_exceeding_shifted_max": sum(r["exceeds_shifted_max"] for r in out),
        "subsamples": out,
    }


def self_check() -> int:
    fails = []
    rng = np.random.default_rng(3)
    domains = []
    for _ in range(300):
        start = int(rng.integers(0, 20_000))
        domains.append(("chr1", start, start + int(rng.integers(100, 2_000))))
    rows = [{"chrom": "chr1", "start": int(rng.integers(0, 25_000)),
             "activity": float(rng.normal())} for i in range(1500)]
    pos = chrom_positions(rows)
    y = np.array([r["activity"] for r in rows], dtype=float)

    res = excess_at_count(domains, pos, y, 100, 2, 4, 1)
    if res.get("status") != "scored":
        fails.append("excess_at_count degraded on a healthy fixture: %s" % res.get("status"))
    else:
        if any(r["n_domains"] != 100 for r in res["subsamples"]):
            fails.append("subsample did not hold the domain count at 100")
        # On PURE NOISE activity the excess must be ~0: the real boundaries carry no information,
        # so observed and shifted should agree. This is what makes a positive excess meaningful.
        if abs(res["excess_mean"]) > 0.05:
            fails.append("excess on structureless activity is %.4f, expected ~0"
                         % res["excess_mean"])

    # Asking for MORE domains than exist must not invent any.
    res2 = excess_at_count(domains, pos, y, 10_000, 1, 3, 1)
    if res2["subsamples"][0]["n_domains"] != 300:
        fails.append("subsample invented domains when n_keep exceeded the set size")

    for msg in fails:
        print("FAIL: %s" % msg)
    print("self-check: %s (%d checks failed)" % ("PASS" if not fails else "FAIL", len(fails)))
    return 1 if fails else 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--domains-dir", default=str(DOMAINS_DIR))
    parser.add_argument("--matched-n", type=int, default=MATCHED_N)
    parser.add_argument("--subsamples", type=int, default=SUBSAMPLES)
    parser.add_argument("--shift-draws", type=int, default=SHIFT_DRAWS)
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--out")
    parser.add_argument("--self-check", action="store_true")
    parser.add_argument("--run-superseded", action="store_true",
                        help="reproduce the historical, WITHDRAWN numbers")
    args = parser.parse_args(argv)

    if args.self_check:
        return self_check()

    # SUPERSEDED 2026-12-01, and it refuses rather than warns because its output LOOKS clean.
    # This test matches domain COUNT but not OCCUPIED domains or ASSIGNED rows, which are what set
    # eta-squared's null floor at (occupied-1)/(assigned-1) -- the very defect it was written to
    # investigate. With each draw scored against its own floor, all nine files agree at +0.021 to
    # +0.026 and the aggregate-versus-single split vanishes. See
    # wiki/regulatory_domain_grouping_2026-12-01.json.
    if not args.run_superseded:
        print("REFUSED: superseded by the floor-corrected statistic in "
              "scripts/regulatory_domain_grouping_probe.py.")
        print("  Its verdict AGGREGATE_SEPARATES_AT_MATCHED_COUNT is WITHDRAWN: it measured "
              "occupancy, not data depth.")
        print("  Pass --run-superseded only to reproduce the historical (wrong) numbers.")
        return 3

    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    source_of = {f["accession"]: f["dataset"] for f in manifest["acquisitions"]["domains"]["files"]}

    first_score = __import__("regulatory_arm_first_score")
    rows = first_score.load_rows()
    positions = chrom_positions(rows)
    y = np.array([r["activity"] for r in rows], dtype=float)
    print("elements                     : %d" % len(rows))
    print("domain count held at         : %d (%d subsamples, %d shift draws each)\n"
          % (args.matched_n, args.subsamples, args.shift_draws))

    per_file = {}
    for path in sorted(Path(args.domains_dir).glob("*.bedpe.gz")):
        acc = path.name.split(".")[0]
        with gzip.open(path, "rt") as handle:
            domains = parse_bedpe_domains(handle.read())
        res = excess_at_count(domains, positions, y, args.matched_n, args.subsamples,
                              args.shift_draws, args.seed)
        dataset = source_of.get(acc, "")
        kind = "aggregate-series" if "aggregate" in dataset else "single-experiment"
        res["dataset"] = dataset
        res["source_kind"] = kind
        res["n_domains_full"] = len(domains)
        per_file[acc] = res
        if res["status"] != "scored":
            print("%s | %s" % (acc, res["status"]))
            continue
        print("%s | %-16s | full %5d | excess@%d %+.4f  [%+.4f, %+.4f] | >null_max %d/%d"
              % (acc, kind, len(domains), args.matched_n, res["excess_mean"],
                 res["excess_min"], res["excess_max"],
                 res["n_subsamples_exceeding_shifted_max"], res["n_subsamples"]), flush=True)

    scored = {k: v for k, v in per_file.items() if v["status"] == "scored"}
    agg = [v["excess_mean"] for v in scored.values() if v["source_kind"] == "aggregate-series"]
    exp = [v["excess_mean"] for v in scored.values() if v["source_kind"] == "single-experiment"]
    separated = bool(agg and exp and min(agg) > max(exp))
    verdict = ("AGGREGATE_SEPARATES_AT_MATCHED_COUNT" if separated
               else "NO_SEPARATION_AT_MATCHED_COUNT" if (agg and exp)
               else "INDETERMINATE_MISSING_A_GROUP")

    report = {
        "schema": SCHEMA, "date": "2026-12-01",
        "question": ("The main probe's 2-of-9 domain signal sits on the two aggregate-series "
                     "files, which also carry the most domains. Is it the DATA or the COUNT?"),
        "design": {
            "matched_domain_count": args.matched_n,
            "why": ("4,000 is below the smallest file's 4,348, so every file reaches it by "
                    "subsampling DOWN. Up-sampling would invent domains."),
            "subsamples_per_file": args.subsamples,
            "shift_draws_per_subsample": args.shift_draws,
            "seed": args.seed,
            "internal_matching": ("Each subsample's shifted null is drawn from that SAME subsampled "
                                  "domain set, so observed and null share count, size distribution "
                                  "and nesting."),
            "code_reuse": ("Imports the main probe's assignment, eta-squared and shift-null "
                           "functions unchanged, so a difference cannot come from a second "
                           "implementation."),
        },
        "per_file": per_file,
        "aggregate_excess_at_matched_count": sorted(round(v, 6) for v in agg),
        "single_experiment_excess_at_matched_count": sorted(round(v, 6) for v in exp),
        "verdict": verdict,
        "honest_limits": [
            "n=2 aggregate files against 7 single experiments. A clean separation at matched count "
            "is consistent with data depth mattering; it is NOT a powered comparison and two "
            "files cannot establish a rate.",
            "Subsampling domains from a nested set changes WHICH elements are assigned, so the row "
            "set differs between a file's full and matched-count runs. Only the matched-count runs "
            "are compared with each other.",
            "Count is matched; MEDIAN SPAN is not. Subsampling a nested set preserves the size "
            "distribution in expectation but a given draw can shift it.",
            "The scope limit of the main probe carries over unchanged: lentiMPRA measures elements "
            "on an EPISOME, so nothing here speaks to endogenous domain structure.",
        ],
    }

    print("\nVERDICT: %s" % verdict)
    print("  aggregate-series  excess@%d : %s" % (args.matched_n, report["aggregate_excess_at_matched_count"]))
    print("  single-experiment excess@%d : %s" % (args.matched_n, report["single_experiment_excess_at_matched_count"]))
    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
