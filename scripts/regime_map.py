"""Emit the measured g->p regime map, and screen a proposal against it.

Read-only report; exit 0 when every regime's cited artifact resolves, 1 when one does not (a regime
whose evidence file is missing is not a regime -- it is a memory, which is the failure this module
exists to prevent).

EXIT 0 WHEN EVERY ROW READS organism_transfer=unmeasured, DELIBERATELY. A non-zero exit means *the
tool failed*; all-unmeasured is a correct description of the world, and the only non-zero exit here is
reserved for a genuine integrity break (a cited artifact that does not resolve). Conflating "the
evidence is absent" with "the map is broken" would make a truthful map look broken on every run, and
this repo has the cost on record: a permanently-red suite trains readers to discount red, which is how
a genuine new failure gets missed. The headline line in stdout carries the loudness instead.

    uv run python scripts/regime_map.py
    uv run python scripts/regime_map.py --screen natural organism zero_shot
    uv run python scripts/regime_map.py --screen constructed molecular supervised --catalog-exists

WHY. The boundary was mis-stated three times, always by compressing a SCOPED negative into a general
one. Prose went stale; this re-derives from the artifacts each run.
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
WIKI = ROOT / "wiki"


def main() -> int:
    from dna_decode.eval.regime import (REGIMES, generator_density_baseline,
                                        organism_transfer_is_unmeasured,
                                        screen_proposal)

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--screen", nargs=3, metavar=("POPULATION", "ENDPOINT", "METHOD"),
                    help="screen one proposal instead of emitting the map")
    ap.add_argument("--catalog-exists", action="store_true",
                    help="a curated determinant catalog already covers this endpoint")
    args = ap.parse_args()

    if args.screen:
        res = screen_proposal(*args.screen, curated_catalog_exists=args.catalog_exists)
        print(json.dumps(res.as_dict(), indent=2))
        print(f"\n{'REFUSED' if res.refused else 'not refused'}: {res.verdict}")
        # Exit 2 on UNKNOWN: a typo'd axis value is a USAGE error, not a clean screen. It previously
        # exited 0, identically to a WORKS verdict, so `--screen a b typo && proceed` proceeded
        # (found by verification, 2026-10-03). 1 stays the refusal code so the two stay distinct.
        if res.verdict == "UNKNOWN":
            return 2
        return 1 if res.refused else 0

    rows, missing = [], []
    for r in REGIMES:
        exists = (ROOT / r.artifact).exists()
        if not exists:
            missing.append(r.key)
        rows.append({**r.as_dict(), "artifact_exists": exists})

    print(f"\n{len(rows)} measured regimes\n")
    print(f"  {'population':12} {'endpoint':24} {'method':22} {'split unit':12} "
          f"{'org transfer':18} verdict")
    for r in rows:
        flag = "" if r["artifact_exists"] else "   [ARTIFACT MISSING]"
        print(f"  {r['population']:12} {r['endpoint']:24} {r['method']:22} "
              f"{','.join(r['split_unit']):12} {r['organism_transfer']:18} {r['verdict']}{flag}")

    # THE HEADLINE. A field carried only into learned_regime_map.json is not a disclosure -- this repo
    # has already paid for that twice (two of five report-card layers rendered nowhere a human reads).
    unmeasured = organism_transfer_is_unmeasured()
    print(f"\n{len(unmeasured)} of {len(rows)} regimes carry NO held-out-ORGANISM transfer evidence.")
    if len(unmeasured) == len(rows):
        print("  That is every row OF THIS TABLE. NOT a project-level claim: one genuine")
        print("  cross-kingdom number exists outside it -- the E. coli conserved-core essentiality")
        print("  decoder applied UNCHANGED to human scores AUROC 0.5805 (spec 0.998 / sens 0.157),")
        print("  universal core transfers, human-specific core missed (proteasome 0/53,")
        print("  spliceosome 0/49) -- wiki/essentiality_e4_transfer_2026-07-28.json.")
    print("  `split unit` is an UNORDERED fact -- a cross-protein split and a leave-one-study split")
    print("  are different questions, not stronger/weaker versions of one.")

    # The generative-density baseline sits BESIDE the table (it is NOT a g->p regime row). Printed
    # here because a fact carried only into the JSON is not a disclosure -- this repo has already
    # paid for that twice (two of five report-card layers rendered nowhere a human reads).
    g = generator_density_baseline()
    print()
    print("GENERATIVE-DENSITY BASELINE (not a row above -- a different question class):")
    print("  %s" % g["status"])
    print("  Q: %s" % g["question"])
    print("  de-confounded on: %s" % g["deconfounded_on"])
    print("  SCOPE: this is DENSITY, not design utility -- held-out cross-entropy is the")
    print("         generator's own training objective, NOT sample quality or selection value.")
    print("  artifact: %s" % g["artifact"])

    print("\nThe discriminating variable is POPULATION DESIGN, not organism complexity.")
    print("The natural-population negative is ZERO-SHOT-scoped; a supervised proposal gets conditions,")
    print("not a refusal -- compressing that scope has hidden a live direction three separate times.")

    out = {"schema": "learned-regime-map-v1", "generated": date.today().isoformat(),
           "discriminating_variable": "population design (constructed vs natural), NOT organism complexity",
           "scope_warning": ("the natural-population negative is ZERO-SHOT-scoped. A supervised "
                             "complement is the shipped architecture; refusing it would re-commit the "
                             "over-generalisation this map exists to prevent."),
           "regimes": rows, "artifacts_missing": missing,
           "generator_density_baseline": generator_density_baseline()}
    (WIKI / "learned_regime_map.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("\nwrote wiki/learned_regime_map.json")
    if missing:
        print(f"REFUSING to certify the map: cited artifacts missing for {missing}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
