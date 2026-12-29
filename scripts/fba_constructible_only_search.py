"""Is any growth-coupled design realisable by deleting only NON-essential genes?

Rows 796/797 measured that every design the search RETURNED is blocked, but the stored artifact
holds only the top 10 of 63, so the other 53 were never individually checked. This asks the
complementary question exhaustively over the constructible subset, which is small enough to
enumerate: strict (known-deletable only) and permissive (also allowing pool members whose genes
the Orth screen does not cover). The gap between the two is what covering those genes would buy.

Gated on the D-lactate control reproducing 63 designs at 13.42495 (exit 3 if it diverges).
"""
from __future__ import annotations
import argparse, json, pathlib, sys
import cobra
from dna_decode.fba.design import find_coupled_designs, constructibility_disclosure

MODEL = pathlib.Path.home() / ".cache/dna_decode/fba/iML1515.xml.gz"
FULL_POOL = ["PFL", "ALCD2x", "ACALD", "FRD2", "FRD3", "ACKr",
             "PTAr", "PTA2", "POX", "MGSA", "LDH_D2", "L_LACD2", "L_LACD3"]
CONTROL_N, CONTROL_BEST = 63, 13.42495


def classify_pool(model, pool):
    blocked, unknown, deletable = [], [], []
    for rid in pool:
        b = constructibility_disclosure(model, [{"knockouts": [rid]}], anaerobic=True)
        uncovered = set(b["genes_not_covered_by_the_screen"])
        genes = {g.id for g in model.reactions.get_by_id(rid).genes}
        if b["reactions_touching_an_essential_gene"].get(rid):
            blocked.append(rid)
        elif genes & uncovered:
            unknown.append(rid)
        else:
            deletable.append(rid)
    return {"blocked": blocked, "unknown": unknown, "deletable": deletable}


def search(model, pool, target="EX_lac__D_e"):
    rec = find_coupled_designs(model, target, growth_frac=0.90, max_knockouts=3,
                               wt_growth=None, anaerobic=True, level="reaction",
                               gene_ids=list(pool))
    ds = rec.get("designs") or []
    best = max((d["min_product_flux"] for d in ds), default=0.0)
    return {"pool": list(pool), "pool_size": len(pool),
            "n_coupled": rec.get("n_coupled_designs", len(ds)),
            "best_guaranteed": best, "search": rec.get("search"),
            "top": sorted(ds, key=lambda d: -d["min_product_flux"])[:5]}


def main() -> int:
    ap = argparse.ArgumentParser(prog="fba-constructible-only-search", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="wiki/fba_constructible_only_2026-12-29.json")
    a = ap.parse_args()
    m = cobra.io.read_sbml_model(str(MODEL))
    classes = classify_pool(m, FULL_POOL)

    control = search(m, FULL_POOL)
    ok = control["n_coupled"] == CONTROL_N and abs(control["best_guaranteed"] - CONTROL_BEST) < 1e-4
    print(f"CONTROL full pool: n={control['n_coupled']} best={control['best_guaranteed']} "
          f"(expect {CONTROL_N} / {CONTROL_BEST}) -> {'MATCH' if ok else 'DIVERGENT'}")
    if not ok:
        print("REFUSING a verdict: the control diverged, so the harness is not reproducing the "
              "published result and no number from it is trustworthy.", file=sys.stderr)
        return 3

    strict = search(m, classes["deletable"])
    permissive = search(m, classes["deletable"] + classes["unknown"])
    print(f"STRICT     (known-deletable only, {strict['pool_size']}): "
          f"n={strict['n_coupled']} best={strict['best_guaranteed']}")
    print(f"PERMISSIVE (+ genes the screen does not cover, {permissive['pool_size']}): "
          f"n={permissive['n_coupled']} best={permissive['best_guaranteed']}")

    if permissive["n_coupled"] == 0:
        verdict = "NO_CONSTRUCTIBLE_DESIGN_EXISTS_IN_THIS_POOL"
    elif strict["n_coupled"] == 0:
        verdict = "ONLY_REACHABLE_THROUGH_AN_UNSCREENED_GENE"
    else:
        verdict = "A_BUILDABLE_COUPLED_DESIGN_EXISTS"
    print(f"VERDICT: {verdict}")

    out = pathlib.Path(a.out)
    out.write_text(json.dumps({
        "record": "fba-constructible-only-v1", "date": "2026-12-29", "verdict": verdict,
        "target": "EX_lac__D_e", "condition": "glucose_anaerobic", "growth_frac": 0.90,
        "max_knockouts": 3, "pool_classes": classes,
        "control": control, "strict": strict, "permissive": permissive,
        "essentiality_source": "Orth 2011 Table S1 via dna_decode.fba.conditional_essentiality",
        "honest_limits": [
            "Depth 3 and ONE pool. A constructible design could exist at depth>3 or outside this pool.",
            "'deletable' means not single-gene-essential in Orth's screen; synthetic lethality across "
            "the simultaneous deletions is NOT tested.",
            "'unknown' reactions are genuinely unknown, never safe: pta (b2297) and the lldPRD operon "
            "(b0306-b0308) are outside the screen's 1,075 genes.",
            "Orth's screen did not force product formation, so a gene dispensable there may still be "
            "needed in a strain pushed to make D-lactate.",
            "A zero here bounds DELETION-based construction only; knock-down, conditional expression "
            "and complementation are untested and are named escapes, not refuted ones.",
        ],
    }, indent=1), encoding="utf-8")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
