"""Which secretable products are DESIGN-NEEDED, and which are already coupled for free?

WHY. `wiki/fba_design_restricted_pool_2026-11-19.json` is the project's one demonstrated step-2
result -- name a trait, get the genome edits -- and its own honest_limits name "ONE target" first.
The obvious way to test that limit is to point the designer at a second product. Measured here, the
two canonical fermentative candidates are DEGENERATE: anaerobic E. coli must secrete ethanol
(min 8.3955 at a 99% growth floor) and succinate (min 0.0520) in order to grow at all, so they are
already OBLIGATORY in the WILD TYPE and `find_coupled_designs` correctly returns nothing to design.
D-lactate sits at min 0.0000 -- POSSIBLE, not obligatory -- which is exactly why it was the
demonstration: E. coli prefers the ethanol/acetate/formate routes and has to be FORCED onto lactate.

So "can the method do a second target" cannot be answered by picking a product off the top of one's
head. It needs the set of products that are PRODUCIBLE but NOT already obligatory. That set is what
this screens for, and the screen is the precondition for any generality claim about the designer.

THE COUPLING CLASS IS FLOOR-DEPENDENT and this screen does not hide that. The repo already measured
the same strain at 0.0027 with a 10% floor and 12.28 with a 99% floor. A high floor forces the cell
toward maximum growth, which forces its obligatory fermentation products, so OBLIGATORY-at-99% is the
EASIEST bar to clear and says the least. Every product is therefore screened at BOTH floors and the
disagreements are reported as the finding, not smoothed away.

WHAT A `POSSIBLE` VERDICT IS AND IS NOT. It means: at this growth floor the model can secrete the
product and can also grow without it, so a knockout design has something to do. It is NOT a claim
that a coupled design exists, NOT a claim that one is constructible, and NOT a bench prediction --
the same stoichiometric limits that bound the D-lactate result bound every row here (no regulation,
no kinetics, no toxicity, no burden).

Read-only with respect to every shipped surface. Needs the `fba` extra (cobra) and iML1515.
"""
from __future__ import annotations

import argparse
import json
import time

FLOORS = (0.10, 0.50, 0.90, 0.99)   # a WIDE span: the repo measured 0.0027 at 0.10 vs 12.28 at 0.99
# Exchanges that are inputs or trivia rather than products worth designing for.
SKIP_PREFIX = ("EX_h_e", "EX_h2o_e", "EX_co2_e", "EX_o2_e", "EX_pi_e", "EX_nh4_e",
               "EX_so4_e", "EX_k_e", "EX_na1_e", "EX_cl_e", "EX_fe2_e", "EX_fe3_e")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="wiki/fba_target_coupling_screen_2026-12-29.json")
    ap.add_argument("--aerobic", action="store_true", help="screen aerobically instead")
    a = ap.parse_args(argv)

    from dna_decode.fba import design as D
    from dna_decode.fba.model import load_model

    t0 = time.time()
    model = load_model()
    anaerobic = not a.aerobic
    if anaerobic:
        assert D.set_anaerobic(model), "set_anaerobic reported it could not close oxygen"
    wt = float(model.optimize().objective_value)

    exchanges = [r for r in model.reactions
                 if r.id.startswith("EX_") and not r.id.startswith(SKIP_PREFIX)]

    rows, errors = [], 0
    for rxn in exchanges:
        row = {"exchange": rxn.id, "name": (rxn.name or "").strip()[:70], "by_floor": {}}
        for fl in FLOORS:
            try:
                mn, mx, gr = D.product_range_at_growth(model, rxn, fl, wt)
                row["by_floor"][str(fl)] = {
                    "min": round(float(mn), 6) if mn == mn else None,
                    "max": round(float(mx), 6) if mx == mx else None,
                    "growth": round(float(gr), 6) if gr == gr else None,
                    "class": D.classify_coupling(mn, mx)}
            except Exception as exc:                      # a per-exchange solve failure is DATA
                row["by_floor"][str(fl)] = {"class": f"ERROR:{type(exc).__name__}"}
                errors += 1
        rows.append(row)

    def cls(row, fl):
        return row["by_floor"].get(str(fl), {}).get("class", "ABSENT")

    possible = {fl: sorted(r["exchange"] for r in rows if cls(r, fl) == "POSSIBLE") for fl in FLOORS}
    oblig = {fl: sorted(r["exchange"] for r in rows if cls(r, fl) == "OBLIGATORY") for fl in FLOORS}
    # A product whose class MOVES across ANY pair of floors is the floor-dependence made concrete.
    # DEFECT FIXED 2026-12-29 BEFORE PUBLISHING: this compared FLOORS[0] vs FLOORS[1] only. With the
    # span widened to four floors those two are both LOW and identical, so the field reported 0 while
    # `counts_by_floor` in the SAME artifact showed 88/1 at the low floors and 85/4 at the high ones --
    # a headline that contradicted its own neighbouring evidence and would have read as
    # "the class is floor-independent". Compare the FULL set of classes per product instead.
    moved = sorted(r["exchange"] for r in rows
                   if len({cls(r, fl) for fl in FLOORS}) > 1)
    moved_detail = {r["exchange"]: {str(fl): cls(r, fl) for fl in FLOORS}
                    for r in rows if r["exchange"] in set(moved)}

    out = {"schema": "fba-target-coupling-screen-v1", "date": "2026-12-29",
           "question": ("which secretable products are DESIGN-NEEDED (producible but not already "
                        "obligatory), i.e. the set on which the restricted-pool designer's "
                        "generality beyond D-lactate can even be tested?"),
           "model": "iML1515", "regime": "anaerobic" if anaerobic else "aerobic",
           "wt_growth": round(wt, 6), "growth_floors": list(FLOORS),
           "n_exchanges_screened": len(exchanges), "n_solver_errors": errors,
           "counts_by_floor": {str(fl): {"POSSIBLE": len(possible[fl]),
                                         "OBLIGATORY": len(oblig[fl])} for fl in FLOORS},
           "possible_by_floor": {str(fl): possible[fl] for fl in FLOORS},
           "obligatory_by_floor": {str(fl): oblig[fl] for fl in FLOORS},
           "class_moved_between_floors": moved,
           "class_moved_detail": moved_detail,
           "seconds": round(time.time() - t0, 1),
           "WHAT_POSSIBLE_DOES_NOT_MEAN": [
               "NOT that a coupled design exists -- only that a design has something to do",
               "NOT that a design is constructible by deleting genes (reaction-level knockouts are "
               "not always realisable, the same limit the D-lactate artifact carries)",
               "NOT a bench prediction: no regulation, no kinetics, no toxicity, no burden"],
           "MEASURED_REFRAMING": (
               "ethanol and succinate, the two canonical next targets, are ALREADY OBLIGATORY in the "
               "wild type anaerobically, so they cannot test the designer at all. D-lactate is "
               "POSSIBLE, which is why it was the demonstration. Picking a second target by intuition "
               "selects degenerate cases."),
           "rows": rows}
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k not in ("rows", "possible_by_floor",
                                                               "obligatory_by_floor")}, indent=2)[:1800])
    for fl in FLOORS:
        print(f"\nPOSSIBLE @ floor {fl} ({len(possible[fl])}): {possible[fl][:18]}")
    print(f"\nclass MOVED between floors ({len(moved)}): {moved[:18]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
