"""Per-target wild-type ceiling at the census floor -- the input for the aggregator's rule (d).

WHY THIS EXISTS AS ITS OWN SCRIPT. The 0.90-floor zero-semantics probe already COMPUTED this
exact quantity for all 85 targets (its `f90_max`) and printed only the aggregate, so the
per-target numbers were derived and then discarded. Rule (d) of the report -- "report each
minimum against that target's OWN ceiling" -- needs them per target, which made a full re-run
of 85 LP solves the only way to get back something already calculated once.

WHAT THE NUMBER IS. With oxygen closed and biomass pinned at `floor * wild-type growth`, the
maximum exchange flux the UNMODIFIED strain can carry for that target. It is the denominator a
design's guaranteed minimum is read against: 15.6 of a 20.0 ceiling is a strong design, while
8e-5 of a 1.05e-4 ceiling is arithmetically fine and practically meaningless.

IT IS A WILD-TYPE NUMBER, NOT A DESIGN NUMBER. It bounds what the unmodified strain can be
PUSHED to at that growth floor; it does not bound what a knockout strain can GUARANTEE, which is
a different quantity and can sit anywhere below it. Do not read a design at 78% of this as "78%
of what is achievable".

THE FLOOR IS PART OF THE NUMBER. Coupling is floor-dependent, so a ceiling computed at one floor
does not describe a census run at another. The floor is written into the output and the
aggregator should be handed a file whose floor matches the run's.
"""
import argparse, importlib.util, json, os, sys


def ceilings(model_path, census_path, targets_path, floor):
    import cobra
    sp = importlib.util.spec_from_file_location("c2", census_path)
    mod = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(mod)
    m = cobra.io.read_sbml_model(model_path)
    m.reactions.get_by_id("EX_o2_e").lower_bound = 0.0
    bio = m.reactions.get_by_id(mod.BIOMASS)
    wt = m.slim_optimize()
    out, detail = {}, []
    for ex in [l.strip() for l in open(targets_path) if l.strip()]:
        r = m.reactions.get_by_id(ex)
        with m:
            bio.lower_bound = floor * wt
            m.objective = r
            m.objective_direction = "max"
            hi = m.slim_optimize()
        hi = 0.0 if hi != hi else hi          # NaN -> 0; an infeasible push is not a ceiling
        out[ex] = round(hi, 6)
        detail.append({"target": ex, "wt_max_at_floor": round(hi, 6)})
    return wt, out, detail


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="D:/fba_census/iML1515.xml.gz")
    ap.add_argument("--census", default="D:/fba_census/census2.py")
    ap.add_argument("--targets-file", default="D:/fba_census/targets85.txt")
    ap.add_argument("--floor", type=float, default=0.90)
    ap.add_argument("--out", required=True, help="flat {target: ceiling} for --ceilings")
    ap.add_argument("--provenance", default="", help="optional sidecar with the floor + wt growth")
    a = ap.parse_args(argv)
    wt, flat, detail = ceilings(a.model, a.census, a.targets_file, a.floor)
    with open(a.out, "w") as f:
        json.dump(flat, f, indent=1, sort_keys=True)
    if a.provenance:
        with open(a.provenance, "w") as f:
            json.dump({"schema": "fba-census-ceilings-v1", "floor": a.floor,
                       "wt_growth": round(wt, 6), "abs_biomass_floor": round(a.floor * wt, 6),
                       "n_targets": len(flat), "model": a.model,
                       "NOT_A_DESIGN_BOUND": "wild-type push ceiling, not what a knockout can guarantee",
                       "targets": detail}, f, indent=1)
    nz = [v for v in flat.values() if v > 1e-9]
    print(json.dumps({"n": len(flat), "n_zero": len(flat) - len(nz),
                      "min_nonzero": min(nz) if nz else None, "max": max(flat.values()),
                      "floor": a.floor, "out": a.out}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
