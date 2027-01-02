"""Exhaust the constructible-only pools at EVERY depth, not just the three the library can reach.

Row 800 closed the constructible-design question at depth <= 3. That bound came from the
LIBRARY, not from the biology: `find_coupled_designs` has exactly three enumeration tiers
(singles, pairs, triples) and no fourth, so depth 4+ was never searched rather than judged
irrelevant. The pools here are small enough to enumerate COMPLETELY -- 2^n - 1 subsets -- so
the bounded negative can be made a complete one.

Gated on the same D-lactate control as row 800: if the full-pool depth<=3 search no longer
reproduces 63 designs at 13.42495, the instrument has drifted and no verdict is emitted.
"""
from __future__ import annotations
import argparse, itertools, json, pathlib, sys, time
import cobra
from dna_decode.fba.design import evaluate_knockouts, set_anaerobic, resolve_target

MODEL = pathlib.Path.home() / ".cache/dna_decode/fba/iML1515.xml.gz"
TARGET = "EX_lac__D_e"
FLOOR = 0.90          # default; --floor overrides the SEARCH floor, never the control
# Classification measured in row 800 against the Orth 2011 glucose_anaerobic screen.
DELETABLE   = ["FRD2", "FRD3", "POX", "MGSA", "LDH_D2"]          # every closing gene dispensable
UNSCREENED  = ["PTAr", "PTA2", "L_LACD2", "L_LACD3"]             # gene not covered by the screen
BLOCKED     = ["PFL", "ALCD2x", "ACALD", "ACKr"]                 # a closing gene is essential
CONTROL_N, CONTROL_BEST = 63, 13.42495


def search_all_depths(model, target_rxn, pool, wt, floor=FLOOR, baseline=0.0):
    """Every non-empty subset, to the pool's full size."""
    best, n_coupled, n_tested = 0.0, 0, 0
    best_set = None
    for k in range(1, len(pool) + 1):
        for combo in itertools.combinations(pool, k):
            n_tested += 1
            d = evaluate_knockouts(model, target_rxn, list(combo), floor, wt, "reaction")
            # must BEAT the wild-type guarantee at this floor, not merely inherit it
            if d.min_product > baseline + 1e-9 and d.growth > 1e-9:
                n_coupled += 1
                if d.min_product > best:
                    best, best_set = d.min_product, list(combo)
    return {"pool": pool, "pool_size": len(pool), "max_depth": len(pool),
            "floor": floor, "wild_type_baseline_at_floor": baseline,
            "n_subsets_tested": n_tested, "n_coupled": n_coupled,
            "best_min_product": best, "best_knockouts": best_set}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="wiki/fba_depth_complete_2026-12-29.json")
    ap.add_argument("--floor", type=float, default=FLOOR,
                    help="growth floor for the SEARCH. The control stays pinned at 0.90 so the "
                         "instrument check against row 800 survives any floor choice. Because "
                         "guaranteed product is monotonic non-decreasing in the floor, a zero at "
                         "a high floor implies a zero at every lower one.")
    a = ap.parse_args()
    t0 = time.time()
    model = cobra.io.read_sbml_model(str(MODEL))
    with model:
        set_anaerobic(model)
        target_rxn = resolve_target(model, TARGET)
        wt = model.slim_optimize()
        # CONTROL: the full pool at depth <= 3 must still reproduce row 800's instrument.
        full = DELETABLE + UNSCREENED + BLOCKED
        cbest, cn = 0.0, 0
        for k in (1, 2, 3):
            for combo in itertools.combinations(full, k):
                d = evaluate_knockouts(model, target_rxn, list(combo), FLOOR, wt, "reaction")
                if d.min_product > 1e-9 and d.growth > 1e-9:
                    cn += 1
                    cbest = max(cbest, d.min_product)
        ok = (cn == CONTROL_N and abs(cbest - CONTROL_BEST) < 1e-4)
        print(f"CONTROL depth<=3 full pool: n={cn} best={cbest:.5f} "
              f"(expect {CONTROL_N} / {CONTROL_BEST}) -> {'MATCH' if ok else 'DIVERGED'}")
        if not ok:
            print("REFUSING a verdict: the instrument drifted.")
            return 3
        # The wild type may itself guarantee product at a high floor; a design must BEAT it.
        base = evaluate_knockouts(model, target_rxn, [], a.floor, wt, "reaction").min_product
        print(f"WILD-TYPE guarantee at floor {a.floor}: {base:.5f} "
              f"(a design must EXCEED this, not inherit it)")
        strict = search_all_depths(model, target_rxn, DELETABLE, wt, a.floor, base)
        perm   = search_all_depths(model, target_rxn, DELETABLE + UNSCREENED, wt, a.floor, base)
    for nm, r in (("STRICT", strict), ("PERMISSIVE", perm)):
        print(f"{nm:11s} pool={r['pool_size']} ALL depths 1..{r['max_depth']} "
              f"({r['n_subsets_tested']} subsets): n_coupled={r['n_coupled']} "
              f"best={r['best_min_product']:.5f}")
    if strict["n_coupled"] == 0 and perm["n_coupled"] == 0:
        verdict = "NO_CONSTRUCTIBLE_DESIGN_AT_ANY_DEPTH_IN_THIS_POOL"
    else:
        verdict = "A_DEEPER_CONSTRUCTIBLE_DESIGN_EXISTS"
    print(f"VERDICT: {verdict}")
    rec = {"schema": "fba-depth-complete-v1", "date": "2026-12-29", "target": TARGET,
           "condition": "glucose_anaerobic", "growth_frac": a.floor,
           "wild_type_guarantee_at_floor": base,
           "wild_type_growth": wt, "verdict": verdict,
           "control": {"n": cn, "best": cbest, "matches_row_800": ok},
           "strict": strict, "permissive": perm,
           "blocked_excluded": BLOCKED, "unscreened_included_in_permissive": UNSCREENED,
           "elapsed_s": round(time.time() - t0, 1),
           "supersedes_limit": ("row 800 bounded its negative at depth<=3 because "
                                "find_coupled_designs has only three enumeration tiers; this "
                                "enumerates every subset to the full pool size."),
           "limits": ["Still ONE target, ONE model, ONE condition, ONE growth floor.",
                      "Still bounded by the 13-reaction POOL -- a pool is a hypothesis too.",
                      "Orth covers 70.9% of model genes; pta (b2297) and lldPRD are UNKNOWN, "
                      "never 'deletable', which is why they sit only in the permissive arm.",
                      "Single-gene essentiality: synthetic lethality across 4-9 simultaneous "
                      "deletions is UNTESTED and FBA cannot test it."]}
    pathlib.Path(a.out).write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
