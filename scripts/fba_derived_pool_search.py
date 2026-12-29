"""Search ANY target over a model-derived pool, gated on the D-lactate control.

Generalises the single-target acald harness (scripts/fba_acald_derived_pool.py, which OWNS that
artifact) so the producer-count rule can be tested out-of-sample. Reads no artifact; takes targets
on the CLI. Pool = reactions touching the target's cytosolic form UNION the 14 mixed-acid routes.
Producers of the target are NOT hand-excluded -- the >1e-6 guaranteed-flux floor filters them.
"""
import argparse, itertools, json, pathlib, sys, time
import cobra
from dna_decode.fba.design import set_anaerobic, product_range_at_growth

ROUTES = ["PFL","ALCD2x","ACALD","FRD2","FRD3","ACKr","PTAr","PTA2","POX","MGSA","LDH_D2","L_LACD2","L_LACD3","LDH_D"]
FLOOR, COMMITTED_BEST = 0.90, 13.42495

def search(m, exchange, pool, wt, label):
    t0 = time.time(); coupled = []
    subs = [c for k in (1,2,3) for c in itertools.combinations(pool, k)]
    for i, sub in enumerate(subs, 1):
        with m:
            for rid in sub:
                r = m.reactions.get_by_id(rid); r.lower_bound = r.upper_bound = 0.0
            sol = m.optimize()
            if sol.status != "optimal" or sol.objective_value is None: continue
            g = sol.objective_value
            if g < 0.05 * wt: continue
            lo, hi, gr = product_range_at_growth(m, exchange, growth_frac=FLOOR, wt_growth=g)
            if lo is not None and lo > 1e-6:
                coupled.append({"knockouts": list(sub), "guaranteed": round(lo,6),
                                "max": round(hi,6) if hi is not None else None,
                                "growth": round(gr,6) if gr is not None else None})
        if i % 500 == 0: print(f"  [{label}] {i}/{len(subs)} {time.time()-t0:.0f}s", flush=True)
    print(f"  [{label}] {len(subs)} subsets in {time.time()-t0:.0f}s -> {len(coupled)} coupled", flush=True)
    return {"exchange": exchange, "pool_size": len(pool), "pool": pool,
            "n_subsets_evaluated": len(subs), "exhaustive_over_the_pool": True,
            "n_coupled": len(coupled),
            "designs": sorted(coupled, key=lambda c: -c["guaranteed"])[:20]}

ap = argparse.ArgumentParser()
ap.add_argument("--targets", required=True, help="comma-separated metabolite BASE ids, e.g. lac__L,12ppd__R")
ap.add_argument("--out", required=True)
a = ap.parse_args()

m = cobra.io.read_sbml_model(str(pathlib.Path.home()/".cache/dna_decode/fba/iML1515.xml.gz"))
set_anaerobic(m)
wt = m.optimize().objective_value
print(f"anaerobic wild-type growth {wt:.6f}", flush=True)

print("CONTROL: D-lactate over the recorded 13-reaction pool", flush=True)
ctrl = search(m, "EX_lac__D_e", [r for r in ROUTES if r != "LDH_D"], wt, "control")
best = max((d["guaranteed"] for d in ctrl["designs"]), default=None)
ok = best is not None and abs(best - COMMITTED_BEST) < 1e-4
print(f"RECONCILE: best {best} vs committed {COMMITTED_BEST} -> {'MATCH' if ok else 'DIVERGENT'}")
if not ok:
    print("REFUSING to report any target from an unvalidated harness."); sys.exit(3)

ids = {x.id for x in m.metabolites}
out = {"schema":"fba-derived-pool-search-v1","date":"2026-12-29","model":"iML1515","regime":"anaerobic",
       "growth_floor":FLOOR,"wildtype_growth":round(wt,6),
       "control":{"best_guaranteed":best,"committed":COMMITTED_BEST,"reconciles":ok,"n_coupled":ctrl["n_coupled"]},
       "targets":{}}
for base in [t for t in a.targets.split(",") if t]:
    cyt = m.metabolites.get_by_id(base + "_c")
    pool = sorted(set(ROUTES) | {r.id for r in cyt.reactions if not r.id.startswith("EX_")})
    print(f"\n{base}: derived pool {len(pool)} reactions ({len(set(pool)-set(ROUTES))} novel)", flush=True)
    res = search(m, f"EX_{base}_e", pool, wt, base)
    res["novel_vs_routes"] = sorted(set(pool) - set(ROUTES))
    out["targets"][base] = res
    print(f"  VERDICT {base}: {'DESIGNS EXIST' if res['n_coupled'] else 'ZERO'}")
    for d in res["designs"][:4]:
        print(f"    {'+'.join(d['knockouts']):28s} guaranteed {d['guaranteed']} growth {d['growth']}")

json.dump(out, open(a.out, "w"), indent=2)
print(f"\nwrote {a.out}")
