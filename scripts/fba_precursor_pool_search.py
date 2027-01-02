"""One-hop PRECURSOR pool search (named to stay distinct from fba_upstream_pool_probe.py,
which asks a different question: whether an upstream repair makes LDH_D admissible) -- discharges the stated limit of ledger rows 793 and 794.

Every prior pool here followed the TARGET's own metabolite only, so each reported zero was explicitly
scoped to that pool rather than to the target. This adds the reactions touching the target's own
PRECURSORS (the non-cofactor substrates of its producing reactions) and re-searches exhaustively.
Gated on reproducing the committed D-lactate headline, same as its siblings.
"""
import itertools, json, pathlib, sys, time
import cobra
from dna_decode.fba.design import set_anaerobic, product_range_at_growth, COFACTORS

ROUTES = ["PFL","ALCD2x","ACALD","FRD2","FRD3","ACKr","PTAr","PTA2","POX","MGSA","LDH_D2","L_LACD2","L_LACD3","LDH_D"]
FLOOR, COMMITTED_BEST, COMMITTED_N = 0.90, 13.42495, 63

def touching(m, base):
    return {r.id for r in m.metabolites.get_by_id(base+"_c").reactions if not r.id.startswith("EX_")}

def producers_of(m, base):
    cyt = m.metabolites.get_by_id(base+"_c"); out = []
    for r in cyt.reactions:
        if r.id.startswith("EX_"): continue
        c = r.metabolites[cyt]
        if (c > 0 and r.upper_bound > 0) or (c < 0 and r.lower_bound < 0): out.append(r)
    return out

def precursors(m, base):
    prec = set()
    for r in producers_of(m, base):
        for met, coef in r.metabolites.items():
            if met.compartment != "c" or met.id == base+"_c" or coef >= 0: continue
            stem = met.id.rsplit("_", 1)[0]
            if stem not in COFACTORS: prec.add(stem)
    return sorted(prec)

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
        if i % 600 == 0: print(f"  [{label}] {i}/{len(subs)} {time.time()-t0:.0f}s", flush=True)
    print(f"  [{label}] {len(subs)} subsets in {time.time()-t0:.0f}s -> {len(coupled)} coupled", flush=True)
    return {"exchange": exchange, "pool_size": len(pool), "pool": pool, "n_subsets_evaluated": len(subs),
            "exhaustive_over_the_pool": True, "n_coupled": len(coupled),
            "designs": sorted(coupled, key=lambda c: -c["guaranteed"])[:20]}

m = cobra.io.read_sbml_model(str(pathlib.Path.home()/".cache/dna_decode/fba/iML1515.xml.gz"))
set_anaerobic(m); wt = m.optimize().objective_value
print(f"anaerobic wild-type growth {wt:.6f}", flush=True)
print("CONTROL: D-lactate over the recorded 13-reaction pool", flush=True)
ctrl = search(m, "EX_lac__D_e", [r for r in ROUTES if r != "LDH_D"], wt, "control")
best = max((d["guaranteed"] for d in ctrl["designs"]), default=None)
ok = (ctrl["n_coupled"] == COMMITTED_N) and best is not None and abs(best - COMMITTED_BEST) < 1e-4
print(f"RECONCILE: n {ctrl['n_coupled']} vs {COMMITTED_N}; best {best} vs {COMMITTED_BEST} -> {'MATCH' if ok else 'DIVERGENT'}")
if not ok:
    print("REFUSING to report an upstream verdict from an unvalidated harness."); sys.exit(3)

out = {"schema":"fba-upstream-pool-search-v1","date":"2026-12-29","model":"iML1515","regime":"anaerobic",
       "growth_floor":FLOOR,"wildtype_growth":round(wt,6),
       "what_this_closes":"the stated limit of ledger rows 793 and 794: every prior pool followed the target's OWN metabolite only, so each zero was scoped to that pool rather than to the target.",
       "upstream_rule":"pool = the 14 mixed-acid routes UNION reactions touching <target>_c UNION reactions touching every non-cofactor cytosolic SUBSTRATE of <target>'s producing reactions (one hop).",
       "cofactors_excluded": sorted(COFACTORS),
       "cofactor_provenance":"dna_decode/fba/design.py COFACTORS (75, canonical) -- imported, not re-declared",
       "control":{"n_coupled":ctrl["n_coupled"],"best_guaranteed":best,"committed":COMMITTED_BEST,"reconciles":ok},
       "targets":{}}
for base in ("lac__L","12ppd__R"):
    own, prec = touching(m, base), precursors(m, base)
    up = set();  [up.update(touching(m, p)) for p in prec]
    pool = sorted(set(ROUTES) | own | up)
    print(f"\n{base}: own {len(own)} + upstream {len(up)} via {prec} -> pool {len(pool)}", flush=True)
    res = search(m, f"EX_{base}_e", pool, wt, base)
    res.update({"precursors": prec, "n_own": len(own), "n_upstream_added": len(up),
                "novel_vs_routes": sorted(set(pool) - set(ROUTES))})
    out["targets"][base] = res
    print(f"  VERDICT {base}: {'DESIGNS EXIST -- ROWS 793/794 NEED RE-SCOPING' if res['n_coupled'] else 'STILL ZERO'}")
    for d in res["designs"][:4]:
        print(f"    {'+'.join(d['knockouts']):30s} guaranteed {d['guaranteed']} growth {d['growth']}")

json.dump(out, open("wiki/fba_upstream_pool_2026-12-29.json","w"), indent=2)
print("\nwrote wiki/fba_upstream_pool_2026-12-29.json")
