"""Does a coupled design exist in a condition where the construction blockers are DELETABLE?

Row 796 blocked all three shipped designs on pflA/pflB/adhE, which are experimentally essential on
glucose ANAEROBICALLY and dispensable in all three of Orth's aerobic media. So the regime axis is the
one lever that could make a design both coupled AND constructible.

Drives the OWNER's condition-setter (conditional_essentiality.apply_condition) rather than set_anaerobic,
and gates on reproducing the committed anaerobic headline THROUGH that setter.
"""
import itertools, json, pathlib, sys, time
import cobra
from dna_decode.fba.design import product_range_at_growth
from dna_decode.fba.conditional_essentiality import apply_condition, CONDITIONS, load_labels

POOLS = {"EX_lac__D_e": ["PFL","ALCD2x","ACALD","FRD2","FRD3","ACKr","PTAr","PTA2","POX","MGSA","LDH_D2","L_LACD2","L_LACD3"],
         "EX_hxa_e":    ["PFL","ALCD2x","ACALD","FRD2","FRD3","ACKr","PTAr","PTA2","POX","MGSA","LDH_D2","L_LACD2","L_LACD3","LDH_D"]}
FLOOR, COMMITTED_BEST, COMMITTED_N = 0.90, 13.42495, 63

def search(m, exchange, pool, wt, label):
    t0=time.time(); coupled=[]
    subs=[c for k in (1,2,3) for c in itertools.combinations(pool,k)]
    for i,sub in enumerate(subs,1):
        with m:
            for rid in sub:
                r=m.reactions.get_by_id(rid); r.lower_bound=r.upper_bound=0.0
            sol=m.optimize()
            if sol.status!="optimal" or sol.objective_value is None: continue
            g=sol.objective_value
            if g < 0.05*wt: continue
            lo,hi,gr = product_range_at_growth(m, exchange, growth_frac=FLOOR, wt_growth=g)
            if lo is not None and lo > 1e-6:
                coupled.append({"knockouts":list(sub),"guaranteed":round(lo,6),
                                "max":round(hi,6) if hi is not None else None,
                                "growth":round(gr,6) if gr is not None else None})
        if i%800==0: print(f"    [{label}] {i}/{len(subs)} {time.time()-t0:.0f}s", flush=True)
    print(f"    [{label}] {len(subs)} subsets in {time.time()-t0:.0f}s -> {len(coupled)} coupled", flush=True)
    return coupled, len(subs)

base = cobra.io.read_sbml_model(str(pathlib.Path.home()/".cache/dna_decode/fba/iML1515.xml.gz"))
recs = load_labels()
ESS = {c: {r.gene_id for r in recs if r.experimental.get(c)} for c in CONDITIONS}
out = {"schema":"fba-regime-sweep-v1","date":"2026-12-29","model":"iML1515","growth_floor":FLOOR,
 "question":"does a coupled design exist in a condition where row 796's construction blockers are experimentally DELETABLE?",
 "condition_setter":"dna_decode/fba/conditional_essentiality.py::apply_condition (OWNER)",
 "pool":"the recorded 13-reaction mixed-acid pool (+LDH_D for hexanoate) -- deliberately the SAME pool as the anaerobic run so the comparison is like-for-like",
 "n_essential_by_condition":{c:len(s) for c,s in ESS.items()},
 "blockers_from_row_796":{"b0902":"pflA","b0903":"pflB","b1241":"adhE"},
 "conditions":{}}
for cond in CONDITIONS:
    m = base.copy(); apply_condition(m, cond)
    sol = m.optimize(); wt = sol.objective_value if sol.status=="optimal" else None
    print(f"\n{cond}: wild-type growth {wt}", flush=True)
    if wt is None or wt <= 1e-9:
        out["conditions"][cond]={"wildtype_growth":wt,"verdict":"NO_GROWTH_IN_THIS_CONDITION"}; continue
    entry={"wildtype_growth":round(wt,6),"n_essential_genes":len(ESS[cond]),
           "blockers_essential_here":sorted({"b0902","b0903","b1241"} & ESS[cond]),"targets":{}}
    for ex,pool in POOLS.items():
        coupled,n = search(m, ex, pool, wt, f"{cond}:{ex}")
        best = max((c["guaranteed"] for c in coupled), default=None)
        entry["targets"][ex]={"n_subsets":n,"n_coupled":len(coupled),"best_guaranteed":best,
                              "designs":sorted(coupled,key=lambda c:-c["guaranteed"])[:10]}
        if coupled:
            top = max(coupled, key=lambda c: c["guaranteed"])     # NOT coupled[0] -- insertion order != best
            n_tied = sum(1 for c in coupled if abs(c["guaranteed"]-best) < 1e-9)
            print(f"      best: {'+'.join(top['knockouts'])} guaranteed {best}  ({n_tied} design(s) TIED at this flux)")
    out["conditions"][cond]=entry

ctrl = out["conditions"].get("glucose_anaerobic",{}).get("targets",{}).get("EX_lac__D_e",{})
ok = ctrl.get("n_coupled")==COMMITTED_N and ctrl.get("best_guaranteed") is not None and abs(ctrl["best_guaranteed"]-COMMITTED_BEST)<1e-4
out["control"]={"n_coupled":ctrl.get("n_coupled"),"best":ctrl.get("best_guaranteed"),
                "committed_n":COMMITTED_N,"committed_best":COMMITTED_BEST,"reconciles":ok,
                "why":"confirms apply_condition(glucose_anaerobic) is equivalent to the set_anaerobic path the committed result used -- so any AEROBIC number from the same setter is trustworthy."}
print(f"\nCONTROL via apply_condition: n {ctrl.get('n_coupled')} vs {COMMITTED_N}, best {ctrl.get('best_guaranteed')} vs {COMMITTED_BEST} -> {'MATCH' if ok else 'DIVERGENT'}")
json.dump(out, open("wiki/fba_regime_sweep_2026-12-29.json","w"), indent=2)
print("wrote wiki/fba_regime_sweep_2026-12-29.json")
if not ok: print("WARNING: control did not reconcile -- aerobic numbers must NOT be published from this run.")
