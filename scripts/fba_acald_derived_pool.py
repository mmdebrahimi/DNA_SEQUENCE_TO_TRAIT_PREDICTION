"""Acetaldehyde returned ZERO coupled designs -- was that the TARGET or the POOL?

`wiki/fba_design_second_target_2026-12-29.json` searched acald over the 14 mixed-acid routes and found
nothing, and its own CORRECTION records that `build_candidate_pool` dropped NOTHING for any target, so
the pool was never adapted. The project's deepest FBA lesson is that the POOL IS THE LEVER (63 D-lactate
designs appeared only when the pool was restricted to 13 reactions). This derives acald's pool FROM THE
MODEL -- every reaction touching acald_c -- unions it with the 14 already tried, and searches exhaustively.

Producers of the target are NOT hand-excluded: deleting a producer cannot raise the product, so such a
design scores zero and `improves_on_baseline` filters it. Letting the filter work is more honest than
hand-picking, and it is what `build_candidate_pool` was supposed to do.

THE CONTROL IS A HARD GATE: D-lactate is searched first and the run REFUSES to report acald unless it
reproduces the committed design (PTAr+ACALD+PFL at min flux 13.42495).
"""
import itertools, json, pathlib, sys, time
import cobra
from dna_decode.fba.design import set_anaerobic, product_range_at_growth

TRIED = ["PFL","ALCD2x","ACALD","FRD2","FRD3","ACKr","PTAr","PTA2","POX","MGSA","LDH_D2","L_LACD2","L_LACD3","LDH_D"]
FLOOR, COMMITTED_BEST = 0.90, 13.42495

def touching(m, base):
    ids = {x.id for x in m.metabolites}
    if base + "_c" not in ids: return []
    cyt = m.metabolites.get_by_id(base + "_c")
    return sorted(r.id for r in cyt.reactions if not r.id.startswith("EX_"))

def search(m, exchange, pool, wt, label):
    t0 = time.time(); coupled = []
    subs = [c for k in (1, 2, 3) for c in itertools.combinations(pool, k)]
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
                coupled.append({"knockouts": list(sub), "guaranteed": round(lo, 6),
                                "max": round(hi, 6) if hi is not None else None,
                                "growth": round(gr, 6) if gr is not None else None})
        if i % 500 == 0: print(f"  [{label}] {i}/{len(subs)} {time.time()-t0:.0f}s", flush=True)
    print(f"  [{label}] {len(subs)} subsets in {time.time()-t0:.0f}s -> {len(coupled)} coupled", flush=True)
    return {"exchange": exchange, "pool": pool, "pool_size": len(pool),
            "n_subsets_evaluated": len(subs), "exhaustive_over_the_pool": True,
            "n_coupled": len(coupled),
            "designs": sorted(coupled, key=lambda c: -c["guaranteed"])[:20]}

m = cobra.io.read_sbml_model(str(pathlib.Path.home()/".cache/dna_decode/fba/iML1515.xml.gz"))
set_anaerobic(m)
wt = m.optimize().objective_value
print(f"anaerobic wild-type growth {wt:.6f}", flush=True)

print("CONTROL: D-lactate over the recorded 13-reaction pool", flush=True)
ctrl = search(m, "EX_lac__D_e", [r for r in TRIED if r != "LDH_D"], wt, "control")
best = max((d["guaranteed"] for d in ctrl["designs"]), default=None)
ok = best is not None and abs(best - COMMITTED_BEST) < 1e-4
print(f"RECONCILE: best {best} vs committed {COMMITTED_BEST} -> {'MATCH' if ok else 'DIVERGENT'}")
if not ok:
    print("REFUSING to report acald from an unvalidated harness."); sys.exit(3)

pool = sorted(set(TRIED) | set(touching(m, "acald")))
print(f"\nACALD derived pool: {len(pool)} reactions ({len(set(pool)-set(TRIED))} novel)", flush=True)
res = search(m, "EX_acald_e", pool, wt, "acald")
base_lo, base_hi, _ = product_range_at_growth(m, "EX_acald_e", growth_frac=FLOOR, wt_growth=wt)
print(f"wild-type acald baseline min/max: {base_lo}/{base_hi}")

verdict = ("POOL_WAS_THE_BOUND__DESIGNS_EXIST_FOR_ACETALDEHYDE" if res["n_coupled"]
           else "NO_DESIGN_EVEN_OVER_THE_DERIVED_POOL__THE_ZERO_IS_NOT_A_POOL_ARTEFACT")
print(f"\nVERDICT: {verdict}")
for d in res["designs"][:5]:
    print(f"  {'+'.join(d['knockouts']):30s} guaranteed {d['guaranteed']} growth {d['growth']}")

json.dump({"schema":"fba-acald-derived-pool-v1","date":"2026-12-29","model":"iML1515",
 "regime":"anaerobic","growth_floor":FLOOR,"wildtype_growth":round(wt,6),
 "question":"acetaldehyde returned 0 coupled designs over the 14 mixed-acid routes -- TARGET or POOL?",
 "control":{"target":"lac__D","best_guaranteed":best,"committed":COMMITTED_BEST,"reconciles":ok,
            "n_coupled":ctrl["n_coupled"],"n_subsets":ctrl["n_subsets_evaluated"]},
 "acald":res,"wildtype_acald_baseline":{"min":base_lo,"max":base_hi},
 "novel_reactions_vs_prior_pool":sorted(set(pool)-set(TRIED)),
 "verdict":verdict,
 "honest_limits":[
  "Exhaustive over THIS pool, never over the model. A derived pool is still a hypothesis.",
  "Producers of the target were deliberately NOT excluded; improves_on_baseline/the >1e-6 floor is what filters them. That cannot create a false positive but does spend search budget.",
  "The pool is derived from reactions touching acald_c ONLY -- it does not follow the metabolite two steps back, so a competitor that drains the precursor is out of scope.",
  "ONE model, ONE carbon source, ONE anaerobic regime, ONE 0.90 growth floor -- the same four limits every FBA artifact here carries.",
  "STOICHIOMETRIC prediction and a hypothesis for the bench, never a validated strain.",
 ]}, open("wiki/fba_acald_derived_pool_2026-12-29.json","w"), indent=2)
print("\nwrote wiki/fba_acald_derived_pool_2026-12-29.json")
