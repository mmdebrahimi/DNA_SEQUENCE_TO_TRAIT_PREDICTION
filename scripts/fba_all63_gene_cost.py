"""The 55 hidden designs: what does each of the 63 coupled D-lactate designs COST IN GENES?

`dna_decode.fba.design.find_coupled_designs` reports n_coupled_designs=63 and then returns
`coupled[:20]`; the committed 2026-11-19 artifact stored 8. So 55 designs have never been seen and
NO gene-level cost has ever been measured across the full set -- while the project's north star is
GENOME EDITS, not reaction knockouts.

This re-enumerates the SAME exhaustive 13-reaction pool using the library's OWN scoring primitives
and keeps all 63. It is GATED on reproducing the committed artifact's headline: if the count or the
best guaranteed flux disagree, it REFUSES rather than publishing a divergent search.

Gene closure is NOT reimplemented -- it imports `minimal_closers` from the module that owns the
design record (scripts/fba_gene_level_realisation.py), per the resource-ownership rule.
"""
import itertools, json, sys, time, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from fba_gene_level_realisation import minimal_closers, MAX_CLOSER     # OWNER's measured closure
from dna_decode.fba.design import classify_coupling, product_range_at_growth, set_anaerobic, resolve_target
import cobra

POOL = ["PFL","ALCD2x","ACALD","FRD2","FRD3","ACKr","PTAr","PTA2","POX","MGSA","LDH_D2","L_LACD2","L_LACD3"]
TARGET, FLOOR = "EX_lac__D_e", 0.90
COMMITTED_N, COMMITTED_BEST = 63, 13.42495

m = cobra.io.read_sbml_model(str(pathlib.Path.home()/".cache/dna_decode/fba/iML1515.xml.gz"))
set_anaerobic(m)
wt = m.optimize().objective_value
print(f"anaerobic wild-type growth {wt:.6f}", flush=True)

t0 = time.time(); coupled = []
subsets = [c for k in (1,2,3) for c in itertools.combinations(POOL, k)]
for i, sub in enumerate(subsets, 1):
    with m:
        for rid in sub:
            r = m.reactions.get_by_id(rid); r.lower_bound = r.upper_bound = 0.0
        sol = m.optimize()
        if sol.status != "optimal" or sol.objective_value is None: continue
        g = sol.objective_value
        if g < 0.05 * wt: continue
        lo, hi, gr = product_range_at_growth(m, TARGET, growth_frac=FLOOR, wt_growth=g)
        if lo is not None and lo > 1e-6:
            coupled.append({"knockouts": list(sub), "guaranteed": round(lo, 5),
                            "max": round(hi, 5) if hi is not None else None,
                            "growth": round(gr, 6) if gr is not None else None})
    if i % 100 == 0: print(f"  ...{i}/{len(subsets)} subsets, {time.time()-t0:.0f}s", flush=True)
print(f"enumerated {len(subsets)} subsets in {time.time()-t0:.0f}s -> {len(coupled)} coupled", flush=True)

best = max(c["guaranteed"] for c in coupled) if coupled else None
ok = (len(coupled) == COMMITTED_N) and (best is not None and abs(best - COMMITTED_BEST) < 1e-4)
print(f"RECONCILE vs committed artifact: n {len(coupled)} vs {COMMITTED_N}; best {best} vs {COMMITTED_BEST} -> {'MATCH' if ok else 'DIVERGENT'}")
if not ok:
    print("REFUSING to publish a divergent search. The committed artifact stands."); sys.exit(3)

print("\nmeasuring minimal gene closure for all", len(coupled), "designs...", flush=True)
t0 = time.time()
for c in coupled:
    closers, alts = minimal_closers(m, c["knockouts"])
    if any(v is None for v in closers.values()):
        c["gene_cost"] = None
        c["unclosable"] = [k for k,v in closers.items() if v is None]
    else:
        genes = sorted({g for v in closers.values() for g in v})
        c["genes"] = genes; c["gene_cost"] = len(genes)
        c["per_reaction_closers"] = closers
        c["n_equivalent_choices"] = alts
print(f"gene closure measured in {time.time()-t0:.0f}s")

closable = [c for c in coupled if c["gene_cost"] is not None]
print(f"\nclosable {len(closable)}/{len(coupled)}; unclosable {len(coupled)-len(closable)} (a reaction needing >{MAX_CLOSER} of its own genes)")
if closable:
    mn = min(c["gene_cost"] for c in closable)
    flux_best = max(closable, key=lambda c: c["guaranteed"])
    cheap = sorted([c for c in closable if c["gene_cost"] == mn], key=lambda c: -c["guaranteed"])
    print(f"MINIMUM gene cost over all {len(closable)} closable designs: {mn}")
    print(f"flux-best design : {'+'.join(flux_best['knockouts'])}  guaranteed {flux_best['guaranteed']}  gene_cost {flux_best['gene_cost']}")
    print(f"cheapest-to-build: {'+'.join(cheap[0]['knockouts'])}  guaranteed {cheap[0]['guaranteed']}  gene_cost {cheap[0]['gene_cost']}  ({len(cheap)} tie at this cost)")
    same = flux_best["knockouts"] == cheap[0]["knockouts"]
    print(f"IS THE FLUX-BEST ALSO THE CHEAPEST TO BUILD? {'YES' if same else 'NO'}")
    if not same:
        print(f"  giving up {flux_best['guaranteed']-cheap[0]['guaranteed']:.5f} mmol/gDW/h of guaranteed flux "
              f"saves {flux_best['gene_cost']-cheap[0]['gene_cost']} gene deletion(s)")

out = {"schema":"fba-all63-gene-cost-v1","date":"2026-12-29","target":TARGET,"growth_floor":FLOOR,
 "pool":POOL,"subsets_enumerated":len(subsets),"n_coupled":len(coupled),
 "reconcile":{"committed_n":COMMITTED_N,"committed_best":COMMITTED_BEST,"observed_n":len(coupled),"observed_best":best,"verdict":"MATCH"},
 "why_this_run_exists":"find_coupled_designs returns coupled[:20] while reporting 63, and the committed artifact stored 8 -- so 55 designs had never been seen and no gene cost had been measured across the full set.",
 "designs":sorted(coupled, key=lambda c:(c["gene_cost"] if c["gene_cost"] is not None else 99, -c["guaranteed"]))}
pathlib.Path("wiki/fba_all63_gene_cost_2026-12-29.json").write_text(json.dumps(out, indent=2))
print("\nwrote wiki/fba_all63_gene_cost_2026-12-29.json")
