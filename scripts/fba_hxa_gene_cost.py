"""Genome edits for the project's SECOND trait: gene cost of the 4 coupled hexanoate designs.

`wiki/fba_design_second_target_2026-12-29.json` is the project's second step-2 result -- name a trait,
get the genome edits -- but it stops at REACTION knockouts. The deliverable is GENES. This measures the
minimal gene closure for each, reusing the owner module's measured `minimal_closers`.
"""
import json, pathlib, sys
sys.path.insert(0, "scripts")
from fba_gene_level_realisation import minimal_closers, MAX_CLOSER
from dna_decode.fba.design import set_anaerobic
import cobra

d = json.load(open("wiki/fba_design_second_target_2026-12-29.json"))
hxa = [t for t in d["new_targets"] if t["target"] == "hxa"][0]
designs = hxa["top_designs"]
print(f"hexanoate: {hxa['n_coupled_designs_beating_baseline']} coupled, {len(designs)} stored")
print(f"baseline min/max flux {hxa['baseline_min_flux']}/{hxa['baseline_max_flux']}\n")

m = cobra.io.read_sbml_model(str(pathlib.Path.home()/".cache/dna_decode/fba/iML1515.xml.gz"))
set_anaerobic(m)

out = []
for g in designs:
    closers, alts = minimal_closers(m, g["knockouts"])
    bad = [k for k, v in closers.items() if v is None]
    rec = dict(g)
    if bad:
        rec["gene_cost"] = None; rec["unclosable"] = bad
    else:
        genes = sorted({x for v in closers.values() for x in v})
        rec["genes"] = genes; rec["gene_cost"] = len(genes)
        rec["per_reaction_closers"] = closers; rec["n_equivalent_choices"] = alts
    out.append(rec)
    ko = "+".join(g["knockouts"])
    print(f"{ko:24s} minflux {g['min_product_flux']:>9} growth {g['growth_per_h']}  "
          f"gene_cost {rec['gene_cost']}  genes {rec.get('genes')}")

closable = [r for r in out if r["gene_cost"] is not None]
print(f"\nclosable {len(closable)}/{len(out)} (MAX_CLOSER={MAX_CLOSER})")
if closable:
    mn = min(r["gene_cost"] for r in closable)
    best = max(closable, key=lambda r: (r["min_product_flux"], -r["gene_cost"]))
    cheap = sorted([r for r in closable if r["gene_cost"] == mn], key=lambda r: -r["min_product_flux"])
    print(f"MINIMUM gene cost: {mn}")
    print(f"flux-best  : {'+'.join(best['knockouts'])} minflux {best['min_product_flux']} gene_cost {best['gene_cost']}")
    print(f"cheapest   : {'+'.join(cheap[0]['knockouts'])} minflux {cheap[0]['min_product_flux']} gene_cost {cheap[0]['gene_cost']}")
    print(f"SAME DESIGN? {best['knockouts']==cheap[0]['knockouts']}")
    # Pareto frontier over (gene_cost, min_product_flux)
    front=[]
    for r in sorted(closable, key=lambda r:(r["gene_cost"], -r["min_product_flux"])):
        if not front or r["min_product_flux"] > front[-1]["min_product_flux"]: front.append(r)
    print("\nPARETO FRONTIER (genes vs guaranteed flux):")
    for r in front: print(f"  {r['gene_cost']} genes -> {r['min_product_flux']}   {'+'.join(r['knockouts'])}")
    # subset domination
    dom=[(a,b) for a in closable for b in closable
         if set(b['knockouts'])<set(a['knockouts']) and a['min_product_flux']<=b['min_product_flux']
         and a['growth_per_h']<=b['growth_per_h']]
    print(f"\nsubset-dominated designs among the 4 stored: {len(dom)}")

json.dump({"schema":"fba-hxa-gene-cost-v1","date":"2026-12-29","target":"hxa (EX_hxa_e)",
 "source_artifact":"wiki/fba_design_second_target_2026-12-29.json",
 "why":"The second-trait artifact stops at REACTION knockouts; the north-star deliverable is GENES.",
 "n_stored_designs":len(out),"n_coupled_reported":hxa["n_coupled_designs_beating_baseline"],
 "designs":out,
 "honest_limits":[
  "Only the 4 STORED designs are measured. The artifact reports %s coupled designs beating baseline, so designs beyond the stored list are NOT covered here." % hxa["n_coupled_designs_beating_baseline"],
  "Gene costs are a UNION of per-reaction minimal closers: additive only where closers are DISJOINT.",
  "A minimal closer is NOT unique; n_equivalent_choices ships per reaction so a bench user can pick the easiest gene.",
  "MAX_CLOSER=3 bounds the closure search to <=3 of a reaction's own genes; a reaction needing 4+ reports NOT closable.",
  "STOICHIOMETRIC, one model / one target / one anaerobic condition / one 0.90 floor. A hypothesis for the bench, never a validated strain.",
 ]}, open("wiki/fba_hxa_gene_cost_2026-12-29.json","w"), indent=2)
print("\nwrote wiki/fba_hxa_gene_cost_2026-12-29.json")
