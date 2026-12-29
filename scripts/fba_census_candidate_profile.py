"""Per-target CANDIDATE counts for all 85 census targets -- persisted, not aggregated away.

Third time in this session a probe computed a per-target quantity and printed only the summary.
This one writes every row. No LP solving: the candidate walk is pure reaction-graph work, so it
runs in seconds and does NOT need the saturated census host.

A candidate count is NOT a pool size -- pool = the capacity-ranked top-cap of the SCORABLE
candidates, and scorability needs one LP per candidate. So this bounds the cost DISTRIBUTION,
it does not predict any single target's runtime.
"""
import importlib.util, json, cobra, sys
sp = importlib.util.spec_from_file_location("c2", r"scripts/fba_designability_census.py")
mod = importlib.util.module_from_spec(sp); sp.loader.exec_module(mod)
m = cobra.io.read_sbml_model(r"C:/Users/Laptop Portable/.cache/dna_decode/fba/iML1515.xml.gz")
m.reactions.get_by_id("EX_o2_e").lower_bound = 0.0
targets = [l.strip() for l in open(".s2probe/targets85.txt") if l.strip()]
rows = []
for ex in targets:
    # derive the metabolite id EXACTLY as the census does (lines 209-211), so the counts
    # describe the same walk the running sweep is doing, not a look-alike of it.
    met_id = ex[3:-2] + "_c" if ex.startswith("EX_") else ex
    if met_id not in [x.id for x in m.metabolites]:
        met_id = ex[3:]
    tgt = m.metabolites.get_by_id(met_id)
    prod = [x for x in tgt.reactions
            if not x.id.startswith("EX_") and mod._can_produce(x, tgt)]
    cand = mod.neighbourhood(m, met_id)
    rows.append({"target": ex, "met_id": met_id,
                 "n_producers": len(prod), "n_candidates": len(cand)})
json.dump({"schema": "fba-census-candidate-profile-v1", "n_targets": len(rows),
           "NOT_A_POOL_SIZE": "pool = capacity-ranked top-cap of the SCORABLE subset; needs one LP per candidate",
           "rows": rows}, open(".s2probe/candprofile.json", "w"), indent=1)
c = sorted(r["n_candidates"] for r in rows)
print(json.dumps({"n": len(c), "min": c[0], "p25": c[len(c)//4], "median": c[len(c)//2],
                  "p75": c[3*len(c)//4], "max": c[-1]}))
