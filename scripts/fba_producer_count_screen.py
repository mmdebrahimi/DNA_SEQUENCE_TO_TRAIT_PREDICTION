"""Screen EVERY secretable product in iML1515 by producer count -- the out-of-sample test of the rule.

Row 793 found that targets couplable by <=3 knockouts have FEW producers of their cytosolic metabolite
(hxa 2 -> 4 designs, lac__D 5 -> 63; acald 10 -> 0, pyr 62 -> 0). That rule was fit on 4 points and
confirmed on ONE prediction. This screens all exchanges by producer count ALONE -- no search, seconds --
so a target with 2-5 producers that has NEVER been searched becomes a genuine out-of-sample test.

Candidate = producers in [2,5] AND currently UNCOUPLED (wild-type guaranteed min ~0) AND real headroom
(wild-type max above a floor). Those three conditions are what made lac__D and hxa searchable at all.
"""
import json, pathlib
import cobra
from dna_decode.fba.design import set_anaerobic, product_range_at_growth

FLOOR, ALREADY = 0.90, {"lac__D","hxa","acald","pyr","etoh","succ"}
m = cobra.io.read_sbml_model(str(pathlib.Path.home()/".cache/dna_decode/fba/iML1515.xml.gz"))
set_anaerobic(m)
wt = m.optimize().objective_value
print(f"anaerobic wild-type growth {wt:.6f}", flush=True)
ids = {x.id for x in m.metabolites}

def producers(base):
    cyt = m.metabolites.get_by_id(base + "_c"); dr = pr = 0
    for r in cyt.reactions:
        if r.id.startswith("EX_"): continue
        c = r.metabolites[cyt]
        if (c < 0 and r.upper_bound > 0) or (c > 0 and r.lower_bound < 0): dr += 1
        if (c > 0 and r.upper_bound > 0) or (c < 0 and r.lower_bound < 0): pr += 1
    return dr, pr

rows, skipped = [], 0
exchanges = [r for r in m.reactions if r.id.startswith("EX_")]
print(f"screening {len(exchanges)} exchanges...", flush=True)
for ex in exchanges:
    mets = list(ex.metabolites)
    if len(mets) != 1: continue
    base = mets[0].id.rsplit("_", 1)[0]
    if base + "_c" not in ids: skipped += 1; continue
    dr, pr = producers(base)
    if not (2 <= pr <= 5): continue
    lo, hi, _ = product_range_at_growth(m, ex.id, growth_frac=FLOOR, wt_growth=wt)
    if lo is None or hi is None: continue
    rows.append({"target": base, "exchange": ex.id, "producers": pr, "drains": dr,
                 "wt_min": round(lo, 6), "wt_max": round(hi, 6),
                 "already_searched": base in ALREADY})
print(f"skipped (no cytosolic form): {skipped}")

cand = [r for r in rows if r["wt_min"] < 1e-6 and r["wt_max"] > 0.5 and not r["already_searched"]]
cand.sort(key=lambda r: (-r["wt_max"], r["producers"]))
print(f"\n{len(rows)} exchanges have 2-5 producers; {len(cand)} are UNCOUPLED with headroom >0.5 and UNSEARCHED")
print(f"\n{'target':14s} {'exch':18s} {'prod':>4} {'drains':>6} {'wt_min':>8} {'wt_max':>10}")
for r in cand[:15]:
    print(f"{r['target']:14s} {r['exchange']:18s} {r['producers']:>4} {r['drains']:>6} {r['wt_min']:>8} {r['wt_max']:>10}")

json.dump({"schema":"fba-producer-count-screen-v1","date":"2026-12-29","model":"iML1515",
 "regime":"anaerobic","growth_floor":FLOOR,"wildtype_growth":round(wt,6),
 "why":"out-of-sample test of row 793's producer-count rule: screen by count ALONE, then search an unsearched 2-5 target.",
 "n_exchanges_screened":len(exchanges),"n_with_2to5_producers":len(rows),
 "candidate_filter":"producers in [2,5] AND wt_min < 1e-6 (currently uncoupled) AND wt_max > 0.5 (real headroom) AND not already searched",
 "n_candidates":len(cand),"candidates":cand,"all_2to5_rows":rows,
 "honest_limits":[
  "A producer count is a STATIC graph property at wild-type bounds, not a flux-carrying count.",
  "Headroom (wt_max) says the product is REACHABLE; row 793 measured that reachable is NOT couplable.",
  "Exchanges whose metabolite has no cytosolic form are skipped, so periplasm-only products are out of scope.",
  "The 2-5 band is read off 4 points. It is the rule under test, not an established threshold.",
 ]}, open("wiki/fba_producer_count_screen_2026-12-29.json","w"), indent=2)
print("\nwrote wiki/fba_producer_count_screen_2026-12-29.json")
