"""Are the shipped genome edits actually CONSTRUCTIBLE? -- the gap between a prediction and a bench hypothesis.

CLAUDE.md names constructibility as one of the things FBA does not model, and the project ships genome
edits for exactly two traits. This asks the question nothing has asked: is any gene a design requires
deleting EXPERIMENTALLY ESSENTIAL in the regime the design was computed in (glucose, anaerobic)?

Uses the two OWNERS rather than re-reading either resource:
  dna_decode/fba/conditional_essentiality.py  -> load_labels / CONDITIONS  (Orth 2011 Table S1)
  scripts/fba_gene_level_realisation.py       -> minimal_closers           (reaction -> minimal gene set)
"""
import json, pathlib, sys
import cobra
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from fba_gene_level_realisation import minimal_closers
from dna_decode.fba.conditional_essentiality import load_labels, CONDITIONS
from dna_decode.fba.design import set_anaerobic, product_range_at_growth, apply_knockout

REGIME = "glucose_anaerobic"
SHIPPED = {
 "D-lactate (cheapest, 4 genes)":  {"target":"EX_lac__D_e","reactions":["PFL","ALCD2x"],            "guaranteed":10.09747},
 "D-lactate (best flux, 6 genes)": {"target":"EX_lac__D_e","reactions":["PFL","ALCD2x","PTAr"],      "guaranteed":13.42495},
 "hexanoate (only design, 5 genes)":{"target":"EX_hxa_e",  "reactions":["ACALD","PTAr","LDH_D"],     "guaranteed":3.91252},
}
m = cobra.io.read_sbml_model(str(pathlib.Path.home()/".cache/dna_decode/fba/iML1515.xml.gz"))
set_anaerobic(m); wt = m.optimize().objective_value
recs = load_labels()
by_id   = {r.gene_id: r for r in recs}
by_name = {r.gene.lower(): r for r in recs}
print(f"Orth 2011: {len(recs)} genes; regime '{REGIME}' in CONDITIONS: {REGIME in CONDITIONS}")
print(f"anaerobic wild-type growth {wt:.6f}; iML1515 genes {len(m.genes)}; Orth coverage {len(recs)}/{len(m.genes)} = {len(recs)/len(m.genes):.1%}\n")

out = {"schema":"fba-edit-constructibility-v1","date":"2026-12-29","model":"iML1515","regime":"anaerobic",
 "question":"is any gene the shipped genome edits require deleting EXPERIMENTALLY ESSENTIAL in the regime the designs were computed in?",
 "essentiality_source":"Orth et al. 2011 Mol Syst Biol 7:535 Supplementary Table 1, via dna_decode/fba/conditional_essentiality.py::load_labels (OWNER, not re-read)",
 "essentiality_condition": REGIME,
 "orth_gene_count": len(recs), "model_gene_count": len(m.genes),
 "orth_coverage_of_model": round(len(recs)/len(m.genes), 4),
 "designs": {}}

for label, d in SHIPPED.items():
    closers, alts = minimal_closers(m, d["reactions"], count_alternatives=True)
    genes, rows = [], []
    for rid in d["reactions"]:
        gs = closers.get(rid) or []
        genes.extend(gs)
        rows.append({"reaction": rid, "minimal_genes": list(gs), "n_alternatives": alts.get(rid)})
    verdicts = []
    for g in genes:
        r = by_id.get(g) or by_name.get(str(g).lower())
        if r is None:
            verdicts.append({"gene": g, "in_orth": False, "experimentally_essential_here": None,
                             "status":"NOT_COVERED__UNKNOWN_NOT_SAFE"})
        else:
            ess = r.experimental.get(REGIME)
            verdicts.append({"gene": g, "gene_name": r.gene, "in_orth": True,
                             "experimentally_essential_here": ess,
                             "n_conditions_essential": r.n_conditions_essential,
                             "conditionally_essential": r.conditionally_essential,
                             "status": "BLOCKS_CONSTRUCTION" if ess else "deletable"})
    # the model's own opinion, for the disagreement check
    with m:
        for g in genes:
            try: apply_knockout(m, g, level="gene")
            except Exception: pass
        sol = m.optimize()
        mg = sol.objective_value if sol.status == "optimal" else None
    blockers = [v for v in verdicts if v["status"] == "BLOCKS_CONSTRUCTION"]
    unknown  = [v for v in verdicts if v["status"] == "NOT_COVERED__UNKNOWN_NOT_SAFE"]
    out["designs"][label] = {"target": d["target"], "reactions": d["reactions"],
        "committed_guaranteed": d["guaranteed"], "closers": rows, "n_genes": len(genes),
        "gene_verdicts": verdicts, "n_blocking": len(blockers), "n_not_covered": len(unknown),
        "model_growth_with_all_genes_deleted": round(mg,6) if mg is not None else None,
        "verdict": ("BLOCKED__A_REQUIRED_GENE_IS_EXPERIMENTALLY_ESSENTIAL" if blockers else
                    "NO_KNOWN_BLOCKER__BUT_%d_OF_%d_GENES_UNCOVERED" % (len(unknown), len(genes)) if unknown else
                    "ALL_REQUIRED_GENES_MEASURED_DELETABLE")}
    print(f"{label}")
    print(f"  genes {genes}  model growth after all deletions: {mg}")
    for v in verdicts:
        print(f"    {v['gene']:8s} in_orth={v['in_orth']!s:5s} essential_here={v['experimentally_essential_here']!s:5s} -> {v['status']}")
    print(f"  VERDICT: {out['designs'][label]['verdict']}\n")

out["honest_limits"]=[
 "Orth covers %d of %d model genes (%.1f%%). A gene ABSENT from the table is UNKNOWN, not safe -- the two are deliberately not collapsed." % (len(recs), len(m.genes), 100*len(recs)/len(m.genes)),
 "Essentiality is single-gene. A COMBINATION of individually-deletable genes can still be lethal (synthetic lethality), which this does not test.",
 "Orth's glucose_anaerobic is minimal M9 glucose without oxygen -- the same regime the designs were computed in -- but the designs also force a product, which the essentiality screen did not.",
 "Deletable says the knockout GROWS, not that the strain is easy to build, stable, or free of regulatory or burden effects.",
 "A minimal gene set is not unique; where n_alternatives > 1 another equally-minimal set exists and may have a different essentiality profile.",
]
json.dump(out, open("wiki/fba_edit_constructibility_2026-12-29.json","w"), indent=2)
print("wrote wiki/fba_edit_constructibility_2026-12-29.json")
