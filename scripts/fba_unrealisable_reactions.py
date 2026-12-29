"""Emit the list of iML1515 reactions that CANNOT be a genome edit, for the aggregator to
post-filter against. Two kinds: orphan (no gene rule -> no deletion closes it) and biomass
pseudo-reactions (not a strain edit at all)."""
import json, sys
sys.path.insert(0, ".")
from cobra.io import read_sbml_model
M = read_sbml_model(r"C:/Users/Laptop Portable/.cache/dna_decode/fba/iML1515.xml.gz")
orphan = sorted(r.id for r in M.reactions if not (r.gene_reaction_rule or "").strip())
biom   = sorted(r.id for r in M.reactions if "BIOMASS" in r.id.upper())
internal = [r for r in orphan if not r.startswith(("EX_","DM_","SK_"))]
d = {"schema":"fba-unrealisable-reactions-v1","date":"2026-12-29","model":"iML1515",
 "what_this_is":"reactions that cannot be realised as a GENOME edit, so a design containing one is not a strain design even if it couples",
 "orphan_no_gene_rule":{"n_total":len(orphan),"n_internal":len(internal),"ids":orphan},
 "biomass_pseudo_reactions":{"n":len(biom),"ids":biom,
   "note":"the OBJECTIVE one self-eliminates (knocking it out gives growth 0, which the search skips); the WT variant does not necessarily, and neither is a strain edit"},
 "unrealisable_union":sorted(set(orphan)|set(biom)),
 "n_unrealisable":len(set(orphan)|set(biom)),
 "HOW_TO_USE":"pass to scripts/fba_census_report.py --unrealisable; it FLAGS a design whose knockouts intersect this set. It does not drop the record -- the reaction-level result is still a valid answer to the reaction-level question.",
 "reproduce":"uv run python scripts/fba_unrealisable_reactions.py --out <path>"}
import argparse
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--out", required=True)
a = ap.parse_args()
with open(a.out, "w", newline="") as f:
    json.dump(d, f, indent=2); f.write("\n")
print("orphan total %d (internal %d) | biomass %d | union %d"
      % (len(orphan), len(internal), len(biom), len(d["unrealisable_union"])))
