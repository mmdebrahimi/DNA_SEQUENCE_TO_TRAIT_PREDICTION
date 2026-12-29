"""Model-wide gene-closure cost: how many GENE deletions does closing each reaction cost?
A census design is k REACTION knockouts; the north star asks for genome edits. Reuses the
committed minimal_closers. No LP."""
import sys, time, json, importlib.util, collections
sys.path.insert(0, ".")
from cobra.io import read_sbml_model
from dna_decode.fba.design import set_anaerobic
spec = importlib.util.spec_from_file_location("gl", "scripts/fba_gene_level_realisation.py")
gl = importlib.util.module_from_spec(spec); spec.loader.exec_module(gl)

M = read_sbml_model(r"C:/Users/Laptop Portable/.cache/dna_decode/fba/iML1515.xml.gz")
set_anaerobic(M)
nz = [r.id for r in M.reactions if len(r.genes) > 0]
t0 = time.time()
closers = gl.minimal_closers(M, nz)
el = time.time() - t0

cost = collections.Counter()
unclosable = []
for rid, sub in closers.items():
    if sub is None:
        unclosable.append(rid); cost["unclosable_at_<=3"] += 1
    else:
        cost[len(sub)] += 1
n = len(nz)
print("swept %d gene-bearing reactions in %.1f s" % (n, el))
print()
print("GENE COST TO CLOSE ONE REACTION:")
for k in (1, 2, 3):
    print("   %d gene(s) : %4d reactions (%.1f%%)" % (k, cost[k], 100.0*cost[k]/n))
print("   >3 genes  : %4d reactions (%.1f%%)  <- NOT closable within the search depth"
      % (cost["unclosable_at_<=3"], 100.0*cost["unclosable_at_<=3"]/n))
print()
# the number that matters: expected genome-edit cost of a 3-reaction design
import statistics
single = [len(v) for v in closers.values() if v]
print("mean genes per closable reaction : %.4f" % statistics.mean(single))
print("median                           : %d" % statistics.median(single))
print("=> a 3-REACTION design costs about %.1f gene deletions on average"
      % (3*statistics.mean(single)))
print("   (the one MEASURED design cost 6 genes for 3 reactions = 2.00/reaction)")
import argparse
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--out", required=True)
a = ap.parse_args()
_sink = open(a.out, "w", newline="")
json.dump({"n_swept": n, "seconds": round(el,1),
           "cost_histogram": {str(k): v for k, v in cost.items()},
           "mean_genes_per_closable_reaction": round(statistics.mean(single), 4),
           "median_genes_per_closable_reaction": statistics.median(single),
           "n_unclosable_at_depth_3": len(unclosable),
           "unclosable_examples": sorted(unclosable)[:12],
           "closers": closers}, _sink, indent=1)
_sink.write("\n"); _sink.close()
