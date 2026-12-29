"""Do the published reaction-level FBA designs survive translation into GENE deletions?

The census and the 2026-11-19 D-lactate result both knock out REACTIONS. The north star asks
for GENOME edits, and a genome edit is a GENE deletion. `design.py` records that gene level is
"strictly weaker than reaction level, and not by a little" -- but that note is about NAIVE
one-gene-per-reaction substitution. This asks the different question: does the design survive
when each reaction is closed by its MINIMAL SUFFICIENT gene set?

Read-only, local, ~2 min (three model loads). Writes nothing unless --out is given.

    uv run python scripts/fba_gene_level_realisation.py --out wiki/fba_gene_level_realisation_<date>.json
"""
import argparse, itertools, json, sys
from cobra.io import read_sbml_model
from dna_decode.fba.design import set_anaerobic, product_range_at_growth

MODEL = r"C:/Users/Laptop Portable/.cache/dna_decode/fba/iML1515.xml.gz"
DESIGNS = "wiki/fba_design_restricted_pool_2026-11-19.json"
TGT, FLOOR = "EX_lac__D_e", 0.90
MAX_CLOSER = 3   # search <=3 of a reaction's OWN genes; a reaction needing 4+ reports NOT closable


def _off(m, rid):
    r = m.reactions.get_by_id(rid)
    return abs(r.upper_bound) < 1e-9 and abs(r.lower_bound) < 1e-9


def minimal_closers(m, rxn_ids):
    """Smallest gene set whose deletion CLOSES each reaction -- measured, not read off the GPR."""
    out = {}
    for rid in rxn_ids:
        gids = [g.id for g in m.reactions.get_by_id(rid).genes]
        found = None
        for k in range(1, min(MAX_CLOSER, len(gids)) + 1):
            if found:
                break
            for sub in itertools.combinations(gids, k):
                with m:
                    for g in sub:
                        m.genes.get_by_id(g).knock_out()
                    if _off(m, rid):
                        found = list(sub)
                        break
        out[rid] = found
    return out


def closed_set(m, genes):
    with m:
        for g in genes:
            m.genes.get_by_id(g).knock_out()
        return {r.id for r in m.reactions
                if abs(r.upper_bound) < 1e-9 and abs(r.lower_bound) < 1e-9}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out")
    a = ap.parse_args()

    m = read_sbml_model(MODEL)
    set_anaerobic(m)
    designs = json.load(open(DESIGNS))["top_designs"]
    rxns = sorted({r for d in designs for r in d["knockouts"]})

    closers = minimal_closers(m, rxns)
    base = closed_set(m, [])
    rows = []
    for d in designs:
        ko = d["knockouts"]
        if any(closers.get(r) is None for r in ko):
            rows.append({"reaction_design": ko, "verdict": "NOT CLOSABLE at gene level"})
            continue
        genes = sorted({g for r in ko for g in closers[r]})
        with m:
            for g in genes:
                m.genes.get_by_id(g).knock_out()
            gg = m.slim_optimize()
            lo = None if (gg != gg or gg <= 1e-9) else product_range_at_growth(m, TGT, FLOOR, gg)[0]
        collateral = sorted(closed_set(m, genes) - base - set(ko))
        rxn_min = d["min_product_flux"]
        if lo is None:
            v = "DEAD -- gene deletion kills growth"
        elif lo <= 1e-6:
            v = "COUPLING LOST"
        elif lo >= rxn_min - 1e-3:
            v = "PRESERVED"
        else:
            v = "WEAKER (%.1f%% of reaction-level)" % (100.0 * lo / rxn_min)
        rows.append({"reaction_design": ko, "n_reactions": len(ko), "genes": genes,
                     "n_genes": len(genes), "rxn_min_product": rxn_min,
                     "gene_min_product": lo, "rxn_growth": d["growth_per_h"],
                     "gene_growth": (gg if lo is not None else 0.0),
                     "collateral_reactions_also_closed": collateral, "verdict": v})
        print("%-22s %d rxn -> %d genes | %8.4f -> %-9s | also closes: %s | %s"
              % ("+".join(ko), len(ko), len(genes), rxn_min,
                 ("%.4f" % lo) if lo is not None else "n/a",
                 ", ".join(collateral) or "none", v))

    rep = {"schema": "fba-gene-level-realisation-v1", "target": TGT, "floor": FLOOR,
           "minimal_closers": closers, "per_design": rows,
           "LIMIT": "one target, one condition, one model -- NOT a general realisability claim",
           "THE_WARNING_IN_design_py_STANDS": "it is about NAIVE one-gene substitution (b0903 alone "
                                              "does not close PFL); this tests MINIMAL SUFFICIENT sets"}
    if a.out:
        with open(a.out, "w", newline="") as f:
            json.dump(rep, f, indent=2)
            f.write("\n")
        print("\nwrote %s" % a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
