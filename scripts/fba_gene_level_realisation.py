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


def minimal_closers(m, rxn_ids, count_alternatives=True):
    """Smallest gene set whose deletion CLOSES each reaction -- measured, not read off the GPR.

    THE CHOICE IS ARBITRARY AMONG EQUIVALENTS, and that is disclosed rather than hidden. FRD2's
    rule is `b4152 and b4151 and b4153 and b4154`, so EACH of the four subunits closes it alone
    -- the minimal closer is not unique. `.genes` is a SET, so without sorting the one reported
    varied BETWEEN PROCESSES (measured: b4152 one run, b4154 the next, same input, same numbers).
    Sorting makes a run reproducible; `n_equivalent` says how much freedom the choice had, so a
    bench user can pick whichever member is easiest to delete.
    """
    out, alts = {}, {}
    for rid in rxn_ids:
        gids = sorted(g.id for g in m.reactions.get_by_id(rid).genes)   # DETERMINISM
        found, n_equiv = None, 0
        for k in range(1, min(MAX_CLOSER, len(gids)) + 1):
            hits = []
            for sub in itertools.combinations(gids, k):
                with m:
                    for g in sub:
                        m.genes.get_by_id(g).knock_out()
                    if _off(m, rid):
                        hits.append(list(sub))
                        if not count_alternatives:
                            break
            if hits:
                found, n_equiv = hits[0], len(hits)
                break
        out[rid] = found
        alts[rid] = n_equiv
    return (out, alts) if count_alternatives else out


def closed_set(m, genes):
    with m:
        for g in genes:
            m.genes.get_by_id(g).knock_out()
        return {r.id for r in m.reactions
                if abs(r.upper_bound) < 1e-9 and abs(r.lower_bound) < 1e-9}


def load_designs(path):
    """Accept EITHER shape, so the translator is not welded to one target.

    `fba-strain-design-v1`  -- what `dna-fba --design-target X --json` emits for ANY target.
    `fba-design-restricted-pool-v1` -- the committed 2026-11-19 D-lactate artifact.

    Target, floor and condition are READ FROM THE RECORD on the CLI path; the older artifact
    does not carry them, so it falls back to the constants it was written against.
    """
    d = json.load(open(path))
    rec, schema = d.get("record"), d.get("schema")
    if rec == "fba-strain-design-v1":
        designs = d.get("designs") or []
        tgt = d["target_reaction"]
        floor = d.get("growth_floor_frac", FLOOR)
        anaerobic = "ANAEROBIC" in (d.get("condition") or "").upper()
        n_total = d.get("n_coupled_designs")
        truncated = n_total is not None and n_total > len(designs)
        return designs, tgt, floor, anaerobic, {
            "source_schema": rec, "n_designs_in_record": len(designs),
            "n_coupled_designs_reported": n_total,
            "TRUNCATED_BY_THE_PRODUCER": truncated,
            "truncation_note": ("the producer reports %s coupled designs and ships %d; design.py "
                                "truncates to coupled[:20]. Gene cost does NOT track guaranteed "
                                "flux, so these are not a cost-representative sample."
                                % (n_total, len(designs))) if truncated else None}
    if schema == "fba-design-restricted-pool-v1":
        return (d["top_designs"], TGT, FLOOR, True,
                {"source_schema": schema, "n_designs_in_record": len(d["top_designs"]),
                 "n_coupled_designs_reported": d.get("search", {}).get("n_coupled_designs"),
                 "TRUNCATED_BY_THE_PRODUCER": True,
                 "truncation_note": "the committed artifact carries top_designs only"})
    raise SystemExit("unrecognised design record: record=%r schema=%r" % (rec, schema))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out")
    ap.add_argument("--design-record", default=DESIGNS,
                    help="a design record to translate. Default is the committed 2026-11-19 "
                         "D-lactate artifact; pass the JSON from `dna-fba --design-target X "
                         "--json` to translate ANY target the CLI can design for.")
    a = ap.parse_args()

    designs, tgt, floor, anaerobic, prov = load_designs(a.design_record)
    m = read_sbml_model(MODEL)
    if anaerobic:
        set_anaerobic(m)
    print("record %s | target %s | floor %.2f | %s | %d design(s)"
          % (a.design_record, tgt, floor, "ANAEROBIC" if anaerobic else "aerobic", len(designs)))
    rxns = sorted({r for d in designs for r in d["knockouts"]})

    closers, n_equiv = minimal_closers(m, rxns)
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
            lo = None if (gg != gg or gg <= 1e-9) else product_range_at_growth(m, tgt, floor, gg)[0]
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

    rep = {"schema": "fba-gene-level-realisation-v1", "target": tgt, "floor": floor,
           "condition": "ANAEROBIC" if anaerobic else "aerobic", "provenance": prov,
           "minimal_closers": closers,
           "n_equivalent_minimal_closers": n_equiv,
           "THE_CLOSER_IS_NOT_UNIQUE": "a pure-AND reaction is closed by ANY one of its subunits, "
               "so n_equivalent_minimal_closers counts the equally-valid choices at the reported "
               "size. The reported set is the lexicographically first, chosen for REPRODUCIBILITY "
               "and not on any biological grounds.",
           "per_design": rows,
           "LIMIT": "ONE condition and ONE model per run. The translator is now target-general, but a RUN is still scoped to the record it was given -- it is not a claim about any other target",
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
