"""Two follow-ups to the zero-target diagnosis, both cheap, both falsifiable.

(1) ARE PYRUVATE'S SEVEN MISSING CONSUMERS USABLE? The diagnosis found 7 active pyruvate
consumers outside the design pool and my write-up would read that as "augment the pool and
search again". But their names are biosynthetic (ACLS -> valine/leucine, DHDPS -> lysine,
ACHBS -> isoleucine) and their fluxes are small. A knockout that abolishes growth cannot appear
in any growth-coupled design, so a reaction missing from the pool only matters if deleting it
leaves the cell alive. Single-deletion each and report which survive. THIS DECIDES WHETHER A
FOLLOW-UP SEARCH IS WORTH RUNNING AT ALL.

(2) IS THE REAL PATTERN TERMINAL-VS-INTERMEDIATE? Both targets that yielded designs (D-lactate,
hexanoate) have ZERO active consumers at the wild-type flux distribution -- the cell does not
dispose of them internally, it secretes them. Both that returned zero (acetaldehyde, pyruvate)
are internal intermediates WITH active consumers. That is n=4 and therefore a hypothesis, not a
finding, so this counts active consumers for every product the coupling screen classified
POSSIBLE at the 0.90 floor and reports the distribution. It does NOT run design searches for
them -- that would be ~263 s each -- so what it produces is a RANKED PREDICTION the next design
run can falsify, not a confirmation.

Read-only on the model; writes one artifact.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

MISSING_PYR_CONSUMERS = ["ACLS", "VPAMTr", "DHDPS", "ACHBS", "POR5"]
LETHAL_FRAC = 0.01          # same 1% convention the repo's deletion scripts use
FLUX_EPS = 1e-9


def active_consumers(model, fluxes, short):
    mid = f"{short}_c"
    if mid not in model.metabolites:
        return None
    met = model.metabolites.get_by_id(mid)
    n = 0
    for rxn in met.reactions:
        if rxn.id.startswith("EX_"):
            continue
        f = float(fluxes.get(rxn.id, 0.0))
        signed = rxn.metabolites[met] * f
        if signed < -FLUX_EPS:
            n += 1
    return n


def main() -> int:
    t0 = time.time()
    from dna_decode.fba.design import apply_knockout, set_anaerobic
    from dna_decode.fba.model import load_model

    model = load_model()
    set_anaerobic(model)
    sol = model.optimize()
    wt = float(sol.objective_value)
    fluxes = sol.fluxes
    floor = wt * LETHAL_FRAC

    # (1) lethality of the pool-missing pyruvate consumers
    lethality = []
    for rid in MISSING_PYR_CONSUMERS:
        if rid not in model.reactions:
            lethality.append({"rxn": rid, "status": "absent_from_model"})
            continue
        with model:
            apply_knockout(model, rid, level="reaction")   # gene level is strictly weaker (isozymes)
            g = model.slim_optimize()
        g = 0.0 if g is None or g != g else float(g)
        lethality.append({
            "rxn": rid,
            "growth_after_knockout": round(g, 6),
            "fraction_of_wild_type": round(g / wt, 4) if wt else None,
            "lethal": g <= floor,
        })
    usable = [r["rxn"] for r in lethality if r.get("lethal") is False]
    lethal = [r["rxn"] for r in lethality if r.get("lethal") is True]

    # (2) terminal-vs-intermediate over the screened POSSIBLE products
    screen_path = ROOT / "wiki" / "fba_target_coupling_screen_2026-12-29.json"
    screened = json.loads(screen_path.read_text(encoding="utf-8"))
    ranked = []
    for row in screened.get("rows", []):
        by = row.get("by_floor", {}).get("0.9")
        # The screen writes this under "class", NOT "coupling". Reading the wrong key skipped all
        # 319 rows and printed "of 0 POSSIBLE products", which READS LIKE A FINDING -- the
        # vacuous-pass signature this repo already documents. The refusal below is the guard.
        if not by or by.get("class") != "POSSIBLE":
            continue
        short = row["exchange"][3:].rsplit("_e", 1)[0]
        n = active_consumers(model, fluxes, short)
        if n is None:
            continue
        head = float(by.get("max", 0.0)) - float(by.get("min", 0.0))
        ranked.append({"exchange": row["exchange"], "metabolite": f"{short}_c",
                       "active_consumers": n, "headroom_at_0.90": round(head, 4),
                       "class": "terminal" if n == 0 else "intermediate"})
    ranked.sort(key=lambda r: (r["active_consumers"], -r["headroom_at_0.90"]))
    terminal = [r for r in ranked if r["class"] == "terminal"]
    intermediate = [r for r in ranked if r["class"] == "intermediate"]

    if screened.get("rows") and not ranked:
        print("REFUSED: classified 0 products from %d screened rows -- that is a key/parse\n"
              "         failure wearing the costume of a clean negative, not a result."
              % len(screened["rows"]), file=sys.stderr)
        return 3

    out = {
        "schema": "fba-terminal-vs-intermediate-v1",
        "date": "2026-12-29",
        "wild_type_growth": round(wt, 6),
        "part_1_pool_missing_pyruvate_consumers": {
            "question": ("The diagnosis found 7 active pyruvate consumers outside the pool. Would adding "
                         "them help, or are they knockouts no growth-coupled design can use?"),
            "lethality_floor": round(floor, 6),
            "per_reaction": lethality,
            "usable_in_a_design": usable,
            "lethal_so_unusable": lethal,
            "verdict": ("AUGMENTING_THE_POOL_IS_WORTH_A_RUN" if usable
                        else "POOL_AUGMENTATION_IS_EMPTY__EVERY_MISSING_CONSUMER_IS_LETHAL"),
        },
        "part_2_terminal_vs_intermediate": {
            "hypothesis": ("Growth-coupling succeeds for TERMINAL products (zero active consumers at the "
                           "wild-type flux distribution -- the cell's only disposal route is secretion) and "
                           "fails for INTERMEDIATES (the cell can consume them internally). Suggested by "
                           "n=4: lac__D and hxa worked with 0 active consumers; acald (1) and pyr (8) "
                           "returned zero designs."),
            "status": "HYPOTHESIS_NOT_A_FINDING__n=4_and_no_new_design_search_was_run",
            "n_screened_POSSIBLE_products_classified": len(ranked),
            "n_terminal": len(terminal),
            "n_intermediate": len(intermediate),
            "terminal_products_ranked_by_headroom": terminal[:15],
            "intermediate_products_with_most_consumers": sorted(
                intermediate, key=lambda r: -r["active_consumers"])[:8],
            "falsifier": ("Run the designer on the highest-headroom TERMINAL product not yet tried. The "
                          "hypothesis predicts a non-empty design set. A zero there falsifies it, and a "
                          "non-zero on an INTERMEDIATE falsifies it the other way."),
        },
        "seconds": round(time.time() - t0, 1),
        "LIMITS": [
            "Lethality is a SINGLE-deletion result at the wild-type regime. A reaction non-lethal alone "
            "can still be lethal in combination, so 'usable' bounds the candidate set from above.",
            "Active-consumer count is taken at ONE flux distribution. It is a property of the unperturbed "
            "cell, not of the reaction, and a design changes the distribution it was measured in.",
            "The terminal/intermediate split predicts; it does not explain. A mechanism (redox balance, "
            "the need for a terminal electron sink) is plausible and NOT tested here.",
        ],
    }
    Path(ROOT / "wiki" / "fba_terminal_vs_intermediate_2026-12-29.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8")

    p1 = out["part_1_pool_missing_pyruvate_consumers"]
    print(f"PART 1  {p1['verdict']}")
    for r in lethality:
        if "growth_after_knockout" in r:
            print(f"   {r['rxn']:8s} growth {r['growth_after_knockout']:.6f} "
                  f"({r['fraction_of_wild_type']:.1%} of wt)  {'LETHAL' if r['lethal'] else 'viable'}")
        else:
            print(f"   {r['rxn']:8s} {r['status']}")
    print(f"\nPART 2  terminal={len(terminal)}  intermediate={len(intermediate)}  "
          f"of {len(ranked)} POSSIBLE products")
    print("   top TERMINAL by headroom (the hypothesis says these are designable):")
    for r in terminal[:8]:
        print(f"      {r['exchange']:16s} consumers={r['active_consumers']} "
              f"headroom={r['headroom_at_0.90']}")
    print(f"   {out['seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
