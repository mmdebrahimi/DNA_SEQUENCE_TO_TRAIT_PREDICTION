"""Derive a per-target COMPETITOR pool instead of reusing D-lactate's, and test whether the designer
generalises once the pool is built for the target rather than inherited from one.

WHY THIS ARM EXISTS. Six targets have been searched over the ONE pool that is known to work -- the 13
mixed-acid routes assembled for D-lactate -- and two yielded designs (lac__D 63, hxa 4) while four did
not (acald, pyr, ala__L, dha, 12ppd__R). Two explanations were tested and killed: headroom does not
separate them, and neither does terminal-vs-intermediate (both untried TERMINAL products returned zero,
falsifying it on a pre-registered prediction). The one explanation still standing is the pool itself: it
was selected as the set of COMPETITORS FOR D-LACTATE'S CARBON, so it should be expected to travel only
to targets competing for the same carbon through the same routes. That is this project's own recorded
mechanism -- a motivated pool found 63 designs where an unrestricted pre-ranked search over 2.57 million
pairs found nothing -- and its own caution, that "a pool is a hypothesis too".

HOW THE POOL IS DERIVED, read off the working pool's STRUCTURE rather than guessed. Measured: the
D-lactate pool's metabolites are dominated by pyr_c (6 of 14 reactions) -- the target's immediate
precursor -- followed by the downstream fates of that same carbon (accoa_c 3, acald_c 2, ac_c/actp_c 2,
etoh_c, for_c). So the pool is a TWO-STEP CARBON NEIGHBOURHOOD around the precursor, not an arbitrary
list. This script reconstructs that shape for any target:

  1. find the reactions that PRODUCE the target (it appears as a product),
  2. take their non-cofactor substrates as the PRECURSORS,
  3. collect every reaction touching those precursors (step 1) and every reaction touching the
     non-cofactor carbon products of those (step 2),
  4. rank by |wild-type anaerobic flux| and cap at the working pool's own size.

WHY RANKING BY FLUX IS NOT THE PRE-RANKING MISTAKE. This project's recorded failure is a shortlist
ranked by SOLO KNOCKOUT SCORE: PFL scores exactly 0.0 alone and sits in every top D-lactate design, so
that ranking discards the answer. Wild-type CARBON FLUX is a different variable and does not have that
defect -- measured on the working pool, PFL ranks FIRST at 18.2448, and the whole winning design
(PFL + ACALD + PTAr) is exactly its three flux-carrying branches, while nine of the fourteen members
carry 0.0. So flux-ranking recovers the known answer where score-ranking destroys it. That is the
justification, and it is a measurement, not a preference.

THE GATE. A derived pool is only trustworthy if the derivation RECOVERS the one design we know is real.
So D-lactate runs first and the run REFUSES to report any new target unless its derived pool both
contains the recorded knockouts and returns the recorded 13.42495 guaranteed flux.
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
import time
from pathlib import Path


def _flush(out, rel):
    """Write the artifact NOW. Called after the control and after EVERY target.

    Earned 2026-12-29: a complete run -- control plus six targets, about ten minutes of solved LPs --
    was discarded at its FINAL LINE because one cobra Reaction object reached json.dumps. The numbers
    survived only because they had been printed. Expensive work must be durable before the fragile
    step, not after it, and `default=str` keeps an unexpected object from costing the whole run.
    """
    Path(ROOT / rel).write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

# Cofactors / currency metabolites. Without this every reaction touching ATP or a proton joins the
# neighbourhood and the "pool" becomes the model.
COFACTORS = {
    "h", "h2o", "nad", "nadh", "atp", "adp", "amp", "pi", "ppi", "nadp", "nadph", "co2", "coa",
    "nh4", "o2", "q8", "q8h2", "mql8", "mqn8", "2dmmql8", "2dmmq8", "fad", "fadh2", "so4", "k",
    "na1", "cl", "fe2", "fe3", "mg2", "ca2", "zn2", "mn2", "cu2", "cobalt2", "ni2", "mobd",
    "pheme", "hco3", "no3", "no2", "nad_p", "thf", "mlthf", "5mthf", "h2s", "accoa_x",
}
POOL_CAP = 14                 # the working D-lactate pool's own size
CLASSIFY_WIDTH = 40           # how many flux-ranked candidates get role-classified before the cap
CONTROL = "lac__D"
CONTROL_KO = {"PTAr", "ACALD", "PFL"}
CONTROL_MIN = 13.42495
FLOOR = 0.90                  # measured 2026-12-29 as the floor that reproduces 13.42495 exactly
MAX_KO = 3
NEW_TARGETS = ["acald", "pyr", "ala__L", "dha", "12ppd__R", "hxa"]


def _base(met_id: str) -> str:
    return met_id.rsplit("_", 1)[0] if met_id.rsplit("_", 1)[-1] in ("c", "e", "p") else met_id


def _carbon_mets(rxn, exclude):
    """Non-cofactor metabolites of a reaction, which is where its carbon actually goes."""
    out = []
    for met in rxn.metabolites:
        b = _base(met.id)
        if b in COFACTORS or b in exclude:
            continue
        out.append(met)
    return out


def derive_pool(model, fluxes, target, cap=CLASSIFY_WIDTH):
    """Two-step carbon neighbourhood around the target's precursor, flux-ranked."""
    mid = f"{target}_c"
    if mid not in model.metabolites:
        return None, {"error": f"no cytosolic metabolite {mid}"}
    tgt = model.metabolites.get_by_id(mid)

    producers = [r for r in tgt.reactions
                 if not r.id.startswith("EX_") and r.metabolites[tgt] > 0]
    precursors = set()
    for r in producers:
        for met in _carbon_mets(r, exclude={target}):
            if met.metabolites if False else True:
                precursors.add(met)

    step1, step2 = set(), set()
    for met in precursors:
        for r in met.reactions:
            if r.id.startswith("EX_"):
                continue
            step1.add(r.id)
    # step 2: where the step-1 reactions send that carbon next
    for rid in list(step1):
        r = model.reactions.get_by_id(rid)
        for met in _carbon_mets(r, exclude={target} | {_base(m.id) for m in precursors}):
            for r2 in met.reactions:
                if not r2.id.startswith("EX_"):
                    step2.add(r2.id)

    cand = (step1 | step2) - {r.id for r in producers}
    # drop transport-only reactions: same base metabolite on both sides, nothing else
    keep = []
    for rid in cand:
        r = model.reactions.get_by_id(rid)
        bases = {_base(m.id) for m in r.metabolites if _base(m.id) not in COFACTORS}
        if len(bases) <= 1:
            continue                      # a transport step moves carbon, it does not compete for it
        keep.append(rid)

    ranked = sorted(keep, key=lambda rid: -abs(float(fluxes.get(rid, 0.0))))
    pool = ranked[:cap]
    diag = {
        "n_producers": len(producers), "producers": sorted(r.id for r in producers),
        "precursors": sorted(_base(m.id) for m in precursors),
        "n_step1": len(step1), "n_step2": len(step2),
        "n_candidates_after_transport_filter": len(keep),
        "pool_capped_to": cap,
        "pool_fluxes": {rid: round(float(fluxes.get(rid, 0.0)), 4) for rid in pool},
    }
    return pool, diag


def search(model, D, target, routes, floor, fluxes, cap=POOL_CAP):
    """Two-pass pool: classify a WIDER flux-ranked candidate set, then spend the cap on the viable ones.

    Measured reason for two passes: build_candidate_pool removes product-essential and absent routes but
    does NOT remove LETHAL ones -- it reports them in a separate list and leaves them in the pool. A
    lethal knockout can never appear in a growth-coupled design (measured 2026-12-29: ACLS, DHDPS and
    ACHBS each drive anaerobic growth to 0.0), so leaving them in burns cap slots on reactions that
    cannot contribute. Worse, a flux-ranked neighbourhood promotes GLYCOLYSIS -- the highest-flux
    reactions in the cell and almost all lethal -- so a single-pass cap would have filled with them and
    the derivation would have failed for a reason that looks like the target's fault.
    """
    tgt = D.resolve_target(model, target)
    wt = model.slim_optimize()
    info = D.build_candidate_pool(model, tgt, routes, growth_frac=floor, level="reaction")
    lethal = set(info.get("lethal") or [])
    viable = [r for r in info["pool"] if r not in lethal]
    pool = sorted(viable, key=lambda rid: -abs(float(fluxes.get(rid, 0.0))))[:cap]
    if not pool:
        return {"target": target, "exchange": getattr(tgt, "id", str(tgt)),
                "pool_size": 0, "pool": [],
                "n_subsets_evaluated": 0, "baseline_min_flux": None,
                "n_coupled_designs_beating_baseline": 0, "top_designs": [],
                "pool_audit": {"n_candidates_classified": len(routes),
                               "n_lethal_dropped": len(lethal),
                               "n_product_essential": len(info.get("product_essential") or []),
                               "note": "every candidate was lethal or product-essential"}}
    bmn, bmx, _ = D.product_range_at_growth(model, tgt, floor, wt)
    designs, n = [], 0
    for k in range(1, MAX_KO + 1):
        for combo in itertools.combinations(pool, k):
            n += 1
            d = D.evaluate_knockouts(model, tgt, list(combo), floor, wt, level="reaction")
            if D.improves_on_baseline(d.min_product, bmn):
                designs.append(d)
    designs = D.rank_designs(designs)
    return {"target": target, "exchange": getattr(tgt, "id", str(tgt)),
            "pool_size": len(pool), "pool": list(pool),
            "n_subsets_evaluated": n, "baseline_min_flux": round(bmn, 6),
            "n_coupled_designs_beating_baseline": len(designs),
            "top_designs": [d.as_dict() for d in designs[:4]],
            "pool_audit": {"n_candidates_classified": len(routes),
                           "n_lethal_dropped": len(lethal),
                           "lethal_dropped": sorted(lethal)[:20],
                           "n_product_essential": len(info.get("product_essential") or []),
                           "product_essential": sorted(info.get("product_essential") or [])[:20]}}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="wiki/fba_derived_competitor_pool_2026-12-29.json")
    a = ap.parse_args(argv)

    from dna_decode.fba import design as D
    from dna_decode.fba.model import load_model

    t0 = time.time()
    model = load_model()
    assert D.set_anaerobic(model), "set_anaerobic could not close oxygen"
    fluxes = model.optimize().fluxes

    out = {"schema": "fba-derived-competitor-pool-v1", "date": "2026-12-29", "floor": FLOOR,
           "pool_cap": POOL_CAP,
           "derivation": ("two-step carbon neighbourhood around the target's precursor, flux-ranked; "
                          "shape read off the working D-lactate pool's own metabolite census")}

    # ---- GATE: the derivation must recover the known design ----
    cpool, cdiag = derive_pool(model, fluxes, CONTROL)
    out["control"] = {"target": CONTROL, "derived_pool": cpool, "derivation_diagnostics": cdiag}
    if cpool is None:
        out["verdict"] = "REFUSED__CONTROL_POOL_COULD_NOT_BE_DERIVED"
        _flush(out, a.out)
        print("REFUSED: control pool not derivable"); return 3
    contains = CONTROL_KO.issubset(set(cpool))
    cres = search(model, D, CONTROL, cpool, FLOOR, fluxes)
    got = {round(d["min_product_flux"], 5) for d in cres["top_designs"]}
    reproduces = contains and (round(CONTROL_MIN, 5) in got)
    out["control"].update(cres, recorded_knockouts_in_derived_pool=contains,
                          reproduces_recorded_design=reproduces,
                          recorded_min_flux=CONTROL_MIN)
    _flush(out, a.out)
    print("CONTROL %s: derived pool=%d  contains recorded KOs=%s  designs=%d  reproduces=%s" % (
        CONTROL, len(cpool), contains, cres["n_coupled_designs_beating_baseline"], reproduces))
    for d in cres["top_designs"][:2]:
        print("    %s min=%s growth=%s" % (sorted(d["knockouts"]), d["min_product_flux"], d["growth_per_h"]))
    if not reproduces:
        out["verdict"] = "REFUSED__DERIVATION_DID_NOT_RECOVER_THE_KNOWN_DESIGN"
        out["why_this_refusal_matters"] = (
            "A per-target pool is only worth believing if the SAME derivation, applied to the one target "
            "whose answer is known, returns that answer. It did not, so no new-target number here is "
            "reportable and the derivation is what needs fixing -- not the targets.")
        _flush(out, a.out)
        print("\nREFUSED: derivation did not recover the recorded design; new targets NOT reported")
        return 3

    # ---- new targets, each with its OWN derived pool ----
    rows = []
    for t in NEW_TARGETS:
        p, dg = derive_pool(model, fluxes, t)
        if p is None:
            rows.append({"target": t, "error": dg.get("error")}); continue
        r = search(model, D, t, p, FLOOR, fluxes)
        r["derivation_diagnostics"] = dg
        r["pool_differs_from_lactate_pool"] = sorted(set(p) ^ set(cpool))
        rows.append(r)
        out["new_targets"] = rows; _flush(out, a.out)
        print("  %-9s derived_pool=%-3d subsets=%-4d baseline=%-8s designs=%d" % (
            t, r["pool_size"], r["n_subsets_evaluated"], r["baseline_min_flux"],
            r["n_coupled_designs_beating_baseline"]))
        for d in r["top_designs"][:2]:
            print("        %s min=%s growth=%s" % (sorted(d["knockouts"]),
                  d["min_product_flux"], d["growth_per_h"]))
    out["new_targets"] = rows

    found = [r for r in rows if r.get("n_coupled_designs_beating_baseline")]
    out["verdict"] = ("DERIVED_POOL_GENERALISES__%d_of_%d_targets_yield_a_design"
                      % (len(found), len([r for r in rows if "error" not in r])) if found
                      else "DERIVED_POOL_DOES_NOT_HELP__NO_NEW_TARGET_YIELDS_A_DESIGN")
    out["seconds"] = round(time.time() - t0, 1)
    out["HONEST_LIMITS"] = [
        "ONE model, ONE carbon source, ONE regime (anaerobic), ONE growth floor -- the four limits every "
        "artifact in this line carries.",
        "The pool is DERIVED but still bounded: a two-step neighbourhood capped at 14 by flux. A design "
        "needing a third-step reaction, or one carrying zero wild-type flux and ranked out by the cap, is "
        "unreachable. A null here still bounds THIS derivation, not the target.",
        "Flux-ranking is justified by recovering the known design on ONE target. That is n=1 evidence for "
        "the ranking variable itself.",
        "Reaction-level knockouts are not always realisable by deleting genes; these are stoichiometric "
        "predictions and hypotheses for a bench, never validated strains.",
    ]
    _flush(out, a.out)
    print("\nVERDICT: %s   %ss" % (out["verdict"], out["seconds"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
