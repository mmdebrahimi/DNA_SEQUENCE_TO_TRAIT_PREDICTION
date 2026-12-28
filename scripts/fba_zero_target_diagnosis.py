"""Why did acetaldehyde and pyruvate return ZERO coupled designs?

Context. `scripts/fba_design_second_target.py` ran the restricted-pool designer on three new
targets with the recorded D-lactate design as a reproduction gate. The gate passed exactly
(PFL+ACALD+PTAr, min 13.42495, growth 0.115583, 63 designs) and one of three new targets
generalised: hexanoate, 4 designs, min 3.91252 at growth 0.091548. Acetaldehyde and pyruvate
returned 0 designs over all 469 subsets.

That write-up asserted the zeros "bound THE POOL, not the target". THAT IS A CLAIM, NOT A RESULT,
and this script is the cheapest test of it. The project's own mechanism says a motivated pool
finds what a pre-ranked shortlist cannot (PFL scores exactly 0.0 alone and sits in every top
D-lactate design), and the D-lactate artifact's own caution is that "a pool is a hypothesis too".
So before spending a bigger search, MEASURE whether the pool could have contained the answer:

  for each zero target, enumerate every reaction in the model that carries its metabolite,
  split them into producers and consumers at the wild-type anaerobic flux distribution, and
  report which of them were IN the 14-route pool and which were NOT.

Forcing secretion of X means leaving the cell no way to dispose of X except out of the cell, so
the reactions that matter are X's CONSUMERS. If the pool already held every active consumer, the
zero is a statement about the TARGET under this regime. If it did not, the zero is a statement
about the POOL and a named augmentation is the next experiment.

This is a DIAGNOSIS, not a search: no subsets are evaluated, so it costs one model load plus one
FBA solve. Read-only on the model; writes one artifact.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

# The pool the second-target run actually used, verbatim from that script.
POOL = ["PFL", "ALCD2x", "ACALD", "FRD2", "FRD3", "ACKr", "PTAr", "PTA2", "POX", "MGSA",
        "LDH_D2", "L_LACD2", "L_LACD3", "LDH_D"]

ZERO_TARGETS = ["acald", "pyr"]
WORKED = ["lac__D", "hxa"]          # scored for contrast, not re-searched
FLUX_EPS = 1e-9


def classify(rxn, met, flux):
    """Producer or consumer of `met` AT THIS FLUX, or inactive.

    The sign convention is the stoichiometric coefficient times the flux: a positive product
    means the reaction is making the metabolite, negative means consuming it. A reaction can be
    a consumer in one flux state and a producer in another, which is why this is reported AT a
    named flux distribution rather than as a property of the reaction.
    """
    coeff = rxn.metabolites[met]
    signed = coeff * flux
    if abs(signed) < FLUX_EPS:
        return "inactive"
    return "producer" if signed > 0 else "consumer"


def main() -> int:
    t0 = time.time()
    from dna_decode.fba.design import set_anaerobic
    from dna_decode.fba.model import load_model

    model = load_model()
    set_anaerobic(model)
    sol = model.optimize()
    wt_growth = float(sol.objective_value)
    fluxes = sol.fluxes

    pool_set = set(POOL)
    rows = []
    for short in ZERO_TARGETS + WORKED:
        mid = f"{short}_c"
        if mid not in model.metabolites:
            rows.append({"target": short, "error": f"no cytosolic metabolite {mid}"})
            continue
        met = model.metabolites.get_by_id(mid)
        consumers, producers, inactive = [], [], []
        for rxn in met.reactions:
            if rxn.id.startswith("EX_"):
                continue
            f = float(fluxes.get(rxn.id, 0.0))
            kind = classify(rxn, met, f)
            rec = {"rxn": rxn.id, "flux": round(f, 6), "in_pool": rxn.id in pool_set}
            {"consumer": consumers, "producer": producers, "inactive": inactive}[kind].append(rec)
        active_consumers = sorted(consumers, key=lambda r: -abs(r["flux"]))
        missing = [r["rxn"] for r in active_consumers if not r["in_pool"]]
        covered = [r["rxn"] for r in active_consumers if r["in_pool"]]
        rows.append({
            "target": short,
            "metabolite": mid,
            "n_reactions_touching": len(met.reactions),
            "n_active_consumers": len(active_consumers),
            "active_consumers": active_consumers,
            "active_consumers_in_pool": covered,
            "active_consumers_MISSING_from_pool": missing,
            "n_inactive_reactions": len(inactive),
            "pool_covers_every_active_consumer": not missing,
        })

    diag = {rr["target"]: rr for rr in rows if "error" not in rr}
    zero_missing = {t: diag[t]["active_consumers_MISSING_from_pool"] for t in ZERO_TARGETS if t in diag}
    any_missing = any(zero_missing.values())

    if any_missing:
        verdict = "POOL_INCOMPLETE__ZERO_IS_NOT_YET_A_STATEMENT_ABOUT_THE_TARGET"
    else:
        verdict = "POOL_COVERED_EVERY_ACTIVE_CONSUMER__ZERO_IS_ABOUT_THE_TARGET_UNDER_THIS_REGIME"

    out = {
        "schema": "fba-zero-target-diagnosis-v1",
        "date": "2026-12-29",
        "question": ("Did acetaldehyde and pyruvate return zero coupled designs because the 14-route "
                     "pool could not express the answer, or because the target is not growth-couplable "
                     "under this model and regime?"),
        "method": ("Enumerate every reaction carrying each target's cytosolic metabolite, classify it as "
                   "producer/consumer/inactive at the wild-type anaerobic flux distribution, and report "
                   "which active consumers the pool contained. No subsets are evaluated."),
        "wild_type_growth": round(wt_growth, 6),
        "pool_used_by_the_second_target_run": POOL,
        "verdict": verdict,
        "zero_targets_missing_consumers": zero_missing,
        "per_target": rows,
        "seconds": round(time.time() - t0, 1),
        "LIMITS": [
            "Consumer/producer is classified AT ONE flux distribution (wild-type anaerobic). A reaction "
            "inactive in the wild type can carry flux in a knockout strain, so 'inactive' here is not "
            "'irrelevant to any design' -- it is 'not competing in the unperturbed cell'.",
            "A pool containing every active consumer still does not guarantee a design exists; it only "
            "removes the pool as the explanation. Feasibility, redox balance and the growth floor are "
            "separate constraints this diagnosis does not test.",
            "Cytosolic metabolite only. A target whose secretion is limited by TRANSPORT rather than by "
            "cytosolic disposal would not be diagnosed correctly by this script.",
        ],
    }
    Path(ROOT / "wiki" / "fba_zero_target_diagnosis_2026-12-29.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8")

    print(f"VERDICT: {verdict}")
    print(f"wild-type anaerobic growth {wt_growth:.6f}   {out['seconds']}s\n")
    for rr in rows:
        if "error" in rr:
            print(f"  {rr['target']:7s} ERROR {rr['error']}")
            continue
        tag = "ZERO" if rr["target"] in ZERO_TARGETS else "worked"
        print(f"  {rr['target']:7s} [{tag}] touching={rr['n_reactions_touching']:3d} "
              f"active_consumers={rr['n_active_consumers']}  covered={len(rr['active_consumers_in_pool'])} "
              f"MISSING={len(rr['active_consumers_MISSING_from_pool'])}")
        for c in rr["active_consumers"][:6]:
            mark = "in-pool" if c["in_pool"] else "NOT-IN-POOL"
            print(f"            {c['rxn']:12s} flux={c['flux']:>12}  {mark}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
