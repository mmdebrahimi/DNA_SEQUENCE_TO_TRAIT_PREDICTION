"""Is REACH the SOLE gap that lost hexanoate, or only one of several?

Tests a claim this project published on 2026-12-29: that the derived two-step flux neighbourhood lost
hexanoate "only on REACH". Prediction registered in advance at
wiki/fba_reach_sufficiency_prediction_2026-12-29.json, falsifiers named there.

METHOD. Take hexanoate's DERIVED pool exactly as the derivation produced it, add the single reaction the
derivation provably could not reach (LDH_D, three steps upstream), and re-run the identical search. This
derives nothing -- it isolates sufficiency. The lactate control runs first and its recorded design must
reproduce, or nothing here is reportable.
"""
from __future__ import annotations

import itertools, json, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))

FLOOR, MAX_KO = 0.90, 3
CONTROL, CONTROL_MIN = "lac__D", 13.42495
RECORDED_HXA = {"min": 3.91252, "growth": 0.091548, "ko": {"ACALD", "ACKr", "LDH_D"}}
MISSING = "LDH_D"


def search(model, D, target, routes, fluxes, cap):
    tgt = D.resolve_target(model, target)
    wt = model.slim_optimize()
    info = D.build_candidate_pool(model, tgt, routes, growth_frac=FLOOR, level="reaction")
    lethal = set(info.get("lethal") or [])
    viable = [r for r in info["pool"] if r not in lethal]
    pool = sorted(viable, key=lambda r: -abs(float(fluxes.get(r, 0.0))))[:cap]
    bmn, _, _ = D.product_range_at_growth(model, tgt, FLOOR, wt)
    designs, n = [], 0
    for k in range(1, MAX_KO + 1):
        for combo in itertools.combinations(pool, k):
            n += 1
            d = D.evaluate_knockouts(model, tgt, list(combo), FLOOR, wt, level="reaction")
            if D.improves_on_baseline(d.min_product, bmn):
                designs.append(d)
    designs = D.rank_designs(designs)
    return {"target": target, "pool_size": len(pool), "pool": list(pool), "n_subsets_evaluated": n,
            "baseline_min_flux": round(bmn, 6), "n_designs": len(designs),
            "top_designs": [d.as_dict() for d in designs[:6]]}


def main() -> int:
    t0 = time.time()
    from dna_decode.fba import design as D
    from dna_decode.fba.model import load_model
    from fba_derived_competitor_pool import derive_pool

    model = load_model(); assert D.set_anaerobic(model)
    fluxes = model.optimize().fluxes
    out = {"schema": "fba-reach-sufficiency-v1", "date": "2026-12-29", "floor": FLOOR,
           "prediction": "wiki/fba_reach_sufficiency_prediction_2026-12-29.json"}

    cpool, _ = derive_pool(model, fluxes, CONTROL)
    c = search(model, D, CONTROL, cpool, fluxes, 14)
    repro = round(CONTROL_MIN, 5) in {round(d["min_product_flux"], 5) for d in c["top_designs"]}
    out["control"] = dict(c, reproduces_recorded_design=repro)
    print("CONTROL %s: designs=%d reproduces=%s" % (CONTROL, c["n_designs"], repro))
    if not repro:
        out["verdict"] = "REFUSED__CONTROL_DID_NOT_REPRODUCE"
        Path(ROOT / "wiki/fba_reach_sufficiency_2026-12-29.json").write_text(
            json.dumps(out, indent=2, default=str), encoding="utf-8")
        print("REFUSED: control broke; no hexanoate number is reportable"); return 3

    hpool, _ = derive_pool(model, fluxes, "hxa")
    base = search(model, D, "hxa", hpool, fluxes, 14)
    aug = search(model, D, "hxa", list(dict.fromkeys(list(base["pool"]) + [MISSING])), fluxes, 15)
    out["hxa_derived_pool_as_is"] = base
    out["hxa_derived_pool_plus_%s" % MISSING] = aug
    got = {round(d["min_product_flux"], 5) for d in aug["top_designs"]}
    recorded_back = round(RECORDED_HXA["min"], 5) in got
    out["recorded_design_returns"] = recorded_back
    out["MISSING_was_actually_added"] = MISSING in aug["pool"]

    if not out["MISSING_was_actually_added"]:
        out["verdict"] = "REFUSED__%s_DID_NOT_SURVIVE_INTO_THE_POOL" % MISSING
    elif aug["n_designs"] == 0:
        out["verdict"] = "FALSIFIED__REACH_IS_NOT_THE_SOLE_GAP"
    elif recorded_back:
        out["verdict"] = "REACH_IS_SUFFICIENT__RECORDED_DESIGN_RETURNS"
    else:
        out["verdict"] = "PARTIAL__DESIGNS_RETURN_BUT_NOT_THE_RECORDED_ONE"
    out["seconds"] = round(time.time() - t0, 1)
    Path(ROOT / "wiki/fba_reach_sufficiency_2026-12-29.json").write_text(
        json.dumps(out, indent=2, default=str), encoding="utf-8")
    print("hxa as-is      : pool=%d designs=%d" % (base["pool_size"], base["n_designs"]))
    print("hxa +%-9s: pool=%d designs=%d  added=%s  recorded_back=%s" % (
        MISSING, aug["pool_size"], aug["n_designs"], out["MISSING_was_actually_added"], recorded_back))
    for d in aug["top_designs"][:3]:
        print("     %s min=%s growth=%s" % (sorted(d["knockouts"]), d["min_product_flux"], d["growth_per_h"]))
    print("\nVERDICT: %s  (%ss)" % (out["verdict"], out["seconds"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
