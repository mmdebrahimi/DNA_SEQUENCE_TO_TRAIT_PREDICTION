"""Does the restricted-pool designer produce a growth-coupled design for a target OTHER than D-lactate?

THE QUESTION. `wiki/fba_design_restricted_pool_2026-11-19.json` is the project's one demonstrated
step-2 result -- name a trait, get the genome edits -- and its own honest_limits name "ONE target"
first. `wiki/fba_target_coupling_screen_2026-12-29.json` then measured that the two targets intuition
reaches for are DEGENERATE (ethanol and succinate are already obligatory in the wild type, so a design
must beat a large baseline rather than create coupling from nothing) and identified the LIKE-FOR-LIKE
candidates: products sitting at D-lactate's near-zero baseline with real headroom -- acetaldehyde
(0.0000 / 3.6280), pyruvate (0.0000 / 2.4187) and hexanoate (0.0000 / 1.8140) at a 0.90 floor.

THE POOL IS NOT TRANSFERABLE VERBATIM, and that is the substance of the test. The recorded pool is the
set of COMPETING fermentation routes that drain carbon away from D-lactate, with `LDH_D` -- the
lactate PRODUCER -- deliberately excluded, because deleting the producer cannot help. For acetaldehyde
`ACALD` IS the producer, so the same list would delete the thing being asked for. Rather than
hand-picking a pool per target (the artifact's own caution: "a pool is a hypothesis too"), this passes
the UNION of mixed-acid routes as `routes` and asks `build_candidate_pool` to drop whatever is
product-essential FOR THAT TARGET.

MEASURED 2026-12-29: IT DROPPED NOTHING. pool_size came back 14 -- the full union -- for all four
targets, so the search ran over a FIXED pool, not an adapted one. That is correct behaviour rather
than a defect: the role test asks what a deletion DOES at the mutant's own growth ceiling, and
iML1515 carries redundant routes (LDH_D2, L_LACD2, L_LACD3 beside LDH_D), so no single deletion makes
any of these products unmakeable. The consequence is that each target's own producer stays in its
pool. That cannot manufacture a false positive -- such a design scores zero and `improves_on_baseline`
filters it -- but do not describe this search as per-target-adapted.

THE CONTROL IS A HARD GATE, not a courtesy. The producing script for the D-lactate result no longer
exists in the repo -- only its artifact -- so this harness is a RE-IMPLEMENTATION, and a null result
from a re-implementation is uninterpretable until it reproduces the known positive. D-lactate is
therefore searched FIRST and the run REFUSES to report any new target unless the recorded design
(`PTAr + ACALD + PFL`, min flux 13.42495) comes back. A re-implemented harness is gated against its
runner before it is believed.

EXHAUSTIVE, not the bounded heuristic. `find_coupled_designs` searches pairs over the top 40 singles
and triples over the top 18, which its own docstring calls a bounded heuristic. The recorded result
is stamped `exhaustive_over_the_pool`, and the mechanism it demonstrated is that a PRE-RANKED
shortlist cannot find a combination whose members are individually unremarkable -- `PFL` scores
exactly 0.0 alone and sits in every top design. So this enumerates every subset of size <= 3 over the
pool directly, via `evaluate_knockouts` + `improves_on_baseline`.

Measured cost: 60.2 ms per warm evaluation, so 377 subsets is 22.7 s -- seconds-range, local-safe.
Needs the `fba` extra (cobra) and iML1515. Touches no shipped surface.
"""
from __future__ import annotations

import argparse
import itertools
import json
import time

# The UNION of mixed-acid fermentation routes: the 13 recorded in the D-lactate artifact PLUS LDH_D,
# the D-lactate producer it excluded. build_candidate_pool drops the product-essential ones per target.
ROUTES = ["PFL", "ALCD2x", "ACALD", "FRD2", "FRD3", "ACKr", "PTAr", "PTA2", "POX", "MGSA",
          "LDH_D2", "L_LACD2", "L_LACD3", "LDH_D"]
CONTROL_TARGET = "lac__D"
CONTROL_KNOCKOUTS = {"PTAr", "ACALD", "PFL"}
CONTROL_MIN_FLUX = 13.42495
NEW_TARGETS = ["acald", "pyr", "hxa"]
MAX_KO = 3


def search(model, D, target: str, growth_frac: float, max_ko: int = MAX_KO) -> dict:
    """Exhaustive subsets of size 1..max_ko over the target's own pool. Returns designs + audit."""
    rxn = D.resolve_target(model, target)
    try:
        pool_info = D.build_candidate_pool(model, rxn, ROUTES, growth_frac=growth_frac,
                                           level="reaction")
    except ValueError as exc:                      # a REFUSAL is data, not a crash
        return {"target": target, "refused": str(exc)[:240]}
    pool = pool_info["pool"]
    base = D.evaluate_knockouts(model, rxn, [], growth_frac, None, "reaction") \
        if False else None
    # baseline: wild type under the same floor convention (its own max == wt max)
    wt_max = model.slim_optimize()
    bmn, bmx, bgr = D.product_range_at_growth(model, rxn, growth_frac, wt_max)
    baseline_min = 0.0 if (bmn is None or bmn != bmn) else bmn

    designs, n = [], 0
    for k in range(1, max_ko + 1):
        for combo in itertools.combinations(pool, k):
            n += 1
            d = D.evaluate_knockouts(model, rxn, list(combo), growth_frac, wt_max, "reaction")
            if d.coupling == "OBLIGATORY" and D.improves_on_baseline(d.min_product, baseline_min):
                designs.append(d)
    designs = D.rank_designs(designs)
    return {"target": target, "exchange": rxn.id, "pool": pool, "pool_size": len(pool),
            "pool_excluded": {k: v for k, v in pool_info.items() if k != "pool"},
            "growth_frac": growth_frac, "baseline_min_flux": round(baseline_min, 6),
            "baseline_max_flux": round(0.0 if bmx is None else bmx, 6),
            "n_subsets_evaluated": n, "exhaustive_over_the_pool": True,
            "n_coupled_designs_beating_baseline": len(designs),
            "top_designs": [d.as_dict() for d in designs[:5]]}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="wiki/fba_design_second_target_2026-12-29.json")
    ap.add_argument("--targets", default=",".join(NEW_TARGETS),
                    help="comma-separated target metabolites; the CONTROL GATE is unaffected, so a "
                         "run on different targets is still only reportable if lac__D reproduces")
    a = ap.parse_args(argv)

    from dna_decode.fba import design as D
    from dna_decode.fba.model import load_model

    t0 = time.time()
    model = load_model()
    assert D.set_anaerobic(model), "set_anaerobic could not close oxygen"

    # --- CONTROL FIRST. Try both plausible floors; the one that reproduces is the one to use. ---
    control, used_floor, attempts = None, None, []
    # 0.90 FIRST: measured 2026-12-29 as the floor that reproduces the recorded 13.42495 exactly
    # (0.75 -> 7.22079, 0.90 -> 13.42495, 0.95 -> 15.49300, 0.99 -> 17.14744, all at growth 0.115583).
    for fl in (0.90, 0.99):
        res = search(model, D, CONTROL_TARGET, fl)
        hit = [d for d in res.get("top_designs", [])
               if set(d["knockouts"]) == CONTROL_KNOCKOUTS
               and abs(d["min_product_flux"] - CONTROL_MIN_FLUX) < 0.01]
        res["reproduces_recorded_design"] = bool(hit)
        res["recorded_design_sought"] = {"knockouts": sorted(CONTROL_KNOCKOUTS),
                                         "min_product_flux": CONTROL_MIN_FLUX}
        # DEFECT FIXED 2026-12-29: this read `if hit and control is None` with an `elif control is
        # None` fallback that kept the last attempt "for the record". The first floor tried (0.99)
        # misses, so the fallback FILLED the slot; when 0.90 then matched exactly, `control is None`
        # was already False and the SUCCESS WAS DISCARDED. The gate refused a harness that does
        # reproduce. A false refusal is the safe direction, but the fallback must never outrank a hit.
        if hit:
            control, used_floor = res, fl
            break
        attempts.append(res)
    if control is None and attempts:
        control = attempts[-1]                      # only now is "last attempt" the right record


    out = {"schema": "fba-design-second-target-v1", "date": "2026-12-29",
           "question": ("does the restricted-pool designer produce a growth-coupled design for a "
                        "target other than D-lactate?"),
           "model": "iML1515", "regime": "anaerobic", "routes_union": ROUTES,
           "control": control, "floor_that_reproduced": used_floor}

    if not control.get("reproduces_recorded_design"):
        out["verdict"] = "REFUSED__CONTROL_DID_NOT_REPRODUCE"
        out["why_refused"] = (
            "The producing script for wiki/fba_design_restricted_pool_2026-11-19.json is absent from "
            "the repo, so this harness is a RE-IMPLEMENTATION. It did not return the recorded design "
            "(PTAr+ACALD+PFL at min flux 13.42495) at either floor tried. A null on a NEW target from "
            "an unvalidated harness cannot be told apart from a harness defect, so no new-target "
            "result is reported. Fix the harness against the known positive first.")
        with open(a.out, "w") as fh:
            json.dump(out, fh, indent=2)
        print(json.dumps(out, indent=2)[:2600])
        return 3

    targets = [s for s in a.targets.split(",") if s]
    out["new_targets"] = [search(model, D, t, used_floor) for t in targets]
    found = [r for r in out["new_targets"] if r.get("n_coupled_designs_beating_baseline", 0) > 0]
    out["verdict"] = ("GENERALISES__%d_of_%d_new_targets_yield_a_coupled_design"
                      % (len(found), len(targets)) if found
                      else "NO_DESIGN_FOUND_FOR_ANY_NEW_TARGET_OVER_THIS_POOL")
    out["seconds"] = round(time.time() - t0, 1)
    out["HONEST_LIMITS"] = [
        "ONE model, ONE carbon source (the model's default glucose M9), ONE regime (anaerobic), ONE "
        "growth floor -- the same four limits the D-lactate artifact carries.",
        "Exhaustive over THIS POOL, never over the model. A pool is a hypothesis; a null here bounds "
        "the pool, not the target.",
        "Reaction-level knockouts are not always realisable by deleting genes.",
        "STOICHIOMETRIC prediction and a hypothesis for the bench, never a validated strain: no "
        "regulation, no kinetics, no toxicity, no burden, no constructibility."]
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=2)
    slim = {k: v for k, v in out.items() if k not in ("control", "new_targets")}
    print(json.dumps(slim, indent=2)[:1200])
    print(f"\nCONTROL lac__D @floor {used_floor}: reproduces={control['reproduces_recorded_design']} "
          f"pool={control['pool_size']} subsets={control['n_subsets_evaluated']} "
          f"designs={control['n_coupled_designs_beating_baseline']}")
    for r in out["new_targets"]:
        if "refused" in r:
            print(f"  {r['target']:7s} REFUSED: {r['refused'][:100]}")
        else:
            print(f"  {r['target']:7s} pool={r['pool_size']:2d} subsets={r['n_subsets_evaluated']:4d} "
                  f"baseline={r['baseline_min_flux']:8.4f} designs={r['n_coupled_designs_beating_baseline']:3d}"
                  + (f"  best={r['top_designs'][0]['knockouts']} min={r['top_designs'][0]['min_product_flux']:.4f}"
                     if r["top_designs"] else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
