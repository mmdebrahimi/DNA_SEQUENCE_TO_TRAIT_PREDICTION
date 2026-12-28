"""Does extending the competitor pool UPSTREAM put LDH_D back in hexanoate's pool?

THE REPAIR BEING TESTED, named by wiki/fba_derived_competitor_pool_2026-12-29.json and untested there:
"a competitor pool must extend UPSTREAM from the precursor, not only around and forward of it."

WHY HEXANOATE IS THE RIGHT TEST AND NOT AN ARBITRARY ONE. Its winning design is ALREADY MEASURED --
ACALD + ACKr + LDH_D, guaranteeing 3.91252 at growth 0.091548 under the hand-picked lactate pool -- and
the derived pool scored ZERO on it for an exactly diagnosed reason: LDH_D was absent. LDH_D competes for
PYRUVATE while hexanoate's precursor is acetyl-CoA, so a neighbourhood that walks forward from the
precursor reaches fatty-acid elongation and never reaches back. So "did the repair work" has a known
correct answer, which is rare.

WHY THIS IS A STRUCTURAL PROBE AND NOT A SEARCH. Whether LDH_D is IN the pool is a set-membership
question answerable in seconds. The 469-subset LP search costs ~66 s per target and is POINTLESS for any
configuration whose pool does not contain LDH_D, because the known design is then unreachable by
construction. Measure membership first; spend LP time only where the answer could change.

THE CONFOUND THIS AVOIDS. Adding upstream reactions AND raising the cap at once would make a recovery
uninterpretable -- either change alone could explain it. So the probe crosses the two factors: upstream
on/off against three caps. LDH_D carries exactly 0.0 wild-type flux, so it sits in the flux-ranking's
tail and a cap change alone could admit it; that is precisely why the factors must be separated.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from fba_derived_competitor_pool import COFACTORS, _base, _carbon_mets  # reuse, do not re-implement

TARGET = "hxa"
NEEDED = "LDH_D"          # the reaction whose absence explains the zero
CAPS = (14, 20, 26)


def neighbourhood(model, fluxes, target, *, upstream: bool):
    """The derived candidate set. `upstream=False` reproduces the shipped derivation exactly."""
    mid = f"{target}_c"
    tgt = model.metabolites.get_by_id(mid)
    producers = [r for r in tgt.reactions if not r.id.startswith("EX_") and r.metabolites[tgt] > 0]
    precursors = set()
    for r in producers:
        for met in _carbon_mets(r, exclude={target}):
            precursors.add(met)

    step1 = {r.id for met in precursors for r in met.reactions if not r.id.startswith("EX_")}
    step2 = set()
    pbases = {_base(m.id) for m in precursors}
    for rid in list(step1):
        r = model.reactions.get_by_id(rid)
        for met in _carbon_mets(r, exclude={target} | pbases):
            step2 |= {r2.id for r2 in met.reactions if not r2.id.startswith("EX_")}

    step_up = set()
    grand = set()
    if upstream:
        # Walk BACK: what makes the precursor, and what else competes for THAT carbon.
        for met in precursors:
            for r in met.reactions:
                if r.id.startswith("EX_") or r.metabolites[met] <= 0:
                    continue                      # only reactions PRODUCING the precursor
                for sub in _carbon_mets(r, exclude={target} | pbases):
                    grand.add(sub)
        for met in grand:
            step_up |= {r.id for r in met.reactions if not r.id.startswith("EX_")}

    cand = (step1 | step2 | step_up) - {r.id for r in producers}
    keep = []
    for rid in cand:
        r = model.reactions.get_by_id(rid)
        bases = {_base(m.id) for m in r.metabolites if _base(m.id) not in COFACTORS}
        if len(bases) <= 1:
            continue
        keep.append(rid)
    ranked = sorted(keep, key=lambda rid: -abs(float(fluxes.get(rid, 0.0))))
    return ranked, {"n_producers": len(producers),
                    "precursors": sorted(_base(m.id) for m in precursors),
                    "grand_precursors": sorted(_base(m.id) for m in grand),
                    "n_step1": len(step1), "n_step2": len(step2), "n_step_up": len(step_up),
                    "n_candidates": len(keep)}


def main() -> int:
    t0 = time.time()
    from dna_decode.fba.design import set_anaerobic
    from dna_decode.fba.model import load_model

    model = load_model()
    set_anaerobic(model)
    fluxes = model.optimize().fluxes

    cells, diags = [], {}
    for upstream in (False, True):
        ranked, dg = neighbourhood(model, fluxes, TARGET, upstream=upstream)
        diags["upstream" if upstream else "baseline"] = dg
        rank_of = (ranked.index(NEEDED) + 1) if NEEDED in ranked else None
        for cap in CAPS:
            pool = ranked[:cap]
            cells.append({"upstream": upstream, "cap": cap,
                          "n_candidates": len(ranked),
                          "LDH_D_in_candidate_set": NEEDED in ranked,
                          "LDH_D_rank_by_flux": rank_of,
                          "LDH_D_in_pool": NEEDED in pool,
                          "pool_head": pool[:8]})

    admits = [c for c in cells if c["LDH_D_in_pool"]]
    base_admits = [c for c in admits if not c["upstream"]]
    up_admits = [c for c in admits if c["upstream"]]
    if not admits:
        verdict = "NO_CONFIGURATION_ADMITS_LDH_D__THE_UPSTREAM_REPAIR_DOES_NOT_REACH_IT"
    elif up_admits and not base_admits:
        verdict = "UPSTREAM_IS_WHAT_ADMITS_IT__CAP_ALONE_DOES_NOT"
    elif base_admits and not up_admits:
        verdict = "CAP_ALONE_ADMITS_IT__UPSTREAM_IS_NOT_THE_MECHANISM"
    else:
        verdict = "BOTH_FACTORS_ADMIT_IT__CONFOUNDED_UNLESS_READ_PER_CELL"

    out = {"schema": "fba-upstream-pool-probe-v1", "date": "2026-12-29", "target": TARGET,
           "reaction_whose_absence_explained_the_zero": NEEDED,
           "repair_under_test": ("a competitor pool must extend UPSTREAM from the precursor, not only "
                                 "around and forward of it"),
           "why_structural_not_a_search": ("membership is answerable in seconds; the 469-subset LP search "
                                           "costs ~66 s and cannot change the answer for any pool that "
                                           "lacks LDH_D, because the known design is then unreachable"),
           "factorial_cells": cells, "derivation_diagnostics": diags, "verdict": verdict,
           "seconds": round(time.time() - t0, 1),
           "LIMITS": [
               "Membership is NECESSARY, not sufficient: a pool containing LDH_D may still return no "
               "design, because two sibling members must also be present and the subset must clear the "
               "growth floor. This probe gates the search; it does not predict its outcome.",
               "One target, one reaction. It tests the diagnosis for hexanoate, not the general rule.",
               "LDH_D carries exactly 0.0 wild-type flux, so its rank sits in the tie-block at the tail; "
               "its admission can therefore be sensitive to sort order among equal-flux candidates.",
           ]}
    Path(ROOT / "wiki" / "fba_upstream_pool_probe_2026-12-29.json").write_text(
        json.dumps(out, indent=2, default=str), encoding="utf-8")

    print("VERDICT: %s   (%ss)\n" % (verdict, out["seconds"]))
    for tag in ("baseline", "upstream"):
        d = diags[tag]
        print("  %-9s step1=%-4d step2=%-5d step_up=%-5d candidates=%d" % (
            tag, d["n_step1"], d["n_step2"], d["n_step_up"], d["n_candidates"]))
        print("            precursors=%s  grand=%s" % (d["precursors"][:6], d["grand_precursors"][:6]))
    print()
    for c in cells:
        print("  upstream=%-5s cap=%-3d  LDH_D in candidates=%-5s rank=%-5s IN POOL=%s" % (
            c["upstream"], c["cap"], c["LDH_D_in_candidate_set"], c["LDH_D_rank_by_flux"],
            c["LDH_D_in_pool"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
