"""Can `classify_member_direction` issue a decisive verdict it has not earned?

WHY THIS EXISTS. The direction disclosure shipped 2026-12-05 and a review pass the next day found
that it could return a decisive verdict about a member concentrating on NEITHER reference: the
separation rule was reached whenever both references were near OR neither was, and in the second
case it picked a winner from the RATIO of two large distances. "Relatively closer to" is not
"concentrates on". That mattered beyond the cell, because the open question on this arm was whether
the direction verdict should become a FIFTH GATING CHECK in the acceptance bar -- and a gate inherits
its classifier's false-positive window, so the question could not be answered while the window was
unmeasured.

This is the measurement. It sweeps a grid of (spread, centre) at a fixed absolute scale and, for
each cell, asks the structural question: WAS A DECISIVE VERDICT EARNED? A verdict is earned only when
at least one reference is near by at least one of the two nearness tests. The old rule is
reimplemented here as a REFERENCE IMPLEMENTATION so the before/after is measured on identical inputs
rather than argued -- it is not imported, because the shipped code no longer contains it.

HONEST SCOPE. This bounds ONE failure mode of ONE function on a synthetic grid. It says nothing about
whether the verdict is the RIGHT instrument for a gate, nothing about the bar's other checks, and
nothing about whether the frozen pre-registration should be amended -- that last is a user authority
call and this script does not touch `check_order`. A clean sweep removes an objection; it does not
make the case.

Read-only. No network, no GPU, seconds. Exit 0 always -- a report, not a gate.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from statistics import fmean, pstdev

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dna_decode.eval.panel_direction import (  # noqa: E402
    AMBIGUOUS_BETWEEN_REFERENCES,
    BETTER_IS_HIGHER,
    INVERTED_CONCENTRATES_ON_FORBIDDEN,
    MIN_SEPARATION_RATIO,
    NEAR_SD,
    ORIENTED,
    classify_member_direction,
)

SCHEMA = "panel-direction-decisiveness-sweep-v1"
OUT = ROOT / "wiki" / "panel_direction_decisiveness_sweep_2026-12-06.json"

#: Spreads spanning degenerate, near-degenerate, and wide. The 2026-12-05 scan used ONLY degenerate
#: draws, which is why it measured one branch and missed that the same hole existed at every spread.
SPREADS = (0.0, 1e-9, 1e-5, 1e-3, 3e-2, 2e-1)

#: The substrate's own references and absolute scale, from the committed K562 500 kb run.
EXPECTED = 0.0
FORBIDDEN = 0.2957587329344478
ABS_TOL = 0.007375794628790622


def _ramp(centre: float, spread: float, n: int = 200) -> list[float]:
    """Deterministic draws with a known centre and population sd. No RNG, so no seed to pin."""
    if spread == 0.0:
        return [centre] * n
    step = spread * 1.7320508075688772
    return [centre - step + (2.0 * step) * (i / (n - 1)) for i in range(n)]


def old_rule(centre: float, spread: float, expected: float, forbidden: float,
             near_sd: float = NEAR_SD,
             min_separation_ratio: float = MIN_SEPARATION_RATIO) -> str:
    """The PRE-FIX rule, reimplemented verbatim so the before/after is measured, not asserted.

    Faithful to `panel_direction.py` as of commit 07635660: no absolute test at all, and one `else`
    covering BOTH "both references near" and "neither near", with the separation ratio deciding in
    both. It is here only as a reference implementation; nothing in the package calls it.
    """
    raw_exp, raw_forb = abs(centre - expected), abs(centre - forbidden)
    if spread == 0.0:
        z_exp, z_forb = raw_exp, raw_forb
        near_exp, near_forb = raw_exp == 0.0, raw_forb == 0.0
    else:
        z_exp, z_forb = raw_exp / spread, raw_forb / spread
        near_exp, near_forb = z_exp <= near_sd, z_forb <= near_sd
    if near_forb and not near_exp:
        return INVERTED_CONCENTRATES_ON_FORBIDDEN
    if near_exp and not near_forb:
        return ORIENTED
    lo, hi = sorted((z_exp, z_forb))
    if lo == 0.0 or (hi / lo) < min_separation_ratio:
        return AMBIGUOUS_BETWEEN_REFERENCES
    return ORIENTED if z_exp < z_forb else INVERTED_CONCENTRATES_ON_FORBIDDEN


def was_earned(draws, expected: float, forbidden: float,
               abs_tol: float | None, near_sd: float = NEAR_SD) -> bool:
    """Is at least one reference near by at least one test? Computed INDEPENDENTLY of the classifier.

    Deliberately not a call into the thing under test: a guard that asks the classifier whether it
    was right is not a guard. This re-derives centre, spread and nearness from the DRAWS with its own
    arithmetic.

    IT TAKES THE DRAWS, NOT THE NOMINAL PARAMETERS, and the first version did the opposite -- which
    produced a false accusation against the classifier. `_ramp(centre, spread)` has a mean and a
    population sd only APPROXIMATELY equal to the centre and spread requested, so at a decision
    BOUNDARY the two arithmetic paths disagree: one grid cell came out at 2.9850 of the draws' actual
    spreads from the expected reference (earned, under the 3.0 threshold) while the nominal-parameter
    computation put it just over, and the sweep reported an unearned decisive verdict that was not
    one. The draws are the input the verdict is about, so the guard must measure THEM. Recomputing a
    check from a generator's requested parameters instead of its output is the trap.
    """
    vals = [float(v) for v in draws]
    centre = fmean(vals)
    spread = pstdev(vals)
    raw_exp, raw_forb = abs(centre - expected), abs(centre - forbidden)
    if spread == 0.0:
        sd_near = raw_exp == 0.0 or raw_forb == 0.0
    else:
        sd_near = min(raw_exp / spread, raw_forb / spread) <= near_sd
    abs_near = abs_tol is not None and min(raw_exp, raw_forb) <= abs_tol
    return bool(sd_near or abs_near)


def sweep(expected: float = EXPECTED, forbidden: float = FORBIDDEN,
          abs_tol: float | None = ABS_TOL, spreads=SPREADS,
          centre_step: float = 0.005, centre_max: float = 1.2) -> dict:
    """Grade every cell under both rules. Returns the record; writes nothing."""
    cells = 0
    new_decisive = 0
    new_unearned: list[dict] = []
    old_decisive = 0
    old_unearned: list[dict] = []
    far_but_decisive = 0
    boundary_sensitive = 0

    for spread in spreads:
        centre = 0.0
        while centre < centre_max:
            cells += 1
            draws = _ramp(centre, spread)
            earned = was_earned(draws, expected, forbidden, abs_tol)

            r = classify_member_direction(draws, expected=expected,
                                          forbidden=forbidden, orientation=BETTER_IS_HIGHER,
                                          abs_tol=abs_tol)
            if not r["spread_is_degenerate"] and abs(
                    min(r["sds_from_expected"], r["sds_from_forbidden"]) - NEAR_SD) < 0.05:
                boundary_sensitive += 1
            decisive = r["concentration"] in ("on_expected", "on_forbidden")
            if decisive:
                new_decisive += 1
                nearer = min(r["distance_from_expected"], r["distance_from_forbidden"])
                if abs_tol is not None and nearer > 10 * abs_tol:
                    far_but_decisive += 1
                if not earned:
                    new_unearned.append({"spread": spread, "centre": round(centre, 4),
                                         "verdict": r["verdict"],
                                         "concentration": r["concentration"]})

            ov = old_rule(fmean(draws), pstdev(draws), expected, forbidden)
            if ov != AMBIGUOUS_BETWEEN_REFERENCES:
                old_decisive += 1
                if not earned:
                    old_unearned.append({"spread": spread, "centre": round(centre, 4),
                                         "verdict": ov})
            centre += centre_step

    return {
        "schema": SCHEMA,
        "date": "2026-12-06",
        "question": ("can the shipped classifier issue a decisive verdict about a member that "
                     "concentrates on NEITHER reference?"),
        "grid": {"spreads": list(spreads), "centre_step": centre_step, "centre_max": centre_max,
                 "cells": cells, "draws_per_cell": 200},
        "references": {"expected": expected, "forbidden": forbidden, "abs_tol": abs_tol,
                       "near_sd": NEAR_SD, "min_separation_ratio": MIN_SEPARATION_RATIO,
                       "source": "the committed K562 500 kb run; abs_tol is its conditioning cost"},
        "shipped_rule": {
            "decisive": new_decisive,
            "unearned": len(new_unearned),
            "examples": new_unearned[:5],
        },
        "pre_fix_rule_reference_implementation": {
            "decisive": old_decisive,
            "unearned": len(old_unearned),
            "examples": old_unearned[:5],
            "note": ("reimplemented in this script, faithful to 07635660; the shipped package no "
                     "longer contains it, so the before/after is measured on identical inputs"),
        },
        "earned_means": ("at least one reference is near by at least one of the two nearness tests "
                         "(within near_sd of the draws' own spreads, OR within abs_tol in the "
                         "quantity's own units), re-derived from the raw numbers WITHOUT asking the "
                         "classifier -- a guard that asks the thing under test is not a guard"),
        "boundary_sensitive_cells": {
            "count": boundary_sensitive,
            "rule": "min(sds_from_expected, sds_from_forbidden) within 0.05 of near_sd",
            "note": ("the nearness threshold is a CLIFF, so a cell this close to it can flip on a "
                     "rounding hair -- which is how the first version of this sweep produced a false "
                     "accusation. Reported because anyone weighing a GATE should know the verdict is "
                     "knife-edge for some inputs, even though it is invariant for the real member"),
        },
        "decisive_while_far_from_the_nearer_reference": {
            "count": far_but_decisive,
            "threshold": "more than 10x abs_tol",
            "note": ("NOT a defect and NOT counted as unearned: these resolve through the sd arm, "
                     "whose whole purpose is to call a centre near a reference it is statistically "
                     "indistinguishable from. Reported because a reader weighing a GATE should see "
                     "that a decisive verdict does not imply a small absolute gap"),
        },
        "honest_limits": [
            "ONE failure mode of ONE function on a SYNTHETIC grid; not a validation of the verdict",
            "says nothing about whether the verdict is the right instrument for a gate",
            "does not touch the bar's check_order; amending a frozen pre-registration is a user call",
            "a clean sweep REMOVES AN OBJECTION to the gate question; it does not make the case",
        ],
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args(argv)

    rec = sweep()
    Path(args.out).write_text(json.dumps(rec, indent=1), encoding="utf-8")

    s, o = rec["shipped_rule"], rec["pre_fix_rule_reference_implementation"]
    print("   cells %d" % rec["grid"]["cells"])
    print("   pre-fix rule : %4d decisive, %4d UNEARNED" % (o["decisive"], o["unearned"]))
    print("   shipped rule : %4d decisive, %4d UNEARNED" % (s["decisive"], s["unearned"]))
    print("   decisive while >10x abs_tol from the nearer reference: %d (sd arm, by design)"
          % rec["decisive_while_far_from_the_nearer_reference"]["count"])
    print("   wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
