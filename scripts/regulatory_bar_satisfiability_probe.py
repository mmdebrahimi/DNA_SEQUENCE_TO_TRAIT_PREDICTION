"""Can the frozen regulatory acceptance bar ever return a SIGNAL verdict? Measured, not argued.

WHY THIS EXISTS. `wiki/regulatory_activity_acceptance_bar.json` declares four outcomes and a forecast
over them (`p_regulatory_signal` 0.5 / `p_no_conditioned_signal` 0.4 / `p_indeterminate` 0.1). Its
FIRST check, `panel_complete`, requires every one of five declared panel members to be present AND to
carry a usable conditioned figure. This probe asks the question nobody asked when the bar was ratified
on 2026-11-28: how many of those five CAN carry a figure?

The answer is three, and the two that cannot are unscorable for two DIFFERENT reasons -- only
ONE of which is permanent, a distinction that was wrong here until 2026-11-29:

  * `tissue_label_shuffled` -- the metric takes no tissue argument, so shuffling tissue labels cannot
    change its result. Recorded in `regulatory_baselines.UNREACHABLE_MEMBERS` on 2026-11-28, when a
    tissue axis was declined for want of a scored multi-tissue substrate. THAT REASON EXPIRED ON
    2026-11-29: one was measured (30 ENCODE tracks over 23 tissue terms,
    wiki/encode_rows_per_locus_2026-11-29.json). The blocker is now the missing metric argument --
    non-frozen code -- and not the data, so this member is unscorable TODAY but not permanently.
  * `mean_profile` -- `mean_profile_predictor` predicts every row by the mean of its own locus, so it
    is constant within each locus by construction and its within-locus residual is identically zero.
    `regulatory_association` refuses it as `UNSCORABLE_ZERO_VARIANCE_PREDICTOR` (a refusal added the
    SAME DAY the bar was ratified) and returns `within_locus: None`. This one is not input-absence but
    MATHEMATICAL impossibility -- no substrate could fix it.

So `panel_complete` fails on two members forever and `INDETERMINATE_PANEL_INCOMPLETE` is the
only outcome the CHECK_ORDER route can reach. `INDETERMINATE_GROUP_FLOOR` is separately reachable
through `score()`'s metric-status short-circuit (see `reachable_outcomes`), so **two of four outcomes
are reachable and BOTH are INDETERMINATE** -- neither `REGULATORY_SIGNAL` nor
`NO_CONDITIONED_SIGNAL` can be reached by any input, which is the sense in which the bar is
UNSATISFIABLE AS WRITTEN while its pins are intact. The bar's own forecast assigns the indeterminate
case **0.1** and 0.9 to the two it cannot reach.

NOT a claim that the bar is wrong, and NOT an edit: `panel_order` is a decision-bearing key of a
pre-registered bar, so changing it is a user authority call. This probe only measures the reachability
so the call is made on a number rather than on an impression.

Read-only. Imports the shipped modules, writes nothing but its own report to --out.
"""
from __future__ import annotations

import argparse
from datetime import date as _date
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

BAR_PATH = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"


def measure(bar: dict) -> dict:
    """Per-member scorability, measured THROUGH the shipped metric where a run is possible."""
    import numpy as np

    from dna_decode.eval.regulatory_baselines import UNREACHABLE_MEMBERS
    from dna_decode.eval.regulatory_metric import (
        mean_profile_predictor,
        regulatory_association,
    )

    rng = np.random.default_rng(0)
    loci = np.repeat(np.arange(6), 40)
    signal = rng.normal(0, 1, 240) + loci * 0.5

    members: dict[str, dict] = {}
    for member in bar["panel_order"]:
        if member in UNREACHABLE_MEMBERS:
            members[member] = {
                "scorable": False,
                "kind": "input-absent",
                "evidence": "regulatory_baselines.UNREACHABLE_MEMBERS: %s"
                % UNREACHABLE_MEMBERS[member],
            }
            continue
        if member == "mean_profile":
            # The one member whose unscorability is checkable by RUNNING it rather than by reading
            # a declaration. Run it through the real metric and report the real status.
            res = regulatory_association(signal, mean_profile_predictor(signal, loci), loci)
            scorable = res["within_locus"] is not None
            members[member] = {
                "scorable": scorable,
                "kind": None if scorable else "zero-variance-by-construction",
                "evidence": "regulatory_association -> status=%s within_locus=%r"
                % (res["status"], res["within_locus"]),
                "metric_refusal_reason": res.get("refusal_reason"),
            }
            continue
        members[member] = {
            "scorable": True,
            "kind": None,
            "evidence": "not in UNREACHABLE_MEMBERS and not constant-within-locus by construction",
        }
    return members


def reachable_outcomes(bar: dict, members: dict) -> list[str]:
    """Which of the bar's declared outcomes can the SCORER still reach?

    CORRECTED 2026-11-29 (pm), and the first version of this function was wrong in the flattering
    direction -- it read ONLY the bar's `check_order` and reported one reachable outcome where there
    are two. `score()` resolves a non-`SCORED` metric status through `_STATUS_TO_OUTCOME` and returns
    BEFORE it walks `check_order` at all, so every outcome a status maps to is reachable regardless of
    the completeness gate. Verified by one real call: a record with `status:
    UNSCORABLE_GROUP_FLOOR` returns `INDETERMINATE_GROUP_FLOOR` at `decided_at_check: metric_status`,
    with `panel_complete` never run -- which is also NOT the order the bar declares.

    So there are two reachability routes and the gate blocks only one of them:
      * the STATUS route (above check_order) -- unaffected by panel completeness;
      * the CHECK_ORDER route -- where `panel_complete` is first and fails whenever any declared
        member carries no figure, making every later check unreachable.
    Both are derived from the artifacts rather than hardcoded, for the reason the scorer derives its
    order: a hardcoded copy drifts.
    """
    import regulatory_arm_score as scorer

    # Route 1: statuses the scorer maps straight to an outcome, short-circuiting check_order.
    via_status = sorted({o for o in scorer._STATUS_TO_OUTCOME.values() if o in bar["outcomes"]})

    # Route 2: the check_order walk, which only a SCORED record reaches.
    order = [entry[0] for entry in bar["check_order"]]
    unscorable = [m for m, v in members.items() if not v["scorable"]]
    if "panel_complete" not in order or not unscorable:
        via_checks = sorted(bar["outcomes"])
    else:
        on_fail = bar["check_order"][order.index("panel_complete")][1]
        via_checks = [on_fail if isinstance(on_fail, str) else on_fail[1]]

    return sorted(set(via_status) | set(via_checks))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bar", default=str(BAR_PATH))
    ap.add_argument("--out", help="write the report here; omitted means print only")
    args = ap.parse_args(argv)

    bar = json.loads(Path(args.bar).read_text(encoding="utf-8"))
    members = measure(bar)
    reachable = reachable_outcomes(bar, members)
    unscorable = sorted(m for m, v in members.items() if not v["scorable"])
    forecast = bar.get("forecast") or {}

    report = {
        "record": "regulatory-bar-satisfiability-v1",
        "date": _date.today().isoformat(),   # RUN date, not the authoring date -- this probe is
        # re-runnable and has produced artifacts on 5 distinct dates, every one of which
        # previously claimed 2026-11-29 (fixed 2026-12-29).
        "question": "can the frozen bar's check_order reach any outcome other than INDETERMINATE?",
        "bar_panel_order": list(bar["panel_order"]),
        "members": members,
        "n_scorable": sum(1 for v in members.values() if v["scorable"]),
        "n_unscorable": len(unscorable),
        "unscorable_members": unscorable,
        "declared_outcomes": list(bar["outcomes"]),
        "reachable_outcomes": reachable,
        "unreachable_outcomes": [o for o in bar["outcomes"] if o not in reachable],
        # The question is NOT "is more than one outcome reachable" -- two INDETERMINATE outcomes are
        # reachable and neither is a verdict about regulatory signal. Satisfiability here means: can
        # the bar reach an outcome that ANSWERS its own question?
        "signal_outcomes": sorted(
            o for o in bar["outcomes"] if not o.startswith("INDETERMINATE")
        ),
        "reachable_signal_outcomes": sorted(
            o for o in reachable if not o.startswith("INDETERMINATE")
        ),
        "satisfiable_as_written": any(
            not o.startswith("INDETERMINATE") for o in reachable
        ),
        "forecast_mass_on_reachable_outcomes": (
            round(float(forecast.get("p_indeterminate", 0.0)), 4)
            if all(o.startswith("INDETERMINATE") for o in reachable)
            else None
        ),
        "honest_limits": [
            "This measures REACHABILITY of the bar's own outcomes, not whether the bar is correct. A "
            "bar that can only return INDETERMINATE is still a sound pre-registration; it is just "
            "not yet gradable to a signal verdict.",
            "AMENDED 2026-12-01: the two members that made this bar unsatisfiable are no longer "
            "in `panel_order`. mean_profile is RETIRED (constant within every locus by "
            "construction, so no substrate or metric argument revives it; its constraint is "
            "subsumed by the primary's own residualization), and tissue_label_shuffled is now "
            "CONDITIONAL on a substrate carrying 2+ cell types. This probe reads `panel_order` "
            "live, so it reports the amended panel; a run of it against the pre-amendment bar "
            "returns 3 of 5 scorable and INDETERMINATE-only reachability.",
            "The conditional member is OUT OF THIS PROBE'S SCOPE and its absence here is not "
            "evidence it is satisfied. It is enforced by the scorer at grade time, where it is "
            "required at 2+ cell types and still blocked by the metric having no tissue argument. "
            "So a multi-cell-type run remains ungradable even though this probe reports the bar "
            "satisfiable, which is a statement about the unconditional panel only.",
            "`forecast_mass_on_reachable_outcomes` is null BY DESIGN once a graded outcome is "
            "reachable: the field exists to quantify an INDETERMINATE-only bar against its own "
            "forecast. Null here means the bar is gradable, not that the figure was lost.",
            "`panel_order` is a decision-bearing key of a pre-registered bar. It was amended on "
            "2026-12-01 under delegated user authority, with the pre-amendment sha256 recorded in "
            "the bar; this probe still proposes no edit of its own.",
            "The third scorable member set (gc_content, kmer_ridge, locus_label_shuffled) is asserted "
            "from the declarations, not re-measured end-to-end here; "
            "tests/test_regulatory_baselines_contract.py already scores them through the metric.",
        ],
    }

    print("panel members declared : %d" % len(report["bar_panel_order"]))
    for m in report["bar_panel_order"]:
        v = members[m]
        print("  %-24s scorable=%-5s %s" % (m, v["scorable"], v["kind"] or ""))
    print("scorable               : %d of %d" % (report["n_scorable"], len(members)))
    print("reachable outcomes     : %s" % ", ".join(reachable))
    print("unreachable outcomes   : %s" % ", ".join(report["unreachable_outcomes"]))
    print("satisfiable as written : %s" % report["satisfiable_as_written"])
    print("reachable SIGNAL outcomes: %s"
          % (", ".join(report["reachable_signal_outcomes"]) or "NONE"))
    if report["forecast_mass_on_reachable_outcomes"] is not None:
        print("every reachable outcome is INDETERMINATE; the bar's OWN forecast assigns %.2f to that"
              % report["forecast_mass_on_reachable_outcomes"])
    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
