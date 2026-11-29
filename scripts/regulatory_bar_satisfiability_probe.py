"""Can the frozen regulatory acceptance bar ever return a SIGNAL verdict? Measured, not argued.

WHY THIS EXISTS. `wiki/regulatory_activity_acceptance_bar.json` declares four outcomes and a forecast
over them (`p_regulatory_signal` 0.5 / `p_no_conditioned_signal` 0.4 / `p_indeterminate` 0.1). Its
FIRST check, `panel_complete`, requires every one of five declared panel members to be present AND to
carry a usable conditioned figure. This probe asks the question nobody asked when the bar was ratified
on 2026-11-28: how many of those five CAN carry a figure?

The answer is three, and the two that cannot are unscorable for two DIFFERENT and permanent reasons:

  * `tissue_label_shuffled` -- the metric takes no tissue argument, so shuffling tissue labels cannot
    change its result. Recorded in `regulatory_baselines.UNREACHABLE_MEMBERS` on 2026-11-28, when a
    tissue axis was deliberately declined for want of a scored multi-tissue substrate. The baseline's
    INPUT does not exist here.
  * `mean_profile` -- `mean_profile_predictor` predicts every row by the mean of its own locus, so it
    is constant within each locus by construction and its within-locus residual is identically zero.
    `regulatory_association` refuses it as `UNSCORABLE_ZERO_VARIANCE_PREDICTOR` (a refusal added the
    SAME DAY the bar was ratified) and returns `within_locus: None`. This one is not input-absence but
    MATHEMATICAL impossibility -- no substrate could fix it.

So `panel_complete` fails on two members forever, and the only reachable outcome is
`INDETERMINATE_PANEL_INCOMPLETE`. The bar's own forecast assigns that outcome **0.1**, and 0.9 to
outcomes it cannot reach. The pins are intact and the bar is UNSATISFIABLE AS WRITTEN.

NOT a claim that the bar is wrong, and NOT an edit: `panel_order` is a decision-bearing key of a
pre-registered bar, so changing it is a user authority call. This probe only measures the reachability
so the call is made on a number rather than on an impression.

Read-only. Imports the shipped modules, writes nothing but its own report to --out.
"""
from __future__ import annotations

import argparse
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
    """Which of the bar's declared outcomes can its OWN check_order still reach?

    `panel_complete` is first and fails whenever any declared member carries no figure, so an
    unscorable member makes every later check unreachable. Derived from the bar's check_order rather
    than hardcoded, for the same reason the scorer derives it: a hardcoded order drifts.
    """
    order = [entry[0] for entry in bar["check_order"]]
    if "panel_complete" not in order:
        return sorted(bar["outcomes"])  # no completeness gate -> nothing is blocked by it
    unscorable = [m for m, v in members.items() if not v["scorable"]]
    if not unscorable:
        return sorted(bar["outcomes"])
    first = order.index("panel_complete")
    on_fail = bar["check_order"][first][1]
    return [on_fail if isinstance(on_fail, str) else on_fail[1]]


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
        "date": "2026-11-29",
        "question": "can the frozen bar's check_order reach any outcome other than INDETERMINATE?",
        "bar_panel_order": list(bar["panel_order"]),
        "members": members,
        "n_scorable": sum(1 for v in members.values() if v["scorable"]),
        "n_unscorable": len(unscorable),
        "unscorable_members": unscorable,
        "declared_outcomes": list(bar["outcomes"]),
        "reachable_outcomes": reachable,
        "unreachable_outcomes": [o for o in bar["outcomes"] if o not in reachable],
        "satisfiable_as_written": len(reachable) > 1,
        "forecast_mass_on_reachable_outcomes": (
            round(float(forecast.get("p_indeterminate", 0.0)), 4)
            if reachable == ["INDETERMINATE_PANEL_INCOMPLETE"]
            else None
        ),
        "honest_limits": [
            "This measures REACHABILITY of the bar's own outcomes, not whether the bar is correct. A "
            "bar that can only return INDETERMINATE is still a sound pre-registration; it is just "
            "not yet gradable to a signal verdict.",
            "The two unscorable members fail for DIFFERENT reasons and only one could ever be fixed "
            "by data: tissue_label_shuffled needs a tissue axis and a multi-tissue substrate, while "
            "mean_profile is constant within every locus by construction and no substrate changes "
            "that.",
            "`panel_order` is a decision-bearing key of a pre-registered bar, asserted byte-identical "
            "by tests/test_regulatory_arm_score.py. Changing it is a USER AUTHORITY call and this "
            "probe deliberately proposes no edit.",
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
    if report["forecast_mass_on_reachable_outcomes"] is not None:
        print("the bar's OWN forecast assigns %.2f to the only reachable outcome"
              % report["forecast_mass_on_reachable_outcomes"])
    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
