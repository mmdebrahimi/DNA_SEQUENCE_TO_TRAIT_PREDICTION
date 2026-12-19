#!/usr/bin/env python
"""Size the remaining chain links from a FINISHED link's own measured rate. Read-only.

WHY THIS IS NOT A FROZEN RECIPE. The Arm B bar pins link 1 at 6792 steps and the chain's endpoint at
88287, and its AMENDMENT_4 records in full why the middle split cannot be pinned with it: Arm A's
0.424 s/step is measured over 6792 steps on a warm GPU, and extrapolating it 13x assumes a constant
rate. So the endpoints are frozen and the SPLIT is measured -- link 1 reports the real rate over the
real chain, and links 2 and 3 are built from that.

THE RATE IT USES IS WALL-CLOCK, NOT THE PROBE'S. The kernel's 2-point rate probe runs on a cold GPU
and OVERSTATES: Arm A measured 0.665 s/step from the probe against 0.424 s/step from wall clock over
the same 6792 steps, a 57 percent difference. Sizing on the probe would cut the chain into six links
instead of three. The wall-clock rate is derived here the same way the bar derived Arm A's: the
minutes between the `rate_measured` note and this arm's `chain_checkpoint_written`, over the steps
actually taken between them.

  uv run python scripts/kaggle/size_cds_chain_links.py --link <pulled_dir_or_results.json>

It prints the --link-param lines to bake, and REFUSES to size anything from a stub run.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

FULL = 88287            # n_batches * EPOCHS = 29429 * 3; the schedule's own ceiling
TIME_BUDGET_MIN = 430.0 # the kernel's hard self-budget
PROBE_STEPS = 6
#: A training-only link may spend 0.92 of the budget on training (bar AMENDMENT_7). A link that also
#: scores must keep its grid's minutes back.
TRAIN_ONLY_FRACTION = 0.92
CELL_MIN = 4.33         # measured per-cell scoring cost from Arm A
STARTUP_MIN = 25.0      # corpus build + model load + preflight, with headroom


def load(spec: str) -> dict:
    p = Path(spec)
    if p.is_dir():
        hits = sorted(p.rglob("cds_cond_results.json"))
        if len(hits) != 1:
            raise SystemExit("REFUSE: %d results files under %s" % (len(hits), p))
        p = hits[0]
    return json.loads(p.read_text(encoding="utf-8"))


def measured_rate(res: dict, arm: str = "cond") -> dict:
    if res.get("dryrun_scope") is not None:
        raise SystemExit("REFUSE: this is a LOCAL STUB run. Its seconds-per-step describes a stub "
                         "model and sizing a GPU chain from it would be meaningless.")
    steps = [s for s in res.get("steps", [])]
    rate_note = [s for s in steps if s.get("step") == "rate_measured"]
    ck = [s for s in steps if s.get("step") == "chain_checkpoint_written" and s.get("arm") == arm]
    trained = [s for s in steps if s.get("step") == "trained" and s.get("arm") == arm]
    if not (rate_note and ck and trained):
        raise SystemExit("REFUSE: need rate_measured, trained and chain_checkpoint_written for arm "
                         "%r; got %d/%d/%d" % (arm, len(rate_note), len(trained), len(ck)))
    t0 = rate_note[0].get("at_min")
    t1 = ck[-1].get("at_min")
    done = trained[-1].get("steps_done")
    if None in (t0, t1, done) or t1 <= t0:
        raise SystemExit("REFUSE: cannot derive a wall-clock rate from at_min %r -> %r" % (t0, t1))
    # The probe's own steps are already done at `rate_measured`, so the span covers done - PROBE.
    span_steps = done - PROBE_STEPS
    if span_steps <= 0:
        raise SystemExit("REFUSE: the link took %d steps past the probe; nothing to measure"
                         % span_steps)
    sec = (t1 - t0) * 60.0 / span_steps
    return {"probe_sec_per_step": rate_note[0].get("sec_per_step"),
            "wall_sec_per_step": round(sec, 4),
            "span_minutes": round(t1 - t0, 2), "span_steps": span_steps,
            "steps_done": done,
            "basis": "minutes between rate_measured and chain_checkpoint_written over the steps "
                     "taken between them -- the same derivation the bar used for Arm A"}


def plan(from_step: int, sec: float) -> dict:
    """Split the remaining schedule so the FINAL link, which also scores, is not the tight one."""
    remaining = FULL - from_step
    train_only_min = TIME_BUDGET_MIN * TRAIN_ONLY_FRACTION - STARTUP_MIN
    # link 3 scores base + the conditioned arm = 20 cells.
    final_scoring_min = 20 * CELL_MIN
    final_train_min = TIME_BUDGET_MIN - final_scoring_min - STARTUP_MIN
    cap2 = int(train_only_min * 60.0 / sec)
    cap3 = int(final_train_min * 60.0 / sec)
    if cap2 + cap3 >= remaining:
        # Two links suffice. LOAD LINK 2 TO ITS CAPACITY and give link 3 the remainder, so the
        # SCORING link carries the most headroom -- a shortfall there costs the 20-cell grid, not
        # just steps, and the grid is what makes the duration contrast readable at all.
        # (An even split is the tempting alternative and it is worse: link 2 has the LARGER
        # capacity, because it spends none of its budget on scoring.)
        link2_target = min(from_step + cap2, FULL - 1)
        l3_steps = FULL - link2_target
        links = [{"link": 2, "target": link2_target, "scores": False,
                  "train_steps": link2_target - from_step,
                  "train_min": round((link2_target - from_step) * sec / 60.0, 1)},
                 {"link": 3, "target": FULL, "scores": True, "train_steps": l3_steps,
                  "train_min": round(l3_steps * sec / 60.0, 1)}]
        enough = True
    else:
        links = [{"link": 2, "target": from_step + cap2, "scores": False, "train_steps": cap2,
                  "train_min": round(cap2 * sec / 60.0, 1)}]
        enough = False
    return {"remaining_steps": remaining, "links": links, "three_links_suffice": enough,
            "capacity_train_only_steps": cap2, "capacity_final_link_steps": cap3,
            "note": None if enough else
            "THREE LINKS DO NOT REACH 88287 AT THIS RATE. Link 2 is sized to its budget; re-run "
            "this after it to size the rest. The chain's endpoint is unchanged -- what changes is "
            "how many links reach it, and the bar's stall rule governs if a link adds nothing."}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--link", required=True)
    ap.add_argument("--arm", default="cond")
    a = ap.parse_args()
    try:
        res = load(a.link)
        rate = measured_rate(res, a.arm)
    except SystemExit as exc:
        print(str(exc), file=sys.stderr)
        return 2
    out = {"record": "cds-chain-link-sizing", "source": a.link, "rate": rate,
           "plan": plan(rate["steps_done"], rate["wall_sec_per_step"])}
    print(json.dumps(out, indent=1))
    print("\n--- bake these ---")
    for L in out["plan"]["links"]:
        parts = ["--link-param CDS_RESUME_FROM=AUTO",
                 "--link-param CDS_LINK_TARGET_STEPS=%d" % L["target"],
                 "--link-param CDS_CHECKPOINT_OUT=/kaggle/working/chain_ck",
                 "--link-param CDS_LINK_ARMS=cond"]
        if not L["scores"]:
            parts.append("--link-param CDS_LINK_SCORE=none")
            parts.append("--link-param CDS_TRAIN_BUDGET_MIN=%d"
                         % int(TIME_BUDGET_MIN * TRAIN_ONLY_FRACTION))
        else:
            parts.append("--link-param CDS_TRAIN_BUDGET_MIN=%d"
                         % int(TIME_BUDGET_MIN - 20 * CELL_MIN - 10))
        print("link %d (target %d, ~%s min training):\n  %s\n"
              % (L["link"], L["target"], L["train_min"], " \\\n  ".join(parts)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
