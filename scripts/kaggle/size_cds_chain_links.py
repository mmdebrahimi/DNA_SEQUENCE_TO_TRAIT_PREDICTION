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
    # A RESUMED LINK HAS NO RATE PROBE, and that refusal is what blocked sizing the continuation
    # (measured 2026-12-24 on glm-cds-chain-l3: rate_measured 0, trained 1, checkpoint 1). The probe
    # runs on the FIRST link only, so demanding it means this script can size the chain from link 1
    # and from nothing else -- including the most recent link, which is the one whose rate is most
    # relevant to what comes next.
    #
    # `link_visit_plan` carries exactly the pair the probe branch needs: the minute training began
    # and the cumulative step it resumed from. So a resumed link is derivable from its OWN notes,
    # and the two bases are kept DISTINGUISHABLE in the returned `basis` string rather than silently
    # merged -- the probe branch subtracts PROBE_STEPS because the probe's steps precede its t0,
    # while a resumed link's t0 precedes every step it takes and must NOT subtract them.
    plan_note = [s for s in steps if s.get("step") == "link_visit_plan" and s.get("arm") == arm]
    if rate_note and ck and trained:
        t0 = rate_note[0].get("at_min")
        t1 = ck[-1].get("at_min")
        done = trained[-1].get("steps_done")
        if None in (t0, t1, done) or t1 <= t0:
            raise SystemExit("REFUSE: cannot derive a wall-clock rate from at_min %r -> %r"
                             % (t0, t1))
        span_steps = done - PROBE_STEPS
        basis = ("minutes between rate_measured and chain_checkpoint_written over the steps "
                 "taken between them -- the same derivation the bar used for Arm A")
    elif plan_note and trained:
        t0 = plan_note[-1].get("at_min")
        t1 = trained[-1].get("at_min")
        done = trained[-1].get("steps_done")
        resume_step = plan_note[-1].get("resume_step")
        if None in (t0, t1, done, resume_step) or t1 <= t0:
            raise SystemExit("REFUSE: cannot derive a resumed-link rate from at_min %r -> %r with "
                             "resume_step %r" % (t0, t1, resume_step))
        span_steps = done - resume_step
        basis = ("RESUMED LINK: minutes between link_visit_plan and trained over the steps taken "
                 "between them. This link ran no rate probe, so probe_sec_per_step is null. The "
                 "probe's PROBE_STEPS are NOT subtracted here -- they precede this link entirely.")
    else:
        raise SystemExit(
            "REFUSE: cannot derive a rate for arm %r. A first link needs rate_measured + trained + "
            "chain_checkpoint_written (got %d/%d/%d); a RESUMED link needs link_visit_plan + "
            "trained (got %d/%d)."
            % (arm, len(rate_note), len(trained), len(ck), len(plan_note), len(trained)))
    if span_steps <= 0:
        raise SystemExit("REFUSE: the link took %d steps past the probe; nothing to measure"
                         % span_steps)
    sec = (t1 - t0) * 60.0 / span_steps
    return {"probe_sec_per_step": rate_note[0].get("sec_per_step") if rate_note else None,
            "wall_sec_per_step": round(sec, 4),
            "span_minutes": round(t1 - t0, 2), "span_steps": span_steps,
            "steps_done": done,
            "basis": basis}


def plan(from_step: int, sec: float, full: int = FULL, first_link: int = 2) -> dict:
    """Split the remaining schedule so the FINAL link, which also scores, is not the tight one.

    `full` is the ENDPOINT to reach. It defaults to the Arm B chain's frozen 88287, and a
    continuation past that endpoint passes its own -- the split arithmetic is identical, only the
    target differs. `first_link` numbers the emitted links so a continuation reads as 4 and 5
    rather than re-using 2 and 3.

    IT REFUSES ON A NON-POSITIVE REMAINDER, and that guard was earned by running it (2026-12-24):
    sizing glm-cds-chain-l3 -- which ENDS at 88287 -- against the default endpoint returned a
    confidently-formatted plan carrying `train_steps: -1`, `train_min: -0.0` and a bakeable
    `target: 88286`. Nothing in the output said it was meaningless, so a reader could have baked a
    target one step BELOW where the chain already stood. A plan with no work in it must refuse, not
    render.
    """
    remaining = full - from_step
    if remaining <= 0:
        raise SystemExit(
            "REFUSE: nothing to size -- this link already stands at step %d and the endpoint is %d "
            "(remaining %d). Pass --full with a LARGER endpoint to size a continuation past it; "
            "sizing against an endpoint already reached yields negative step counts that still "
            "render as a plan." % (from_step, full, remaining))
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
        link2_target = min(from_step + cap2, full - 1)
        l3_steps = full - link2_target
        links = [{"link": first_link, "target": link2_target, "scores": False,
                  "train_steps": link2_target - from_step,
                  "train_min": round((link2_target - from_step) * sec / 60.0, 1)},
                 {"link": first_link + 1, "target": full, "scores": True, "train_steps": l3_steps,
                  "train_min": round(l3_steps * sec / 60.0, 1)}]
        enough = True
    else:
        links = [{"link": first_link, "target": from_step + cap2, "scores": False, "train_steps": cap2,
                  "train_min": round(cap2 * sec / 60.0, 1)}]
        enough = False
    return {"remaining_steps": remaining, "links": links, "three_links_suffice": enough,
            "capacity_train_only_steps": cap2, "capacity_final_link_steps": cap3,
            "note": None if enough else
            "THE LINKS DO NOT REACH %d AT THIS RATE. Link %d is sized to its budget; re-run " % (full, first_link) + 
            "this after it to size the rest. The chain's endpoint is unchanged -- what changes is "
            "how many links reach it, and the bar's stall rule governs if a link adds nothing."}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--link", required=True)
    ap.add_argument("--arm", default="cond")
    ap.add_argument("--full", type=int, default=FULL,
                    help="endpoint to reach (default %d, the Arm B chain's frozen endpoint). A "
                         "continuation past it passes its own." % FULL)
    ap.add_argument("--first-link", type=int, default=2,
                    help="number the emitted links from here (default 2)")
    a = ap.parse_args()
    try:
        res = load(a.link)
        rate = measured_rate(res, a.arm)
    except SystemExit as exc:
        print(str(exc), file=sys.stderr)
        return 2
    out = {"record": "cds-chain-link-sizing", "source": a.link, "rate": rate,
           "plan": plan(rate["steps_done"], rate["wall_sec_per_step"],
                        full=a.full, first_link=a.first_link)}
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
