#!/usr/bin/env python
"""Stage B of the retrain-variance arm: the between-replicate sd, and NOTHING else.

    uv run python scripts/glm_cds_retrain_stage_b.py --self-check
    uv run python scripts/glm_cds_retrain_stage_b.py \
        --replicate <a1_dir> --replicate <a2_dir> --replicate <a3_dir>

WRITTEN BEFORE ANY REPLICATE VALUE WAS READ. Committed while a1 is still running on Kaggle, a2 is a
reserved-but-unpushed slug and a3 does not exist. The frozen spec
(wiki/glm_cds_retrain_stage_spec_2026-12-23.json) requires exactly that, and its wording is the whole
design of this file: "the script prints the sd and nothing else -- no verdict, no comparison to the
3.00 equivalence bound, no 'is it enough'. A number plus a verdict invites reading the verdict."

SO IT DOES NOT PRINT THE PER-REPLICATE MEANS EITHER, and that is deliberate rather than terse. Those
means ARE the replicate values the blind window exists to protect; printing them would hand the
operator the three numbers while claiming the run was value-blind. The script sees them internally
because an sd cannot be computed otherwise -- the operator does not. Stage C needs only the sd.

THE UNIT IS THE TRAJECTORY. df = n-1 over REPLICATES. The ten scoring seeds inside one replicate are
ten reads of ONE training draw and buy no degrees of freedom; treating them as n=10 is the exact
error that produced the rejected 1.02x cushion. Seed 11 is the reconcile PIN and is EXCLUDED from the
primary mean, per the spec -- using the pin seed as a scored cell too would let the instrument check
and the measurement share a cell.

THE QUANTITY IS SETTLED BY REPRODUCTION, not by assumption. `--self-check` rebuilds the two published
figures through THIS code path: Arm A 4.4421 and link1 7.9893, the mean over seeds 7,11,13,17,19 of
per-seed codon percent-closed for arm `finetuned` on set `cds`. The finetuned-MINUS-base reading gives
-6.8805 and -3.3334 and is published nowhere, so the bare mean is the quantity. This check exists
because scripts/glm_seed_role_variance_v2.py records the failure verbatim: v1 "answered the right
question with the wrong geometry", every arm was off-geometry, and "because the comparison between
arms was the entire finding, the finding does not survive the correction."

NOTHING IS REIMPLEMENTED. The grid parse is build_cds_grid_from_arms.build_grid (which refuses a
summary file, because the kernel's own summary DROPS the ceiling that percent-closed divides by); the
cell lookup and percent-closed are grade_cds_cond_arm_b.cell / .percent_closed. Its SEEDS constant is
deliberately NOT imported -- that is the historical five, and silently inheriting it is how the wrong
geometry travels.

Exit 0 sd computed / 1 a precondition FAILED / 2 inputs unusable / 3 the self-check failed.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import pathlib
import statistics
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]

#: The frozen primary scored set. Seed 11 is ABSENT on purpose -- see the module docstring.
PRIMARY_SEEDS = (37, 41, 43, 47, 53, 59, 61, 67, 71, 73)
PIN_SEED = 11
ARM = "finetuned"
NATURAL_SET = "cds"
#: n=2 yields a "variance" that is just the pair's half-difference and invites reading it as a floor.
MIN_REPLICATES = 3
#: The historical pair, used ONLY by --self-check to reproduce two published numbers.
HISTORICAL_SEEDS = (7, 11, 13, 17, 19)
HISTORICAL = {
    "arm_A": (ROOT / "wiki" / "glm_cds_cond_matched_raw_grid_2026-12-13.json", 4.4421),
    "link1": (ROOT / "wiki" / "glm_cds_chain_link1_grid_2026-12-14.json", 7.9893),
}


def _load(name: str):
    s = importlib.util.spec_from_file_location(name, ROOT / "scripts" / (name + ".py"))
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def load_grid(path: pathlib.Path) -> dict:
    """A directory of arm_*.json, or a committed grid artifact whose cells live under 'grid'."""
    if path.is_dir():
        return _load("build_cds_grid_from_arms").build_grid(path)
    if not path.is_file():
        raise SystemExit("REFUSE: %s is neither a directory of arm files nor a grid artifact" % path)
    d = json.loads(path.read_text(encoding="utf-8"))
    grid = d.get("grid")
    if not isinstance(grid, dict) or not grid:
        raise SystemExit("REFUSE: %s carries no non-empty 'grid' object" % path)
    return grid


def trajectory_value(grid: dict, seeds=PRIMARY_SEEDS, arm: str = ARM) -> float:
    """ONE number per training draw: the mean over `seeds` of per-seed codon percent-closed.

    `cell` REFUSES a missing seed rather than averaging over whichever landed, so a replicate whose
    scoring grid was cut short by the budget can never be silently averaged over fewer cells and
    reported beside full ones.
    """
    g = _load("grade_cds_cond_arm_b")
    return statistics.fmean(g.percent_closed(g.cell(grid, arm, NATURAL_SET, s)) for s in seeds)


def between_replicate_sd(values: list[float]) -> dict:
    n = len(values)
    if n < MIN_REPLICATES:
        raise SystemExit(
            "REFUSE: %d replicate(s). Stage B needs at least %d. At n=2 the 'sd' is the pair's "
            "half-difference and would read as a noise floor measured on one pair -- which is the "
            "state this whole arm exists to leave." % (n, MIN_REPLICATES))
    sd = statistics.stdev(values)             # sample sd, df = n-1, over TRAJECTORIES
    if sd == 0.0:
        raise SystemExit(
            "REFUSE: the between-replicate sd is EXACTLY 0. Training is unseeded, so identical "
            "trajectory means are not a quiet result -- they mean the replicates are not independent "
            "draws (the same grid read twice, or a checkpoint reused). Diagnose before reporting.")
    return {"sd": sd, "n_replicates": n, "df": n - 1}


def check_preconditions(state_path: pathlib.Path) -> tuple[list[str], str | None]:
    """Delegate to the ONE blind reader. Never open these files a second way."""
    spec = importlib.util.spec_from_file_location(
        "retrain_preconditions", ROOT / "scripts" / "kaggle" / "retrain_preconditions.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    rows, top = m._rows_from_state(state_path)
    kept, _ = m.redact(rows)
    m.assert_no_value_leaked(kept)
    by = {}
    for r in kept:
        by.setdefault(r["step"], []).append(r)
    fails = []
    if top.get("status") != "COMPLETE":
        fails.append("%s: status %r, not COMPLETE" % (state_path.parent.name, top.get("status")))
    if top.get("link_shortfalls"):
        fails.append("%s: link_shortfalls non-empty -- budget expiry does NOT raise, so a short run "
                     "still files COMPLETE" % state_path.parent.name)
    if by.get("link_shortfall"):
        fails.append("%s: a link_shortfall note fired" % state_path.parent.name)
    tr = (by.get("trained") or [{}])[-1].get("steps_done")
    if tr is not None and int(tr) != 6792:
        fails.append("%s: steps_done %s != 6792" % (state_path.parent.name, tr))
    if not by.get("reconcile_passed"):
        fails.append("%s: no reconcile_passed note" % state_path.parent.name)
    dig = (by.get("chain_checkpoint_written") or [{}])[-1].get("trainable_digest")
    return fails, dig


def self_check() -> int:
    """Reproduce BOTH published figures through this exact code path, then their spread."""
    got = {}
    for name, (path, expect) in HISTORICAL.items():
        if not path.is_file():
            print("SELF-CHECK UNUSABLE: %s absent" % path); return 3
        v = trajectory_value(load_grid(path), seeds=HISTORICAL_SEEDS)
        got[name] = v
        if abs(v - expect) > 5e-4:
            print("SELF-CHECK FAILED: %s gives %.4f, published %.4f. The quantity this script "
                  "computes is NOT the one the record reports." % (name, v, expect))
            return 3
        print("  %-7s %.4f  (published %.4f)" % (name, v, expect))
    spread = abs(got["link1"] - got["arm_A"])
    pair_sd = spread / math.sqrt(2)
    print("  spread  %.4f   pair-sd %.4f" % (spread, pair_sd))
    if abs(spread - 3.5472) > 5e-4:
        print("SELF-CHECK FAILED: spread %.4f != 3.5472" % spread); return 3
    # The contrast reading must NOT reproduce them -- that is what makes the choice falsifiable.
    for name, (path, expect) in HISTORICAL.items():
        g = load_grid(path)
        diff = trajectory_value(g, HISTORICAL_SEEDS, ARM) - trajectory_value(g, HISTORICAL_SEEDS, "base")
        if abs(diff - expect) <= 5e-4:
            print("SELF-CHECK FAILED: the finetuned-MINUS-base reading ALSO reproduces %s, so this "
                  "check cannot tell the two definitions apart" % name)
            return 3
    print("self-check OK: the bare finetuned|cds codon mean reproduces both published figures and "
          "their 3.5472 spread; the minus-base reading reproduces neither.")
    print("NOTE: the published record reports 3.5493, which used the ROUNDED 4.44. 3.5472 is what "
          "the grids give. See wiki/glm_cds_retrain_stage_spec_addendum_2026-12-24.json.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicate", action="append", default=[],
                    help="a pulled replicate dir (arm_*.json + cds_cond_results.json). Repeatable.")
    ap.add_argument("--emit", help="write a machine-readable sd sidecar here, so Stage C reads the "
                                   "FULL-PRECISION sd instead of a human retyping a 4-dp print")
    ap.add_argument("--skip-preconditions", action="store_true",
                    help="compute the sd without the per-replicate precondition gate. Records "
                         "skipped_preconditions=true in the output; do NOT use for a reported sd.")
    ap.add_argument("--self-check", action="store_true")
    a = ap.parse_args()
    if a.self_check:
        return self_check()
    if not a.replicate:
        raise SystemExit("REFUSE: pass --replicate at least %d times, or --self-check" % MIN_REPLICATES)

    dirs = [pathlib.Path(r) for r in a.replicate]
    fails, seen = [], []
    if not a.skip_preconditions:
        for d in dirs:
            st = d / "cds_cond_results.json"
            if not st.is_file():
                raise SystemExit("REFUSE: %s has no cds_cond_results.json, so its preconditions "
                                 "cannot be checked. Pull it, or pass --skip-preconditions and "
                                 "accept that the sd is not reportable." % d)
            f, dig = check_preconditions(st)
            fails += f
            if dig:
                # key by the RESOLVED PATH, never the basename: two --replicate paths sharing a
                # basename collapsed into one dict entry, which made this guard UNDERCOUNT and miss
                # three identical digests entirely (measured on real a1 files, 2026-12-24).
                seen.append((str(d.resolve()), dig))
            else:
                fails.append("%s: no trainable_digest in its chain_checkpoint_written notes, so it "
                             "CANNOT be shown to be an independent draw. A missing digest is a "
                             "FAILURE, not an exemption -- skipping it silently would let the "
                             "uniqueness check pass over an empty set." % d.name)
        vals = [dig for _, dig in seen]
        print("Stage A -- trainable_digest per replicate (%d of %d readable):" % (len(vals), len(dirs)))
        for path, dig in seen:
            print("  %s  %s" % (dig, path))
        dupes = sorted({v for v in vals if vals.count(v) > 1})
        if dupes:
            fails.append("two replicates share a trainable_digest %r -- torch seeds from OS entropy "
                         "per process, so IDENTICAL adapters mean the replicates are not independent "
                         "draws, which is a STOP-AND-DIAGNOSE, not a quiet pass" % dupes)
    if fails:
        print("PRECONDITIONS FAILED (%d):" % len(fails))
        for f in fails:
            print("  - %s" % f)
        print("No sd is computed. A replicate that failed a precondition is not a replicate of this "
              "arm, and pooling it would put an unrelated run inside the noise floor.")
        return 1

    values = [trajectory_value(load_grid(d)) for d in dirs]
    out = between_replicate_sd(values)
    print("between-replicate sd = %.4f" % out["sd"])
    print("  n_replicates        %d" % out["n_replicates"])
    print("  seeds per replicate %d  %s" % (len(PRIMARY_SEEDS), list(PRIMARY_SEEDS)))
    print("  df (TRAJECTORIES)   %d" % out["df"])
    print("  pin seed %d EXCLUDED from the primary mean" % PIN_SEED)
    if a.skip_preconditions:
        print("  skipped_preconditions=TRUE -- this sd is NOT reportable")
    if a.emit:
        # Carries the sd, n and df ONLY. NOT the per-replicate means: those are the values the blind
        # window protects, and a sidecar is exactly the place a leak would go unnoticed.
        pathlib.Path(a.emit).write_text(json.dumps({
            "record": "stage-b between-replicate sd, full precision, for Stage C to read directly",
            "sd": out["sd"],
            "n_replicates": out["n_replicates"],
            "df": out["df"],
            "seeds_per_replicate": len(PRIMARY_SEEDS),
            "pin_seed_excluded": PIN_SEED,
            "skipped_preconditions": bool(a.skip_preconditions),
            "replicates": [str(d.resolve()) for d in dirs],
            "trainable_digests": [dig for _, dig in seen],
            "why": "a 4-dp print retyped by hand is how 4.41539644 became 4.4151 on 2026-12-24",
        }, indent=2) + "\n", encoding="utf-8")
        print("  sd sidecar -> %s" % a.emit)
    print()
    print("No verdict here BY DESIGN. Stage C sizes N from this sd against its own upper bound; the "
          "per-replicate means are deliberately not printed, because they are the values the blind "
          "window protects.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
