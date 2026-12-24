#!/usr/bin/env python
"""Stage C: size N against the frozen bar, from the Stage B sd's UPPER bound.

    uv run python scripts/glm_cds_retrain_stage_c.py --self-check
    uv run python scripts/glm_cds_retrain_stage_c.py --sd 2.5082 --from-replicates 3

WRITTEN BEFORE ANY REPLICATE VALUE WAS READ, for the same reason Stage B was: a sizing rule authored
after seeing the sd is a sizing rule fitted to the sd. a1 was still RUNNING at commit time.

WHY IT EXISTS AS CODE AND NOT AS A TABLE. wiki/glm_cds_retrain_stage_spec_addendum_2026-12-24.json
already carries the forward table, but a table is a claim and this is the claim that may END the arm.
Anyone can re-derive the verdict here instead of trusting the figures in a JSON I wrote.

THE THREE PARAMETERS ARE FROZEN AND ARE NOT ARGUMENTS. The +/-3.00 equivalence bound is IMPORTED from
grade_cds_cond_arm_b.EQUIV_POINTS rather than restated, so it cannot drift from the grader that
enforces it. The 1.40x cushion and the cap of 20 are the spec's, declared before any N was computed
precisely so they could not be relaxed once the implied N was visible. There is deliberately no
--cushion, no --bound and no --cap flag: the spec's UNREACHABLE instruction is "do not buy a 1.0x
cushion, do not widen the equivalence bound, do not switch the unit from trajectory to seed", and a
flag is how that instruction gets quietly disobeyed.

THE UPPER BOUND IS THE POINT. sizing against the sd's POINT estimate at 2 df would under-size by
~4.4x. The spec says to size against the upper bound and gets the multiplier wrong (it says ~3.7x,
which is alpha=0.0704, not 95%); the closed form for chi2 on 2 df is -2*ln(1-alpha), giving 4.4154x
one-sided. ONE-SIDED is used because only the upper end is consumed, and because it is the LOOSER of
the two readings -- the one most favourable to the arm continuing. If even that says unreachable, the
verdict does not rest on having quietly chosen a conservative bound. `--two-sided` reports the
stricter 6.2847x reading alongside.

Exit 0 reachable at some N <= the cap / 1 UNREACHABLE / 2 input unusable / 3 self-check failed.
"""
from __future__ import annotations

import argparse
import importlib.util
import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
CUSHION = 1.40
CAP = 20
MIN_REPLICATES_FOR_AN_SD = 3


def _equiv_points() -> float:
    s = importlib.util.spec_from_file_location(
        "grade_cds_cond_arm_b", ROOT / "scripts" / "grade_cds_cond_arm_b.py")
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return float(m.EQUIV_POINTS)


def _stats():
    try:
        from scipy import stats
        return stats
    except Exception:
        raise SystemExit(
            "REFUSE: scipy is unavailable, and the t and chi2 quantiles this sizing needs have no "
            "adequate closed form past df=2. Approximating them would produce a confident N from a "
            "wrong quantile, which is worse than refusing.")


def sd_upper_multiplier(df: int, two_sided: bool = False) -> float:
    """s_upper = s * sqrt(df / chi2_lower_quantile). Closed form at df=2: chi2(2) is exponential."""
    if df < 1:
        raise SystemExit("REFUSE: df %d has no sd upper bound" % df)
    a = 0.025 if two_sided else 0.05
    q = -2.0 * math.log(1.0 - a) if df == 2 else float(_stats().chi2.ppf(a, df))
    return math.sqrt(df / q)


def half_width(sd_upper: float, N: int) -> float:
    """The two-sided 95% half-width of a mean of N TRAJECTORIES. df = N-1, never N*seeds-1."""
    return float(_stats().t.ppf(0.975, N - 1)) / math.sqrt(N) * sd_upper


def size(sd: float, from_replicates: int, two_sided: bool = False) -> dict:
    if from_replicates < MIN_REPLICATES_FOR_AN_SD:
        raise SystemExit(
            "REFUSE: an sd from %d replicate(s) is not a Stage B sd. Stage B refuses below %d for "
            "the same reason." % (from_replicates, MIN_REPLICATES_FOR_AN_SD))
    if not (sd > 0):
        raise SystemExit("REFUSE: sd must be > 0; Stage B refuses an exact 0 as non-independence")
    df = from_replicates - 1
    mult = sd_upper_multiplier(df, two_sided)
    sd_up = sd * mult
    target = _equiv_points() / CUSHION
    rows, reached = [], None
    for N in range(from_replicates, CAP + 1):
        hw = half_width(sd_up, N)
        rows.append({"N": N, "half_width": round(hw, 4), "clears": hw <= target})
        if hw <= target and reached is None:
            reached = N
    return {"sd_point": sd, "from_replicates": from_replicates, "df": df,
            "bound": "two-sided 95%" if two_sided else "one-sided 95%",
            "multiplier": round(mult, 4), "sd_upper": round(sd_up, 4),
            "equivalence_points": _equiv_points(), "cushion": CUSHION,
            "required_half_width": round(target, 4), "cap": CAP,
            "N_required": reached, "table": rows}


def render(r: dict) -> int:
    print("Stage C sizing -- against the UPPER bound of the Stage B sd, not its point estimate")
    print("  sd (point)          %.4f  from %d replicates, df %d"
          % (r["sd_point"], r["from_replicates"], r["df"]))
    print("  %-19s %.4fx  -> sd_upper %.4f" % (r["bound"], r["multiplier"], r["sd_upper"]))
    print("  bound +/-%.2f  cushion %.2fx  -> half-width must be <= %.4f"
          % (r["equivalence_points"], r["cushion"], r["required_half_width"]))
    print("  cap                 %d replicates" % r["cap"])
    print()
    for row in r["table"]:
        if row["N"] in (r["from_replicates"], r["cap"]) or row["clears"]:
            print("    N=%-3d half-width %7.4f  %s"
                  % (row["N"], row["half_width"], "CLEARS" if row["clears"] else ""))
    print()
    if r["N_required"] is None:
        print("UNREACHABLE at N <= %d." % r["cap"])
        print("Per the frozen spec this is REPORTED, not worked around: do NOT buy a 1.0x cushion, do")
        print("NOT widen the equivalence bound, do NOT switch the unit from trajectory to scoring seed.")
        print("An unreachable bound is a real finding about this substrate and is strictly more useful")
        print("than an underpowered number. The binding term is the %d-df uncertainty on the sd" % r["df"])
        print("(x%.4f), not the noise floor itself." % r["multiplier"])
        return 1
    # NAME THE ARM COUNT IN THE HEADLINE. half_width() is t(N-1)/sqrt(N)*sd_upper -- the
    # half-width of ONE arm's mean. The closing sentence below has always said a contrast
    # carries BOTH arms, but an unqualified "REACHABLE at N" was read (by its own author, one
    # tick after writing it) as sizing the CONTRAST. A prose disclaimer under a bare verdict
    # does not travel; the verdict has to carry its own scope.
    print("REACHABLE at N = %d replicates for ONE ARM'S MEAN (<= the cap of %d)."
          % (r["N_required"], r["cap"]))
    two = None
    for row in r["table"]:
        if row["half_width"] * math.sqrt(2.0) <= r["required_half_width"]:
            two = row["N"]
            break
    print("  An UNPAIRED two-arm CONTRAST has se = sd*sqrt(2/N), i.e. half-width x%.4f:"
          % math.sqrt(2.0))
    if two is None:
        print("    TWO-ARM contrast UNREACHABLE at N <= %d." % r["cap"])
    else:
        print("    TWO-ARM contrast reachable at N = %d (<= the cap of %d)." % (two, r["cap"]))
    print("  Which figure applies is a property of the DESIGN, not of this script:")
    print("    independent chains per depth -> the TWO-ARM figure, and Stage B's")
    print("      between-replicate LEVEL sd IS the matching variance component.")
    print("    one chain resumed to both depths -> the one-sample SHAPE is right, but its")
    print("      component is the within-chain CHANGE sd, which Stage B has NOT measured.")
    # MEASURED, not argued: arm_base_cds_s11.json is byte-identical across a1/a2/a3 (md5
    # 0efef3991fa8172f) while all three arm_finetuned files differ. A score-only base carries
    # NO training-trajectory variance, so a contrast against it has the floor on ONE arm only.
    print("    trained vs a SCORE-ONLY arm (e.g. base) -> the floor is on ONE arm only, so the")
    print("      one-arm figure is correct and the LEVEL sd is its component. Do NOT apply the")
    print("      two-arm figure blanket; it holds only where BOTH arms are trained.")
    # This line used to read "a duration or base contrast carries the floor on BOTH arms",
    # which the three design cases above now CONTRADICT: the base arm is score-only and was
    # measured to carry none. A closing sentence that disagrees with the lines above it is
    # worse than no sentence -- a reader trusts whichever they read last.
    print("This sizes the DESIGN. It is not a result, and running N replicates does not by itself")
    print("resolve any contrast -- read the three cases above and pick the one your design is.")
    return 0


def self_check() -> int:
    """Reproduce the addendum's published figures through this code path."""
    ok = True
    for df, two, want in ((2, False, 4.4154), (2, True, 6.2847)):
        got = sd_upper_multiplier(df, two)
        print("  df=%d %-10s %.4fx (addendum %.4fx)" % (df, "two-sided" if two else "one-sided", got, want))
        ok &= abs(got - want) < 1e-4   # tight: 5e-4 let a wrong 4th decimal through once
    target = _equiv_points() / CUSHION
    print("  required half-width %.4f (addendum 2.1429)" % target)
    ok &= abs(target - 2.1429) < 5e-4
    hw20 = half_width(1.0, 20)
    print("  t(19)/sqrt(20)      %.4f (addendum 0.4680)" % hw20)
    ok &= abs(hw20 - 0.4680) < 5e-4
    max_point = target / hw20 / 4.4151
    print("  max point sd at N=20, one-sided: %.4f (addendum 1.0370)" % max_point)
    ok &= abs(max_point - 1.0370) < 5e-4
    # The arm's only prior estimate must come back UNREACHABLE, or this check proves nothing.
    r = size(2.5082, 3)
    print("  sizing the sole prior estimate 2.5082 at n=3 -> N_required %r" % r["N_required"])
    ok &= r["N_required"] is None
    if not ok:
        print("SELF-CHECK FAILED: this code path does not reproduce the addendum's figures."); return 3
    print("self-check OK: multipliers, half-width and the UNREACHABLE verdict on 2.5082 all reproduce.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sd", type=float, help="the Stage B between-replicate sd (point estimate)")
    ap.add_argument("--from-replicates", type=int, default=3, help="n the sd was computed from")
    ap.add_argument("--two-sided", action="store_true",
                    help="use the stricter two-sided 95%% upper bound (6.2847x at df=2)")
    ap.add_argument("--from-stage-b", help="read the sd AND n from Stage B's --emit sidecar, so "
                                           "neither number is retyped")
    ap.add_argument("--self-check", action="store_true")
    a = ap.parse_args()
    if a.self_check:
        return self_check()
    sd, n = a.sd, a.from_replicates
    if a.from_stage_b:
        import json as _json
        sp = pathlib.Path(a.from_stage_b)
        if not sp.is_file():
            # The LIKELY cause, not a missing file in general: Stage B deliberately writes NO
            # sidecar when a replicate fails its preconditions, so an absent sidecar usually means
            # Stage B refused -- read ITS output, do not debug this script.
            raise SystemExit("REFUSE: no sidecar at %s. Stage B writes one only on a run that "
                             "PASSED preconditions and computed an sd, so an absent sidecar most "
                             "likely means Stage B REFUSED. Re-read Stage B's output: it names the "
                             "replicate and the precondition that failed." % a.from_stage_b)
        d = _json.loads(sp.read_text(encoding="utf-8"))
        for k in ("sd", "n_replicates", "skipped_preconditions"):
            if k not in d:
                raise SystemExit("REFUSE: %s has no %r -- that is not a Stage B sd sidecar, and "
                                 "sizing off an unknown file would invent a noise floor."
                                 % (a.from_stage_b, k))
        if d["skipped_preconditions"]:
            raise SystemExit("REFUSE: that sidecar was produced with --skip-preconditions, so its sd "
                             "is NOT reportable. Stage B says so in its own output; sizing off it "
                             "would launder an unreportable number into a budget.")
        if a.sd is not None and abs(a.sd - float(d["sd"])) > 1e-9:
            raise SystemExit("REFUSE: --sd %r disagrees with the sidecar's %r. One of them is stale; "
                             "guessing which would be the transcription error this flag exists to "
                             "remove." % (a.sd, d["sd"]))
        sd, n = float(d["sd"]), int(d["n_replicates"])
    if sd is None:
        raise SystemExit("REFUSE: pass --sd, or --from-stage-b <sidecar>, or --self-check")
    return render(size(sd, n, a.two_sided))


if __name__ == "__main__":
    sys.exit(main())
