"""Re-derive every number in wiki/glm_cds_duration_power_rootcause_2026-12-15.json from the grids.

Read-only, offline, CPU-only, no torch. The point of this script is that the root-cause memo's
arithmetic is recomputable from the three committed raw grids alone, so a later reader does not
have to trust the memo's prose.

WHY THIS EXISTS: the Arm B duration arm returned INDETERMINATE_UNDERPOWERED after a 4.69 h paid run.
Two wrong root causes were published before this one. (1) The retrospective blamed the variance
COMPONENT; it was correct -- the contrast is within ONE trajectory, so scoring-seed spread is the right
component. (2) A first draft claimed no power calculation was done; also false -- the base bar has a
REACHABILITY_CHECKED_AGAINST_ARM_A_AS_PILOT_DATA section with three MDEs, and AMENDMENT_1 explicitly
compares the CI half-width against its equivalence bound. The real defect is the MARGIN: the bound was
set "just above what the design can resolve" (3.00 vs a half-width of 2.5684, a 14% cushion tolerating a
1.17x pilot error) from a pilot sd measured on a contrast whose second arm is DEGENERATE. The realised
sd was 3.27x the pilot. This script recomputes all of it, including the cushion ratio.
"""
from __future__ import annotations

import json
import math
import statistics as st
import sys
from pathlib import Path

WIKI = Path(__file__).resolve().parent.parent / "wiki"
ARM_A = WIKI / "glm_cds_cond_matched_raw_grid_2026-12-13.json"
LINK1 = WIKI / "glm_cds_chain_link1_grid_2026-12-14.json"
LINK3 = WIKI / "glm_cds_cond_l3_raw_grid_2026-12-15.json"

SEEDS = (7, 11, 13, 17, 19)
MODE = "codon"
T_CRIT_DF4 = 2.776          # the bar's own threshold, df=4
EQUIV_POINTS = 3.00         # the bar's own equivalence bound
# Scoring geometry, read from scripts/kaggle/glm_cds_cond_link3_kernel.py:
#   LIMIT_NATURAL = 1200, N_GEN = 120, and falsifier.heldout_auroc splits the COMBINED set 50/50.
N_NATURAL_SCORED, N_GEN_SCORED = 600, 60


def percent_closed(e: dict) -> float:
    """The grader's formula, copied not re-derived (scripts/grade_cds_cond_arm_b.py:57)."""
    denom = e["null"] - e["ceiling"]
    if denom == 0:
        raise SystemExit("REFUSE: null equals ceiling, so percent-closed has no denominator")
    return (e["null"] - e["model"]) / denom * 100.0


def load(path: Path) -> dict:
    if not path.exists():
        raise SystemExit("REFUSE: missing grid %s. This audit recomputes from committed grids "
                         "only; it does not reconstruct them." % path)
    return json.loads(path.read_text(encoding="utf-8"))["grid"]


def arm_series(grid: dict, arm: str, natural_set: str = "cds") -> list[float]:
    out = []
    for s in SEEDS:
        key = "%s|%s|%d" % (arm, natural_set, s)
        if key not in grid:
            raise SystemExit("REFUSE: grid has no cell %r. Grading a partial grid would report a "
                             "contrast computed on whichever seeds happened to land." % key)
        out.append(percent_closed(grid[key][MODE]))
    return out


def paired(x: list[float], y: list[float]) -> dict:
    """Paired statistics on per-seed differences, using the BAR'S spread definition (sd/sqrt(n))."""
    if len(x) != len(y):
        raise SystemExit("REFUSE: unpaired series (%d vs %d)" % (len(x), len(y)))
    d = [a - b for a, b in zip(x, y)]
    n = len(d)
    mean = st.mean(d)
    sd = st.stdev(d)
    se = sd / math.sqrt(n)
    return {"per_seed": [round(v, 4) for v in d], "n": n, "mean": mean, "sd": sd, "se": se,
            "t": (mean / se if se else float("nan")), "mde_at_this_n": T_CRIT_DF4 * se,
            "signs_agree": len({v > 0 for v in d}) == 1}


def seeds_needed(sd: float, bound: float = EQUIV_POINTS, cap: int = 400) -> int | None:
    """Smallest n whose two-sided 95% MDE fits inside `bound`. REFUSES to guess without scipy,
    because a hardcoded t-table silently stops being right past its last row."""
    try:
        from scipy import stats
    except ImportError:
        return None
    for n in range(5, cap + 1):
        if float(stats.t.ppf(0.975, n - 1)) * sd / math.sqrt(n) <= bound:
            return n
    return None


def hanley_mcneil_sd(a: float, n1: int, n2: int) -> float:
    """Sampling sd of an AUROC at its OBSERVED value. The null formula
    sqrt((n1+n2+1)/(12*n1*n2)) applies at AUROC=0.5 and badly overstates it at 0.95, which is
    where these cells actually sit -- using the null form here would inflate the sampling share
    roughly fourfold and make the spread look fully explained when it is not."""
    q1 = a / (2.0 - a)
    q2 = 2.0 * a * a / (1.0 + a)
    num = a * (1 - a) + (n1 - 1) * (q1 - a * a) + (n2 - 1) * (q2 - a * a)
    return math.sqrt(num / (n1 * n2))


def main() -> int:
    ga, g1, g3 = load(ARM_A), load(LINK1), load(LINK3)

    cond_a, bare_a = arm_series(ga, "finetuned"), arm_series(ga, "finetuned_bare_padmasked")
    cond_1, shuf_1 = arm_series(g1, "finetuned"), arm_series(g1, "finetuned_shuffled_slice")
    cond_3 = arm_series(g3, "finetuned")
    base_a, base_1, base_3 = (arm_series(g, "base") for g in (ga, g1, g3))

    # The base arm must be identical across all three grids: the null and the self-control ceiling
    # are properties of the NATURAL sets and the scoring seed, not of any model. If this ever
    # drifts, the three grids are not on a shared yardstick and no cross-grid contrast is valid.
    if not (base_a == base_1 == base_3):
        raise SystemExit("REFUSE: base percent-closed differs across grids, so the three grids do "
                         "not share a yardstick:\n  ArmA %s\n  l1   %s\n  l3   %s"
                         % (base_a, base_1, base_3))

    print("Base arm identical across all three grids: mean %.4f  (shared yardstick CONFIRMED)\n"
          % st.mean(base_a))

    print("LEVELS (percent of codon headroom closed, mean over %d scoring seeds)" % len(SEEDS))
    for lab, v in (("Arm A cond @6792", cond_a), ("link1 cond @6792", cond_1),
                   ("link3 cond @88287", cond_3), ("link1 shuffled-slice @6792", shuf_1),
                   ("Arm A bare-padmasked", bare_a), ("base (zero-shot)", base_a)):
        print("  %-28s %8.4f   sd %6.4f" % (lab, st.mean(v), st.stdev(v)))

    contrasts = (
        ("ArmA cond - bare  [the sd source]", cond_a, bare_a),
        ("DURATION l3 - l1  [within ONE run]", cond_3, cond_1),
        ("RETRAIN  l1 - ArmA [both 6792]", cond_1, cond_a),
        ("COVERAGE l1cond - l1shuffled", cond_1, shuf_1),
    )
    print("\nCONTRASTS (paired, spread = sd/sqrt(n) per the frozen bar)")
    for lab, x, y in contrasts:
        r = paired(x, y)
        print("  %-36s mean %7.3f  sd %6.3f  se %6.3f  t %6.3f  MDE %6.3f  %s"
              % (lab, r["mean"], r["sd"], r["se"], r["t"], r["mde_at_this_n"],
                 "clears" if abs(r["t"]) > T_CRIT_DF4 else "does NOT clear"))
        print("  %-36s per-seed %s" % ("", r["per_seed"]))

    # The bar's OWN frozen reachability check, re-derived, and the cushion it left.
    pilot_sd = paired(cond_a, bare_a)["sd"]
    hw_pilot = T_CRIT_DF4 * pilot_sd / math.sqrt(len(SEEDS))
    sd_obs_pre = paired(cond_3, cond_1)["sd"]
    print("\nTHE BAR'S OWN REACHABILITY CHECK (AMENDMENT_1), RE-DERIVED -- AND ITS MARGIN")
    print("  pilot sd %.4f (ArmA cond-minus-bare; bare is DEGENERATE at mean %.3f sd %.3f)"
          % (pilot_sd, st.mean(bare_a), st.stdev(bare_a)))
    print("  CI half-width at n=%d: %.4f   bound: %.2f   cushion: %.4f pts = %.0f%% of the bound"
          % (len(SEEDS), hw_pilot, EQUIV_POINTS, EQUIV_POINTS - hw_pilot,
             100 * (EQUIV_POINTS - hw_pilot) / EQUIV_POINTS))
    print("  -> the bound tolerates a pilot-sd underestimate of at most %.2fx" % (EQUIV_POINTS / hw_pilot))
    print("  -> the REALISED sd was %.3f = %.2fx the pilot, giving half-width %.3f = %.1fx the bound"
          % (sd_obs_pre, sd_obs_pre / pilot_sd, T_CRIT_DF4 * sd_obs_pre / math.sqrt(len(SEEDS)),
             T_CRIT_DF4 * sd_obs_pre / math.sqrt(len(SEEDS)) / EQUIV_POINTS))
    print("  -> MARGIN, not a missing check, is the defect. The check was performed and passed.")

    print("\nSIZING AGAINST THE BAR'S OWN STANDARD (half-width, not just MDE)")
    sd_opt = st.stdev(cond_a) * math.sqrt(2)      # two non-degenerate cond-like arms, independent
    sd_obs = paired(cond_3, cond_1)["sd"]
    for lab, sd in (("OPTIMISTIC sqrt(2) x ArmA cond sd", sd_opt), ("OBSERVED duration sd", sd_obs)):
        mde5 = T_CRIT_DF4 * sd / math.sqrt(5)
        need = seeds_needed(sd)
        verdict = "INSIDE" if mde5 <= EQUIV_POINTS else "EXCEEDS -> design cannot resolve its bound"
        print("  %-34s sd %6.3f  MDE@n=5 %6.3f vs bound %.2f  %s"
              % (lab, sd, mde5, EQUIV_POINTS, verdict))
        print("  %-34s seeds needed for MDE <= %.2f: %s"
              % ("", EQUIV_POINTS, need if need else "scipy absent - not guessed"))

    print("\nIS THE SPREAD JUST AUROC SAMPLING NOISE?")
    aurocs, denoms = [], []
    for g in (g1, g3):
        for s in SEEDS:
            e = g["finetuned|cds|%d" % s][MODE]
            aurocs.append(e["model"])
            denoms.append(e["null"] - e["ceiling"])
    a_bar, pts = st.mean(aurocs), 100.0 / st.mean(denoms)
    hm = hanley_mcneil_sd(a_bar, N_NATURAL_SCORED, N_GEN_SCORED)
    diff_pts = hm * math.sqrt(2) * pts
    print("  geometry: %d natural vs %d generated scored per cell (LIMIT_NATURAL=1200, N_GEN=120, "
          "50/50 split)" % (N_NATURAL_SCORED, N_GEN_SCORED))
    print("  mean model AUROC %.4f;  %.1f percent-closed points per 1.0 AUROC" % (a_bar, pts))
    print("  Hanley-McNeil sampling sd per cell : %.4f AUROC = %5.2f pts" % (hm, hm * pts))
    print("  difference of two such cells       : %5.2f pts" % diff_pts)
    print("  OBSERVED duration-diff sd          : %5.2f pts" % sd_obs)
    print("  -> sampling floor is %.0f%% of the VARIANCE, %.0f%% of the sd. The remainder is "
          "generation\n     sampling (120 drawn sequences/cell) + discriminator fit. BOTH shrink "
          "with sequences\n     per cell and with more scoring seeds; NEITHER shrinks with more "
          "training."
          % (100 * (diff_pts / sd_obs) ** 2, 100 * diff_pts / sd_obs))
    return 0


if __name__ == "__main__":
    sys.exit(main())
