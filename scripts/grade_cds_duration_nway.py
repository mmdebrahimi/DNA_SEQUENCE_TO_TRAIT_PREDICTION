#!/usr/bin/env python
"""Grade the Arm B duration contrast at ANY scoring n, under bar AMENDMENT_12. Read-only.

WHY A SECOND GRADER RATHER THAN A WIDER FIRST ONE. `scripts/grade_cds_cond_arm_b.py` implements the
bar as frozen: `SEEDS` and `T_CRIT_DF4 = 2.776` are module constants, and its docstring quotes the
standard as "all 5 seeds agree in sign ... |t| > 2.776 at df=4". That file is the record of how the
published five-seed grade was computed and it is left alone, because a grader edited to accept a
different n can no longer show what the original verdict was.

THE DEFECT AMENDMENT_12 REPAIRS. The frozen clause "all 5 seeds agree in sign" is ANTI-MONOTONE IN
n: the more seeds you add, the harder unanimity becomes, for any effect smaller than about 3 sd. The
duration contrast is 3 positive and 2 negative at n=5, so a larger-n re-score graded under the
literal clause can return only BUYS_NOTHING or INDETERMINATE -- NEVER `CLEARS`. Simulated over 4
truths x 3 dispersion models x n in {30,45,81}: P(CLEARS) is 0.0 percent in all 36 cells. The bar had
already recognised this exact pattern ONCE -- it pins spread at sd/sqrt(n) because max-minus-min "is
anti-monotone in n and would punish adding seeds" -- and left the sign clause in.

THE REPLACEMENT, and it is outcome-neutral at n=5 BY CONSTRUCTION rather than by argument: a
ONE-SIDED exact Wilcoxon signed-rank test at alpha = 0.05, one-sided in the direction of the point
estimate. At n = 5 the only configuration clearing 0.05 is all five differences agreeing in sign
(p = 1/32 = 0.03125); the most favourable 4-1 split, with the lone dissenter the SMALLEST in
magnitude, gives 0.0625 and fails. So every contrast already graded grades identically -- and
`--self-check` proves it by re-deriving Arm A's published figures with this file's own arithmetic.

WHY SIGNED-RANK AND NOT A SIGN TEST. A one-sided sign test is ALSO exactly unanimity at n=5, so
neutrality did not decide it. The sign test is a test about the MEDIAN while the bar's primary is a
test about the MEAN, and a median companion can veto a real mean effect concentrated in a minority
of seeds -- which is this contrast's measured shape. Signed-rank still serves the clause's stated
purpose ("no contrast can clear on four seeds dragging one outlier"): one extreme seed takes rank n
and contributes n of n(n+1)/2, which is 4.3 percent of the statistic at n=45 and cannot carry
significance alone. The sign test is computed and REPORTED anyway, so the choice stays visible.

  self-check : uv run python scripts/grade_cds_duration_nway.py --self-check
  grade      : uv run python scripts/grade_cds_duration_nway.py --fresh FRESH.json \
                   --minuend l3_88287 --subtrahend l1_6792 \
                   [--pooled-l1 L1.json --pooled-l3 L3.json] [--out OUT.json]

Exit 0 graded / 2 inputs unusable / 3 the self-check failed.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ARM_A_GRID = ROOT / "wiki" / "glm_cds_cond_matched_raw_grid_2026-12-13.json"
L1_GRID = ROOT / "wiki" / "glm_cds_chain_link1_grid_2026-12-14.json"
L3_GRID = ROOT / "wiki" / "glm_cds_cond_l3_raw_grid_2026-12-15.json"
PRIMARY_MODE = "codon"
#: UNCHANGED by amendment 12. It touches how robustness is tested, never what counts as small.
DEFAULT_MINUEND = "l3_88287"
DEFAULT_SUBTRAHEND = "l1_6792"
EQUIV_POINTS = 3.00
EQUIV_GAP = 0.0135
ALPHA = 0.05
PUBLISHED_SEEDS = (7, 11, 13, 17, 19)


def _grid(obj: dict) -> dict:
    return obj.get("grid", obj)


def load_grid(path: str) -> dict:
    try:
        return _grid(json.loads(Path(path).read_text(encoding="utf-8")))
    except Exception as exc:
        raise SystemExit("REFUSE: cannot read grid %s (%r)" % (path, exc))


def seeds_in(grid: dict, arm: str, natural_set: str = "cds") -> list[int]:
    """Read the seed set FROM THE GRID rather than from a constant.

    A hardcoded seed list is precisely what made the frozen grader n=5-only, and a grader that
    asserts its own seeds cannot notice that the grid holds different ones -- it would grade
    whichever cells happened to match and report the rest as missing.
    """
    pre = "%s|%s|" % (arm, natural_set)
    out = sorted(int(k[len(pre):]) for k in grid if k.startswith(pre))
    if not out:
        raise SystemExit("REFUSE: grid holds no cell for arm %r at natural_set %r. Grading would "
                         "report a contrast computed on nothing." % (arm, natural_set))
    return out


def cell(grid: dict, arm: str, natural_set: str, seed: int, mode: str = PRIMARY_MODE) -> dict:
    key = "%s|%s|%d" % (arm, natural_set, seed)
    if key not in grid:
        raise SystemExit("REFUSE: grid has no cell %r. Grading a partial grid would report a "
                         "contrast computed on whichever seeds happened to land." % key)
    if mode not in grid[key]:
        raise SystemExit("REFUSE: cell %r carries no mode %r." % (key, mode))
    return grid[key][mode]


def percent_closed(e: dict) -> float:
    """Per seed, against THAT seed's own chain and ceiling. Copied from the frozen grader."""
    denom = e["null"] - e["ceiling"]
    if denom == 0:
        raise SystemExit("REFUSE: null equals ceiling, so percent-closed has no denominator")
    return (e["null"] - e["model"]) / denom * 100.0


def raw_gap(e: dict) -> float:
    """model minus its OWN seed-matched null. LOWER IS BETTER, so a NEGATIVE gap beats the chain."""
    return e["model"] - e["null"]


def t_crit(df: int) -> float:
    """Two-sided 0.05 critical value. REFUSES rather than interpolating a table.

    The frozen grader hardcodes 2.776 for df=4. Guessing a value for df=44 from a printed table is
    the shape of error that silently moves a threshold, so this refuses without scipy instead --
    the same choice the duration-power audit made for its own sizing arithmetic.
    """
    if df < 1:
        raise SystemExit("REFUSE: t has no critical value at df=%d; a contrast needs n >= 2." % df)
    try:
        from scipy import stats
    except ImportError:
        raise SystemExit(
            "REFUSE: scipy is required to grade at n != 5, because t_crit at df = n-1 must be "
            "computed rather than read off a table. The frozen grader's 2.776 is df=4 only; using "
            "it at any other n would silently apply the wrong threshold.")
    return float(stats.t.ppf(1 - ALPHA / 2, df))


def signed_rank_p(diffs: list[float]) -> float | None:
    """One-sided exact Wilcoxon signed-rank p, in the direction of the point estimate."""
    try:
        from scipy import stats
    except ImportError:
        return None
    if all(d == 0 for d in diffs):
        return 1.0
    mean = sum(diffs) / len(diffs)
    alt = "greater" if mean >= 0 else "less"
    # method="exact" is PASSED, not left to scipy's auto switch. MEASURED on scipy 1.17.1: auto and
    # exact agree at n=23/45/46/50 and DIVERGE at n=51 (6.56e-08 vs 2.26e-09) and n=68 -- scipy falls
    # back to the normal approximation above n=50. This grader is generic over --minuend/--subtrahend
    # and any seed count, so a pooled run crossing 50 would silently change WHICH TEST ran while the
    # field name still said signed-rank. The amended standard names an EXACT test; honour it. Exact
    # copes with ties here (verified: a tied vector returns 0.078125 rather than raising).
    try:
        return float(stats.wilcoxon(diffs, alternative=alt, zero_method="wilcox",
                                    method="exact").pvalue)
    except Exception as exc:                      # recorded, never silently treated as a pass
        raise SystemExit("REFUSE: the signed-rank companion could not be computed (%r). It is the "
                         "robustness half of the amended standard; a contrast must not be graded "
                         "with it missing." % exc)


def sign_test_p(diffs: list[float]) -> float:
    """One-sided exact binomial sign test, reported so the rejected alternative stays visible."""
    from math import comb
    nz = [d for d in diffs if d != 0]
    n = len(nz)
    if n == 0:
        return 1.0
    npos = sum(1 for d in nz if d > 0)
    k = max(npos, n - npos)
    return sum(comb(n, i) for i in range(k, n + 1)) / float(2 ** n)


def paired(diffs: list[float]) -> dict:
    """Paired two-sided t, with the bar's own spread definition and df = n-1."""
    n = len(diffs)
    if n < 2:
        raise SystemExit("REFUSE: a paired t needs at least 2 seeds; got %d." % n)
    mean = sum(diffs) / n
    var = sum((d - mean) ** 2 for d in diffs) / (n - 1)
    sd = math.sqrt(var)
    se = sd / math.sqrt(n)                      # THE BAR'S SPREAD. Not max-minus-min.
    t = mean / se if se else (float("inf") if mean else 0.0)
    tc = t_crit(n - 1)
    half = tc * se
    try:
        from scipy import stats
        p = float(2 * stats.t.sf(abs(t), n - 1))
    except Exception:
        p = None
    npos = sum(1 for d in diffs if d > 0)
    return {"n": n, "mean": mean, "sd": sd, "se": se, "t": t, "df": n - 1, "t_crit": tc,
            "p_two_sided": p, "ci95": [mean - half, mean + half], "ci95_half_width": half,
            "n_positive": npos, "n_negative": n - npos,
            "all_same_sign": npos == n or npos == 0,
            "clears_t": abs(t) > tc,
            "signed_rank_p_one_sided": signed_rank_p(diffs),
            "sign_test_p_one_sided": sign_test_p(diffs),
            "spread_definition": "sd/sqrt(n); max-minus-min is NOT used",
            "per_seed": [round(d, 6) for d in diffs]}


def _direction(arm_a: str, arm_b: str, mean: float) -> str:
    """What the SIGN means for THIS pair, derived from the labels.

    These strings used to be hardcoded to l3-vs-l1 ("longer training is BETTER"), which is false for
    any other invocation -- and the script already accepts --minuend/--subtrahend, so a base-vs-l3
    run would have shipped a confident sentence about training DURATION for a contrast that has no
    duration axis at all. The standard is sign-blind, so the verdict alone never says which way;
    this is the sentence that does, and it has to be about the arms actually compared.
    """
    if mean == 0:
        return "exactly zero"
    better, worse = (arm_a, arm_b) if mean > 0 else (arm_b, arm_a)
    return "%s is BETTER: it closes MORE headroom than %s (contrast is %s minus %s, and higher " \
           "percent-closed is better)" % (better, worse, arm_a, arm_b)


def _equiv_label(arm_a: str, arm_b: str) -> str:
    """The equivalence VERDICT string, for THIS pair.

    THIRD instance of one defect class, found by an independent review on 2026-12-19. `DIRECTION`
    and the scope sentence were both derived from the arms earlier that day; the equivalence verdict
    itself stayed hardcoded to "DURATION", so a base pair landing inside the bound would have
    returned DURATION_BUYS_NOTHING for a contrast that has no duration axis. That is not a remote
    branch: the open question is precisely whether the trained arm is distinguishable from the
    untrained one, so a pair landing inside the bound is a live outcome. An earlier version of this
    docstring called equivalence "arguably the MOST LIKELY outcome" -- STRUCK 2026-12-19, same day,
    on a second review. Reachability does not require likelihood, and the likelihood is not
    knowable here: half-width at n=45 is 2.04 at the base-minus-cond pilot sd of 6.79 but 1.35 at
    the 4.4793 measured for l3-minus-l1, so the same mean falls on OPPOSITE sides of the bound
    depending on which spread is borrowed. Equivalence also needs BOTH reporting units inside
    their bounds (+/-3.00 points AND +/-0.0135 gap), and that arithmetic covered only points. A
    verdict naming the wrong mechanism is worse here than elsewhere: the verdict string is the field
    a reader quotes.

    A non-base pair keeps the exact prior string, so every duration grade is byte-identical.
    """
    if "base" in {arm_a, arm_b}:
        return "TRAINING_BUYS_NOTHING_within_the_equivalence_bound"
    return "DURATION_BUYS_NOTHING_within_the_equivalence_bound"


def _scope(arm_a: str, arm_b: str) -> str:
    """What CLEARS does and does not license, for THIS pair."""
    arms = {arm_a, arm_b}
    if "base" in arms:
        trained = (arms - {"base"}).pop() if len(arms) > 1 else "itself"
        return ("this contrast involves the UNTRAINED arm, so it DOES speak to whether training "
                "beats no training -- that is the one question the duration contrast could not "
                "answer. It is scoped to %s against base, at these seeds, in percent-closed under "
                "PRIMARY_MODE=%s. It says nothing about any OTHER checkpoint, and nothing about "
                "whether more training would help further." % (trained, PRIMARY_MODE))
    return ("this contrast is %s MINUS %s, and NEITHER is the untrained arm, so it compares two "
            "trained checkpoints and says nothing about whether either beats NO training. The base "
            "arm is the declared arm for that question." % (arm_a, arm_b))


def contrast(grid_a: dict, arm_a: str, grid_b: dict, arm_b: str,
             seeds: list[int], natural_set: str = "cds") -> dict:
    """arm_a MINUS arm_b, per seed, in BOTH units, graded under the literal AND amended rules."""
    pts, gaps = [], []
    for s in seeds:
        ca, cb = cell(grid_a, arm_a, natural_set, s), cell(grid_b, arm_b, natural_set, s)
        pts.append(percent_closed(ca) - percent_closed(cb))
        gaps.append(raw_gap(ca) - raw_gap(cb))
    points, gap = paired(pts), paired(gaps)
    equiv = bool(abs(points["ci95"][0]) <= EQUIV_POINTS and abs(points["ci95"][1]) <= EQUIV_POINTS
                 and abs(gap["ci95"][0]) <= EQUIV_GAP and abs(gap["ci95"][1]) <= EQUIV_GAP)
    t_both = bool(points["clears_t"] and gap["clears_t"])
    robust_literal = bool(points["all_same_sign"] and gap["all_same_sign"])
    srp, srg = points["signed_rank_p_one_sided"], gap["signed_rank_p_one_sided"]
    robust_amended = bool(srp is not None and srg is not None and srp <= ALPHA and srg <= ALPHA)

    def verdict(robust: bool) -> str:
        clears = robust and t_both
        # BOTH CAN BE TRUE AT ONCE, and the precedence is DECLARED here rather than left to
        # whichever `if` happens to come first. A CI that excludes zero AND lies entirely inside
        # +/-3.00 says two non-contradictory things: the effect is real, and it is smaller than the
        # bound the bar set as the threshold of mattering. That is reachable here -- it needs the sd
        # under about 5 points -- and it is arguably the MOST informative outcome available, so it
        # gets its own label instead of being filed under either neighbour.
        # ROBUSTNESS IS DELIBERATELY NOT A TERM HERE, and that is the bar's wording, not a choice
        # made at the keyboard. AMENDMENT 12 defines this label as "the 95 percent CI excludes zero
        # in both units AND lies entirely within +/-3.00 points / +/-0.0135 gap" -- the intervals
        # alone -- and says in the same breath that "filing it under BUYS_NOTHING denies a measured
        # effect". This branch used to require `clears`, i.e. the robustness companion as well, so a
        # contrast whose CI excluded zero in BOTH units while the signed-rank companion failed fell
        # through to the bare equivalence branch and was labelled BUYS_NOTHING -- the exact outcome
        # the bar names as wrong. Found by independent review 2026-12-19 and REPRODUCED: 33 small
        # negative differences and 12 differences near +1.0 give points CI [+0.118, +0.393] and gap
        # CI [-0.00197, -0.00059], both excluding zero and both far inside the bounds, with W+ = 474
        # against a null centre of 517.5 so the greater tail fails.
        if t_both and equiv:
            return "REAL_BUT_WITHIN_THE_EQUIVALENCE_BOUND"
        if clears:
            return "CLEARS_THE_STANDARD"
        # INDETERMINATE TAKES PRECEDENCE over equivalence only when the CI is too wide to be inside
        # the bound; a CI genuinely inside it IS the positive evidence of smallness the bar demands.
        if equiv:
            return _equiv_label(arm_a, arm_b)
        return "INDETERMINATE_UNDERPOWERED"

    return {
        "minuend": arm_a, "subtrahend": arm_b, "natural_set": natural_set,
        "n_seeds": len(seeds), "seeds": seeds,
        "points": points, "gap": gap,
        "WITHIN_EQUIVALENCE_BOUND": equiv,
        "clears_t_in_both_units": t_both,
        "robustness_literal_all_same_sign": robust_literal,
        "robustness_amended_signed_rank": robust_amended,
        "VERDICT_LITERAL_RULE": verdict(robust_literal),
        "VERDICT_AMENDED_RULE": verdict(robust_amended),
        "rules_agree": verdict(robust_literal) == verdict(robust_amended),
        # THE STANDARD IS SIGN-BLIND, so the verdict alone does not say WHICH WAY. A negative mean
        # means the LONGER run was WORSE, and "CLEARS" would then be clearing in the direction that
        # says duration HURT -- the opposite decision from the one the word suggests.
        "DIRECTION": _direction(arm_a, arm_b, points["mean"]),
        "WHAT_CLEARS_DOES_AND_DOES_NOT_MEAN": _scope(arm_a, arm_b),
        "WHY_BOTH_ARE_REPORTED": "amendment 12 is a USER ratification, and the same cells grade under"
                                 " either rule. Reporting both means the run is not held hostage to"
                                 " the ratification and the reader can see exactly what the choice"
                                 " changes.",
    }


def self_check() -> int:
    """Three things, and the first two are what make this file trustworthy at all.

    1. This arithmetic reproduces Arm A's PUBLISHED attribution contrast (5/5, p = 0.0098). A grader
       that cannot reproduce the one contrast already in the record cannot be trusted with a new one.
    2. The amended rule is OUTCOME-NEUTRAL at n = 5 -- proved by exhausting all 32 sign assignments
       of a 5-seed contrast and checking the two rules agree on every one, not by asserting it.
    3. The literal rule's defect is REAL: on the published duration contrast, with one seed's sign
       flipped, the literal rule cannot clear while the amended one can.
    """
    fails = []
    grid = _grid(json.loads(ARM_A_GRID.read_text(encoding="utf-8")))
    c = contrast(grid, "finetuned", grid, "finetuned_bare_padmasked", list(PUBLISHED_SEEDS))
    print("1. Arm A attribution contrast, recomputed here:")
    print("   points mean %+.4f  t %.4f  p %.4f  5/5 same sign %s"
          % (c["points"]["mean"], c["points"]["t"], c["points"]["p_two_sided"] or -1,
             c["points"]["all_same_sign"]))
    if not c["points"]["all_same_sign"]:
        fails.append("Arm A's attribution contrast is not 5/5 here")
    if c["points"]["p_two_sided"] is None or abs(c["points"]["p_two_sided"] - 0.0098) > 5e-4:
        fails.append("Arm A's p is %r, published 0.0098" % c["points"]["p_two_sided"])
    if c["VERDICT_LITERAL_RULE"] != "CLEARS_THE_STANDARD":
        fails.append("Arm A does not CLEAR under the literal rule here")
    if c["VERDICT_AMENDED_RULE"] != "CLEARS_THE_STANDARD":
        fails.append("Arm A does not CLEAR under the amended rule -- neutrality broken")

    print("2. Outcome-neutrality at n=5, over all 32 sign assignments:")
    import itertools
    base = [abs(x) for x in c["points"]["per_seed"]]
    disagree = []
    for signs in itertools.product((1, -1), repeat=5):
        d = [s * v for s, v in zip(signs, base)]
        pt = paired(d)
        lit = pt["all_same_sign"]
        srp = pt["signed_rank_p_one_sided"]
        amd = srp is not None and srp <= ALPHA
        if lit != amd:
            disagree.append((signs, lit, amd, srp))
    print("   assignments where the two robustness rules DISAGREE: %d of 32" % len(disagree))
    if disagree:
        fails.append("the rules disagree at n=5 on %d of 32 sign assignments: %r"
                     % (len(disagree), disagree[:3]))

    print("3. The literal rule's defect, on the real published duration contrast:")
    l1, l3 = _grid(json.loads(L1_GRID.read_text(encoding="utf-8"))), \
        _grid(json.loads(L3_GRID.read_text(encoding="utf-8")))
    d = contrast(l3, "finetuned", l1, "finetuned", list(PUBLISHED_SEEDS))
    print("   published 5-seed duration contrast: points mean %+.4f  sd %.4f  t %.4f"
          % (d["points"]["mean"], d["points"]["sd"], d["points"]["t"]))
    print("   literal %s   amended %s"
          % (d["VERDICT_LITERAL_RULE"], d["VERDICT_AMENDED_RULE"]))
    if d["points"]["n_positive"] != 3:
        fails.append("the published duration contrast is not 3-positive-of-5 here")
    if d["VERDICT_LITERAL_RULE"] != "INDETERMINATE_UNDERPOWERED":
        fails.append("the published duration contrast no longer reads INDETERMINATE_UNDERPOWERED")
    # the amended rule must ALSO not clear it at n=5 -- the repair is more seeds, not a looser rule
    if d["VERDICT_AMENDED_RULE"] == "CLEARS_THE_STANDARD":
        fails.append("the amended rule CLEARS the 5-seed contrast; it must not -- amendment 12 is a"
                     " generalisation, not a weakening, and at n=5 it is the literal rule exactly")

    print()
    if fails:
        for f in fails:
            print("SELF-CHECK FAILED: %s" % f)
        return 3
    print("SELF-CHECK PASSED: reproduces the record, neutral at n=5 on all 32 assignments, and does"
          " NOT clear the 5-seed contrast it is meant to re-measure.")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-check", action="store_true")
    ap.add_argument("--fresh", help="raw grid from the score-only run (the PRIMARY grade)")
    ap.add_argument("--fresh-subtrahend", default=None, metavar="FILE",
                    help="OPTIONAL second grid holding the subtrahend arm. The two arms of a "
                         "contrast were often produced by different runs and live in different "
                         "files; contrast() already reads each arm from its own grid, so give "
                         "the second file here rather than merging them. Merging would combine "
                         "'<arm>|<set>|<seed>' keys from both files and a same-named cell could "
                         "then be overwritten invisibly; keeping the arms in separate files "
                         "makes that impossible rather than merely detectable.")
    ap.add_argument("--drop-seed", action="append", type=int, default=[], metavar="N",
                    help="drop this seed from BOTH arms before pairing (declared, logged). The "
                         "arms may legitimately differ by the published reconcile seed; an "
                         "automatic intersection would equally hide a cell that genuinely failed.")
    ap.add_argument("--drop-reason", default=None,
                    help="why the dropped seeds are dropped; required with --drop-seed")
    ap.add_argument("--minuend", default=DEFAULT_MINUEND)
    ap.add_argument("--subtrahend", default=DEFAULT_SUBTRAHEND)
    ap.add_argument("--pooled-l1", default=None, help="committed l1 grid, for the SECONDARY pooled grade")
    ap.add_argument("--pooled-l3", default=None, help="committed l3 grid, for the SECONDARY pooled grade")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    if a.self_check:
        return self_check()
    if not a.fresh:
        ap.error("--fresh is required unless --self-check")
    if a.drop_seed and not a.drop_reason:
        ap.error("--drop-seed requires --drop-reason: a dropped seed with no recorded reason is "
                 "indistinguishable from a lost one")
    g = load_grid(a.fresh)
    g_sub = load_grid(a.fresh_subtrahend) if a.fresh_subtrahend else g
    dropped = set(a.drop_seed)
    seeds = sorted(set(seeds_in(g, a.minuend)) - dropped)
    other = sorted(set(seeds_in(g_sub, a.subtrahend)) - dropped)
    if seeds != other:
        only_a = sorted(set(seeds) - set(other))
        only_b = sorted(set(other) - set(seeds))
        raise SystemExit(
            "REFUSE: the two arms do not cover the same seeds (%d vs %d). A contrast over "
            "mismatched seeds is not paired. Only in %s: %s. Only in %s: %s. Declare an "
            "intended difference with --drop-seed, or find the missing cells."
            % (len(seeds), len(other), a.minuend, only_a or "none",
               a.subtrahend, only_b or "none"))
    overlap = sorted(set(seeds) & set(PUBLISHED_SEEDS))
    fresh_seeds = [s for s in seeds if s not in PUBLISHED_SEEDS]
    if not fresh_seeds:
        raise SystemExit("REFUSE: this grid holds no seed outside the published five. Both the"
                         " amended rule and the sample size were chosen after seeing those, so a"
                         " grade over them alone would be graded on the data that chose it.")
    out = {
        "record": "glm-cds-duration-nway-grade",
        "graded_under": "wiki/glm_cds_cond_arm_b_bar_amendment12_2026-12-15.json",
        "fresh_grid": a.fresh,
        "fresh_grid_subtrahend": a.fresh_subtrahend or a.fresh,
        "dropped_seeds": sorted(dropped),
        "drop_reason": a.drop_reason,
        "PRIMARY_fresh_seeds_only": contrast(g, a.minuend, g_sub, a.subtrahend, fresh_seeds),
        "reconcile_seeds_present_in_this_grid": overlap,
        "why_the_primary_excludes_the_published_seeds":
            "the amended rule and n were both chosen after seeing seeds 7/11/13/17/19. Any cell at"
            " those seeds in this grid is a RECONCILE cell, scored to prove the reloaded adapter"
            " reproduces the record -- it is not fresh evidence and is excluded from the primary.",
    }
    if overlap:
        # NOT A CONTRAST AND DELIBERATELY NOT RUN THROUGH `contrast`. The shipped design carries ONE
        # reconcile seed per block, and a paired t at n=1 has no spread -- `paired` rightly refuses
        # it. Caught by rehearsing the grader on a grid of the real shape BEFORE any data existed;
        # run against the real result it would have crashed at the moment the numbers landed, which
        # is the worst moment to be debugging a grader. So the overlap is reported as RAW per-seed
        # differences, which is all it is for: evidence that the reload reproduced, never evidence
        # about duration.
        per_seed = []
        for s in overlap:
            ca = cell(g, a.minuend, "cds", s)
            cb = cell(g_sub, a.subtrahend, "cds", s)
            per_seed.append({"seed": s,
                             "points": round(percent_closed(ca) - percent_closed(cb), 6),
                             "gap": round(raw_gap(ca) - raw_gap(cb), 6)})
        out["reconcile_cells_NOT_EVIDENCE"] = {
            "per_seed": per_seed,
            "why_no_statistics": "these seeds are published; they are scored again only to prove the"
                                 " reloaded adapter reproduces the record. Running a t-test over "
                                 "them would re-use the data that chose the rule and the n.",
        }
    if a.pooled_l1 and a.pooled_l3:
        # The pooled block below reads the arm label "finetuned" from each pooled file and
        # subtracts pooled_l1's cell from pooled_l3's. That renders the DURATION contrast and
        # nothing else. It does not consult --minuend/--subtrahend, so for any other requested
        # contrast it would fold a figure from two unrelated arms into SECONDARY_pooled under
        # the requested contrast's heading. Refuse instead of reporting a different quantity.
        if a.minuend != DEFAULT_MINUEND or a.subtrahend != DEFAULT_SUBTRAHEND:
            raise SystemExit(
                "REFUSE: --pooled-l1/--pooled-l3 render the duration contrast "
                "(%s minus %s) via the 'finetuned' arm of each file, and cannot express the "
                "requested contrast (%s minus %s). Reporting it would put a figure computed "
                "from neither requested arm under the requested contrast's heading. Omit the "
                "pooled arguments to grade %s minus %s on fresh seeds alone."
                % (DEFAULT_MINUEND, DEFAULT_SUBTRAHEND, a.minuend, a.subtrahend,
                   a.minuend, a.subtrahend))
        pl1, pl3 = load_grid(a.pooled_l1), load_grid(a.pooled_l3)
        pooled_pts, pooled_gap = [], []
        for s in PUBLISHED_SEEDS:
            ca, cb = cell(pl3, "finetuned", "cds", s), cell(pl1, "finetuned", "cds", s)
            pooled_pts.append(percent_closed(ca) - percent_closed(cb))
            pooled_gap.append(raw_gap(ca) - raw_gap(cb))
        fresh = out["PRIMARY_fresh_seeds_only"]
        allp = fresh["points"]["per_seed"] + [round(x, 6) for x in pooled_pts]
        allg = fresh["gap"]["per_seed"] + [round(x, 6) for x in pooled_gap]
        pts, gp = paired(allp), paired(allg)
        equiv = bool(abs(pts["ci95"][0]) <= EQUIV_POINTS and abs(pts["ci95"][1]) <= EQUIV_POINTS
                     and abs(gp["ci95"][0]) <= EQUIV_GAP and abs(gp["ci95"][1]) <= EQUIV_GAP)
        out["SECONDARY_pooled"] = {
            "n_seeds": pts["n"], "points": pts, "gap": gp, "WITHIN_EQUIVALENCE_BOUND": equiv,
            "STATUS": "SECONDARY. Pooling is only legitimate if the reconcile gate reproduced the"
                      " committed cells exactly; if it did not, the published seeds are a different"
                      " instrument and this block must be withdrawn (bar AMENDMENT_12).",
        }
    txt = json.dumps(out, indent=1, ensure_ascii=False)
    if a.out:
        Path(a.out).write_text(txt + "\n", encoding="utf-8")
        print("wrote %s" % a.out)
    p = out["PRIMARY_fresh_seeds_only"]
    print("PRIMARY (n=%d fresh seeds)  points mean %+.4f  sd %.4f  CI95 [%+.4f, %+.4f]  hw %.4f"
          % (p["n_seeds"], p["points"]["mean"], p["points"]["sd"],
             p["points"]["ci95"][0], p["points"]["ci95"][1], p["points"]["ci95_half_width"]))
    print("  literal rule : %s" % p["VERDICT_LITERAL_RULE"])
    print("  amended rule : %s" % p["VERDICT_AMENDED_RULE"])
    # THE VERDICT IS SIGN-BLIND and `DIRECTION` has carried the answer in the --out JSON since
    # 2026-12-19 -- but stdout showed only the labels, and stdout is what a terminal reader sees.
    # DEMONSTRATED 2026-12-21 on synthetic twins carrying the real seed keys: a points mean of
    # -26.1185, CI95 [-26.6073, -25.6298] with the SUBTRAHEND decisively better, prints
    # CLEARS_THE_STANDARD under both rules. Reuses the existing _direction() via the field it
    # already populates; no field, threshold or verdict string moves, and nothing new is computed.
    print("  DIRECTION    : %s" % p["DIRECTION"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
