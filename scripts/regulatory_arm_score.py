"""Score the regulatory arm against its frozen acceptance bar. Built 2026-11-28.

WHY THIS EXISTS. The bar was PRESERVED but not RATIFIED, and the reason it could not be ratified
was misdiagnosed as "it freezes no numeric effect-size tolerance". That is true and it is not the
blocker: the bar's rule is RELATIVE -- clear the permutation null at 200 draws, then clear the
panel -- and a relative rule is a complete decision procedure. What was missing was a SCORER. This
repo held 8 `freeze_*_bar.py` scripts and 9 `*_score.py` scorers on the day this was written and
NONE of them was regulatory, so `primary_decision` named two outcome branches that no code
implemented. The bar was unratifiable because it was ungradable, not because it lacked a number.

THE CHECK ORDER IS READ FROM THE ARTIFACT, NEVER HARDCODED, and that is the load-bearing design
choice. A sibling arm in this repo already drifted exactly that way: `glm.frame_verdict.CHECK_ORDER`
grew a ninth outcome while `wiki/promoteratlas_frame_acceptance_bar.json` still named eight, so the
grader could return a verdict its own pre-registered bar gave no reading for -- and the
self-consistency test could not see it, because it checked the artifact against itself. Here the
bar is the only source of the order, and an outcome this module cannot implement is a REFUSAL
rather than a default, so the same drift surfaces as an error instead of a plausible verdict.

REFUSALS, each because the alternative is a confident wrong answer:
  * an unknown check name or outcome in the bar          -> exit 3 (the drift guard above)
  * a metric status the bar has no outcome for           -> exit 4
  * a panel member present but UNABLE to reach the statistic -> INDETERMINATE_PANEL_INCOMPLETE

That last one is the bar's own pre-registered outcome, not a new verdict. It fires today because
two of the bar's five required members cannot reach the metric -- see
`regulatory_baselines.UNREACHABLE_MEMBERS` -- and they are blocked for DIFFERENT reasons that must
not be collapsed. `tissue_label_shuffled` is blocked by a MISSING METRIC ARGUMENT: the multi-tissue
substrate it was once said to lack now exists and was measured on 2026-11-29 (30 ENCODE tracks over
23 tissue terms), so only non-frozen code stands in the way. `mean_profile` is blocked BY
CONSTRUCTION and no substrate or argument revives it. So the arm cannot currently reach
REGULATORY_SIGNAL, and that is the honest reading rather than a silent pass on a control that
cannot fail.

Read-only: it never writes the bar, and `--out` is required before it writes anything at all.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from dna_decode.eval.regulatory_baselines import panel_reachability  # noqa: E402

BAR_PATH = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"

# Metric statuses this module knows how to route. A status outside this map is a refusal (exit 4),
# never a guess -- `UNSCORABLE_ZERO_VARIANCE_PREDICTOR` is deliberately NOT given an outcome here,
# because the bar names none for a degenerate predictor and inventing a fifth outcome for a
# pre-registered bar would not be outcome-neutral.
_STATUS_TO_OUTCOME = {
    "UNSCORABLE_GROUP_FLOOR": "INDETERMINATE_GROUP_FLOOR",
}


class ScoreRefused(Exception):
    """Raised when scoring cannot proceed honestly. Carries an exit code."""

    def __init__(self, message: str, code: int):
        super().__init__(message)
        self.code = code


def load_bar(path: Path = BAR_PATH) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def bar_sha256(path: Path = BAR_PATH) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _member_value(panel: dict, member: str):
    """A member's conditioned figure, or None when it carries no usable number.

    ONE definition, consumed by both `_check_panel_complete` and `_check_primary_decision`, so
    the two can never disagree about what counts as a scored member. Accepts either a bare number
    or a dict carrying `within_locus`.
    """
    value = (panel or {}).get(member)
    if isinstance(value, dict):
        value = value.get("within_locus")
    if value is None:
        return None
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    # NaN AND +/-inf are both unusable, and the symmetry matters: this helper is the SINGLE
    # definition of "scored", so rejecting one and admitting the other is a contradiction inside
    # the thing meant to end disagreement. The first version of it rejected NaN only, which let an
    # infinite panel member pass `panel_complete` and route to NO_CONDITIONED_SIGNAL instead of
    # INDETERMINATE_PANEL_INCOMPLETE -- a wrong verdict reached for a plausible-looking reason.
    if value != value or value in (float("inf"), float("-inf")):
        return None
    return value


def _check_panel_complete(bar: dict, panel: dict) -> tuple[bool, str]:
    """Present AND scored AND reachable. All three failures route to the same outcome.

    The `unscored` arm was added 2026-11-29 to close a reproduced false positive: a panel whose
    five declared KEYS were all present but whose VALUES were all None passed this check on
    presence alone, and `_check_primary_decision` then compared the observed statistic against an
    EMPTY set, where "exceeds every member" is trivially true. Verdict came out REGULATORY_SIGNAL
    on a panel nothing had been scored on.

    It is fixed HERE rather than in the comparison loop because that is what the defect actually
    is: a declared member carrying no figure is a panel that is not complete in substance, and
    `panel_complete` is the check the bar runs first.
    """
    declared = list(bar["panel_order"])
    missing = [m for m in declared if m not in (panel or {})]
    if missing:
        return False, "panel members absent: %s" % ", ".join(missing)
    unscored = [m for m in declared if _member_value(panel, m) is None]
    if unscored:
        return False, (
            "panel members PRESENT BUT UNSCORED (no usable conditioned figure): %s. A declared "
            "member carrying no number is not a member this panel can be compared against"
            % ", ".join(unscored)
        )
    status = panel_reachability(panel)
    inert = {m: v["reason"] for m, v in status.items() if not v["reachable"]}
    if inert:
        return False, "panel members present but UNABLE to reach the statistic: %s" % "; ".join(
            "%s (%s)" % (m, why) for m, why in sorted(inert.items())
        )
    return True, "all %d declared members present, scored and able to reach the statistic" % len(
        declared
    )


def _check_group_floor(bar: dict, result: dict) -> tuple[bool, str]:
    """Does every locus meet the floor the BAR pre-registers -- and did the run USE that floor?

    THE SECOND HALF WAS MISSING UNTIL 2026-11-29, and this function did not read `bar` at all.
    `regulatory_metric.regulatory_association` takes `min_n` as an ORDINARY KEYWORD ARGUMENT
    defaulting to `MIN_LOCUS_N`, so `regulatory_association(..., min_n=2)` returns a SCORED record
    and this check passed it while printing "every locus meets the 2-row floor" -- a sentence that
    states the defect and reads as a pass. The only guard was
    `tests/test_regulatory_activity_bar_schema.py`, which ties the bar's number to the module
    DEFAULT; a default is not the value a run used, so that test stayed green throughout.
    It is enforced HERE, at grade time, for the reason the fix belongs at the grading seam: a test
    that calls the metric itself can only pin the kwarg the TEST passed.

    It RAISES rather than returning False, following `_check_permutation_null`'s precedent for a
    record that disagrees with the bar's design parameters. Returning False would route to
    INDETERMINATE_GROUP_FLOOR, whose meaning is "this substrate's loci are too thin" -- a claim
    about the DATA. A record produced under a floor the bar never pre-registered is a claim about
    PROVENANCE, and filing the second as the first would publish a substrate finding that the
    substrate never supported.
    """
    declared = int(bar["primary_measurement"]["minimum_rows_per_locus"])
    used = result.get("min_n")

    if used is None:
        raise ScoreRefused(
            "the scored record carries no `min_n`, so the floor it was produced under cannot be "
            "compared to the %d rows the bar pre-registers; an unstated floor is not a floor"
            % declared,
            3,
        )
    try:
        used_int = int(used)
    except (TypeError, ValueError):
        raise ScoreRefused(
            "the scored record's `min_n` is %r, which is not a row count" % (used,), 3
        ) from None
    # `used_int != used` catches a non-integral float (30.7 would otherwise truncate to a passing
    # 30), and because bool subclasses int a `min_n` of True arrives as 1 and is refused by the
    # comparison below rather than reading as a set floor.
    if used_int != used or used_int != declared:
        raise ScoreRefused(
            "the scored record was produced with a %r-row locus floor but the bar pre-registers "
            "%d; the bar's floor is a decision-bearing parameter and a record graded against a "
            "different one is not the measurement the bar describes" % (used, declared),
            3,
        )

    below = int(result.get("n_loci_below_min") or 0)
    if below:
        return False, "%d locus/loci below the minimum of %d rows" % (below, declared)
    return True, "every locus meets the %d-row floor the bar pre-registers" % declared


def _check_permutation_null(bar: dict, result: dict) -> tuple[bool, str]:
    """Does the observed conditioned statistic clear its own within-locus permutation null?

    One-sided on |observed| against the null's upper quantile. The draw count is the bar's, not
    this module's: `permutation_null_draws` is a pre-registered design parameter.
    """
    import numpy as np

    # THREE REFUSALS, EACH NAMING ITS OWN CAUSE, AND THE ORDER IS THE FIX (2026-11-29).
    #
    # This used to strip NaN FIRST and then compare the surviving count to the bar's
    # pre-registered draw count, so a null of 200 draws carrying 7 NaNs refused with "the null
    # carries 193 draws but the bar pre-registers 200". The count never was 193: 200 were produced
    # and 7 were unusable. A diagnostic that misattributes its own cause sends the next reader to
    # the wrong place -- so the RAW count is checked against the bar before any filtering, and the
    # unusable-draw case gets its own separate wording.
    #
    # `np.isfinite` rather than `~np.isnan` on purpose: +/-inf is equally unusable in a quantile
    # and slipped through the old NaN-only filter.
    raw = np.asarray(result["permutation_null"], dtype=float)
    declared = int(bar["thresholds_fixed_before_any_model_score"]["permutation_null_draws"])

    # (1) Disagrees with the bar's design parameter.
    if raw.size != declared:
        raise ScoreRefused(
            "the null carries %d draws but the bar pre-registers %d; a draw count that does not "
            "match the bar is not the test the bar describes" % (raw.size, declared),
            3,
        )

    draws = raw[np.isfinite(raw)]

    # (2) Nothing usable at all.
    if draws.size == 0:
        raise ScoreRefused(
            "all %d of the null's draws are non-finite (NaN or infinite), so the null produced no "
            "usable draws at all. This is a data fault, NOT a disagreement with the bar's "
            "pre-registered draw count of %d, which was met" % (raw.size, declared),
            4,
        )

    # (3) Partially usable -- refused rather than quietly scored on a thinner null.
    if draws.size != raw.size:
        raise ScoreRefused(
            "non-finite draws (NaN or infinite): %d of %d, leaving only %d usable. The bar's "
            "pre-registered count of %d WAS met, so this is a data fault and not a count "
            "mismatch; scoring on the survivors would silently test a thinner null than the bar "
            "describes" % (raw.size - draws.size, raw.size, draws.size, declared),
            4,
        )
    # SIGNED observed against a TWO-SIDED ceiling, and the asymmetry is deliberate.
    #
    # Observed is signed for the same reason as in `_check_primary_decision`: the bar says
    # "Spearman", not "|Spearman|", and an inverted metric is a bug signature in this repo. A
    # negative observed therefore fails this gate rather than clearing it on magnitude.
    #
    # The CEILING stays `quantile(|draws|, 0.95)`. `preregistration.validate_bar` warns that
    # taking abs() turns a one-sided test into a two-sided one, so this is recorded rather than
    # left for a reader to re-derive: measured on a real null it is STRICTER, not looser --
    # quantile(|draws|, .95) = 0.09379 against a signed quantile(draws, .95) = 0.08691. Stricter
    # is the safe direction for a gate, so the two-sided ceiling is kept on purpose.
    observed = float(result["within_locus"])
    upper = float(np.quantile(np.abs(draws), 0.95))
    if observed <= upper:
        return False, (
            "observed %.4f does not clear the null's two-sided 95th percentile %.4f over %d draws"
            % (observed, upper, draws.size)
        )
    return True, "observed %.4f clears the null's two-sided 95th percentile %.4f over %d draws" % (
        observed, upper, draws.size,
    )


def _check_primary_decision(bar: dict, result: dict, panel: dict) -> tuple[bool, str]:
    """Does the conditioned statistic exceed every REACHABLE panel member?

    No numeric margin, because the bar freezes none and inventing one here would be the
    bar-shopping this arm exists to prevent. The comparison is strict `>` against each member's
    own conditioned figure.

    THE OBSERVED STATISTIC IS SIGNED (changed 2026-11-29). It used to be wrapped in `abs()`, which
    returned REGULATORY_SIGNAL for a conditioned Spearman of -0.80 against a panel of 0.10. Two
    reasons that was wrong: the bar's `primary_measurement` says "Spearman", not "|Spearman|", so
    the abs() was an unpre-registered liberty; and in this repo an inverted metric is a documented
    BUG SIGNATURE (calibration / label-column / row-order / class-mapping), not a result. Signed
    comparison needs no threshold -- a negative observed simply fails to exceed a positive panel
    and routes to the pre-registered NO_CONDITIONED_SIGNAL.

    PANEL members keep MAGNITUDE comparison, deliberately: a strongly anti-correlated baseline
    explains real within-locus variation and is a genuine bar to clear.
    """
    observed = float(result["within_locus"])
    beaten, lost = [], []
    for member in bar["panel_order"]:
        value = _member_value(panel, member)
        if value is None:
            continue
        if observed > abs(value):
            beaten.append("%s %.4f" % (member, abs(value)))
        else:
            lost.append("%s %.4f" % (member, abs(value)))

    # BELT AND BRACES. Unreachable once `panel_complete` rejects unscored members, and kept so a
    # caller that bypasses `panel_complete` cannot resurrect the vacuous pass: `all()` over an
    # empty set is True, so an empty comparison set must never be allowed to read as a pass.
    covered = len(beaten) + len(lost)
    if covered != len(bar["panel_order"]):
        raise ScoreRefused(
            "the comparison covered %d of %d declared panel members, so 'exceeds every member' "
            "would be decided over an incomplete set. A comparison that compares nothing is not a "
            "comparison; either score every declared member or let `panel_complete` refuse first"
            % (covered, len(bar["panel_order"])),
            4,
        )

    if lost:
        return False, "observed %.4f does not exceed: %s" % (observed, ", ".join(lost))
    return True, "observed %.4f exceeds every scored member: %s" % (observed, ", ".join(beaten))


def _diagnostics(result: dict) -> list:
    """Notes for the reader that MUST NOT influence the verdict.

    This exists because of a standing discipline in this repo: keep what was MEASURED and what to
    DO about it in separate fields, because conflating them invites motivated reasoning at
    decision time. A negative conditioned statistic is the case in point -- it is a documented bug
    signature here, which is worth saying loudly and is NOT grounds for a different verdict.
    `score()` never reads this list.
    """
    notes = []
    within = result.get("within_locus")
    if isinstance(within, (int, float)) and within == within and within < 0:
        notes.append(
            "the conditioned statistic is NEGATIVE (%.4f). In this repo an inverted metric is a "
            "documented bug signature -- calibration, label column, row order or class mapping -- "
            "rather than an anti-predictive finding. Inspect the pipeline before reading this "
            "verdict as a result. This note did not affect the verdict." % float(within)
        )
    return notes


def score(bar: dict, result: dict, panel: dict) -> dict:
    """Walk the bar's OWN check_order, first match wins. Refuses on anything it cannot read."""
    diagnostics = _diagnostics(result)
    status = str(result.get("status"))
    if status != "SCORED":
        mapped = _STATUS_TO_OUTCOME.get(status)
        if mapped is None:
            raise ScoreRefused(
                "the metric returned status %r and the bar names no outcome for it. Refusing "
                "rather than defaulting: %s" % (status, result.get("refusal_reason") or ""),
                4,
            )
        return {
            "verdict": mapped,
            "decided_at_check": "metric_status",
            "checks": [{"check": "metric_status", "passed": False, "detail": status}],
            "diagnostics": diagnostics,
        }

    checks: list[dict] = []
    for entry in bar["check_order"]:
        name, on_fail = entry[0], entry[1]
        if name == "panel_complete":
            ok, detail = _check_panel_complete(bar, panel)
        elif name == "group_floor":
            ok, detail = _check_group_floor(bar, result)
        elif name == "permutation_null":
            ok, detail = _check_permutation_null(bar, result)
        elif name == "primary_decision":
            ok, detail = _check_primary_decision(bar, result, panel)
        else:
            raise ScoreRefused(
                "the bar names check %r, which this scorer does not implement. Refusing rather "
                "than skipping it: an unimplemented check silently passed is how a grader comes "
                "to disagree with its own bar" % name,
                3,
            )
        checks.append({"check": name, "passed": ok, "detail": detail})
        if not ok:
            outcome = on_fail[1] if isinstance(on_fail, list) else on_fail
            if outcome not in bar["outcomes"]:
                raise ScoreRefused(
                    "check %r fails to outcome %r which is not in the bar's own outcomes list"
                    % (name, outcome),
                    3,
                )
            return {"verdict": outcome, "decided_at_check": name, "checks": checks,
                    "diagnostics": diagnostics}
        if name == "primary_decision":
            outcome = on_fail[0] if isinstance(on_fail, list) else on_fail
            return {"verdict": outcome, "decided_at_check": name, "checks": checks,
                    "diagnostics": diagnostics}

    raise ScoreRefused("the bar's check_order ended without reaching a decision", 3)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--result", required=True,
                    help="JSON from regulatory_metric.regulatory_association")
    ap.add_argument("--panel", required=True,
                    help="JSON mapping each panel member to its own conditioned figure")
    ap.add_argument("--bar", default=str(BAR_PATH))
    ap.add_argument("--out", help="write the verdict here; omitted means print only")
    args = ap.parse_args(argv)

    bar_path = Path(args.bar)
    bar = load_bar(bar_path)
    result = json.loads(Path(args.result).read_text(encoding="utf-8"))
    panel = json.loads(Path(args.panel).read_text(encoding="utf-8"))

    try:
        verdict = score(bar, result, panel)
    except ScoreRefused as exc:
        print("REFUSED: %s" % exc)
        return exc.code

    verdict["bar_sha256"] = bar_sha256(bar_path)
    verdict["bar_frozen"] = bar.get("frozen")
    verdict["bar_amended"] = bar.get("amended")
    verdict["panel_members_declared"] = list(bar["panel_order"])
    verdict["scorer"] = "scripts/regulatory_arm_score.py"

    print("VERDICT %s (decided at %s)" % (verdict["verdict"], verdict["decided_at_check"]))
    for c in verdict["checks"]:
        print("  [%s] %s: %s" % ("PASS" if c["passed"] else "FAIL", c["check"], c["detail"]))
    # PRINTED, not just serialized. A standing lesson in this repo is that a block carried only in
    # JSON is not a disclosure -- two trust-surface layers once reached the artifact and never a
    # human for exactly this reason. Silent when empty, so it is never noise.
    for note in verdict.get("diagnostics") or []:
        print("  DIAGNOSTIC: %s" % note)
    if args.out:
        Path(args.out).write_text(json.dumps(verdict, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
