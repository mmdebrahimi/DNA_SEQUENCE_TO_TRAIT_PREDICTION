"""How a multi-seed generator result is read -- FROZEN BEFORE ANY OF THOSE RESULTS EXIST.

WHY THE TIMING IS THE WHOLE POINT. Four runs are in flight on the GPU host as this is written: three
real seeds and one shuffled-label control. Writing the decision rule afterwards means choosing a
threshold that the numbers have already suggested, and this project has paid for that once -- a bar
was frozen before the mechanism analysis that said what a correct result could even achieve, and it
then rejected a real gain and demanded an impossible one. So the rule is written now, while the
answer is genuinely unknown, exactly as `design_bar_verdict` was written before a generator existed.

WHAT IT DOES NOT DO. It does not replace the frozen design bar. `design_bar_verdict.grade_cell`
grades ONE run against the bar's four outcomes; this reads a SET of runs and answers a different
question -- is the set interpretable at all, and does its centre clear the null once its own spread
is accounted for. A single run cannot answer that, which is why three were bought.

THE CONTROL IS EVALUATED FIRST AND IT CAN WITHHOLD EVERYTHING. With activity labels permuted the
model must score near zero. If it does not, something connects the label to the output that should
not, and every real number in the set is uninterpretable regardless of how good it looks. That
ordering is deliberate: the bacterial arm's recorded failure is a set where the model and both nulls
all scored worse than uniform and the delta between them carried no information.

THE SCATTER RULE IS SCALE-FREE ON PURPOSE, AND ITS FIRST VERSION WAS WRONG. "Is the spread too wide"
is answered against the DYNAMIC RANGE OF THE QUESTION -- the null-to-ceiling span, which is the whole
interval a meaningful answer can land in. If twice the standard error of the mean exceeds that span,
the set cannot distinguish "at the null" from "at the ceiling" and is too imprecise to support any
claim, so the actionable reading is BUY MORE SEEDS. Only once the set is precise enough does the
mean's position decide, and a tight set sitting at the null means the effect is absent at THIS
duration and size -- buy duration or size, not seeds. That distinction is the actionable part.

The first version compared the standard deviation against the GAP to the null instead, and its own
test killed it before any real data arrived: a set at [0.205, 0.208, 0.209] -- tight, and sitting
almost exactly ON the null -- graded SCATTERED, because any nonzero spread exceeds a near-zero gap.
That is precisely backwards; it is the tightest possible null result. Recorded rather than quietly
corrected, because the failure mode generalises: a ratio whose denominator can approach zero is not
scale-free, it is unstable, and it fails in the regime the experiment is most likely to produce.

The ONE asserted number here is the control's near-zero band, and it is flagged as asserted rather
than dressed up as derived.

THE CEILING IS DISCLOSED, NEVER ENFORCED. A mean above the committed real-sequence ceiling is the
signature of oracle-circular selection rather than design. Whether that should be a hard
INSTRUMENT_INVALID tripwire is a USER AUTHORITY question that has been surfaced and NOT adopted, so
this module reports the breach loudly and does not act on it. Enforcing an unratified bar would be
taking the decision quietly, which is the thing being avoided.
"""
from __future__ import annotations

import statistics
from dataclasses import dataclass, field

#: ASSERTED, not derived -- and flagged everywhere it is used. The committed uniform arm at this same
#: per-stratum count scored rho 0.0301 on K562, so this is roughly 3x a measured no-information draw,
#: chosen wide so the gate does not false-fire on one unlucky control. It is a single draw's worth of
#: evidence, not a measured noise band; a control that lands between 0.03 and 0.10 is reported as
#: BORDERLINE rather than silently passed.
CONTROL_NEAR_ZERO_ABS = 0.10
CONTROL_BORDERLINE_ABS = 0.03
MIN_SEEDS = 3
#: Standard errors of the mean the centre must clear the null by. 2.0 is conventional, asserted, and
#: stated as such; with n=3 the standard error is sd/sqrt(3), so this is a deliberately modest bar.
SE_MULTIPLE = 2.0

OUTCOMES = (
    "CONTROL_FAILED_EVERYTHING_WITHHELD",
    "INSUFFICIENT_SEEDS",
    "SCATTERED_NEEDS_MORE_SEEDS",
    "BEATS_NULL",
    "INDISTINGUISHABLE_FROM_NULL_PROMOTES_DURATION_AND_SIZE",
)


class SpreadError(ValueError):
    """Raised rather than returning a verdict on an input the rule cannot read."""


@dataclass
class SeedRun:
    seed: int
    monotonicity: float | None
    lift: float | None = None


@dataclass
class SpreadVerdict:
    outcome: str
    reason: str
    reportable: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        return {"outcome": self.outcome, "reason": self.reason,
                "reportable": dict(self.reportable)}


def grade_spread(
    *,
    seeds: list[SeedRun],
    control_monotonicity: float | None,
    null_monotonicity: float,
    ceiling_monotonicity: float,
) -> SpreadVerdict:
    """Read a SET of runs. First match wins; the control gate is evaluated before anything else."""
    if control_monotonicity is None:
        raise SpreadError(
            "the shuffled-label control carries no monotonicity. It is evaluated FIRST and can "
            "withhold every real number, so an unscored control cannot be waved through -- a set "
            "whose plumbing was never checked is not a set with a clean control.")

    ctrl = abs(control_monotonicity)
    if ctrl > CONTROL_NEAR_ZERO_ABS:
        return SpreadVerdict(
            "CONTROL_FAILED_EVERYTHING_WITHHELD",
            "the shuffled-label control scored |%.4f|, above the asserted near-zero band of %.2f. "
            "With labels permuted the model must score near zero, so something connects the label "
            "to the output that should not. Every real seed in this set is uninterpretable and no "
            "design number is reported." % (control_monotonicity, CONTROL_NEAR_ZERO_ABS),
            {"control_monotonicity": control_monotonicity,
             "real_seed_numbers_withheld": True,
             "band_is_asserted_not_derived": True})

    scored = [s for s in seeds if s.monotonicity is not None]
    if len(scored) < MIN_SEEDS:
        return SpreadVerdict(
            "INSUFFICIENT_SEEDS",
            "%d of the required %d real seeds carry a monotonicity. A spread is the quantity this "
            "set exists to produce, and it cannot be formed from fewer." % (len(scored), MIN_SEEDS),
            {"seeds_scored": len(scored), "seeds_required": MIN_SEEDS})

    vals = [s.monotonicity for s in scored]
    mean = statistics.fmean(vals)
    sd = statistics.stdev(vals) if len(vals) > 1 else 0.0
    gap = mean - null_monotonicity
    se = sd / (len(vals) ** 0.5) if sd else 0.0

    base = {
        "seeds_scored": len(vals),
        "per_seed_monotonicity": {s.seed: s.monotonicity for s in scored},
        "mean": round(mean, 4), "sd": round(sd, 4), "range": [round(min(vals), 4), round(max(vals), 4)],
        "null_monotonicity": null_monotonicity,
        "gap_to_null": round(gap, 4),
        "standard_error_of_mean": round(se, 4),
        "ceiling_monotonicity": ceiling_monotonicity,
        "control_monotonicity": control_monotonicity,
        "control_is_borderline": CONTROL_BORDERLINE_ABS < ctrl <= CONTROL_NEAR_ZERO_ABS,
        "fraction_of_ceiling": (round(mean / ceiling_monotonicity, 4)
                                if ceiling_monotonicity else None),
        "fraction_of_ceiling_caveat": (
            "a single fraction of a pooled ceiling is denominator-dependent; quote it as indicative "
            "and carry the sd, never as a precise share of achievable signal"),
    }
    if mean > ceiling_monotonicity:
        base["ABOVE_CEILING_DISCLOSURE"] = (
            "the mean (%.4f) EXCEEDS the committed real-sequence ceiling (%.4f). A generator cannot "
            "honestly beat genuinely on-target sequence judged by the same oracle, so this is the "
            "signature of oracle-circular selection rather than design. Whether it should be a hard "
            "tripwire is an OPEN user-authority question that has NOT been adopted, so it is "
            "disclosed here and deliberately not acted on." % (mean, ceiling_monotonicity))

    span = ceiling_monotonicity - null_monotonicity
    base["null_to_ceiling_span"] = round(span, 4)
    base["precision_needed_vs_available"] = {
        "two_se": round(SE_MULTIPLE * se, 4), "span": round(span, 4)}
    if span > 0 and SE_MULTIPLE * se > span:
        return SpreadVerdict(
            "SCATTERED_NEEDS_MORE_SEEDS",
            "twice the standard error of the mean (%.4f) exceeds the whole null-to-ceiling span "
            "(%.4f), so this set cannot tell 'at the null' from 'at the ceiling' and supports no "
            "claim in either direction -- the limiting factor is PRECISION, not the effect. Promote "
            "the more-seeds arm rather than quoting the mean (%.4f, sd %.4f)."
            % (SE_MULTIPLE * se, span, mean, sd),
            base)

    if gap > SE_MULTIPLE * se:
        return SpreadVerdict(
            "BEATS_NULL",
            "the mean (%.4f) clears the null (%.4f) by %.4f, more than %.1f standard errors "
            "(%.4f). Report the SPREAD and the oracle's own held-out Spearman alongside it; the "
            "judge is moderate and the verdict is valid only to its precision."
            % (mean, null_monotonicity, gap, SE_MULTIPLE, se),
            base)

    return SpreadVerdict(
        "INDISTINGUISHABLE_FROM_NULL_PROMOTES_DURATION_AND_SIZE",
        "the mean (%.4f) does not clear the null (%.4f) by %.1f standard errors (gap %.4f, se "
        "%.4f). This is a result about THIS duration at THIS model size, not about the approach: "
        "VRAM was measured at 12.3%% of free, so size was not the constraint, and the duration and "
        "larger-model arms are declared planned and are promoted by this outcome rather than "
        "cancelled by it." % (mean, null_monotonicity, SE_MULTIPLE, gap, se),
        base)
