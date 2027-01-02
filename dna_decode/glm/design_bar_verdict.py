"""The frozen human design bar's verdict ladder, as a pure function. Written BEFORE any number.

WHY NOW, WITH NOTHING TO GRADE. `wiki/human_design_bar_2026-11-22.json` is pre-registered -- its own
`frozen_before` field says it was fixed before any activity-conditioned generator existed. A ladder
written at RESULTS time can be tuned to the result without anyone intending it, and this project has
the receipts: a registered prediction graded from unpaired medians when the bar meant paired; a
verdict ladder whose threshold judged the wrong quantity; a 'most conservative clearing cut' that was
then dominated on held-out data. Writing the ladder while there is nothing to grade is the cheapest
available protection against all three.

THE LADDER IS THE BAR'S, NOT MINE. The four outcomes and their order are copied from
`outcomes_ordered_first_match_wins`; the conditions are transcribed, not reinterpreted. A fifth
outcome is NOT added -- the bar's outcome set is closed, and widening it would be an acceptance-bar
change, which is the user's call and not a side effect of writing a scorer.

SO AN UNRESOLVABLE INPUT RAISES RATHER THAN RETURNING A VERDICT. The distinction that forces this:
the bar separates DESIGNS_TO_SPEC_BEYOND_4MERS from DESIGNS_TO_SPEC_NOT_BEYOND_4MERS purely on
whether the lift exceeds the null's by more than the seed spread. If the lift was never measured,
treating it as 'did not exceed' silently converts a measurement gap into the weaker SUCCESS verdict.
That direction is conservative, which is exactly what makes it tempting and wrong: it reports a
result where none was computed. `MissingMeasurement` is raised instead.

THE TOLERANCE IS NEVER A CONSTANT. The bar says so in `no_numeric_tolerance_is_frozen_here`: the
tolerance is the generated set's OWN seed spread, derived in the run, because freezing a constant now
would be guessing at a scale nobody has measured. So `lift_seed_spread` has NO default and a `None`
raises.

THE COPYING CHECK IS DELEGATED, NOT REIMPLEMENTED. `scripts/glm_copying_penalty.py` owns it, including
the rule that matters most -- an ABSOLUTE verbatim-reproduction test evaluated BEFORE any ratio,
because a ratio against a sampled baseline missed total memorisation at 150 of 150 bp. This module
consumes that verdict STRING and never recomputes a substring.
"""
from __future__ import annotations

from dataclasses import dataclass, field

#: Copied from the bar's `outcomes_ordered_first_match_wins`, in its order. First match wins.
OUTCOMES = (
    "INSTRUMENT_INVALID",
    "DESIGNS_TO_SPEC_BEYOND_4MERS",
    "DESIGNS_TO_SPEC_NOT_BEYOND_4MERS",
    "NO_TARGET_CONTROL",
)
#: The copying state the bar names as instrument-invalidating. Produced by glm_copying_penalty.verdict.
COPYING_INVALIDATES = "VERBATIM_REPRODUCTION"


class MissingMeasurement(ValueError):
    """A quantity the ladder needs was not supplied. Refuse rather than infer an outcome from it."""


@dataclass
class ArmScore:
    """One arm's score against the chance level the uniform sanity gate compares to."""
    name: str
    score: float | None
    chance_level: float | None

    def below_chance(self) -> bool | None:
        if self.score is None or self.chance_level is None:
            return None
        return self.score < self.chance_level


@dataclass
class CellMeasurement:
    """Everything the ladder needs for ONE cell. Cells are never pooled (the bar says so)."""
    cell: str
    oracle_gate_passed: bool | None = None
    targets_requested: int = 0
    targets_scored: int = 0
    copying_verdict: str | None = None
    sanity_arms: tuple[ArmScore, ...] = ()
    monotonicity: float | None = None
    # The matched uniform control at the SAME n. The bar freezes no numeric tolerance because
    # the tolerance is meant to come from the run's OWN controls -- that is how the secondary
    # quantity is graded (against the seed spread), and the primary needs the same treatment.
    # A sign is not a signal: measured 2026-12-31, run A scored 0.0332 against a uniform
    # control of 0.0301 at n=1200 and the old `> 0` test called that DESIGNS_TO_SPEC.
    control_monotonicity: float | None = None
    # The dispersion of the PRIMARY, on the same footing the secondary already has. Measured
    # 2026-12-31: run A cleared its control by 0.0031, which is 0.12x the known seed-to-seed
    # noise of this very statistic (0.0254), so "exceeds the control" without a scale is as
    # empty as "has a positive sign". There is no default -- one run has no spread, and that
    # is a real answer, not a gap to fill.
    monotonicity_spread: float | None = None
    top_target_lift: float | None = None
    null_top_target_lift: float | None = None
    lift_seed_spread: float | None = None
    notes: dict = field(default_factory=dict)


@dataclass
class CellVerdict:
    cell: str
    outcome: str
    reason: str
    reportable: dict

    def as_dict(self) -> dict:
        return {"cell": self.cell, "outcome": self.outcome, "reason": self.reason,
                "reportable": dict(self.reportable)}


def _missing_target_cells(m: CellMeasurement) -> int:
    if m.targets_requested <= 0:
        raise MissingMeasurement(
            "%s: targets_requested is %d. The ladder cannot tell 'no target was requested' from "
            "'the field was not filled in', and the bar invalidates the instrument on a MISSING "
            "cell-by-target cell -- so the requested count must be stated."
            % (m.cell, m.targets_requested))
    return max(0, m.targets_requested - m.targets_scored)


def _why_no_control(m: "CellMeasurement") -> str:
    """Say WHICH way the cell landed here: unresolved, negative, or on its own noise floor.

    The third is the case the old `> 0` test hid, and it reads completely differently from the
    first two -- a generator that produced a positive number which happens to equal uniform noise
    is not the same object as one that produced nothing.
    """
    if m.monotonicity is None:
        return "unresolved"
    if m.control_monotonicity is None:
        return "%.4f with no control to compare it against" % m.monotonicity
    if m.monotonicity <= 0:
        return "%.4f, not positive (its matched uniform control is %.4f)" % (
            m.monotonicity, m.control_monotonicity)
    margin = m.monotonicity - m.control_monotonicity
    if margin <= 0:
        return ("%.4f, which does NOT exceed its own matched uniform control %.4f -- a positive "
                "sign on the noise floor is not target control"
                % (m.monotonicity, m.control_monotonicity))
    return ("%.4f against a matched uniform control of %.4f: a margin of %.4f that does not exceed "
            "the spread %.4f, so it is inside the noise of its own estimate"
            % (m.monotonicity, m.control_monotonicity, margin, m.monotonicity_spread))


def grade_cell(m: CellMeasurement) -> CellVerdict:
    """Return ONE of the bar's four outcomes for one cell, first match wins. Never pools."""
    missing = _missing_target_cells(m)
    if m.oracle_gate_passed is None:
        raise MissingMeasurement(
            "%s: oracle_gate_passed is None. It is the bar's control zero -- a weak oracle makes "
            "every design verdict uninterpretable -- so its state cannot be left unstated." % m.cell)
    if m.copying_verdict is None:
        raise MissingMeasurement(
            "%s: copying_verdict is None. The bar invalidates the instrument when the copying check "
            "returns %s, so a run without that check cannot be graded. Delegate to "
            "scripts/glm_copying_penalty.py:verdict." % (m.cell, COPYING_INVALIDATES))

    below = [a.name for a in m.sanity_arms if a.below_chance()]
    unknown = [a.name for a in m.sanity_arms if a.below_chance() is None]
    if unknown:
        raise MissingMeasurement(
            "%s: sanity arm(s) %s carry no score or no chance level. The uniform gate is evaluated "
            "FIRST and a positive delta between two sub-chance predictors reads as a result and is "
            "not one, so an unscored arm cannot be waved through." % (m.cell, unknown))

    # ---- 1. INSTRUMENT_INVALID (bar order: first) -------------------------------------------
    invalid: list[str] = []
    if below:
        invalid.append("uniform sanity gate fired: %s below chance" % ", ".join(below))
    if not m.oracle_gate_passed:
        invalid.append("the oracle failed its own gate for this cell")
    if missing:
        invalid.append("%d of %d cell-by-target cells missing" % (missing, m.targets_requested))
    if m.copying_verdict == COPYING_INVALIDATES:
        invalid.append("the copying check returned %s" % COPYING_INVALIDATES)
    if invalid:
        return CellVerdict(
            m.cell, "INSTRUMENT_INVALID",
            "; ".join(invalid) + ". No design number is reported for this cell, and a missing cell "
            "is not averaged over.",
            {"monotonicity_withheld": True, "copying_verdict": m.copying_verdict,
             "targets_scored": m.targets_scored, "targets_requested": m.targets_requested})

    # ---- the primary quantity, needed by every remaining branch -----------------------------
    if m.monotonicity is not None and m.monotonicity > 0 and m.control_monotonicity is None:
        raise MissingMeasurement(
            "%s: monotonicity is %.4f but control_monotonicity is None. The bar freezes NO numeric "
            "tolerance because the tolerance comes from the run's own controls, so there is no "
            "default to fall back on; grading a positive SIGN as target control would report "
            "success for a value that may sit on the noise floor." % (m.cell, m.monotonicity))
    if m.monotonicity is not None and m.monotonicity > 0:
        if m.control_monotonicity is None:
            raise MissingMeasurement(
                "%s: monotonicity is %.4f but control_monotonicity is None. The bar freezes NO "
                "numeric tolerance because the tolerance comes from the run's own controls, so "
                "there is no default; grading a positive SIGN as target control would report "
                "success for a value that may sit on the noise floor." % (m.cell, m.monotonicity))
        if m.monotonicity > m.control_monotonicity and m.monotonicity_spread is None:
            raise MissingMeasurement(
                "%s: monotonicity %.4f exceeds its control %.4f by %.4f, but monotonicity_spread "
                "is None, so the margin has no scale. A single run HAS no spread -- that is why "
                "the multi-seed rule exists (dna_decode/glm/seed_spread.py) -- and inventing one "
                "here would grade a one-seed run the frozen rule refuses to grade."
                % (m.cell, m.monotonicity, m.control_monotonicity,
                   m.monotonicity - m.control_monotonicity))
        if m.monotonicity_spread is not None and m.monotonicity_spread < 0:
            raise MissingMeasurement(
                "%s: monotonicity_spread is %r. A spread is a non-negative dispersion; negative, "
                "used as a tolerance, makes the comparison pass automatically."
                % (m.cell, m.monotonicity_spread))
    resolved_positive = (
        m.monotonicity is not None and m.control_monotonicity is not None
        and m.monotonicity_spread is not None
        and (m.monotonicity - m.control_monotonicity) > m.monotonicity_spread)

    if resolved_positive:
        if m.top_target_lift is None or m.null_top_target_lift is None:
            raise MissingMeasurement(
                "%s: monotonicity is resolved and positive, so the ladder must separate "
                "DESIGNS_TO_SPEC_BEYOND_4MERS from DESIGNS_TO_SPEC_NOT_BEYOND_4MERS -- and those "
                "differ ONLY on the top-target lift against the activity-stratified null. Treating "
                "an unmeasured lift as 'did not exceed' would report the weaker SUCCESS verdict for "
                "a quantity nobody computed." % m.cell)
        if m.lift_seed_spread is None:
            raise MissingMeasurement(
                "%s: lift_seed_spread is None. The bar freezes NO numeric tolerance -- the tolerance "
                "IS the generated set's own seed spread, derived in the run -- so there is no "
                "default to fall back on and inventing one would be guessing at the scale."
                % m.cell)
        if m.lift_seed_spread < 0:
            raise MissingMeasurement(
                "%s: lift_seed_spread is %r. A spread is a non-negative dispersion; a negative value "
                "is a sign error, and used as a tolerance it would make the comparison pass "
                "automatically." % (m.cell, m.lift_seed_spread))
        margin = m.top_target_lift - m.null_top_target_lift
        reportable = {"monotonicity": m.monotonicity,
                      "control_monotonicity": m.control_monotonicity,
                      "monotonicity_margin_over_control": m.monotonicity - m.control_monotonicity,
                      "monotonicity_spread": m.monotonicity_spread,
                      "top_target_lift": m.top_target_lift,
                      "null_top_target_lift": m.null_top_target_lift, "margin": margin,
                      "lift_seed_spread": m.lift_seed_spread,
                      "copying_verdict": m.copying_verdict}
        # ---- 2. DESIGNS_TO_SPEC_BEYOND_4MERS -------------------------------------------------
        if margin > m.lift_seed_spread:
            return CellVerdict(
                m.cell, "DESIGNS_TO_SPEC_BEYOND_4MERS",
                "target monotonicity %.4f is resolved and positive, and the top-target lift exceeds "
                "the activity-stratified null's by %.4f, more than the generated set's own seed "
                "spread %.4f. This does NOT show the sequence is functional in vivo: the oracle is a "
                "~0.5-correlation MPRA-trained predictor, not an assay."
                % (m.monotonicity, margin, m.lift_seed_spread), reportable)
        # ---- 3. DESIGNS_TO_SPEC_NOT_BEYOND_4MERS ---------------------------------------------
        return CellVerdict(
            m.cell, "DESIGNS_TO_SPEC_NOT_BEYOND_4MERS",
            "target monotonicity %.4f is resolved and positive, but the lift margin %.4f does not "
            "exceed the seed spread %.4f. The generator hits the target and so does a 4-mer model: "
            "target-hitting is real and the architecture is not earning its keep. Report BOTH; do "
            "not quote the monotonicity alone."
            % (m.monotonicity, margin, m.lift_seed_spread), reportable)

    # ---- 4. NO_TARGET_CONTROL ----------------------------------------------------------------
    return CellVerdict(
        m.cell, "NO_TARGET_CONTROL",
        "target monotonicity is %s while the oracle and uniform gates both passed, so conditioning "
        "did not take. Check that the conditioning signal MOVES the output before concluding "
        "anything about capacity -- an invariance from an unverified knob is plumbing, not a null "
        "result." % _why_no_control(m),
        {"monotonicity": m.monotonicity, "control_monotonicity": m.control_monotonicity,
         "copying_verdict": m.copying_verdict})


def grade(measurements) -> dict:
    """Grade every cell separately. REFUSES to emit a pooled headline."""
    out = {}
    for m in measurements:
        if m.cell in out:
            raise MissingMeasurement("cell %r supplied twice" % m.cell)
        out[m.cell] = grade_cell(m).as_dict()
    return {
        "bar": "wiki/human_design_bar_2026-11-22.json",
        "per_cell": out,
        "pooled_headline": None,
        "why_no_pooled_headline": (
            "the bar states HepG2 and K562 are different assays in different cells that have already "
            "been measured CONTRADICTING each other on a related verdict, so pooling would average a "
            "disagreement into a number describing neither"),
    }
