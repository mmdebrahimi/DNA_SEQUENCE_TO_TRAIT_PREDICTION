"""Does an acceptance-bar panel member point the way the bar needs?

WHY THIS EXISTS. A panel member is a number the primary must beat. On the regulatory-activity arm
one member turned out to be a proxy for the quantity the primary is structurally BELOW, so requiring
the primary to exceed it inverted the purpose of the measurement (`locus_label_shuffled` shuffles the
GROUPING while the primary residualizes BOTH variables by locus mean, so a random grouping makes the
residualization near-identity and the member's conditioned statistic converges on POOLED). Measured
2026-12-05: `wiki/regulatory_control_direction_2026-12-05.md`.

Three guards already existed for neighbouring failures and NONE could see this one:
`panel_is_complete` asks whether every declared member is PRESENT; `panel_reachability` separates
absent from present-but-inert; the scorer refuses when the primary is A MEMBER OF ITS OWN PANEL.
Completeness, membership and reachability are each orthogonal to DIRECTION -- a member can be
present, reachable, distinct from the primary, and still point the wrong way.

PANEL-NEUTRAL ON PURPOSE, and the module is named for the question rather than for either panel so
neither becomes the owner of a shared contract. It imports from no panel; `tests/test_panel_direction`
asserts that, because the one real cycle risk here is the contract learning its consumers' member
names.

WHY AN ORIENTATION PARAMETER IS NOT CEREMONY. Two live panels exist and they DISAGREE. The regulatory
bar treats a HIGHER association as better. The GLM mandated panel in `scripts/glm_baseline_panel_ce`
treats a LOWER cross-entropy as better -- its `paired()` defines a positive delta as the left side
having the lower CE. A guard written for one convention would silently invert on the other.

TWO INDEPENDENT QUESTIONS, reported separately rather than averaged into one verdict:

  1. CONCENTRATION (orientation-free, a distance question). Across redraws, which reference does the
     member's distribution sit on -- the one a correct member concentrates on, or the one that makes
     it inverted? Distances are normalized by the distribution's OWN spread, because "concentrates
     on" is only meaningful in units of its own width. This drives the verdict.
  2. SIDE (orientation-dependent). A null must sit on the WORSE-than-primary side; a null that
     outperforms the real predictor is suspicious whatever it is near. Under BETTER_IS_HIGHER worse
     means lower, under BETTER_IS_LOWER worse means higher. This is corroborating evidence and is
     reported as its own field, never folded into the verdict.

WHAT THIS DELIBERATELY DOES NOT DO. It does not ask whether the member EXCEEDS the primary. A member
legitimately above the primary only means the primary failed; the defect is a member that proxies the
quantity the primary is structurally below. Conflating those two would make every honest failure look
like a broken panel.

IT IS A DISCLOSURE, NOT A GATE. The regulatory bar's `check_order` is frozen and its `frozen_before`
is "any human regulatory-activity model score", so inserting a fifth check would amend a frozen
pre-registration -- a user authority call. Callers attach this beside a verdict; nothing here may
change one.
"""
from __future__ import annotations

from dataclasses import dataclass
from statistics import fmean, pstdev

#: A higher value is better for the primary (e.g. the regulatory arm's association statistic).
BETTER_IS_HIGHER = "better_is_higher"
#: A lower value is better for the primary (e.g. cross-entropy on the GLM mandated panel).
BETTER_IS_LOWER = "better_is_lower"
ORIENTATIONS = (BETTER_IS_HIGHER, BETTER_IS_LOWER)

#: The member's draws sit on the reference a correct member concentrates on.
ORIENTED = "ORIENTED"
#: The member's draws sit on the reference that makes it a proxy for what the primary is below.
INVERTED_CONCENTRATES_ON_FORBIDDEN = "INVERTED_CONCENTRATES_ON_FORBIDDEN"
#: Neither reference wins by the required margin. NOT a pass.
AMBIGUOUS_BETWEEN_REFERENCES = "AMBIGUOUS_BETWEEN_REFERENCES"
#: Fewer draws than the floor. REFUSED rather than answered on a thin sample.
INDETERMINATE_TOO_FEW_DRAWS = "INDETERMINATE_TOO_FEW_DRAWS"
#: The member has no seed, so there is nothing to redraw. Its direction is DECLARED, not measured.
NOT_RANDOMIZED_DECLARATION_ONLY = "NOT_RANDOMIZED_DECLARATION_ONLY"

VERDICTS = (ORIENTED, INVERTED_CONCENTRATES_ON_FORBIDDEN, AMBIGUOUS_BETWEEN_REFERENCES,
            INDETERMINATE_TOO_FEW_DRAWS, NOT_RANDOMIZED_DECLARATION_ONLY)

ROLES = ("null", "baseline")

#: Minimum redraws before a concentration verdict is given. Below this the answer is REFUSED.
MIN_DRAWS = 30

#: How many of its own standard deviations from a reference still counts as concentrating on it.
#: Fixed from the MECHANISM, not tuned to an outcome: a distribution whose centre sits within a few
#: of its own sds of a reference is indistinguishable from being centred there.
NEAR_SD = 3.0

#: How much closer (in sd units) the winning reference must be before the verdict is definitive.
#: Below this ratio the honest answer is AMBIGUOUS rather than a guess.
MIN_SEPARATION_RATIO = 2.0

#: Which reference the draws sit on, reported BESIDE the verdict rather than inside it.
#:
#: Four situations collapse into three verdicts, so the fourth would be lost if the enum carried this
#: alone: `on_neither` and `between` are both AMBIGUOUS but they are different findings, and a reader
#: deciding what to do needs to tell them apart. It is a FIELD and not a fifth verdict deliberately --
#: a new refusal state breaks every consumer written against the old enum, and `verdict_is_a_problem`
#: already flags AMBIGUOUS, so folding them there is the safe direction with no vocabulary change.
CONCENTRATIONS = ("on_expected", "on_forbidden", "between", "on_neither")

#: Marks an argument the caller did not supply, so "absent" is distinguishable from a real 0.0.
_UNSET = object()


class DirectionError(ValueError):
    """A declaration or call that cannot be answered, as distinct from an answer of 'inverted'."""


@dataclass(frozen=True)
class MemberDirection:
    """What direction a panel member is SUPPOSED to point, and why.

    `orientation` is deliberately absent: it is a property of the PANEL, not of one member, so it is
    declared once per panel and passed to `classify_member_direction`. Carrying it per member would
    create as many sources of truth as there are members.
    """

    role: str
    randomized: bool
    why: str
    expected_reference: str | None = None
    forbidden_reference: str | None = None

    def __post_init__(self) -> None:
        if self.role not in ROLES:
            raise DirectionError("role must be one of %r, got %r" % (ROLES, self.role))
        if not self.why or not self.why.strip():
            raise DirectionError("every declaration must carry a non-empty `why`")
        if self.randomized and not (self.expected_reference and self.forbidden_reference):
            raise DirectionError(
                "a randomized member is measurable, so it MUST name both references; got "
                "expected=%r forbidden=%r" % (self.expected_reference, self.forbidden_reference))


def assert_declarations_cover(members, declarations, *, retired=()) -> None:
    """Every panel member must carry a declaration. A new member cannot ship undeclared.

    `retired` widens what a declaration table is ALLOWED to carry, and never what it must. A member
    retired from a panel keeps its declaration on purpose: the measured verdict is usually the
    evidence the retirement rests on, and a disclosure consumer reads this table to go on reporting
    it. Without this parameter the only way to retire a measured member was to delete the record of
    why -- which is the failure mode that made the 2026-12-06 retirement risky.

    Both directions still bite. A panel member with no declaration is `missing` exactly as before,
    and a declaration for a name that is neither live nor retired is still `extra`, so the table
    cannot quietly accumulate entries for members that never existed. `retired` defaults to empty,
    so every caller that wants exact set equality gets it by saying nothing.
    """
    allowed = set(members) | set(retired)
    missing = [m for m in members if m not in declarations]
    extra = [m for m in declarations if m not in allowed]
    if missing or extra:
        raise DirectionError(
            "declaration table does not match the panel: missing=%r extra=%r" % (missing, extra))


def worse_side_of(primary: float, orientation: str) -> str:
    """Which side of the primary a null must sit on. Returns 'below' or 'above'."""
    if orientation not in ORIENTATIONS:
        raise DirectionError("orientation must be one of %r, got %r" % (ORIENTATIONS, orientation))
    return "below" if orientation == BETTER_IS_HIGHER else "above"


def _resolve_references(declaration, references, expected, forbidden):
    """Resolve the two reference VALUES, by NAME whenever a declaration governs the call.

    A declaration names its references instead of valuing them because both are runtime quantities of
    whichever substrate is being scored. Until this function existed those names were read only for
    `.randomized`, so a caller could pass `expected=`/`forbidden=` the wrong way round and the verdict
    would invert with nothing able to catch it -- measured on the real committed draws, where swapping
    them turns INVERTED into ORIENTED. Resolving here closes that by construction, because the
    declaration decides which name is the expected one and the caller no longer gets a say.

    SCOPE, because the phrase "impossible by construction" would over-claim: this removes a ROLE swap.
    It does NOT check that a name was mapped to the right QUANTITY -- a caller who resolves
    `signal_destroyed_zero` to the pooled statistic still receives a confident wrong answer, and no
    pure function can know better.
    """
    governed = declaration is not None and (
        declaration.expected_reference or declaration.forbidden_reference)
    if governed:
        if expected is not _UNSET or forbidden is not _UNSET:
            raise DirectionError(
                "this call is governed by a declaration naming %r / %r, so the references are "
                "resolved from those names; passing `expected=`/`forbidden=` as well re-opens "
                "exactly the swap this refusal exists to make impossible"
                % (declaration.expected_reference, declaration.forbidden_reference))
        if references is None:
            raise DirectionError(
                "a declaration NAMES its references rather than valuing them, so `references` is "
                "required: a mapping from each name to its value on the substrate being scored")
        missing = [n for n in (declaration.expected_reference, declaration.forbidden_reference)
                   if n not in references]
        if missing:
            raise DirectionError(
                "`references` does not carry %r, so the declaration cannot be resolved; it has %r"
                % (missing, sorted(references)))
        return (float(references[declaration.expected_reference]),
                float(references[declaration.forbidden_reference]))
    if expected is _UNSET or forbidden is _UNSET:
        raise DirectionError(
            "with no declaration to resolve them by name, both `expected` and `forbidden` are "
            "required")
    return float(expected), float(forbidden)


def classify_member_direction(draws, *, expected=_UNSET, forbidden=_UNSET, orientation,
                              primary=None, min_draws=MIN_DRAWS, near_sd=NEAR_SD,
                              min_separation_ratio=MIN_SEPARATION_RATIO, abs_tol=None,
                              declaration=None, references=None) -> dict:
    """Which reference do these redraws concentrate on, and does the member sit on the worse side?

    `draws` are the member's values across seeds. `expected` is the value a correct member
    concentrates on; `forbidden` is the one that makes it a proxy for what the primary is below.
    When a `declaration` governs the call those two are resolved BY NAME from `references` and passing
    them directly is refused. `primary` is optional and enables the side check only.

    NEARNESS IS TWO TESTS AND EITHER ONE SUFFICES. A centre is "on" a reference when it is within
    `near_sd` of its own spreads of it (is it statistically distinguishable from being centred there?)
    OR within `abs_tol` of it in the quantity's own units (is the gap one that MATTERS here?). The
    absolute arm therefore only ever ADDS nearness; it can never take it away. `abs_tol` has no
    default and no module-level value, because the scale at which a difference matters is a property
    of the substrate -- a regulatory conditioning cost, a cross-entropy nat -- and a pure contract
    cannot know it. With `abs_tol=None` the absolute arm never fires, which in the DEGENERATE-spread
    branch leaves exactly-on-the-reference as the only route to a decisive verdict.

    Refuses rather than guesses: too few draws, or a declaration saying the member is not randomized,
    each return their own verdict instead of a concentration answer -- and a centre near NEITHER
    reference is AMBIGUOUS, never decided on a ratio of two large distances.
    """
    if orientation not in ORIENTATIONS:
        raise DirectionError("orientation must be one of %r, got %r" % (ORIENTATIONS, orientation))
    if declaration is not None and not declaration.randomized:
        return {"verdict": NOT_RANDOMIZED_DECLARATION_ONLY, "n_draws": len(list(draws)),
                "why": ("this member has no seed, so there is nothing to redraw; its direction is a "
                        "DECLARATION about its definition and reporting it as a measurement would be "
                        "an over-claim")}
    expected, forbidden = _resolve_references(declaration, references, expected, forbidden)

    vals = [float(v) for v in draws]
    if len(vals) < min_draws:
        return {"verdict": INDETERMINATE_TOO_FEW_DRAWS, "n_draws": len(vals),
                "min_draws": min_draws,
                "why": "a concentration verdict on fewer than %d redraws is a guess" % min_draws}

    centre = fmean(vals)
    spread = pstdev(vals)
    raw_exp = abs(centre - expected)
    raw_forb = abs(centre - forbidden)
    degenerate_spread = spread == 0.0
    if degenerate_spread:
        # Every draw identical: the seed does not move the member at all.
        #
        # DECIDE ON RAW DISTANCE, which is what this comment always promised and what the first
        # version did NOT do. That version mapped every non-zero distance to inf, so an INERT null
        # sitting midway between the two references produced inf/inf = nan; `nan < ratio` is False,
        # execution fell through to `z_exp < z_forb` (inf < inf, also False), and the function
        # returned INVERTED on no evidence at all. Confidently wrong is the dangerous direction, and
        # an inert null is exactly the input that lands here.
        #
        # With a degenerate spread "near" can only mean EXACTLY ON the reference -- comparing a raw
        # distance against a threshold expressed in sd units would be meaningless -- and the
        # separation rule then does the rest, so midway stays AMBIGUOUS.
        z_exp, z_forb = raw_exp, raw_forb
        near_exp, near_forb = raw_exp == 0.0, raw_forb == 0.0
    else:
        z_exp = raw_exp / spread
        z_forb = raw_forb / spread
        near_exp, near_forb = z_exp <= near_sd, z_forb <= near_sd
    # THE ABSOLUTE ARM. Distance in the quantity's own units, which the sd test cannot see: a member
    # with a very small spread is many of its own spreads from a reference it is sitting almost
    # exactly on. Either test alone is sufficient, so this only ADDS nearness -- an AND would have
    # cost the real finding its threshold invariance, since at near_sd=1.0 the committed member is
    # 1.31 spreads from the forbidden reference and is decisive only via its absolute distance.
    if abs_tol is not None:
        near_exp = near_exp or raw_exp <= abs_tol
        near_forb = near_forb or raw_forb <= abs_tol

    if near_forb and not near_exp:
        verdict, concentration = INVERTED_CONCENTRATES_ON_FORBIDDEN, "on_forbidden"
    elif near_exp and not near_forb:
        verdict, concentration = ORIENTED, "on_expected"
    elif near_exp and near_forb:
        # BOTH near: the separation rule arbitrates between two references the draws genuinely sit
        # near, and a thin margin stays AMBIGUOUS.
        lo, hi = sorted((z_exp, z_forb))
        if lo == 0.0 or (hi / lo) < min_separation_ratio:
            verdict, concentration = AMBIGUOUS_BETWEEN_REFERENCES, "between"
        else:
            verdict = ORIENTED if z_exp < z_forb else INVERTED_CONCENTRATES_ON_FORBIDDEN
            concentration = "on_expected" if z_exp < z_forb else "on_forbidden"
    else:
        # NEITHER near, and this branch is the fix. The separation rule used to reach here and return
        # a decisive verdict on the RATIO of two large distances, so a member concentrating on nothing
        # was reported as concentrating on whichever reference it happened to be relatively closer to:
        # measured, a centre 0.08 from the forbidden reference -- eleven times the conditioning cost
        # -- was called INVERTED, with 22 such centres in one scan. "Relatively closer to" is not
        # "concentrates on", so the honest answer is that neither reference describes these draws.
        verdict, concentration = AMBIGUOUS_BETWEEN_REFERENCES, "on_neither"

    out = {
        "verdict": verdict,
        # WHICH reference the draws sit on, beside the verdict and never inside it. `on_neither` and
        # `between` are both AMBIGUOUS and are different findings; this is where they separate.
        "concentration": concentration,
        "n_draws": len(vals),
        "centre": centre,
        "spread": spread,
        "sds_from_expected": z_exp,
        "sds_from_forbidden": z_forb,
        # Distance in the quantity's own units, which is what the absolute arm tests against. Always
        # present, so a reader can see the gap without having to undo the sd normalisation.
        "distance_from_expected": raw_exp,
        "distance_from_forbidden": raw_forb,
        "abs_tol": abs_tol,
        # When the spread is degenerate the two figures above are RAW distances, not sd multiples.
        # Flagged rather than silently unit-switched: a reader comparing them to `near_sd` otherwise
        # compares two different units.
        "spread_is_degenerate": degenerate_spread,
        "expected_reference_value": float(expected),
        "forbidden_reference_value": float(forbidden),
        "orientation": orientation,
        "rule": ("a centre is ON a reference when it is within %.1f of its own spreads of it OR "
                 "within abs_tol=%s of it in the quantity's own units -- either test suffices. When "
                 "BOTH references are on, the closer wins only by a factor of %.1f, else AMBIGUOUS. "
                 "When NEITHER is, the answer is AMBIGUOUS/on_neither: a ratio of two large "
                 "distances is relative closeness, not concentration"
                 % (near_sd, abs_tol, min_separation_ratio)),
    }
    if primary is not None:
        must_sit = worse_side_of(float(primary), orientation)
        actually = "below" if centre < float(primary) else "above"
        out["side_check"] = {
            "primary": float(primary),
            "a_null_must_sit": must_sit,
            "member_actually_sits": actually,
            "sits_on_worse_side_of_primary": actually == must_sit,
            "note": ("corroborating evidence only, never folded into the verdict: a null that "
                     "outperforms the real predictor is suspicious whatever reference it is near"),
        }
    return out


def verdict_is_a_problem(verdict: str) -> bool:
    """Is this verdict one a reader must act on? Kept separate so no caller re-derives the set."""
    if verdict not in VERDICTS:
        raise DirectionError("unknown verdict %r" % verdict)
    return verdict in (INVERTED_CONCENTRATES_ON_FORBIDDEN, AMBIGUOUS_BETWEEN_REFERENCES)
