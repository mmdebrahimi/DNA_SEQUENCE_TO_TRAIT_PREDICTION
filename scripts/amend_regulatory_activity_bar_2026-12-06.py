"""Retire `locus_label_shuffled` from `panel_order`: it is not a correctly-shaped null, and as a
threshold it is a quantity of the wrong kind. Corrective amendment, 2026-12-06.

AUTHORITY. Delegated user authority. The instruction, verbatim, in answer to two decisions put to
the user as an authority call: "Decision 1 - should the direction verdict become a gating check?
==> knowing our north star, use your best judgement." / "Decision 2 - should locus_label_shuffled
stay as a number the primary must exceed? I have not idea, again use your best judgement since your
knowledge on the matter is higher than mine".

THIS AMENDMENT SUPERSEDES THE LEGITIMACY PROOF BOTH PRIOR AMENDMENTS RELIED ON, AND SAYS SO FIRST.
The 2026-12-01 and 2026-12-02 amendments each asserted `panel_order` byte-identical as the mechanical
proof that the set of figures a primary must EXCEED did not move. THIS ONE MOVES IT. The binding
threshold falls from 0.2976 (`locus_label_shuffled`) to 0.2884 (`kmer_ridge`). That is a LOWERING of
the bar and it is recorded here in those words rather than described as a clarification.

WHY IT IS STILL NOT BAR-SHOPPING -- the grounds, every one of which holds without reference to any
model's score, and each of which was already recorded in code before this amendment was written:

  1. IT IS NOT A CORRECTLY-SHAPED NULL. It permutes the GROUPING vector and leaves the predictor
     alone (`regulatory_baselines.locus_label_shuffled_null`), while the primary residualizes BOTH
     variables by locus mean. Under a random grouping every locus mean collapses toward the global
     mean, the residualization approaches the identity, and the member's conditioned statistic
     converges on the primary's POOLED statistic rather than on zero. A null destroys SIGNAL; this
     one destroys the CONDITIONING.
  2. ITS CONTRACTED BEHAVIOUR IS THEREFORE UNREACHABLE BY CONSTRUCTION, on this substrate and on
     every other. Its declared `expected_reference` is `signal_destroyed_zero`. No substrate, seed
     or metric argument brings a grouping shuffle to zero. This is the IDENTICAL ground on which
     `mean_profile` was retired 2026-12-01 (vacuous by construction) and `tissue_label_shuffled`
     2026-12-02 (contracted control unsatisfiable under the pinned locus definition). This is the
     third member of one family, disposed of the same way.
  3. THE CORRECTLY-SHAPED NULL ALREADY EXISTS IN THIS BAR, AS A SEPARATE CHECK, AND ALREADY PASSES.
     `regulatory_metric.permutation_null` permutes the PREDICTOR within TRUE loci, which destroys
     signal while preserving the conditioning, and lands at a two-sided 95th percentile of 0.0095.
     `permutation_null` is row 3 of `check_order` and it PASSED on 2026-11-30. So this member is
     redundant as a null, not merely mis-shaped.
  4. AS A THRESHOLD IT IS THE WRONG KIND OF QUANTITY. `primary_measurement` defines exactly ONE
     quantity -- Spearman after residualizing both variables by locus mean -- and
     `_check_primary_decision` compares the primary's value of that quantity against each member's.
     This member's value of it is contaminated with the POOLED figure, so the primary pays the
     conditioning cost and the threshold it must clear does not. Comparing two different quantities
     is the defect class recorded in this project as "two AUROCs on different class balances cannot
     be subtracted".
  5. DECISIVE, AND INDEPENDENT OF EVERY NUMBER ABOVE: its height is set by whichever predictor is
     hardcoded at `scripts/regulatory_arm_first_score.py:330-332` (`kmer_pred`). Change that line
     and the bar's threshold changes with it. A threshold that moves with an implementation detail
     was never a pre-registered threshold.

KNOWN AT AMENDMENT TIME, AND SCORE-DEPENDENT, SO LISTED SEPARATELY RATHER THAN USED AS A GROUND:
the stand-in primary's conditioned statistic (0.2884) fell 0.0092 short of this member, and over the
200 seeds measured 2026-12-05 every single seed exceeded it. Both facts were known when this was
written. They are what make the LOWERING consequential, and they are deliberately not part of the
case for it -- the case is 1-5, which would read identically had the stand-in cleared the member.

WHAT THIS DOES NOT DO.

  * IT DOES NOT MAKE THE ARM GRADE. `kmer_ridge` stays in `panel_order` and is still the hardcoded
    stand-in primary, so `REFUSED_PRIMARY_IS_ITS_OWN_BASELINE` still fires. That refusal is a
    PRODUCER defect (the arm has no primary yet) and is not addressed here. This amendment makes
    the threshold correct for whenever a real primary arrives; it does not supply one.
  * IT DOES NOT TOUCH `check_order`, which is DECISION 1 and was answered NO. After this amendment
    both remaining panel members are `randomized=False`, so a direction gate could never fire on
    this panel -- it would be dead vocabulary the day it shipped, which this project already
    refused once for the `doubt_layer` renderer. A TRIPWIRE test ships instead, failing the moment
    any `panel_order` member becomes randomized, so the gating question is forced at the point
    there is a member to answer it about rather than settled now on one historical case.
  * IT DOES NOT DELETE THE MEMBER OR ITS EVIDENCE. `locus-label-shuffled null` already sits in
    `secondary_measurements` and stays there; its direction DECLARATION and its measured verdict
    stay live, and the airtightness disclosure is widened to keep reporting them. Retiring the
    member must not erase the measurement the retirement rests on.
  * IT DEPARTS FROM READING A of `wiki/regulatory_arm_graded_from_cache_2026-12-02.json`, which
    names all three members as things a learned primary must beat. That reading is correct that the
    primary must be a learned predictor and is wrong that this member is a legitimate baseline.

Run: python scripts/amend_regulatory_activity_bar_2026-12-06.py [--dry-run]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BAR_PATH = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"

PRE_AMENDMENT_SHA256 = "a62c1af96d1b22d2620242c90d15e3b250dc81b6b634547d603b702e5d75914a"

RETIRED = "locus_label_shuffled"

# Keys that must be byte-identical across this amendment. `panel_order` is DELIBERATELY ABSENT --
# this is the one amendment that changes it, and listing it here would make the script assert the
# opposite of what it does. `check_order` IS here: Decision 1 was answered NO.
DECISION_BEARING = (
    "schema", "record", "frozen", "frozen_before", "question",
    "primary_measurement", "secondary_measurements",
    "outcomes", "outcomes_ordered_first_match_wins", "check_order",
    "thresholds_fixed_before_any_model_score", "refused_comparisons", "forecast",
    "amendment_record", "amendment_record_2026_12_01", "amendment_record_2026_12_02",
)

RETIRED_ENTRY = {
    "retired": "2026-12-06",
    "was": "panel_order, from this bar's freezing until 2026-12-06",
    "reason": (
        "it is not a correctly-shaped null. It permutes the GROUPING vector and leaves the "
        "predictor alone, while the primary residualizes BOTH variables by locus mean -- so under a "
        "random grouping every locus mean collapses toward the global mean, the residualization "
        "approaches the identity, and the member's conditioned statistic converges on the primary's "
        "POOLED statistic rather than on the zero its declared expected_reference names. A null "
        "destroys SIGNAL; this one destroys the CONDITIONING."
    ),
    "unreachable_by_construction_not_by_substrate": (
        "no substrate, seed or metric argument brings a grouping shuffle to zero. Same ground as "
        "mean_profile (2026-12-01, vacuous by construction) and tissue_label_shuffled (2026-12-02, "
        "contracted control unsatisfiable). This is the third member of one family."
    ),
    "the_correctly_shaped_null_is_already_in_this_bar_and_already_passes": (
        "regulatory_metric.permutation_null permutes the PREDICTOR within TRUE loci, destroying "
        "signal while preserving the conditioning, and lands at a two-sided 95th percentile of "
        "0.0095. It is row 3 of check_order and it PASSED on 2026-11-30. This member was redundant "
        "as a null as well as mis-shaped."
    ),
    "as_a_threshold_it_was_the_wrong_KIND_of_quantity": (
        "primary_measurement defines ONE quantity and _check_primary_decision compares the primary's "
        "value of it against each member's. This member's value is contaminated with the pooled "
        "figure, so the primary paid the conditioning cost and the threshold did not."
    ),
    "its_height_was_set_by_an_implementation_detail": (
        "the member is scored on whichever predictor is hardcoded at "
        "scripts/regulatory_arm_first_score.py:330-332 (kmer_pred). Change that line and the "
        "threshold changes with it. A threshold that moves with an implementation detail was never "
        "a pre-registered threshold. This ground is independent of every measured figure."
    ),
    "IT_DID_carry_a_number_to_EXCEED_and_retiring_it_LOWERS_that_set": (
        "unlike mean_profile and tissue_label_shuffled, which never carried a figure, this member "
        "carried the BINDING one. The threshold falls from 0.2976 to 0.2884 (kmer_ridge). Stated as "
        "a lowering rather than a clarification. Known at amendment time and deliberately NOT used "
        "as a ground: the stand-in primary fell 0.0092 short of it, and all 200 seeds measured "
        "2026-12-05 exceeded the stand-in. The case for retirement is the construction, not the gap."
    ),
    "it_remains_in_secondary_measurements_and_keeps_its_direction_declaration": (
        "deliberately. A secondary gates nothing, and the measured INVERTED verdict is the evidence "
        "this retirement rests on -- dropping the declaration would erase it. "
        "regulatory_scorer_airtightness_probe.panel_direction_disclosure is widened to report "
        "panel_order plus retired-but-measurable members, each flagged retired_from_panel."
    ),
    "what_it_does_NOT_fix": (
        "REFUSED_PRIMARY_IS_ITS_OWN_BASELINE still fires -- kmer_ridge remains in panel_order and "
        "remains the hardcoded stand-in primary. That is a PRODUCER defect; this arm still has no "
        "primary. The threshold is now correct for whenever one arrives."
    ),
    "record": "wiki/regulatory_panel_threshold_kind_2026-12-06.md",
}

NEW_HONEST_LIMITS = [
    "The panel's only randomized member was retired 2026-12-06: a locus-label shuffle destroys the "
    "conditioning rather than the signal, so its conditioned figure converges on the pooled "
    "statistic by construction and was never a like-for-like threshold. Nulling is carried by "
    "permutation_null, which permutes the predictor within true loci. No member of panel_order is "
    "randomized, so a direction verdict on this panel is declaration-only.",
]

AMENDMENT_RECORD = {
    "date": "2026-12-06",
    "pre_amendment_sha256": PRE_AMENDMENT_SHA256,
    "authority": (
        "Delegated user authority, 2026-12-06. Two decisions were put to the user as authority "
        "calls and both were delegated back, verbatim: \"Decision 1 - should the direction verdict "
        "become a gating check? ==> knowing our north star, use your best judgement.\" and "
        "\"Decision 2 - should locus_label_shuffled stay as a number the primary must exceed? I "
        "have not idea, again use your best judgement since your knowledge on the matter is higher "
        "than mine\"."
    ),
    "decision_1_direction_gating": (
        "ANSWERED NO. check_order is byte-unchanged. After this amendment both panel members are "
        "randomized=False, so a direction gate could never fire -- dead vocabulary on the day it "
        "ships, which this project already refused for the doubt_layer renderer. A tripwire test "
        "ships instead and fails the moment any panel_order member becomes randomized, forcing the "
        "gating question at the point there is a member to answer it about."
    ),
    "decision_2_panel_membership": (
        "ANSWERED RETIRE. Grounds are structural and score-free; see retired_panel_members."
    ),
    "it_is_NOT_outcome_neutral_and_that_is_stated_first": (
        "this amendment LOWERS the binding threshold from 0.2976 to 0.2884. Both prior amendments "
        "cited an unchanged panel_order as their legitimacy proof; this one supersedes that proof "
        "rather than borrowing it. The frozen_before clause reads 'any human regulatory-activity "
        "model score' and NO model has been scored, so the amendment window is open -- which is "
        "precisely why it was taken now rather than after a predictor existed."
    ),
    "what_is_unchanged_and_mechanically_asserted": (
        "check_order, primary_measurement, secondary_measurements, outcomes, refused_comparisons, "
        "forecast and all three prior amendment records are byte-identical. honest_limits is "
        "append-only."
    ),
}


def amend(bar: dict) -> dict:
    after = json.loads(json.dumps(bar))

    panel = list(after["panel_order"])
    assert RETIRED in panel, "%s is not in panel_order; this amendment is already applied" % RETIRED
    after["panel_order"] = [m for m in panel if m != RETIRED]

    retired = dict(after["retired_panel_members"])
    assert RETIRED not in retired, "%s is already retired" % RETIRED
    retired[RETIRED] = RETIRED_ENTRY
    after["retired_panel_members"] = retired

    after["honest_limits_fixed_in_advance"] = (
        list(after["honest_limits_fixed_in_advance"]) + NEW_HONEST_LIMITS)
    after["amendment_record_2026_12_06"] = AMENDMENT_RECORD
    return after


def assert_invariants(before: dict, after: dict) -> None:
    for key in DECISION_BEARING:
        a = json.dumps(before.get(key), sort_keys=True)
        b = json.dumps(after.get(key), sort_keys=True)
        assert b == a, "decision-bearing key %r changed" % key

    # check_order byte-unchanged IS Decision 1. Asserted by name as well as by the loop above, so a
    # future edit to DECISION_BEARING cannot silently drop it.
    assert after["check_order"] == before["check_order"], "Decision 1 was NO; check_order moved"

    assert after["panel_order"] == ["gc_content", "kmer_ridge"], after["panel_order"]
    assert RETIRED not in after["panel_order"]
    assert RETIRED in after["retired_panel_members"]
    for name in after["retired_panel_members"]:
        assert name not in after["panel_order"], "%s is both retired and in the panel" % name

    # The member must stay REPORTED. A retirement that removes its own evidence is the failure this
    # amendment is most at risk of, so it is asserted rather than trusted.
    assert "locus-label-shuffled null" in after["secondary_measurements"], (
        "the retired member left secondary_measurements; its measurement would be orphaned")

    ob, oa = before["honest_limits_fixed_in_advance"], after["honest_limits_fixed_in_advance"]
    assert oa[: len(ob)] == ob, "honest_limits was not append-only"
    assert len(oa) == len(ob) + len(NEW_HONEST_LIMITS)
    assert oa[3] == "Cell types are reported separately and are never pooled.", (
        "honest_limits[3] moved; every artifact citing it by index would repoint")

    empty = [k for k, v in after.items()
             if v is None or (hasattr(v, "__len__") and len(v) == 0)]
    assert not empty, "these keys would be left empty: %s" % empty


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dry-run", action="store_true", help="validate and print, write nothing")
    args = ap.parse_args(argv)

    raw = BAR_PATH.read_bytes()
    actual = hashlib.sha256(raw).hexdigest()
    assert actual == PRE_AMENDMENT_SHA256, (
        "the bar on disk is not the artifact this amendment was written against.\n  expected %s\n"
        "  actual   %s\nRefusing." % (PRE_AMENDMENT_SHA256, actual))

    before = json.loads(raw.decode("utf-8"))
    after = amend(before)
    assert_invariants(before, after)

    text = json.dumps(after, indent=2, ensure_ascii=False) + "\n"
    if args.dry_run:
        print("DRY RUN -- validated, nothing written.")
        print("panel_order  %s -> %s" % (before["panel_order"], after["panel_order"]))
        print("retired      %s" % sorted(after["retired_panel_members"]))
        print("check_order  UNCHANGED: %s" % (after["check_order"] == before["check_order"]))
        print("honest_limits %d -> %d" % (len(before["honest_limits_fixed_in_advance"]),
                                          len(after["honest_limits_fixed_in_advance"])))
        print("post sha256 would be: %s" % hashlib.sha256(text.encode("utf-8")).hexdigest())
        return 0

    BAR_PATH.write_text(text, encoding="utf-8", newline="\n")
    print("amended %s" % BAR_PATH)
    print("  pre  %s" % PRE_AMENDMENT_SHA256)
    print("  post %s" % hashlib.sha256(BAR_PATH.read_bytes()).hexdigest())
    print("  panel_order %s -> %s" % (before["panel_order"], after["panel_order"]))
    print("  check_order UNCHANGED (Decision 1 = NO)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
