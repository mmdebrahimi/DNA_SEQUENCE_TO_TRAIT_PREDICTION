"""Retire `tissue_label_shuffled`: the contracted control is UNSATISFIABLE under the pinned locus
definition. Corrective amendment, 2026-12-02.

AUTHORITY. Delegated user authority. The instruction, verbatim: "all technical challenges needs to
be decided based on your best judgmenet."

WHAT THIS CORRECTS, AND IT IS MY OWN CALL FROM THE DAY BEFORE. The 2026-12-01 amendment made
`tissue_label_shuffled` CONDITIONAL on a 2+ cell-type substrate rather than retiring it, reasoning
that "deleting it would discard a real control permanently to fix a substrate-specific blockage."
That assumed the control was AVAILABLE in the design the same amendment pinned. Measured
2026-12-02 (`wiki/tissue_null_infeasible_2026-12-02.md`): it is not.

  * Under reading A (locus = element, rows = tissues) the control WORKS -- a within-locus
    permutation drives the conditioned statistic +0.9929 -> -0.0098 -- but a sequence-only
    predictor is then `UNSCORABLE_ZERO_VARIANCE_PREDICTOR`, so the bar's own question is unaskable.
    That is why the amendment rejected reading A.
  * Under reading B (locus = region, rows = elements), which the amendment PINNED,
    honest_limits[3] forbids pooling cell types, so every locus group holds exactly ONE cell type
    and a within-group permutation of cell-type labels is the identity. Nothing to shuffle.
  * The one route that looked like a way out -- swapping predictions ACROSS separately reported
    per-cell-type scores -- FAILS the frozen Step-2 contract twice over. On realistic correlated
    cell types (+0.9888 pooled) the swap moves the statistic only +0.9820 -> +0.7717, nowhere near
    the ~0 the contract requires; and on a sequence-only candidate it is EXACTLY the identity
    (+0.8620 -> +0.8620), so the member ties and a tie loses on strict `>`. The verdict would be
    fixed by predictor class rather than by evidence -- the `mean_profile` pathology exactly.

ALSO CORRECTED: A MIS-DIAGNOSIS, WRONG WHEN WRITTEN. The 2026-12-01 record said this member was
blocked because `regulatory_association` "takes no tissue argument". A null does not need a tissue
argument to reach the statistic -- it only has to perturb something the metric already consumes,
which is what `locus_label_shuffled_null` does. The reading-A measurement above changed the metric
not at all. The metric was never the obstacle; the locus definition is.

WHAT THIS DOES NOT TOUCH, and the proof is mechanical. `panel_order` is UNCHANGED, so the set of
figures a primary must EXCEED is provably identical -- and the retired member never carried one
(`ABSENT_NO_SUBSTRATE`, `within_locus: null` on 2026-11-30). `conditional_panel_members` is REMOVED
rather than emptied, because the schema test requires every declared key to be non-empty. Both
prior amendment records are kept. `honest_limits_fixed_in_advance` is appended to only.

WHAT IS LOST, stated rather than buffered: this bar now has NO tissue control at all, so no verdict
it returns carries any tissue-specificity claim. The arm's original question was about
tissue-SPECIFIC regulatory activity, and under the locus definition that makes its primary
estimable, this bar cannot answer it.

Run: python scripts/amend_regulatory_activity_bar_2026-12-02.py [--dry-run]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BAR_PATH = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"

PRE_AMENDMENT_SHA256 = "325dafcaffbffb6bb958797e9ca180f7ac40081807fefaf86adfeb9c870226ae"

# Every key whose value must be byte-identical across this amendment. `panel_order` is in this list
# deliberately: it is the proof that what a primary must exceed did not move.
DECISION_BEARING = (
    "schema", "record", "frozen", "frozen_before", "question",
    "primary_measurement", "secondary_measurements", "panel_order",
    "outcomes", "outcomes_ordered_first_match_wins", "check_order",
    "thresholds_fixed_before_any_model_score", "refused_comparisons", "forecast",
    "amendment_record", "amendment_record_2026_12_01",
)

RETIRED_ENTRY = {
    "retired": "2026-12-02",
    "was": "conditional_panel_members, 2026-12-01 to 2026-12-02",
    "reason": (
        "the contracted control is UNSATISFIABLE under this bar's own locus definition, and the two "
        "cannot both hold. Step 2 of the arm's plan contracts the control's defining behaviour as "
        "driving the CONDITIONED statistic to approximately 0 while leaving the POOLED figure "
        "substantially intact. That requires rows within a locus to be distinguished by tissue, "
        "i.e. locus = element and rows = tissues -- the reading this bar REJECTS, because under it "
        "a sequence-only predictor is constant within its locus and the primary is UNDEFINED "
        "(measured: UNSCORABLE_ZERO_VARIANCE_PREDICTOR). Under the pinned reading, "
        "honest_limits_fixed_in_advance[3] forbids pooling cell types, so every locus group holds "
        "exactly one cell type and a within-group permutation of cell-type labels is the identity."
    ),
    "the_route_that_looked_like_a_way_out_and_what_it_measured": (
        "permuting cell-type labels ACROSS separately reported per-cell-type scores needs no metric "
        "change and pools nothing, so it looked like the fix. It fails the contract twice. On "
        "realistically CORRELATED cell types (+0.9888 pooled, the K562/HepG2 shape) the swap moves "
        "the conditioned statistic only +0.9820 to +0.7717, nowhere near 0 -- it reaches 0 only if "
        "the cell types are made independent, which no real pair is. And on a SEQUENCE-ONLY "
        "candidate, which emits one value per element regardless of cell type, the swap is exactly "
        "the identity (+0.8620 to +0.8620), so the member TIES and a tie loses on the scorer's "
        "strict comparison -- making the verdict a function of predictor class rather than of "
        "evidence. Evidence: wiki/tissue_null_infeasible_2026-12-02.md"
    ),
    "the_2026_12_01_record_NAMED_THE_WRONG_BLOCKER": (
        "it said this member was blocked because regulatory_association takes no tissue argument. "
        "That was wrong when written, not merely stale: a null reaches the statistic by perturbing "
        "something the metric already consumes, as locus_label_shuffled_null does with the locus "
        "vector, and the reading-A measurement above changed the metric not at all. The metric was "
        "never the obstacle."
    ),
    "it_never_carried_a_number_to_EXCEED": (
        "on 2026-11-30 it was ABSENT_NO_SUBSTRATE with within_locus null, so retiring it leaves the "
        "set of figures a primary must exceed unchanged -- which this amendment proves by asserting "
        "panel_order byte-identical."
    ),
    "why_the_conditional_form_was_incoherent_as_well_as_unsatisfiable": (
        "under the pinned reading a multi-cell-type substrate is scored as REPEATED single-cell-type "
        "runs, because no locus group may mix cell types. So `required when the substrate carries 2 "
        "or more cell types` gated a per-cell-type measurement on a substrate-level property, and "
        "the gate could never fire on anything it could also grade."
    ),
}

NEW_HONEST_LIMITS = [
    "THIS BAR HAS NO TISSUE CONTROL. The tissue-label-shuffled null was retired on 2026-12-02 as "
    "unsatisfiable under the locus definition in primary_measurement.locus_definition, so NO "
    "verdict this bar returns -- on one cell type or on many, scored separately -- carries any "
    "tissue-specificity claim. The arm's originating question was about tissue-SPECIFIC regulatory "
    "activity; this bar does not answer it, and under the locus definition that makes its primary "
    "estimable it cannot be made to. Answering it needs a different bar, not a further amendment "
    "to this one.",
]

AMENDMENT_RECORD = {
    "date": "2026-12-02",
    "pre_amendment_sha256": PRE_AMENDMENT_SHA256,
    "authority": (
        "Delegated user authority, 2026-12-02. The instruction, verbatim: \"all technical "
        "challenges needs to be decided based on your best judgmenet.\" This amendment decides a "
        "technical question -- whether a contracted control is satisfiable in the pinned design -- "
        "and reverses half of my own 2026-12-01 call rather than deferring it."
    ),
    "what_changed": [
        "conditional_panel_members was REMOVED (not emptied -- the schema test requires every "
        "declared key to be non-empty), and its single member tissue_label_shuffled moved into "
        "retired_panel_members with the structural reason it is unsatisfiable.",
        "honest_limits_fixed_in_advance gained one entry at the END, recording that this bar now "
        "has no tissue control and that no verdict it returns carries a tissue-specificity claim.",
    ],
    "what_did_not_change": [
        "panel_order -- asserted byte-identical, which is the proof that the set of figures a "
        "primary must EXCEED did not move",
        "primary_measurement, including locus_definition",
        "check_order", "outcomes", "outcomes_ordered_first_match_wins", "question",
        "secondary_measurements", "refused_comparisons",
        "thresholds_fixed_before_any_model_score, including the settleability statement",
        "frozen (still 2026-11-26) and frozen_before",
        "forecast",
        "retired_panel_members.mean_profile",
        "amendment_record (2026-11-28) and amendment_record_2026_12_01, both kept",
        "honest_limits_fixed_in_advance[0..6], indices included",
    ],
    "is_this_outcome_neutral": (
        "NOT ENTIRELY, and the one effect is named. It removes a gate: before it, a substrate "
        "declaring 2 or more cell types routed to INDETERMINATE_PANEL_INCOMPLETE because the "
        "conditional member could not be satisfied. After it, such a run is gradable. That is not "
        "a loosening of evidence, because the gate was unsatisfiable by construction rather than "
        "demanding -- it could never be met by any predictor on any substrate, so it blocked "
        "without discriminating. What a primary must EXCEED is provably unchanged (panel_order "
        "byte-identical), and no numeric tolerance was introduced here or anywhere else."
    ),
    "what_is_LOST": (
        "the bar's only tissue control, and with it any tissue-specificity reading of any verdict "
        "it returns. Recorded as honest limit 7 rather than left for a reader to infer from the "
        "absence of a panel member."
    ),
    "what_this_amendment_does_NOT_close": (
        "the arm's originating tissue-specificity question, which now provably needs a different "
        "bar. The conditional-member MECHANISM is deliberately left in the scorer with no declared "
        "members and a tripwire test, so that a future bar declaring a conditional member gets the "
        "cell-type-count requirement enforced rather than silently waived."
    ),
}


def amend(bar: dict) -> dict:
    out = json.loads(json.dumps(bar))

    conditional = out.pop("conditional_panel_members")
    assert set(conditional) == {"tissue_label_shuffled"}, (
        "expected exactly one conditional member to retire, found %s" % sorted(conditional)
    )
    out["retired_panel_members"]["tissue_label_shuffled"] = RETIRED_ENTRY
    out["honest_limits_fixed_in_advance"] = (
        list(bar["honest_limits_fixed_in_advance"]) + NEW_HONEST_LIMITS
    )
    out["amended"] = "2026-12-02"
    out["amendment_record_2026_12_02"] = AMENDMENT_RECORD
    return out


def assert_decision_bearing_keys_intact(before: dict, after: dict) -> None:
    for key in DECISION_BEARING:
        b = json.dumps(before.get(key), sort_keys=True)
        a = json.dumps(after.get(key), sort_keys=True)
        assert b == a, "decision-bearing key %r changed" % key

    ob, oa = before["honest_limits_fixed_in_advance"], after["honest_limits_fixed_in_advance"]
    assert oa[: len(ob)] == ob, "honest_limits was not append-only"
    assert len(oa) == len(ob) + len(NEW_HONEST_LIMITS)
    assert oa[3] == "Cell types are reported separately and are never pooled.", (
        "honest_limits[3] moved; every artifact citing it by index would repoint"
    )

    assert "conditional_panel_members" not in after, "the empty key must be REMOVED, not emptied"
    assert set(after["retired_panel_members"]) == {"mean_profile", "tissue_label_shuffled"}
    for name in after["retired_panel_members"]:
        assert name not in after["panel_order"], "%s is both retired and in the panel" % name
    # No declared key may be empty -- the schema test enforces this and a removal is the one way
    # this amendment could break it.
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
        "  actual   %s\nRefusing: an amendment recording the wrong pre-amendment hash is worse "
        "than no amendment." % (PRE_AMENDMENT_SHA256, actual)
    )

    before = json.loads(raw.decode("utf-8"))
    after = amend(before)
    assert_decision_bearing_keys_intact(before, after)

    text = json.dumps(after, indent=2, ensure_ascii=False) + "\n"
    if args.dry_run:
        print("DRY RUN -- validated, nothing written.")
        print("panel_order UNCHANGED: %s" % after["panel_order"])
        print("retired: %s" % sorted(after["retired_panel_members"]))
        print("conditional key present after: %s"
              % ("conditional_panel_members" in after))
        print("honest_limits: %d -> %d" % (len(before["honest_limits_fixed_in_advance"]),
                                           len(after["honest_limits_fixed_in_advance"])))
        print("post-amendment sha256 would be: %s"
              % hashlib.sha256(text.encode("utf-8")).hexdigest())
        return 0

    BAR_PATH.write_text(text, encoding="utf-8", newline="\n")
    print("amended %s" % BAR_PATH)
    print("  pre  %s" % PRE_AMENDMENT_SHA256)
    print("  post %s" % hashlib.sha256(BAR_PATH.read_bytes()).hexdigest())
    print("  panel_order UNCHANGED: %s" % after["panel_order"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
