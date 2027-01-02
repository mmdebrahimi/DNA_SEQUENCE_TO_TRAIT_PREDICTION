"""Amend the regulatory-activity acceptance bar: the three-item amendment, authored 2026-12-01.

AUTHORITY. Authored and ratified on delegated user authority. The user's instruction, verbatim:
"Author and ratify the three-item amendment. but use your best judgement." Amending a frozen
pre-registration is a user-authority call and was treated as one; nothing here was done before
that instruction.

WHAT THE THREE ITEMS ARE, and why the bar could not be graded without them.
  (a) `locus` was never DEFINED. The hole was outcome-determinative: under one reading (locus =
      region, rows = elements) the primary is estimable, under the other (locus = element, rows =
      tissues) every sequence-only predictor is constant within its locus and the primary is
      UNDEFINED. The 2026-11-30 run used a pre-declared ladder rule; this pins that rule INTO the
      bar so a later reader cannot pick a grouping per run.
  (b) Two of the five required panel members could never carry a figure, so `check_order` row 1
      returned INDETERMINATE_PANEL_INCOMPLETE on every possible run. `mean_profile` is retired
      (its constraint is subsumed by the primary's own residualization); `tissue_label_shuffled`
      becomes CONDITIONAL on a multi-cell-type substrate rather than being deleted.
  (c) `honest_limits_fixed_in_advance[3]` forbids pooling cell types, which silently forecloses
      the ENCODE tiled design that item (b) might otherwise seem to invite. The consequence is now
      written down instead of left for a reader to rediscover.

THIS AMENDMENT IS NOT OUTCOME-NEUTRAL, AND THE RECORD SAYS SO RATHER THAN CLAIMING OTHERWISE. It
makes REGULATORY_SIGNAL reachable for the first time. The 2026-11-28 amendment could honestly say
"both additions can only constrain"; this one cannot, and reusing that wording would be false. What
IS true is narrower and is recorded in the amendment record: no candidate model has been scored,
and the set of numbers a primary must EXCEED is unchanged.

DISCIPLINE, following the 2026-11-28 precedent. Every decision-bearing key is asserted
byte-identical as this writes, the pre-amendment sha256 is recorded, the prior amendment record is
KEPT beside the new one, and `honest_limits_fixed_in_advance` is only APPENDED to so that index 3
keeps meaning what every other artifact cites it as. `forecast` is deliberately left untouched: it
is the audit record of a prediction that put 0.9 of its mass on outcomes which were then
unreachable, and rewriting it would destroy the finding.

Run: python scripts/amend_regulatory_activity_bar_2026-12-01.py [--dry-run]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BAR_PATH = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"

PRE_AMENDMENT_SHA256 = "5ea5e8edc40edfec492ac156cc85c1c9c183983e895e0d5d36c6fc1a099a58c2"

# Keys whose VALUE must be byte-identical across this amendment. `thresholds_...` is checked
# sub-key by sub-key below, because `settleability.statement` legitimately changes.
DECISION_BEARING = (
    "schema", "record", "frozen", "frozen_before", "question",
    "secondary_measurements", "outcomes", "outcomes_ordered_first_match_wins",
    "check_order", "refused_comparisons", "forecast", "amendment_record",
)
PRIMARY_UNCHANGED = ("definition", "function", "group", "minimum_rows_per_locus")

LOCUS_DEFINITION = {
    "rule": (
        "the FINEST bin size in the pre-declared ladder whose share of the substrate lying in "
        "floor-clearing loci EXCEEDS the coverage rule"
    ),
    "ladder_bp": [50000, 100000, 500000, 1000000],
    "coverage_rule": 0.5,
    "selection_inputs": (
        "genomic coordinates and the row count of each candidate locus, and nothing else. Never a "
        "model score, and never a comparison between scores."
    ),
    "code": (
        "scripts/regulatory_arm_first_score.py::select_bin, over BIN_LADDER_BP and COVERAGE_RULE. "
        "The ladder now lives in two places and is tied by test; it is not restated anywhere else."
    ),
    "returns_on_the_k562_lentimpra_substrate": 500000,
    "recorded_as_a_measurement_not_a_constant": (
        "500000 is what the rule RETURNS on that substrate given its committed coverage table "
        "(50 kb 0.0000, 100 kb 0.0018, 500 kb 0.5250, 1 Mb 0.8348); it is not a bin size frozen "
        "independently of the rule. On a different substrate the same rule may return a different "
        "size, and that is the intended behaviour."
    ),
    "the_reading_this_rejects": (
        "locus = one element with rows = tissues. Under that reading a sequence-only predictor is "
        "constant within every locus, so the primary is UNDEFINED rather than merely hard to "
        "estimate. It is recorded here because the choice was outcome-determinative and belongs in "
        "the bar rather than in a later reader's judgement."
    ),
    "if_this_definition_is_ever_changed": (
        "every panel figure must be RE-SCORED under the new definition before any predictor is "
        "graded. The panel values are a function of the grouping, so a threshold measured at one "
        "grouping says nothing at another. They are constant across MODELS at a fixed grouping, "
        "which is a different statement."
    ),
}

CONDITIONAL_PANEL_MEMBERS = {
    "tissue_label_shuffled": {
        "required_when": "the substrate carries 2 or more cell types",
        "waived_when": (
            "the substrate carries exactly 1 cell type, where there are no tissue labels to "
            "permute and the null could not change the statistic even in principle"
        ),
        "cell_type_count_is_a_REQUIRED_input": (
            "the scorer REFUSES when the count is absent and never defaults it. A default of 1 "
            "would waive this member silently on every run, which is the failure this conditional "
            "form exists to avoid."
        ),
        "pooling_is_still_forbidden": (
            "honest_limits_fixed_in_advance[3] is unchanged, so a multi-cell-type substrate must "
            "report cell types SEPARATELY. The null permutes cell-type labels ACROSS separately "
            "reported per-cell-type scores; pooling cell types inside one locus group to create a "
            "tissue axis is NOT a permissible way to satisfy this member."
        ),
        "still_blocked_in_code_and_that_is_not_waived": (
            "regulatory_metric.regulatory_association takes no tissue argument, so on a "
            "multi-cell-type substrate this member cannot reach the statistic until the metric "
            "gains one. The bar names the requirement and the scorer refuses; a code gap is not a "
            "reason to waive a control."
        ),
        "why_conditional_rather_than_retired": (
            "the control is real wherever a tissue axis exists. Deleting it would discard it "
            "permanently to fix a substrate-specific blockage, which is the weakening this form "
            "avoids: it binds wherever it can bind, and is waived only where it provably cannot."
        ),
    }
}

RETIRED_PANEL_MEMBERS = {
    "mean_profile": {
        "retired": "2026-12-01",
        "reason": (
            "mean_profile_predictor is constant within every locus BY CONSTRUCTION, so its "
            "within-locus residual is identically zero and regulatory_association refuses it as "
            "UNSCORABLE_ZERO_VARIANCE_PREDICTOR. No substrate and no metric argument revives it."
        ),
        "where_the_constraint_now_LIVES": (
            "primary_measurement residualizes BOTH variables by locus mean, which is exactly the "
            "quantity this baseline was meant to test. The locus-mean baseline is removed from the "
            "primary BY CONSTRUCTION rather than by comparison, so the constraint is SUBSUMED, not "
            "dropped. Retiring the member removes a duplicate of the primary's own definition."
        ),
        "it_never_carried_a_number_to_EXCEED": (
            "on the 2026-11-30 pass it returned UNSCORABLE_ZERO_VARIANCE_PREDICTOR carrying no "
            "figure, so it contributed nothing to the set the primary must exceed. Retiring it "
            "does not lower that set. What it did do was block check_order row 1 forever."
        ),
        "it_remains_in_secondary_measurements": (
            "deliberately. A secondary is a reporting item that gates nothing, and removing it "
            "would edit a key this amendment has no need to touch."
        ),
    }
}

SETTLEABILITY_STATEMENT = (
    "This bar's criterion is settleable in UNDER ONE EPOCH and must stay so. One 9-hour session is "
    "0.926 epochs on the measured per-step cost, and a week's allowance is about 3.09 epochs, so "
    "any convergence-shaped criterion would be unreachable on this hardware. The criterion here is "
    "deliberately not convergence-shaped: it asks whether the conditioned statistic clears the "
    "permutation null at the frozen draw count and then exceeds every scored member of the "
    "baseline panel, which is decidable from a single scored pass. AMENDED 2026-12-01: this "
    "sentence previously named the criterion as clearing \"the tissue-label-shuffled null and the "
    "mean-profile baseline\". Those were the two members the 2026-12-01 amendment retired and made "
    "conditional, so the sentence would otherwise have defined the criterion in terms of gates the "
    "bar no longer requires. The property it asserts -- settleable in one scored pass -- is "
    "unchanged, and no numeric tolerance is introduced here or anywhere else."
)

NEW_HONEST_LIMITS = [
    "A verdict reached on a single-cell-type substrate makes NO tissue-specificity claim. The "
    "tissue-label-shuffled null is waived there because there are no tissue labels to permute, not "
    "because tissue specificity was demonstrated.",
    "Limit 3 forecloses any design whose rows pool cell types inside a locus group. The ENCODE "
    "tiled H3K27ac design is the concrete case and is NOT a permissible panel route under this "
    "bar: its 30 tracks are 30 distinct tissues each from a distinct donor, so a 100 kb region "
    "group pools cell types and tissue is one-to-one confounded with donor.",
    "At the grouping the locus definition selects on the K562 lentiMPRA substrate, the conditioned "
    "statistic sits within 0.0074 Spearman of the pooled one, so on that substrate the "
    "conditioning cancels very little. Clearing this bar there is not evidence that the "
    "conditioning did substantial work.",
]

AMENDMENT_RECORD = {
    "date": "2026-12-01",
    "pre_amendment_sha256": PRE_AMENDMENT_SHA256,
    "authority": (
        "Delegated user authority, 2026-12-01. The instruction, verbatim: \"Author and ratify the "
        "three-item amendment. but use your best judgement.\" The three items had been standing as "
        "an open user-authority call since 2026-11-29."
    ),
    "what_changed": [
        "primary_measurement gained `locus_definition`, pinning the ladder rule that the "
        "2026-11-30 run already used. `locus` had never been defined, and the two available "
        "readings disagreed about whether the primary is even estimable.",
        "panel_order dropped `mean_profile` (retired; see retired_panel_members) and "
        "`tissue_label_shuffled` (now conditional; see conditional_panel_members), leaving the "
        "three members that can carry a figure.",
        "The bar gained `conditional_panel_members` and `retired_panel_members`, each recording "
        "the mechanism rather than only the decision.",
        "thresholds_fixed_before_any_model_score.settleability.statement was amended, because it "
        "defined the criterion in terms of the two members this amendment retired and conditioned.",
        "honest_limits_fixed_in_advance gained three entries at the END, so indices 0-3 keep the "
        "meaning every other artifact cites them by.",
    ],
    "what_did_not_change": [
        "check_order",
        "outcomes",
        "outcomes_ordered_first_match_wins",
        "question",
        "primary_measurement.definition",
        "primary_measurement.function",
        "primary_measurement.group",
        "primary_measurement.minimum_rows_per_locus (still 30, still tied to MIN_LOCUS_N)",
        "secondary_measurements",
        "refused_comparisons",
        "thresholds_fixed_before_any_model_score.rule (still freezes NO numeric tolerance)",
        "thresholds_fixed_before_any_model_score.permutation_null_draws",
        "frozen (still 2026-11-26) and frozen_before",
        "forecast (left as the audit record of a prediction made against outcomes that were then "
        "unreachable; rewriting it would destroy the finding)",
        "amendment_record (the 2026-11-28 record is kept beside this one, not replaced)",
        "honest_limits_fixed_in_advance[0..3], indices included",
    ],
    "this_amendment_is_NOT_outcome_neutral": (
        "It makes REGULATORY_SIGNAL reachable for the first time. Before it, two of five required "
        "panel members could never carry a figure, so check_order's first row returned "
        "INDETERMINATE_PANEL_INCOMPLETE on every possible run and the bar was ungradable by "
        "construction. The 2026-11-28 amendment could honestly claim that both of its additions "
        "could only CONSTRAIN; this one cannot, and reusing that wording here would be false."
    ),
    "what_is_true_instead": [
        "It was authored AFTER the baseline panel was scored on 2026-11-30, and after the "
        "within-locus figures 0.2884 (kmer_ridge) and 0.2976 (locus_label_shuffled) were known.",
        "NO candidate model has been scored against this bar. `frozen_before: any human "
        "regulatory-activity model score` is literally true for candidate models at the moment "
        "this was written; what had been scored were the bar's own baseline panel members.",
        "The set of numbers a primary must EXCEED is unchanged. gc_content, kmer_ridge and "
        "locus_label_shuffled keep their comparison at their measured values; the retired member "
        "never carried a number, and the conditional member never carried one either.",
        "No numeric effect-size tolerance was introduced. The rule stays relative.",
        "The locus definition pins a rule that is a function of coordinates and row counts only, "
        "and it is the rule the 2026-11-30 run had already declared and used.",
    ],
    "the_part_a_reader_should_be_most_SUSPICIOUS_of": (
        "Item (a) pins the reading under which the primary is ESTIMABLE. The competing reading "
        "makes every sequence-only predictor unscorable, so choosing the estimable one is choosing "
        "the reading in which this arm can produce a verdict at all. That is a real liberty, even "
        "though the selection rule itself consults no score and was declared before any was taken. "
        "A reader who wants to discount this bar should start there."
    ),
    "what_this_amendment_does_NOT_close": (
        "The bar still names no outcome for a DEGENERATE predictor; regulatory_association refuses "
        "that case itself, so the bar never receives a NaN to grade, and inventing a fifth outcome "
        "would have been a larger change than this amendment needs. The tissue axis also remains "
        "unreachable in code: the metric takes no tissue argument, so a multi-cell-type claim "
        "cannot yet be graded at all."
    ),
}


def amend(bar: dict) -> dict:
    out = json.loads(json.dumps(bar))  # deep copy; the input is never mutated

    out["primary_measurement"]["locus_definition"] = LOCUS_DEFINITION
    out["panel_order"] = ["gc_content", "kmer_ridge", "locus_label_shuffled"]
    out["conditional_panel_members"] = CONDITIONAL_PANEL_MEMBERS
    out["retired_panel_members"] = RETIRED_PANEL_MEMBERS
    out["thresholds_fixed_before_any_model_score"]["settleability"]["statement"] = (
        SETTLEABILITY_STATEMENT
    )
    out["honest_limits_fixed_in_advance"] = (
        list(bar["honest_limits_fixed_in_advance"]) + NEW_HONEST_LIMITS
    )
    out["amended"] = "2026-12-01"
    out["amendment_record_2026_12_01"] = AMENDMENT_RECORD
    return out


def assert_decision_bearing_keys_intact(before: dict, after: dict) -> None:
    """Byte-identical on every key this amendment must not touch. Raises, never warns."""
    for key in DECISION_BEARING:
        b, a = json.dumps(before.get(key), sort_keys=True), json.dumps(after.get(key), sort_keys=True)
        assert b == a, "decision-bearing key %r changed:\n  before=%s\n  after =%s" % (key, b, a)

    for sub in PRIMARY_UNCHANGED:
        b = json.dumps(before["primary_measurement"].get(sub), sort_keys=True)
        a = json.dumps(after["primary_measurement"].get(sub), sort_keys=True)
        assert b == a, "primary_measurement.%s changed: %s -> %s" % (sub, b, a)

    th_b, th_a = (before["thresholds_fixed_before_any_model_score"],
                  after["thresholds_fixed_before_any_model_score"])
    for sub in ("rule", "permutation_null_draws", "why"):
        assert th_b.get(sub) == th_a.get(sub), "thresholds.%s changed" % sub
    assert th_a["rule"].startswith("No numeric effect-size tolerance"), (
        "the amendment must not introduce an effect-size threshold"
    )
    assert th_b["settleability"]["criterion_must_be_settleable_within_epochs"] == (
        th_a["settleability"]["criterion_must_be_settleable_within_epochs"]
    ), "the settleability epoch figure must not move"

    # honest_limits is APPEND-ONLY: every original index keeps its original text.
    ob, oa = before["honest_limits_fixed_in_advance"], after["honest_limits_fixed_in_advance"]
    assert oa[: len(ob)] == ob, "honest_limits_fixed_in_advance was not append-only"
    assert len(oa) == len(ob) + len(NEW_HONEST_LIMITS)

    # The retired and conditional members must have LEFT panel_order, and nothing else may have.
    removed = set(before["panel_order"]) - set(after["panel_order"])
    assert removed == {"mean_profile", "tissue_label_shuffled"}, (
        "unexpected members left panel_order: %s" % sorted(removed)
    )
    assert not set(after["panel_order"]) - set(before["panel_order"]), (
        "the amendment must not ADD a panel member"
    )
    # Nothing may be both retired and conditional, and neither may be back in the panel.
    assert not (set(after["retired_panel_members"]) & set(after["conditional_panel_members"]))
    for name in list(after["retired_panel_members"]) + list(after["conditional_panel_members"]):
        assert name not in after["panel_order"], "%s is both panel and retired/conditional" % name

    # The settleability sentence must stop naming the gates the bar no longer requires, while
    # keeping the two tokens tests/test_regulatory_activity_bar_schema.py checks for.
    stmt = th_a["settleability"]["statement"]
    assert "0.926" in stmt and "epoch" in stmt.lower()
    criterion = stmt.split("AMENDED 2026-12-01")[0]
    for gone in ("tissue-label-shuffled null", "mean-profile baseline"):
        assert gone not in criterion, (
            "the settleability criterion still names %r, a gate this amendment removed" % gone
        )


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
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
        print("panel_order: %s -> %s" % (before["panel_order"], after["panel_order"]))
        print("honest_limits: %d -> %d entries"
              % (len(before["honest_limits_fixed_in_advance"]),
                 len(after["honest_limits_fixed_in_advance"])))
        print("post-amendment sha256 would be: %s"
              % hashlib.sha256(text.encode("utf-8")).hexdigest())
        return 0

    BAR_PATH.write_text(text, encoding="utf-8", newline="\n")
    print("amended %s" % BAR_PATH)
    print("  pre-amendment  sha256 %s" % PRE_AMENDMENT_SHA256)
    print("  post-amendment sha256 %s"
          % hashlib.sha256(BAR_PATH.read_bytes()).hexdigest())
    print("  panel_order %s -> %s" % (before["panel_order"], after["panel_order"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
