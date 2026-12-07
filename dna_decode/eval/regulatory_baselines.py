"""Baseline panel for continuous sequence-to-regulatory-activity prediction."""
from __future__ import annotations

import numpy as np
from sklearn.linear_model import Ridge

from dna_decode.eval.panel_direction import BETTER_IS_HIGHER, MemberDirection
from dna_decode.eval.regulatory_metric import mean_profile_predictor


def gc_content(sequence):
    s = str(sequence).upper()
    return float(sum(s.count(b) for b in ("G", "C")) / len(s)) if s else 0.0


def kmer_counts(sequence, k=4):
    s = str(sequence).upper()
    n_bases = 4**k
    encode = {"A": 0, "C": 1, "G": 2, "T": 3}
    out = np.zeros(n_bases, dtype=float)
    for i in range(len(s) - k + 1):
        word = s[i:i+k]
        if any(b not in encode for b in word):
            continue
        idx = 0
        for b in word:
            idx = idx * 4 + encode[b]
        out[idx] += 1.0
    total = float(np.sum(out))
    return out / total if total else out


def gc_baseline_predictor(train_sequences, train_signal, test_sequences):
    train_x = np.asarray([[gc_content(s)] for s in train_sequences], dtype=float)
    test_x = np.asarray([[gc_content(s)] for s in test_sequences], dtype=float)
    model = Ridge(alpha=10.0).fit(train_x, np.asarray(train_signal, dtype=float))
    return model.predict(test_x)


def kmer_ridge_predictor(train_sequences, train_signal, test_sequences, k=4):
    train_x = np.asarray([kmer_counts(s, k=k) for s in train_sequences], dtype=float)
    test_x = np.asarray([kmer_counts(s, k=k) for s in test_sequences], dtype=float)
    model = Ridge(alpha=10.0).fit(train_x, np.asarray(train_signal, dtype=float))
    return model.predict(test_x)


def locus_label_shuffled_null(signal, loci, seed=0):
    """Shuffle locus labels while preserving the value vector and tissue/row positions."""
    y = np.asarray(signal, dtype=float).copy()
    g = np.asarray(loci).copy()
    rng = np.random.default_rng(seed)
    rng.shuffle(g)
    return y, g


def tissue_label_shuffled_null(signal, loci, tissues, seed=0):
    """Within each locus, permute tissue labels while leaving the value vector in row order."""
    y = np.asarray(signal, dtype=float).copy()
    g = np.asarray(loci)
    t = np.asarray(tissues).copy()
    rng = np.random.default_rng(seed)
    for locus in np.unique(g):
        idx = np.flatnonzero(g == locus)
        shuffled = t[idx].copy()
        rng.shuffle(shuffled)
        t[idx] = shuffled
    return y, t


# AMENDED 2026-12-01 under delegated user authority, together with the acceptance bar's
# `panel_order`. This tuple is the UNCONDITIONALLY required panel and must stay set-equal to the
# bar's `panel_order` -- tests/test_regulatory_bar_contract.py ties the two in both directions, so
# shrinking one without the other turns it red rather than silently changing which runs are graded.
#
# Two members left: `mean_profile` RETIRED (its constraint is subsumed by the primary, which
# already residualizes both variables by locus mean), `tissue_label_shuffled` made CONDITIONAL on a
# multi-cell-type substrate rather than deleted. Both reasons live in the bar under
# `retired_panel_members` and `conditional_panel_members`; the mechanisms stay recorded in
# UNREACHABLE_MEMBERS below, which is deliberately NOT pruned -- it is the record of why the panel
# was ungradable for five days, and a reader who finds the shorter panel should be able to find
# that out here.
#
# SHRUNK AGAIN 2026-12-06 under delegated user authority: `locus_label_shuffled` RETIRED. It is not
# a correctly-shaped null -- it permutes the GROUPING and leaves the predictor alone, so the
# residualization approaches the identity and its conditioned figure converges on the POOLED
# statistic rather than on the zero its own declaration names. Unlike the two retirements above it
# DID carry the binding figure, so this one LOWERED the set a primary must exceed, 0.2976 -> 0.2884.
# Its DECLARATION in MEMBER_DIRECTIONS is deliberately KEPT (see there).
#
# NO MEMBER OF THIS PANEL IS RANDOMIZED. A direction verdict here is declaration-only, which is why
# Decision 1 of 2026-12-06 answered NO to a fifth gating check and shipped a tripwire instead.
PANEL_MEMBERS = ("gc_content", "kmer_ridge")

#: EMPTY as of 2026-12-02, and deliberately still a declared category.
#:
#: `tissue_label_shuffled` was made conditional on 2026-12-01 and RETIRED on 2026-12-02: the
#: contracted control is unsatisfiable under the locus definition the bar pins, so the gate could
#: never fire on anything it could also grade (`wiki/tissue_null_infeasible_2026-12-02.md`).
#:
#: The MECHANISM is kept in `regulatory_arm_score._check_conditional_members` with no declared
#: members, following the doubt-layer precedent in this repo: don't ship speculative output, but
#: make its absence DETECTABLE when it starts mattering. A tripwire test runs the mechanism against
#: a SIMULATED bar carrying a conditional member, so the cell-type-count requirement stays proven
#: to fire and a future bar that declares one cannot have it silently waived.
CONDITIONAL_PANEL_MEMBERS = ()

#: Retired members, kept so the name resolves for a reader of an older artifact, and so the REASON
#: each left survives the member. Set-equal to the bar's `retired_panel_members`, tied by test.
#: `mean_profile` retired 2026-12-01 (vacuous by construction, constraint subsumed by the primary);
#: `tissue_label_shuffled` retired 2026-12-02 (control undefined under the pinned locus reading);
#: `locus_label_shuffled` retired 2026-12-06 (destroys the CONDITIONING not the signal, so its
#: contracted zero is unreachable by construction; the correctly-shaped null is `permutation_null`,
#: which the bar already carries and already passes). The 12-06 retirement is the only one of the
#: three that LOWERED the threshold a primary must exceed.
RETIRED_PANEL_MEMBERS = ("locus_label_shuffled", "mean_profile", "tissue_label_shuffled")

# MEASURED 2026-11-28. A panel member is UNREACHABLE when the metric cannot consume the thing the
# member perturbs, so running it changes nothing and it can never fail.
#
# `tissue_label_shuffled` is unreachable: it permutes TISSUE labels, and
# `regulatory_metric.regulatory_association(signal, predicted, loci)` takes no tissue argument at
# all, so the metric returns a BIT-IDENTICAL result with and without the shuffle. The null's own
# logic is correct; there is nowhere to feed it.
#
# A TISSUE AXIS WAS DELIBERATELY NOT ADDED (2026-11-28), AND THAT DECISION'S REASON HAS SINCE
# EXPIRED (2026-11-29) -- the decision stands on a NARROWER ground, which is why both halves are
# recorded here rather than the comment simply being deleted.
#
# The 2026-11-28 ground was that no scored multi-tissue substrate existed to populate an axis
# against: wiki/encode_regulatory_cohort_probe_2026-11-27.json reported
# overall_status=METADATA_CANDIDATE and signal_coverage_status=UNMEASURED, downloaded no payload,
# and said in its own honest limits that its biosample-term count "is not evidence of tissue
# diversity". THAT GROUND IS NOW MEASURED FALSE. The signal substrate was measured on
# 2026-11-29 (wiki/encode_rows_per_locus_2026-11-29.json): 30 donor-distinct ENCODE H3K27ac tracks
# over 23 distinct tissue terms, every probed locus at 30 usable rows against the bar's frozen
# 30-row floor. A multi-tissue substrate exists.
#
# WHAT STILL STANDS is the first clause alone: the METRIC takes no tissue argument. That is a
# missing argument in non-frozen code, not missing data -- so this member's blocker moved from
# "awaiting a substrate" to "awaiting a metric change", and the entry stays because the metric has
# not changed. Adding a parameter every caller must pass as a constant is how THIS inert control
# came to exist, so the fix is an axis the metric actually consumes, not a parameter to excuse it.
# The bar PINS primary_measurement.function and its definition, so an additive optional argument
# consumed only by the null leaves the pinned definition intact while residualizing on a second
# axis would change it -- the latter is a bar amendment and therefore a user-authority call.
# `mean_profile` ADDED 2026-11-29, and the two entries are unreachable for DIFFERENT reasons, so
# each carries its own `kind`. Collapsing them under one undifferentiated flag is the same
# contradiction `regulatory_arm_score._member_value` was fixed for: a single declaration that ends
# disagreement must not hide two mechanisms behind one word.
#
# Until now this dict named ONE blocker while the panel had TWO, so a reader of the module whose
# job is to record inert members saw half the problem. `mean_profile` was unscorable only as a
# RUNTIME consequence of the metric's refusal, which meant it was invisible to anyone who had not
# actually run it -- and the composition that follows (two of five required members permanently
# unscorable, so the bar's FIRST check can never pass) went unnoticed for exactly that reason.
#
# `mean_profile`'s case is the STRONGER of the two: tissue-label shuffling awaits a substrate that
# could in principle exist, whereas `mean_profile_predictor` predicts every row by the mean of its
# own locus, so it is constant within each locus BY CONSTRUCTION, its within-locus residual is
# identically zero, and Spearman against it is undefined. No substrate changes that.
UNREACHABLE_MEMBERS = {
    "tissue_label_shuffled": {
        # `kind` CORRECTED 2026-12-02. It read "perturbation-not-consumed", which named the metric's
        # missing tissue argument as the blocker. That was a MIS-DIAGNOSIS, wrong when written: a
        # null reaches the statistic by perturbing something the metric already consumes -- exactly
        # what `locus_label_shuffled_null` does with the locus vector -- and a within-locus
        # permutation of the PREDICTOR drives the conditioned statistic +0.9929 -> -0.0098 with the
        # metric untouched. The metric was never the obstacle.
        "kind": "undefined-under-the-pinned-locus-definition",
        "reason": (
            "the contracted control and this bar's locus definition CANNOT BOTH HOLD. Step 2 of the "
            "arm's plan contracts the control's defining behaviour as driving the CONDITIONED "
            "statistic to approximately 0 while leaving POOLED substantially intact, which requires "
            "rows inside a locus to be distinguished by tissue (locus = element, rows = tissues). "
            "That is the reading the bar REJECTS, because under it a sequence-only predictor is "
            "constant within its locus and the primary is UNDEFINED. Under the pinned reading, "
            "honest_limits[3] forbids pooling cell types, so every locus group holds exactly one "
            "cell type and a within-group permutation of cell-type labels is the identity. The "
            "cross-cell-type swap that looked like a way out fails the contract twice: on "
            "realistically correlated cell types it moves the statistic only +0.9820 -> +0.7717, "
            "and on a sequence-only candidate it is EXACTLY the identity so the member ties and a "
            "tie loses. RETIRED 2026-12-02; evidence wiki/tissue_null_infeasible_2026-12-02.md"
        ),
    },
    "mean_profile": {
        "kind": "metric-refuses-predictor",
        "reason": (
            "mean_profile_predictor is constant within every locus by construction, so its "
            "within-locus residual is identically zero and regulatory_association refuses it as "
            "UNSCORABLE_ZERO_VARIANCE_PREDICTOR; no substrate can make it scorable"
        ),
    },
}


#: This panel's convention: the primary's statistic is an ASSOCIATION, so higher is better. Declared
#: once per panel rather than per member -- orientation is a property of the panel, and carrying it on
#: each declaration would create as many sources of truth as there are members.
PANEL_ORIENTATION = BETTER_IS_HIGHER

#: The `kind` naming a direction defect, in the same shape as the `kind` values in
#: UNREACHABLE_MEMBERS. It is DELIBERATELY NOT ADDED TO THAT MAPPING: UNREACHABLE_MEMBERS drives
#: `panel_reachability`, and a reachability answer is not a direction answer. `panel_is_complete`'s
#: docstring already records what folding one question into a function named for another costs --
#: it made a function named `..._is_complete` answer a different question and silently voided a
#: drift guard. An anti-correlated member is REACHABLE; that is exactly what makes it dangerous.
DIRECTION_KIND_ANTI_CORRELATED = "member-anti-correlated-with-primary"

# MEASURED 2026-12-05 (`wiki/regulatory_control_direction_2026-12-05.md`). What each member is
# SUPPOSED to point at, so a member that points the other way is detectable rather than assumed sound.
#
# References are named, not valued: `signal_destroyed_zero` and `primary_pooled_statistic` are
# RUNTIME quantities of whichever substrate is being scored, so the consumer resolves them and
# passes the numbers in. Baking a number here would pin the declaration to one substrate.
#
# `locus_label_shuffled` WAS RETIRED FROM `panel_order` 2026-12-06 AND ITS DECLARATION IS KEPT HERE
# ON PURPOSE. The retirement rests on this member's MEASURED inverted verdict, so dropping the
# declaration would delete the evidence for the decision -- and `panel_direction_disclosure` reads
# this table to keep reporting it. The table therefore covers `PANEL_MEMBERS` PLUS
# `RETIRED_PANEL_MEMBERS` that are measurable; `assert_declarations_cover` takes the retired set
# explicitly so a STRAY declaration is still caught while a retained one is not.
#
# ONLY `locus_label_shuffled` IS MEASURABLE. `gc_content` and `kmer_ridge` are deterministic fits
# with no seed, so there is nothing to redraw and their direction is a DECLARATION about their
# definition. Reporting a declaration as a measurement is the over-claim this repo tracks, so the
# classifier returns NOT_RANDOMIZED_DECLARATION_ONLY for them rather than a concentration verdict.
MEMBER_DIRECTIONS = {
    "gc_content": MemberDirection(
        role="baseline", randomized=False,
        why=("a real predictor fit on training sequence, not a null. A baseline has no reference to "
             "concentrate on: the primary is simply supposed to beat it, and a baseline that beats "
             "the primary means the primary failed rather than that the panel is broken"),
    ),
    "kmer_ridge": MemberDirection(
        role="baseline", randomized=False,
        why=("same as gc_content -- a real predictor, deterministic given its folds. NOTE it is also "
             "the bar's designated primary, which is a separate defect the scorer already refuses on "
             "(REFUSED_PRIMARY_IS_ITS_OWN_BASELINE); membership and direction are orthogonal"),
    ),
    "locus_label_shuffled": MemberDirection(
        role="null", randomized=True,
        expected_reference="signal_destroyed_zero",
        forbidden_reference="primary_pooled_statistic",
        why=("MEASURED INVERTED. It shuffles the GROUPING vector and leaves the predictor alone, "
             "while the primary residualizes BOTH variables by locus mean -- so under a random "
             "grouping every locus mean collapses toward the global mean, the residualization "
             "approaches the identity, and the member's conditioned statistic converges on the "
             "primary's POOLED statistic rather than on zero. Over 200 seeds it sat 0.001027 above "
             "pooled with sd 0.000786 and never more than 0.003309 away, against a conditioning cost "
             "of 0.007376, and all 200 seeds exceeded the observed statistic. A correctly shaped null "
             "permutes the PREDICTOR within TRUE loci, which destroys signal while preserving the "
             "conditioning and lands at zero -- `regulatory_metric.permutation_null` already does "
             "exactly that and the bar already passes it, so this member is redundant as a null as "
             "well as inverted. See wiki/regulatory_control_direction_2026-12-05.md"),
    ),
}


def panel_reachability(record):
    """Per-member {present, reachable, kind, reason}. Separates 'absent' from 'present but inert'.

    `reachable` and `reason` keep the exact shape the acceptance scorer and the contract test
    already consume; `kind` is additive and names WHICH mechanism makes a member inert.
    """
    if not isinstance(record, dict):
        raise TypeError("record must be a dict keyed by panel member name")
    out = {}
    for m in PANEL_MEMBERS:
        entry = UNREACHABLE_MEMBERS.get(m)
        if entry is not None and not isinstance(entry, dict):
            raise TypeError(
                "UNREACHABLE_MEMBERS[%r] must be a dict carrying 'kind' and 'reason', got %s"
                % (m, type(entry).__name__)
            )
        out[m] = {
            "present": m in record,
            "reachable": entry is None,
            "kind": entry["kind"] if entry else None,
            "reason": entry["reason"] if entry else None,
        }
    return out


def panel_is_complete(record):
    """Is every declared member PRESENT? Presence only -- deliberately NOT reachability.

    KEPT presence-only 2026-11-28, after trying the other way and reverting. Folding reachability
    in here looked like the tidy fix and was wrong twice over: it made a function named
    `..._is_complete` answer a different question, and it silently voided the pre-existing
    bar-to-code drift guard in tests/test_regulatory_bar_contract.py, which exists to catch the
    acceptance bar and this module declaring different panels. Accommodating my own change by
    rewriting that test is the failure this arm exists to prevent.

    Completeness and reachability are separate facts and are reported separately:
    `panel_reachability` carries the second one, and the SCORER is what refuses on it.
    """
    return isinstance(record, dict) and all(m in record for m in PANEL_MEMBERS)
