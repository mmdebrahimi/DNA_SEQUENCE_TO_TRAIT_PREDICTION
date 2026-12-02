"""Baseline panel for continuous sequence-to-regulatory-activity prediction."""
from __future__ import annotations

import numpy as np
from sklearn.linear_model import Ridge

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
PANEL_MEMBERS = ("gc_content", "kmer_ridge", "locus_label_shuffled")

#: Members required only when the substrate makes them meaningful. The SCORER enforces this (see
#: `regulatory_arm_score._check_panel_complete`); it is not enforced by `panel_is_complete`, which
#: answers the unconditional question and whose contract test would read a conditional member as
#: declared-but-unenforced. Set-equal to the bar's `conditional_panel_members`, tied by test.
CONDITIONAL_PANEL_MEMBERS = ("tissue_label_shuffled",)

#: Retired 2026-12-01, kept so the name resolves for a reader of an older artifact. Set-equal to
#: the bar's `retired_panel_members`, tied by test.
RETIRED_PANEL_MEMBERS = ("mean_profile",)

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
        "kind": "perturbation-not-consumed",
        "reason": (
            "TWO code blockers, not one. (1) the metric takes no tissue argument, so shuffling "
            "tissue labels cannot change its result. (2) `tissue_label_shuffled_null` permutes "
            "labels WITHIN each locus, while the 2026-12-01 amendment requires the null to permute "
            "cell-type labels ACROSS separately reported per-cell-type scores -- because "
            "honest_limits[3] forbids pooling cell types inside a locus group. So satisfying this "
            "member needs a new null as well as a new metric signature. A multi-tissue substrate "
            "EXISTS (30 ENCODE tracks over 23 tissue terms, "
            "wiki/encode_rows_per_locus_2026-11-29.json), so neither blocker is missing data"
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
