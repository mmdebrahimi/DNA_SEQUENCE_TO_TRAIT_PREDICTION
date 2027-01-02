"""Guards for the arm's first-score run, each aimed at a way the number could be flattering.

The run exists because a locus was defined as ONE element whose rows were CELL TYPES, which makes
the DNA identical in every row and every sequence-only predictor unscorable. Redefining a locus as a
genomic REGION fixes that -- and a regrouping chosen AFTER discovering the other grouping fails is
exactly the shape of bar-shopping. So most of these tests are about the SELECTION RULE and the
SPLIT, not about the statistic: the statistic is the shipped metric's, already tested elsewhere.
"""

from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import regulatory_arm_first_score as S  # noqa: E402

from dna_decode.eval.regulatory_metric import (  # noqa: E402
    mean_profile_predictor,
    regulatory_association,
)


def _rows(spec):
    """spec: {chrom: n_elements}. Distinct starts, so these are distinct SEQUENCES in one region."""
    out = []
    for chrom, n in spec.items():
        for i in range(n):
            out.append({"name": "%s_%d" % (chrom, i), "chrom": chrom,
                        "start": 1000 + i * 137, "activity": float(i % 7),
                        "seq": ("ACGT" * 50)[:200]})
    return out


# --- the selection rule: fixed before any score, and not a function of one -----------------------


def test_the_ladder_rule_picks_the_FINEST_qualifying_bin_not_the_largest():
    """Coarseness buys the floor and costs de-confounding, so the rule must prefer fine.

    A rule that took the first bin clearing the floor at ALL would drift to 1 Mb and quietly stop
    removing the confound the whole measurement exists to remove.
    """
    rows = _rows({"chr1": 40})
    chosen, table = S.select_bin(rows, floor=30, ladder=(50_000, 500_000, 1_000_000), rule=0.5)
    assert chosen == 50_000, (
        "all 40 elements fall inside one 50 kb bin here, so the finest bin already clears the "
        "rule and must be chosen; got %r" % chosen
    )
    assert [t["bin_bp"] for t in table] == [50_000, 500_000, 1_000_000], (
        "the ladder must be reported finest-first so a reader sees what was rejected"
    )


def test_a_coarser_bin_is_chosen_ONLY_when_the_finer_one_misses_the_rule():
    rows = _rows({"chr1": 20})          # 20 < 30, so no bin clears on chr1 alone
    rows += [{"name": "far_%d" % i, "chrom": "chr1", "start": 600_000 + i * 137,
              "activity": 1.0, "seq": "ACGT" * 50} for i in range(20)]
    # 50 kb splits them into two sub-floor bins; 1 Mb unites them into one 40-element locus.
    assert S.select_bin(rows, floor=30, ladder=(50_000, 1_000_000), rule=0.5)[0] == 1_000_000


def test_an_unreachable_floor_is_REFUSED_rather_than_coarsened_until_it_passes():
    """The failure mode this guards is a silent slide to whole-chromosome loci.

    At that scale residualizing by the locus mean removes almost nothing, so the statistic would
    still be computable and would have stopped answering the question.
    """
    rows = _rows({"chr1": 5})
    with pytest.raises(S.ScoreError, match="no bin size"):
        S.select_bin(rows, floor=30, ladder=(50_000, 1_000_000), rule=0.5)


def test_the_rule_reads_only_COORDINATES_and_never_an_activity_or_a_prediction():
    """Pins that no score can influence the grouping -- the anti-bar-shopping property.

    Scrambling every activity value must leave the selected bin and the whole ladder identical.
    """
    rows = _rows({"chr1": 40, "chr2": 35})
    before = S.select_bin(rows, floor=30)
    scrambled = [dict(r, activity=-999.0 * (i + 1)) for i, r in enumerate(rows)]
    after = S.select_bin(scrambled, floor=30)
    assert before == after, "the grouping moved when only activities changed"


# --- the substrate filter ------------------------------------------------------------------------


def test_thin_loci_are_DROPPED_and_COUNTED_never_silently_absorbed():
    rows = _rows({"chr1": 40, "chr9": 4})
    sub = S.build_substrate(rows, 500_000, floor=30)
    assert sub["n_loci"] == 1
    assert sub["n_rows_dropped_thin_loci"] == 4, (
        "a dropped row must be reported; an unreported drop makes the denominator unknowable"
    )
    assert all(r["chrom"] == "chr1" for r in sub["rows"])


def test_every_surviving_locus_meets_the_floor_so_the_metric_never_refuses_globally():
    rows = _rows({"chr1": 40, "chr2": 31, "chr3": 29})
    sub = S.build_substrate(rows, 500_000, floor=30)
    counts = defaultdict(int)
    for r in sub["rows"]:
        counts[r["locus"]] += 1
    assert counts and min(counts.values()) >= 30, counts


# --- the split -----------------------------------------------------------------------------------


def test_no_locus_spans_a_fold():
    """A locus split across train and test leaks the very grouping the statistic conditions on."""
    rows = _rows({"chr1": 40, "chr2": 35, "chr3": 33, "chr4": 31})
    sub = S.build_substrate(rows, 500_000, floor=30)
    folds = S.chromosome_folds(sub["rows"], n_folds=3)
    seen = defaultdict(set)
    for r in sub["rows"]:
        seen[r["locus"]].add(folds["assignment"][r["chrom"]])
    assert seen, "nothing was grouped, so this would pass vacuously"
    straddling = {locus: sorted(folds_) for locus, folds_ in seen.items() if len(folds_) > 1}
    assert not straddling, "these loci span more than one fold: %r" % straddling


def test_folds_are_deterministic_with_no_seed():
    rows = _rows({"chr1": 40, "chr2": 35, "chr3": 33})
    sub = S.build_substrate(rows, 500_000, floor=30)
    a = S.chromosome_folds(sub["rows"], n_folds=2)
    b = S.chromosome_folds(sub["rows"], n_folds=2)
    assert a["assignment"] == b["assignment"]
    assert sum(a["rows_per_fold"]) == len(sub["rows"]), "every row must land in exactly one fold"


def test_cross_val_predict_refuses_to_return_a_partially_filled_vector():
    """An un-predicted row would otherwise ride into the statistic as NaN and be silently dropped.

    `regulatory_association` filters NaN, so a broken fold assignment would shrink n without
    changing the status -- a quieter failure than an exception.
    """
    rows = _rows({"chr1": 40, "chr2": 35})
    sub = S.build_substrate(rows, 500_000, floor=30)
    folds = S.chromosome_folds(sub["rows"], n_folds=2)

    def broken(train_seqs, train_y, test_seqs):
        return np.full(len(test_seqs), np.nan)

    with pytest.raises(S.ScoreError, match="no out-of-fold prediction"):
        S.cross_val_predict(sub["rows"], folds, broken)


# --- the finding the whole run rests on ----------------------------------------------------------


def test_a_constant_within_locus_predictor_is_STILL_refused_on_the_region_grouping():
    """The non-vacuity anchor.

    If this ever returns a number, the metric stopped residualizing and every figure the run
    reports is meaningless. It must stay refused even though the grouping now admits sequence
    variation -- the refusal is about the PREDICTOR, not about the substrate.
    """
    rows = _rows({"chr1": 60})
    sub = S.build_substrate(rows, 500_000, floor=30)
    y = np.array([r["activity"] for r in sub["rows"]], dtype=float)
    loci = np.array([r["locus"] for r in sub["rows"]])
    out = regulatory_association(y, mean_profile_predictor(y, loci), loci, min_n=30,
                                 permutation_draws=10)
    assert out["status"] == "UNSCORABLE_ZERO_VARIANCE_PREDICTOR"
    assert out["within_locus"] is None, "a refusal must carry no number"


def test_a_predictor_that_VARIES_within_a_locus_is_scorable_on_the_same_rows():
    """The control that makes the test above non-vacuous: the refusal is not refusing everything."""
    rows = _rows({"chr1": 60})
    sub = S.build_substrate(rows, 500_000, floor=30)
    y = np.array([r["activity"] for r in sub["rows"]], dtype=float)
    loci = np.array([r["locus"] for r in sub["rows"]])
    varying = y * 0.4 + np.arange(len(y)) * 0.01
    out = regulatory_association(y, varying, loci, min_n=30, permutation_draws=10)
    assert out["status"] == "SCORED"
    assert out["within_locus"] is not None


def test_tissue_label_shuffled_is_reported_ABSENT_and_never_given_a_stand_in_number():
    """A one-cell design has no tissue column. A zero here would read as a passed control."""
    rows = _rows({"chr1": 40, "chr2": 35})
    sub = S.build_substrate(rows, 500_000, floor=30)
    folds = S.chromosome_folds(sub["rows"], n_folds=2)
    panel = S.score_panel(sub["rows"], folds, floor=30, draws=10)
    assert panel["members"]["tissue_label_shuffled"] is None


def test_a_split_that_cannot_hold_out_anything_is_REFUSED():
    """Found by running the suite, not by reading the code.

    With one fold the training set is empty, every prediction would be in-sample, and the old code
    SKIPPED the fold -- surfacing much later as a generic "no out-of-fold prediction" that named the
    symptom and hid the cause. Same for more folds than chromosomes.
    """
    rows = _rows({"chr1": 40, "chr2": 35})
    sub = S.build_substrate(rows, 500_000, floor=30)
    with pytest.raises(S.ScoreError, match="not a held-out split"):
        S.chromosome_folds(sub["rows"], n_folds=1)
    with pytest.raises(S.ScoreError, match="cannot fill"):
        S.chromosome_folds(sub["rows"], n_folds=5)


def test_the_precomputed_path_matches_the_shipped_predictor_exactly():
    """Gate the re-implemented harness against its runner, or a divergence ships as a result.

    The first full run re-featurized the whole corpus once PER FOLD, because
    `kmer_ridge_predictor` takes sequences and features do not depend on the fold. It ran about
    fifty minutes and then died without writing anything. Precomputing the matrix once is a 5x
    saving and is also a SECOND IMPLEMENTATION of the same baseline -- so it is only admissible if
    it reproduces the shipped one. `alpha` is the thing most likely to drift silently: the bar names
    `kmer_ridge`, and a different alpha is a different baseline wearing that name.
    """
    import numpy as np
    from dna_decode.eval.regulatory_baselines import kmer_ridge_predictor

    rng = np.random.default_rng(11)
    seqs = ["".join(rng.choice(list("ACGT"), size=200)) for _ in range(80)]
    y = rng.normal(0, 1, 80)
    fold_of = np.array([i % 2 for i in range(80)])

    fast = S.ridge_cv_on_matrix(S.kmer_matrix(seqs), y, fold_of)

    shipped = np.full(80, np.nan)
    for f in (0, 1):
        test = np.flatnonzero(fold_of == f)
        train = np.flatnonzero(fold_of != f)
        shipped[test] = kmer_ridge_predictor(
            [seqs[i] for i in train], y[train], [seqs[i] for i in test])

    assert not np.any(np.isnan(shipped))
    np.testing.assert_allclose(fast, shipped, rtol=1e-9, atol=1e-9)


def test_the_precomputed_path_would_FAIL_this_check_under_a_different_alpha():
    """Non-vacuity: the equivalence test above must be able to detect a drifted hyperparameter."""
    import numpy as np
    from dna_decode.eval.regulatory_baselines import kmer_ridge_predictor

    rng = np.random.default_rng(12)
    seqs = ["".join(rng.choice(list("ACGT"), size=200)) for _ in range(80)]
    y = rng.normal(0, 1, 80)
    fold_of = np.array([i % 2 for i in range(80)])

    wrong = S.ridge_cv_on_matrix(S.kmer_matrix(seqs), y, fold_of, alpha=1.0)
    shipped = np.full(80, np.nan)
    for f in (0, 1):
        test = np.flatnonzero(fold_of == f)
        train = np.flatnonzero(fold_of != f)
        shipped[test] = kmer_ridge_predictor(
            [seqs[i] for i in train], y[train], [seqs[i] for i in test])
    assert not np.allclose(wrong, shipped, rtol=1e-9, atol=1e-9), (
        "alpha=1.0 must NOT match the shipped alpha=10.0, or the equivalence check proves nothing"
    )


def test_build_report_survives_a_NUMPY_permutation_null():
    """The bug that discarded a completed 24-minute scoring run.

    `regulatory_association` returns `permutation_null` as a numpy ARRAY, while hand-built fixtures
    use a list. `array or []` raises ValueError on a multi-element array, so the old emptiness test
    blew up in the REPORT BUILDER after every expensive stage had already succeeded. The cheap
    formatting step is where the bug was and the costly compute is what paid for it.
    """
    import numpy as np

    rows = _rows({"chr1": 40, "chr2": 35})
    sub = S.build_substrate(rows, 500_000, floor=30)
    folds = S.chromosome_folds(sub["rows"], n_folds=2)
    bar = {"primary_measurement": {"minimum_rows_per_locus": 30},
           "thresholds_fixed_before_any_model_score": {"permutation_null_draws": 10}}
    panel = {"members": {"gc_content": {"status": "SCORED", "within_locus": 0.2, "pooled": 0.3,
                                        "n_used": 75, "n_loci": 2, "permutation_null": None},
                         "kmer_ridge": {"status": "SCORED", "within_locus": 0.9, "pooled": 0.5,
                                        "n_used": 75, "n_loci": 2,
                                        "permutation_null": np.linspace(-0.1, 0.1, 10)},
                         "mean_profile": {"status": "UNSCORABLE_ZERO_VARIANCE_PREDICTOR",
                                          "within_locus": None, "pooled": 0.1},
                         "locus_label_shuffled": {"status": "SCORED", "within_locus": 0.01,
                                                  "pooled": 0.0, "n_used": 75, "n_loci": 2},
                         "tissue_label_shuffled": None},
             "seconds": {"gc": 1.0, "kmer": 2.0}}
    report = S.build_report(bar, rows, [{"bin_bp": 500_000, "coverage": 0.9}], 500_000,
                            sub, folds, panel, floor=30, draws=10)
    null = report["permutation_null_vs_primary"]
    assert null is not None, "a numpy null must still produce the summary, not be silently dropped"
    assert null["draws"] == 10
    assert null["observed"] == 0.9
    assert null["exceeds_null_max_abs"] is True, (
        "0.9 is outside a null spanning -0.1..0.1, so this must be True or the comparison is wrong"
    )
    assert report["panel"]["tissue_label_shuffled"]["status"] == "ABSENT_NO_SUBSTRATE"


def test_a_panel_cache_built_for_a_DIFFERENT_substrate_is_refused(tmp_path):
    """A cache that silently applied to the wrong substrate would publish numbers from other rows."""
    cache = tmp_path / "panel.json"
    S.save_panel_cache(cache, {"members": {}}, {"bin_bp": 500_000, "n_rows": 10})
    assert S.load_panel_cache(cache, {"bin_bp": 500_000, "n_rows": 10}) == {"members": {}}
    with pytest.raises(S.ScoreError, match="different substrate"):
        S.load_panel_cache(cache, {"bin_bp": 1_000_000, "n_rows": 10})
