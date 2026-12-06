"""The bar's `locus_label_shuffled` member is anti-correlated with the primary it gates.

Found 2026-12-05 and recorded in `wiki/regulatory_control_direction_2026-12-05.md`. The member
shuffles the GROUPING and leaves the predictor alone, while the primary residualizes both variables
by locus mean -- so under a random grouping the conditioned statistic converges on the POOLED one,
and "observed must EXCEED this member" reduces to "conditioning must RAISE the statistic".

These tests are offline, synthetic and fast. They pin the MECHANISM rather than the dataset's
numbers, because the dataset's numbers need a 56 MB workbook and a ridge fit while the direction is
structural. The real-substrate figures live in the artifact.

Third member of a family: a vacuous PASS (empty comparison set) was fixed by hardening panel
COMPLETENESS; a vacuous FAIL (primary among its own baselines) was a MEMBERSHIP problem that fix
could not reach; this is a DIRECTION problem neither can see.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from dna_decode.eval.regulatory_baselines import locus_label_shuffled_null  # noqa: E402
from dna_decode.eval.regulatory_metric import group_centered_association  # noqa: E402


def _substrate(seed=7, n_loci=200, per=40, regional_sd=2.0):
    """A substrate with BOTH a real regional (locus-level) confound and real within-locus signal.

    That combination is the regime the bar targets: conditioning is supposed to strip the regional
    part and leave the within-locus part. A substrate with no regional structure would make the two
    groupings agree and the test vacuous, which is why the confound is explicit.
    """
    rng = np.random.default_rng(seed)
    g = np.repeat(np.arange(n_loci), per)
    regional = rng.normal(0, regional_sd, n_loci)[g]
    x = regional + rng.normal(0, 1.0, len(g))
    y = regional + 0.5 * (x - regional) + rng.normal(0, 1.0, len(g))
    return y, x, g


def test_the_member_shuffles_the_grouping_and_leaves_the_predictor_alone():
    """The mechanism, pinned at the source. If this ever changes, the rest of this file is moot."""
    y, x, g = _substrate()
    y_out, g_out = locus_label_shuffled_null(y, g, seed=0)

    assert np.array_equal(y_out, y), "the value vector must be preserved in row order"
    assert not np.array_equal(g_out, g), "the grouping must actually be permuted"
    assert sorted(g_out.tolist()) == sorted(g.tolist()), \
        "the permutation must preserve the multiset of locus labels"


def test_shuffling_the_grouping_moves_the_conditioned_statistic_TOWARD_pooled():
    """The direction claim: a random grouping makes residualization near-identity."""
    y, x, g = _substrate()
    pooled, within_true, _ = group_centered_association(y, x, g)
    _, g_sh = locus_label_shuffled_null(y, g, seed=0)
    _, within_shuffled, _ = group_centered_association(y, x, g_sh)

    assert within_true < pooled, \
        "conditioning on the TRUE grouping must COST something, else there is no confound to remove"
    assert abs(within_shuffled - pooled) < abs(within_true - pooled), \
        ("the shuffled grouping must land CLOSER to pooled than the true grouping does -- that is "
         "what makes this member a proxy for pooled rather than a null")


def test_the_member_exceeds_the_true_conditioned_statistic_across_every_seed():
    """Unsatisfiable, not merely failed: no seed rescues `observed > member`."""
    y, x, g = _substrate()
    _, within_true, _ = group_centered_association(y, x, g)

    exceeded = 0
    n_seeds = 25
    for seed in range(n_seeds):
        _, g_sh = locus_label_shuffled_null(y, g, seed=seed)
        _, within_sh, _ = group_centered_association(y, x, g_sh)
        if within_sh > within_true:
            exceeded += 1
    assert exceeded == n_seeds, (
        "every seed must exceed the true conditioned statistic; got %d of %d. If this fails the "
        "direction argument has changed and the artifact must be re-measured." % (exceeded, n_seeds))


def test_the_correct_null_shape_destroys_signal_and_lands_near_zero():
    """Permuting the PREDICTOR within TRUE loci is the shape a null should have.

    Contrast with the member above: this preserves the conditioning and destroys the signal, which is
    what `regulatory_metric.regulatory_association` already runs internally as `permutation_null`.
    """
    y, x, g = _substrate()
    _, within_true, _ = group_centered_association(y, x, g)

    rng = np.random.default_rng(11)
    xp = x.copy()
    for locus in np.unique(g):
        idx = np.flatnonzero(g == locus)
        v = xp[idx].copy()
        rng.shuffle(v)
        xp[idx] = v
    _, within_null, _ = group_centered_association(y, xp, g)

    assert abs(within_null) < 0.05, \
        "a signal-destroying null must land near zero, got %.4f" % within_null
    assert within_true > 10 * abs(within_null), \
        ("the observed conditioned statistic must clear its own null decisively; got observed "
         "%.4f vs null %.4f" % (within_true, within_null))


def test_the_two_shapes_point_in_OPPOSITE_directions():
    """The whole finding in one assertion, so a reader sees it without reading the others."""
    y, x, g = _substrate()
    pooled, within_true, _ = group_centered_association(y, x, g)

    _, g_sh = locus_label_shuffled_null(y, g, seed=0)
    _, grouping_shuffled, _ = group_centered_association(y, x, g_sh)

    rng = np.random.default_rng(3)
    xp = x.copy()
    for locus in np.unique(g):
        idx = np.flatnonzero(g == locus)
        v = xp[idx].copy()
        rng.shuffle(v)
        xp[idx] = v
    _, predictor_permuted, _ = group_centered_association(y, xp, g)

    assert grouping_shuffled > within_true > predictor_permuted, (
        "expected grouping-shuffled ABOVE the observed statistic (it approximates pooled) and "
        "predictor-permuted BELOW it (it destroys signal); got %.4f / %.4f / %.4f"
        % (grouping_shuffled, within_true, predictor_permuted))
