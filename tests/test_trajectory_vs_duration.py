"""Which variance component the duration curve's error bar uses."""
from __future__ import annotations

import pytest

from scripts.trajectory_vs_duration import (
    DecompositionRefused, conditioned_runs, decompose, qualify,
)


def test_runs_are_selected_on_the_arm_FIELD_not_the_tag_string():
    """The control's tag is the conditioned tag plus a suffix, so a substring match would fold
    the shuffled arm into a spread meant to describe the conditioned one."""
    rs = {"runs": {
        "K562_l_seed0": {"arm": "conditioned", "seed": 0,
                         "generated": {"target_monotonicity_spearman": 0.03}},
        "K562_l_seed0_shuffled": {"arm": "no_information_shuffled_labels", "seed": 0,
                                  "generated": {"target_monotonicity_spearman": -0.03}},
        "K562_l_seed1": {"arm": "conditioned", "seed": 1,
                         "generated": {"target_monotonicity_spearman": 0.09}},
    }}
    got = conditioned_runs(rs)
    assert got == {0: 0.03, 1: 0.09}


def test_one_run_cannot_support_a_run_variance_claim():
    rs = {"runs": {"a": {"arm": "conditioned", "seed": 0,
                         "generated": {"target_monotonicity_spearman": 0.03}}}}
    with pytest.raises(DecompositionRefused, match="at least two"):
        conditioned_runs(rs)


def test_the_committed_three_runs_reproduce_the_published_decomposition():
    d = decompose([0.0332, 0.0948, 0.0306], 0.0308)
    assert d["sd_total_single_draw"] == pytest.approx(0.0363, abs=1e-4)
    assert d["sd_run_point_estimate"] == pytest.approx(0.0193, abs=1e-4)
    assert d["sd_run_upper_95"] == pytest.approx(0.0650, abs=1e-4)
    assert d["consistent_with_no_run_effect"] is False


def test_runs_no_more_spread_than_draws_report_zero_and_keep_the_raw_negative():
    """Clipping silently would hide that the data are consistent with no run effect at all."""
    d = decompose([0.030, 0.031, 0.030], 0.0308)
    assert d["sd_run_point_estimate"] == 0.0
    assert d["var_run_raw"] < 0
    assert d["consistent_with_no_run_effect"] is True


def test_three_runs_bound_a_spread_loosely_and_the_artifact_says_so():
    """se(sd) = sd/sqrt(2(n-1)), so at n=3 it is half the sd itself. The wide upper bound is a
    property of having three runs, and more runs must tighten it."""
    wide = decompose([0.0332, 0.0948, 0.0306], 0.0308)
    tight = decompose([0.0332, 0.0948, 0.0306], 0.0308, n_runs=30)
    assert tight["sd_run_upper_95"] < wide["sd_run_upper_95"]


def test_the_rise_is_expressed_in_BOTH_denominators_and_names_the_needed_one():
    d = decompose([0.0332, 0.0948, 0.0306], 0.0308)
    q = qualify(0.0700, 0.0133, d)
    assert q["in_draw_se"] > q["in_run_sd_point_estimate"] > q["in_run_sd_upper_95"]
    assert q["the_denominator_the_claim_NEEDS"] == "run"
    assert q["in_run_sd_upper_95"] == pytest.approx(1.1, abs=0.1)
