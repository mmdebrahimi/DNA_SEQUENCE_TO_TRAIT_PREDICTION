"""Separating a trend from a single trajectory's wander across its own checkpoints."""
from __future__ import annotations

import pytest

from scripts.checkpoint_wander_vs_trend import WanderRefused, fit_arm


def _pts(vals, se=0.01, step0=36000, dstep=18000):
    return {str(step0 + i * dstep): {"rho": v, "se": se} for i, v in enumerate(vals)}


def test_three_points_are_refused_because_a_line_leaves_one_degree_of_freedom():
    with pytest.raises(WanderRefused, match="at least four"):
        fit_arm(_pts([0.0, 0.01, 0.02]))


def test_a_zero_standard_error_cannot_scale_a_residual():
    p = _pts([0.0, 0.01, 0.02, 0.03]); p["36000"]["se"] = 0.0
    with pytest.raises(WanderRefused, match="standard error"):
        fit_arm(p)


def test_a_flat_noisy_series_is_flat_and_its_scatter_is_draw_sized():
    """What the control looks like: no trend, and the points scatter by about their own error."""
    f = fit_arm(_pts([0.004, -0.006, 0.005, -0.004, 0.001], se=0.005))
    assert f["chi2_vs_flat"] < 2.5 * f["df_flat"]
    assert abs(f["slope_per_1000"]) < 1e-4


def test_a_clean_line_rejects_flatness_and_then_fits():
    """What the conditioned arm looks like: flatness dies, a line survives."""
    f = fit_arm(_pts([0.00, 0.02, 0.04, 0.06, 0.08], se=0.005))
    assert f["chi2_vs_flat"] > 10 * f["df_flat"]
    assert f["chi2_vs_linear"] < 1e-6


def test_a_WANDERING_series_fails_BOTH_models_which_is_the_case_this_exists_to_catch():
    """Monotone is not enough. A series that jumps far more than its errors allow must fail the
    linear fit too, or the analysis could not tell a trend from a wander."""
    f = fit_arm(_pts([0.00, 0.06, 0.01, 0.07, 0.02], se=0.005))
    assert f["chi2_vs_linear"] > 5 * f["df_linear"]


def test_the_committed_arms_reproduce_their_published_fits():
    import json, io
    real = json.load(io.open('wiki/duration_curve_points_2026-12-31.json', encoding='utf-8'))
    ctrl = json.load(io.open('wiki/control_duration_curve_points_2027-01-02.json', encoding='utf-8'))
    r, c = fit_arm(real), fit_arm(ctrl)
    assert r["chi2_vs_flat"] == pytest.approx(47.57, abs=0.05)
    assert r["chi2_vs_linear"] == pytest.approx(3.61, abs=0.05)
    assert c["chi2_vs_flat"] == pytest.approx(4.69, abs=0.05)
