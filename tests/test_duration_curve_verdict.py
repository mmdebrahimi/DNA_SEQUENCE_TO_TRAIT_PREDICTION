"""Pin the duration-curve verdict module. It gates 21-44 GPU-hours, so its refusals matter."""
import importlib.util
import math
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "duration_curve_verdict", _ROOT / "scripts" / "kaggle" / "duration_curve_verdict.py")
dcv = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(dcv)

L1, L2, L3 = 6792, 61198, 88287
P1, P3 = 5.829124650457179, 10.336371630111705


def _bar():
    if not (_ROOT / dcv.BAR).is_file():
        pytest.skip("frozen bar absent")
    return dcv.load_bar(_ROOT)


def test_the_rederived_secant_matches_the_bars_published_value():
    """If this drifts, the budget in the bar and the fit here no longer agree."""
    got = dcv.secant_per_e_fold({L1: P1, L3: P3})
    assert round(got, 4) == pytest.approx(round(float(_bar()["THE_POWER_FINDING_THAT_SIZES_THE_RUN"]
                                                       ["secant_points_per_e_fold"]), 4), abs=1e-4)


def test_two_points_refuse_a_saturation_verdict():
    """On 2 points log-linearity is ASSUMED; the bar says so. A verdict here would be invented."""
    out = dcv.saturation_verdict({L1: P1, L3: P3}, _bar())
    assert out["verdict"] == "AWAITING_THIRD_POINT"
    assert "curvature" not in out


def test_curvature_refuses_on_anything_but_three_points():
    for pts in ({L1: P1, L3: P3}, {L1: P1}):
        with pytest.raises(dcv.CurveRefusal):
            dcv.curvature(pts)


def test_a_saturating_midpoint_stops_the_run_and_a_linear_one_does_not():
    """NON-VACUITY IN BOTH DIRECTIONS -- the whole point of buying the third point.

    A module that returned one verdict for every input would read as a clean answer while deciding
    nothing, which is the failure this project keeps finding.
    """
    bar = _bar()
    sat = dcv.saturation_verdict({L1: P1, L2: 10.25, L3: P3}, bar)
    lin = dcv.saturation_verdict({L1: P1, L2: 9.69, L3: P3}, bar)
    assert sat["verdict"] == "SATURATED_EARLY_STOP"
    assert lin["verdict"] == "CURVE_SUPPORTS_CONTINUATION"
    assert sat["curvature"]["shape"] == "concave_saturating"
    assert sat["forward_rate_per_e_fold"] < lin["forward_rate_per_e_fold"]


def test_the_forward_rate_is_the_upper_leg_not_the_full_secant():
    """Reusing the full-range rate would carry early cheap gain into an unmeasured region."""
    pts = {L1: P1, L2: 10.25, L3: P3}
    out = dcv.saturation_verdict(pts, _bar())
    expected = (P3 - 10.25) / math.log(L3 / L2)
    assert out["forward_rate_per_e_fold"] == pytest.approx(round(expected, 4), abs=1e-4)
    assert out["forward_rate_per_e_fold"] != pytest.approx(out["rederived_secant_per_e_fold"],
                                                           abs=1e-3)


def test_the_base_comparison_is_refused_and_names_both_quantities():
    """The curve and the paired base comparison are different quantities at similar values."""
    msg = dcv.refuse_base_comparison_from_curve()
    assert msg.startswith("REFUSED_BY_DESIGN")
    for token in ("10.3364", "11.3226", "+0.1450", "n=34", "CI95"):
        assert token in msg, token


def test_link4_alone_cannot_clear_the_resolution_floor():
    """link4 is a CHUNK, not an experiment -- which is why it must not score.

    Scoring a link whose expected gain is below the instrument's resolution invites exactly the
    optional stopping the frozen table forbids in its first clause.
    """
    gain = float(_bar()["THE_POWER_FINDING_THAT_SIZES_THE_RUN"]["secant_points_per_e_fold"]) \
        * math.log(141597 / L3)
    assert gain < dcv.RESOLUTION_FLOOR_POINTS
    assert gain == pytest.approx(0.830, abs=0.01)
