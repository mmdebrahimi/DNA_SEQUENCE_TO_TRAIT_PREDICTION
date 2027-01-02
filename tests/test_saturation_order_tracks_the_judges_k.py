"""The judge-k saturation test: is ceiling-recovery a fact about sequences or about the judge?"""
from __future__ import annotations

import io
import json
from pathlib import Path

import pytest

from scripts.saturation_order_tracks_the_judges_k import (
    CEILING_FRACTION, COMMITTED_CURVE, GATE1_TOL, JUDGE_KS, PREDICTED_SATURATION,
    first_saturating_order,
)

ART = Path(__file__).resolve().parents[1] / "wiki" / "saturation_order_tracks_the_judges_k_2026-12-31.json"


def _rec():
    if not ART.exists():
        pytest.skip("artifact absent")
    return json.loads(io.open(ART, encoding="utf-8").read())


def test_the_prediction_is_k_minus_one_for_every_judge():
    """Registered before the run: saturation order == judge_k - 1."""
    assert PREDICTED_SATURATION == {2: 1, 4: 3, 6: 5}


def test_saturation_is_read_against_each_judges_OWN_ceiling():
    """A percentage of another judge's ceiling is the F8 denominator error. 2-mer and 6-mer
    ceilings differ by 2x, so sharing one denominator would invent a result."""
    c = {2: 0.30, 4: 0.80}
    # ONE curve, two ceilings -> two different answers. (First draft of this fixture asserted
    # order 1 against a 0.30 ceiling while curve[0]=0.25 already cleared 0.8*0.30=0.24; the
    # fixture was wrong, not the function.)
    curve = {0: 0.10, 1: 0.45, 2: 0.55}
    assert first_saturating_order(curve, c[2]) == 1      # 0.45 >= 0.8*0.30 = 0.24
    assert first_saturating_order(curve, c[4]) is None   # 0.55 < 0.8*0.80 = 0.64


def test_first_saturating_order_returns_the_LOWEST_qualifying_order():
    """'First' must mean lowest, not any. Returning a later order would read as a judge needing
    more structure than it does."""
    assert first_saturating_order({0: 0.9, 1: 0.9, 2: 0.9}, 1.0) == 0
    assert first_saturating_order({0: 0.1, 1: 0.9, 2: 0.95}, 1.0) == 1


def test_a_never_saturating_judge_is_None_not_the_last_order():
    """Falling back to the last order would silently report saturation that never happened."""
    assert first_saturating_order({0: 0.1, 1: 0.2}, 1.0) is None


def test_ceiling_fraction_matches_the_committed_markov_run():
    """Both runs must agree on what saturation MEANS or their columns are incomparable."""
    from scripts.markov_order_recovers_the_ceiling import CEILING_FRACTION as MK
    assert CEILING_FRACTION == MK


def test_gate1_tolerance_is_numerical_not_statistical():
    """The local fitter is meant to BE the deployed oracle, not to approximate it. A loose
    tolerance here would let a genuinely different instrument pass as a mirror."""
    assert GATE1_TOL <= 1e-9


def test_both_gates_passed_in_the_committed_run():
    r = _rec()
    g = r["gates"]
    assert g["local_fitter_equals_deployed_oracle"] is True
    assert g["k6_column_reproduces_committed_curve"] is True
    assert abs(g["deployed_ceiling"] - 0.4912) < 5e-4


def test_the_k6_column_reproduces_the_committed_markov_curve_exactly():
    """Gate 2 in the artifact, re-asserted from the record: this pins the GENERATION path, not
    only the scorer, so the three judges are reading the same sequences."""
    r = _rec()
    got = {int(k): v for k, v in r["curve_rho_by_judge_by_order"]["6"].items()}
    assert got == COMMITTED_CURVE


def test_saturation_order_moves_with_the_judge():
    """The headline. If every judge saturated at the same order, order-5's success would be a
    fact about the sequences; they do not."""
    r = _rec()
    sat = {int(k): v for k, v in r["observed_saturation_order"].items()}
    assert sat[6] > sat[4] > sat[2], sat
    assert len(set(sat.values())) == len(JUDGE_KS)


def test_the_low_k_judges_are_EXCEEDED_not_merely_reached():
    """The one deviation from the prediction, recorded rather than smoothed: a composition-matched
    resample can BEAT real sequences on a judge that reads only composition, because it strips the
    within-band scatter the judge cannot use. That is why the 2-mer judge saturates at order 0."""
    r = _rec()
    ceil = {int(k): v for k, v in r["ceiling_rho_by_judge"].items()}
    cur = {int(k): {int(o): v for o, v in c.items()}
           for k, c in r["curve_rho_by_judge_by_order"].items()}
    assert cur[2][0] > ceil[2], "order 0 should already exceed the 2-mer ceiling"
    assert max(cur[4].values()) > ceil[4], "the 4-mer judge is exceeded too, so it is not a 2-mer quirk"
    assert max(cur[6].values()) < ceil[6], "the 6-mer judge is NOT exceeded -- the asymmetry is the evidence"


def test_the_verdict_is_one_of_the_registered_four():
    r = _rec()
    assert r["verdict"] in {
        "CONFIRMED_SATURATION_ORDER_IS_THE_JUDGES_K_MINUS_ONE",
        "REFUTED_EVERY_JUDGE_SATURATES_AT_THE_SAME_ORDER",
        "PARTIAL_SATURATION_MOVES_WITH_THE_JUDGE_BUT_NOT_AT_K_MINUS_ONE",
        "INCONCLUSIVE_A_JUDGE_NEVER_SATURATED",
    }


def test_the_record_states_what_it_does_not_show():
    """It must not read as 'the oracle is wrong'. The oracle is the deployed one and its ceiling
    on real sequences stands; what is rescoped is the MEANING of order-5 recovery."""
    r = _rec()
    txt = " ".join(r["what_this_does_NOT_show"]).lower()
    assert "does not make the 6-mer judge wrong" in txt
    assert "12.8%" in txt
