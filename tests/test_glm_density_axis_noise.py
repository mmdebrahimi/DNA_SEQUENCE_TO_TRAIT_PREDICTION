"""Tests for the density axis's noise-source measurement.

The claim under test is not arithmetic, it is WHICH NOISE SOURCE a resolution is quoted over. The
script exists because I read a mask-seed standard deviation (0.001632 nats) against the model's
0.0233-nat win over the best Markov chain, got a factor of 14, and called the axis adequate. Mask-seed
noise is the error of re-scoring the same model on the same windows; every claim the axis serves is
governed by which windows were drawn. The refutation was already in this project's ledger -- Evidence
row 7 called -0.0097 nats at 22 of 55 windows a tie, and that is about six times the mask standard
deviation -- so if mask noise governed, that margin would have been reported as a result.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "glm_density_axis_noise.py"
sys.path.insert(0, str(ROOT / "scripts"))


def _load():
    spec = importlib.util.spec_from_file_location("_dens_noise", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_dens_noise"] = mod
    spec.loader.exec_module(mod)
    return mod


# ------------------------------------------------------------------ the sign test
def test_the_sign_test_reproduces_the_two_values_already_in_the_ledger():
    """An independent check, not a self-consistent one: both figures were recorded before this code.

    Evidence row 7 reports in_distribution winning 85 of 120 at p<0.0001, and ecoli_heldout at 22 of
    55 as a tie. A correct implementation must agree with both verdicts.
    """
    m = _load()
    assert m.sign_test_two_sided(85, 120) < 1e-4, "the ledger calls this a real win at p<0.0001"
    assert m.sign_test_two_sided(22, 55) > 0.05, "the ledger calls this a tie"
    assert m.sign_test_two_sided(60, 120) == pytest.approx(1.0), "a perfect coin is p=1"
    assert m.sign_test_two_sided(0, 0) == 1.0, "no units cannot be significant"


def test_the_sign_test_matches_scipy_where_scipy_is_available():
    scipy_stats = pytest.importorskip("scipy.stats")
    m = _load()
    for k, n in ((85, 120), (22, 55), (60, 120), (3, 10), (1, 7)):
        assert m.sign_test_two_sided(k, n) == pytest.approx(
            scipy_stats.binomtest(k, n, 0.5).pvalue, abs=1e-9), f"disagrees at {k}/{n}"


def test_the_sign_test_is_symmetric():
    """k wins out of n must score the same as n-k, or the test has a direction it should not have."""
    m = _load()
    for k, n in ((85, 120), (22, 55), (3, 10)):
        assert m.sign_test_two_sided(k, n) == pytest.approx(m.sign_test_two_sided(n - k, n))


# ------------------------------------------------------------------ the bootstrap
def test_the_bootstrap_refuses_an_interval_below_two_units():
    """One unit has no spread. Returning 0.0 would read as perfect precision."""
    m = _load()
    out = m.bootstrap_ci([0.5], n_draws=100, seed=0)
    assert out["ci_lo"] is None and out["ci_hi"] is None
    assert "fewer than two units" in out["note"]
    empty = m.bootstrap_ci([], n_draws=100, seed=0)
    assert empty["mean"] is None


def test_the_bootstrap_is_deterministic_under_its_seed():
    m = _load()
    xs = [0.1, -0.05, 0.3, 0.02, 0.11, -0.2, 0.07]
    a = m.bootstrap_ci(xs, n_draws=500, seed=7)
    b = m.bootstrap_ci(xs, n_draws=500, seed=7)
    assert a == b
    assert m.bootstrap_ci(xs, n_draws=500, seed=8) != a, "a different seed must move the interval"


def test_a_ci_that_spans_zero_is_reported_as_spanning_zero():
    """THE LOAD-BEARING CASE, and the real 40-window smoke had exactly this shape: mean +0.0130 with
    a 95% interval of [-0.0003, 0.0261]. A mean of the right sign is not a result."""
    m = _load()
    xs = [0.2, -0.18, 0.25, -0.22, 0.19, -0.15]      # mean near zero, wide spread
    out = m.bootstrap_ci(xs, n_draws=2000, seed=0)
    assert out["ci_lo"] < 0 < out["ci_hi"]
    assert 0.0 < out["frac_draws_above_zero"] < 1.0


def test_the_standard_error_shrinks_with_more_units_which_is_why_the_unit_matters():
    """Resampling the wrong unit gives a tighter interval. That is the whole error being corrected:
    mask draws are many and cheap, windows are the unit the claims are about."""
    m = _load()
    import random
    rng = random.Random(0)
    few = [rng.gauss(0.02, 0.15) for _ in range(40)]
    many = [rng.gauss(0.02, 0.15) for _ in range(1278)]
    se_few = m.bootstrap_ci(few, 1000, seed=0)["standard_error_of_mean"]
    se_many = m.bootstrap_ci(many, 1000, seed=0)["standard_error_of_mean"]
    assert se_many < se_few, "more units must tighten the interval"


# ------------------------------------------------------------------ the structural claims
def test_the_configuration_is_READ_from_the_runner_and_not_restated():
    """A restated constant can drift from the thing it must match. The reconcile gate is only
    meaningful if this run is configured identically to the committed one."""
    src = SCRIPT.read_text(encoding="utf-8")
    assert "import glm_diffusion_learned_anything as runner" in src
    for const in ("EVAL_FRACTION", "SPLIT_SEED", "N_T_GRID", "EPS", "SEED", "MARKOV_ORDERS"):
        assert f"runner.{const}" in src, f"{const} must be read from the runner, not restated"
    assert "config_read_from_runner" in src, "the artifact must record what it read"


def test_the_reconcile_gate_refuses_rather_than_decomposing_a_different_quantity():
    """A per-window decomposition is only meaningful if the aggregate it decomposes IS the committed
    quantity. An earlier comparison was not apples-to-apples -- a 120-window prefix on a 20-rung grid
    agreed with the committed 1.3134 to 0.0004, which looked like a reproduction and was two
    different estimators on different subsets."""
    src = SCRIPT.read_text(encoding="utf-8")
    assert "REFUSED_DOES_NOT_REPRODUCE_THE_COMMITTED_QUANTITY" in src
    assert "RECONCILE_TOL_BOUND" in src and "RECONCILE_TOL_MARGIN" in src
    assert 'return 3' in src, "the refusal must be a distinct non-zero exit"
    # the gate must sit BEFORE the noise rows are computed and reported
    assert src.index("REFUSED_DOES_NOT_REPRODUCE") < src.index("the two noise sources")


def test_the_mask_row_states_what_it_licenses_and_names_the_error_it_corrects():
    """The mask standard deviation is real and small; the harm is in quoting it as the resolution."""
    src = SCRIPT.read_text(encoding="utf-8")
    assert "licenses_ONLY" in src
    assert "my_error_this_corrects" in src
    assert "THE SAME model on THE SAME" in src, "the scope of the mask row must be explicit"
    assert "Evidence row 7" in src, "the in-repo refutation must be cited, not just asserted"


def test_the_window_row_names_the_claims_it_governs():
    src = SCRIPT.read_text(encoding="utf-8")
    assert '"governs"' in src
    assert "every claim this axis is actually used for" in src


def test_dependence_between_windows_is_disclosed_with_its_direction():
    """Correlated windows make the interval too TIGHT. Stating the direction is what makes the
    disclosure usable rather than a hedge."""
    src = SCRIPT.read_text(encoding="utf-8")
    assert "NOT independent" in src
    assert "too TIGHT" in src and "optimistic rather than conservative" in src


def test_the_script_does_no_generation_because_the_axis_never_calls_the_generator():
    """If this ever imports `sample`, the cost argument and the noise-source argument both break."""
    src = SCRIPT.read_text(encoding="utf-8")
    # Checked on the IMPORT LINE, which is the clause that binds. My first version joined this
    # to `"import sample" not in src` with an `or`; the script never writes that phrase, so the
    # right-hand clause was trivially true and the assertion passed whatever the left said.
    # A test that cannot fail is not a test.
    import_line = src.split("from dna_decode.glm.diffusion import")[1].split(chr(10))[0]
    assert "sample" not in import_line, f"generation imported: {import_line!r}"
    assert "corrupt" in import_line and "encode" in import_line, "real imports must be there"
    assert "sample(" not in src, "no call to the generator anywhere in the script"


def test_the_sign_test_survives_the_size_the_CALL_SITE_actually_passes():
    """THE COVERAGE GAP THAT LET A CRASH THROUGH A GREEN SUITE.

    Every earlier test here used a sample size taken from the ledger -- 85/120, 22/55, and a couple of
    small cases -- and cross-checked them against SciPy. All of them sit in the regime where the
    original implementation worked. The script's real call site passes the number of held-out windows,
    1278, which no test exercised. The full-scale run therefore died AFTER spending its expensive
    forward passes, on `math.comb(1278, 639) * 0.5 ** 1278`: a 384-digit integer times a float that
    has underflowed to exactly 0.0, which Python will not multiply.

    A test pinned to recorded values is not a test of the argument the call site passes.
    """
    m = _load()
    for n in (1278, 2000, 5000):
        for k in (n // 2, int(n * 0.55), n):
            p = m.sign_test_two_sided(k, n)
            assert 0.0 <= p <= 1.0, f"out of range at {k}/{n}: {p}"


def test_the_naive_implementation_WOULD_have_failed_at_that_size():
    """Non-vacuity. If the direct form also worked at 1278, the test above would prove nothing."""
    import math
    with pytest.raises(OverflowError):
        _ = math.comb(1278, 639) * 0.5 ** 1278
    # and it does work at the sizes the old tests used, which is exactly why they passed
    assert math.comb(120, 60) * 0.5 ** 120 > 0


def test_the_sign_test_matches_scipy_at_LARGE_n_too():
    scipy_stats = pytest.importorskip("scipy.stats")
    m = _load()
    for k, n in ((639, 1278), (700, 1278), (400, 1278), (2500, 5000)):
        mine = m.sign_test_two_sided(k, n)
        theirs = scipy_stats.binomtest(k, n, 0.5).pvalue
        assert mine == pytest.approx(theirs, rel=1e-9, abs=1e-300), f"disagrees at {k}/{n}"


def test_the_sign_test_rejects_an_impossible_count_instead_of_returning_a_number():
    m = _load()
    with pytest.raises(ValueError, match="outside"):
        m.sign_test_two_sided(50, 10)
    with pytest.raises(ValueError, match="outside"):
        m.sign_test_two_sided(-1, 10)
    assert m.sign_test_two_sided(0, 0) == 1.0, "no units is not an error, it is p=1"


def test_the_artifact_path_carries_the_window_count():
    """A 40-window smoke must not occupy the name a 1278-window run writes to.

    The window count is exactly what decides whether the reconcile gate can pass -- 40 windows cannot
    reproduce the committed aggregate by construction -- so under one filename the two artifacts make
    opposite claims about whether this script measures the committed quantity. The sibling
    scripts/glm_axis_resolution.py was given this fix hours earlier; this script was not, and a smoke
    result did end up sitting in the shared name.
    """
    m = _load()
    a, b = m.out_path(40), m.out_path(1278)
    assert a != b
    assert "w40" in a.name and "w1278" in b.name
    src = SCRIPT.read_text(encoding="utf-8")
    assert "artifact_is_keyed_on_window_count" in src
    assert "OUT.write_text" not in src, "a fixed-path write remains"
