"""Pins the continuous-covariate partial Spearman.

Every other de-confounder in `dna_decode/deconfound/deconfound.py` centers by a CATEGORICAL group
mean, which cannot adjust for a graded covariate such as GC content -- the standing confound on this
project's regulatory-activity readouts. These tests pin the behaviour that makes the adjustment
trustworthy: it removes a pure confound, leaves genuine signal alone, agrees EXACTLY with the
closed-form partial, and REFUSES degenerate input instead of returning a plausible number.
"""
import numpy as np
import pytest

from dna_decode.deconfound.deconfound import covariate_adjusted_spearman as f


def _draw(seed, n=400):
    rng = np.random.default_rng(seed)
    return rng


def test_pure_confound_collapses_and_the_dict_shows_why():
    rng = _draw(7)
    n = 400
    z = rng.normal(size=n)
    x = z + 0.3 * rng.normal(size=n)
    y = z + 0.3 * rng.normal(size=n)
    r = f(y, x, z)
    assert r["raw"] > 0.80, r
    assert abs(r["partial"]) < 0.10, r
    # the disclosure is the point: a collapsed partial is uninterpretable without the confound's own
    # strength, so y_vs_z must be populated and large here.
    assert r["y_vs_z"] > 0.80, r


def test_genuine_signal_orthogonal_to_the_covariate_survives():
    rng = _draw(11)
    n = 400
    s = rng.normal(size=n)
    z = rng.normal(size=n)
    x = s + 0.2 * rng.normal(size=n)
    y = s + 0.2 * rng.normal(size=n)
    r = f(y, x, z)
    assert r["raw"] > 0.85, r
    assert abs(r["raw"] - r["partial"]) < 0.01, r
    # NOT a no-op: the residualization is applied, so the two differ in the tail digits.
    assert r["raw"] != r["partial"], r


def test_matches_the_closed_form_partial_exactly():
    """An INDEPENDENT formula, not a re-run of the same code path."""
    rng = _draw(11)
    n = 400
    s = rng.normal(size=n)
    z = rng.normal(size=n)
    x = s + 0.2 * rng.normal(size=n)
    y = s + 0.2 * rng.normal(size=n)
    r = f(y, x, z)
    rxy, rxz, ryz = r["raw"], r["x_vs_z"], r["y_vs_z"]
    closed = (rxy - rxz * ryz) / (((1 - rxz ** 2) ** 0.5) * ((1 - ryz ** 2) ** 0.5))
    assert abs(closed - r["partial"]) < 1e-12, (closed, r)


def test_constant_covariate_is_the_identity_not_a_failure():
    rng = _draw(3)
    n = 200
    x = rng.normal(size=n)
    y = x + 0.1 * rng.normal(size=n)
    r = f(y, x, np.full(n, 0.5))
    assert r["partial"] == r["raw"], r
    assert r["status"].startswith("ok:constant-covariate"), r


@pytest.mark.parametrize(
    "y,x,z,expect",
    [
        ([1, 2, 3, 4], [5, 5, 5, 5], [1, 2, 3, 4], "refused:constant-x"),
        ([5, 5, 5, 5], [1, 2, 3, 4], [1, 2, 3, 4], "refused:constant-y"),
        ([1, 2], [3, 4], [5, 6], "refused:too-few-finite-triples"),
    ],
)
def test_degenerate_input_refuses_rather_than_returning_a_number(y, x, z, expect):
    r = f(y, x, z)
    assert r["status"] == expect, r
    assert r["partial"] != r["partial"], r  # nan


def test_length_mismatch_raises():
    with pytest.raises(ValueError, match="same length"):
        f([1, 2, 3], [1, 2], [1, 2, 3])


def test_a_heavily_tied_covariate_does_not_crash_or_impose_an_ordering():
    rng = _draw(11)
    n = 400
    s = rng.normal(size=n)
    z = rng.normal(size=n)
    x = s + 0.2 * rng.normal(size=n)
    y = s + 0.2 * rng.normal(size=n)
    tied = f(y, x, np.round(z))
    assert tied["status"] == "ok", tied
    assert abs(tied["raw"] - tied["partial"]) < 0.05, tied


def test_a_covariate_BLOCK_is_accepted_and_n_is_not_squared():
    """The finite-mask broadcast bug: once z is 2-D, a bare `& np.isfinite(z)` broadcasts (n,) against
    (n,1) into an (n,n) mask, so `n = ok.sum()` silently becomes n squared. Pinned because the
    IndexError that exposed it fires only on the slice one line later -- a different shape would have
    returned a confident wrong n instead of raising."""
    rng = _draw(5)
    n = 300
    s = rng.normal(size=n)
    x = s + 0.2 * rng.normal(size=n)
    y = s + 0.2 * rng.normal(size=n)
    Z = rng.normal(size=(n, 16))
    r = f(y, x, Z)
    assert r["n"] == n, r["n"]
    assert r["n_covariates"] == 16, r
    assert r["status"] == "ok", r


def test_a_block_has_no_sign_so_the_signed_field_is_None():
    """A signed correlation is undefined for a block. Reusing `y_vs_z` for a multiple R would make one
    field mean two things -- the exact trap this repo keeps paying for."""
    rng = _draw(5)
    n = 200
    x = rng.normal(size=n)
    y = x + 0.1 * rng.normal(size=n)
    blk = f(y, x, rng.normal(size=(n, 8)))
    assert blk["y_vs_z"] is None and blk["x_vs_z"] is None, blk
    assert blk["y_vs_z_multiple_r"] == blk["y_vs_z_multiple_r"], blk  # not nan
    one = f(y, x, rng.normal(size=n))
    assert one["y_vs_z"] is not None, one
    assert abs(abs(one["y_vs_z"]) - one["y_vs_z_multiple_r"]) < 1e-9, one


def test_random_covariates_do_not_eat_real_signal_by_dimensionality():
    """The control the composition sweep depends on: many covariates with no real relationship must
    leave the association essentially untouched."""
    rng = _draw(9)
    n = 400
    s = rng.normal(size=n)
    x = s + 0.2 * rng.normal(size=n)
    y = s + 0.2 * rng.normal(size=n)
    r = f(y, x, rng.normal(size=(n, 32)))
    assert abs(r["partial"] - r["raw"]) < 0.02, r
