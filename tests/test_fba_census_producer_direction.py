"""A reaction's WRITTEN direction is a convention; producing capability is what the walk needs.

MEASURED 2026-12-29 on iML1515. The census derives its candidate pool by walking outward from the
reactions that PRODUCE the target. The test was `r.metabolites[tgt] > 0`, which reads the direction
the model happens to write the reaction in. iML1515 writes the amino-acid transaminases
degradatively, so `PHETA1` carries coefficient -1 on phenylalanine while being freely reversible at
(-1000, 1000) -- i.e. it IS how E. coli makes phenylalanine, and the walk skipped it.

Consequence before the fix: 15 of 85 census targets derived an EMPTY pool, including phenylalanine,
tyrosine, isoleucine and homoserine, and the runner would have reported each as a clean `0 designs`.
"""
import importlib.util
from pathlib import Path

_SRC = Path(__file__).resolve().parents[1] / "scripts" / "fba_designability_census.py"
_SPEC = importlib.util.spec_from_file_location("census_dir", _SRC)
census = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(census)


class _Met:
    pass


class _Rxn:
    """Minimal stand-in: the helper only reads coefficients and bounds."""

    def __init__(self, coef, lower, upper, met):
        self.metabolites = {met: coef}
        self.lower_bound = lower
        self.upper_bound = upper


def test_the_four_measured_reactions_are_recognised_as_producers():
    """Verbatim coefficients and bounds read off iML1515."""
    met = _Met()
    for name in ("PHETA1", "TYRTA", "ILETA", "HSDy"):
        r = _Rxn(-1, -1000, 1000, met)          # negative coef, freely reversible
        assert census._can_produce(r, met), (
            "%s is written degradatively but is reversible -- it CAN make the target" % name)


def test_the_old_written_direction_test_WOULD_have_missed_them():
    """Non-vacuity: show the previous rule fails on the same input."""
    met = _Met()
    r = _Rxn(-1, -1000, 1000, met)
    assert not (r.metabolites[met] > 0), (
        "the old test no longer fails here, so this test proves nothing -- re-derive it")
    assert census._can_produce(r, met)


def test_an_irreversible_consumer_is_NOT_a_producer():
    """The fix must not turn every reaction touching the target into a producer."""
    met = _Met()
    assert not census._can_produce(_Rxn(-1, 0, 1000, met), met), "irreversible consumer admitted"
    assert not census._can_produce(_Rxn(-0.18, 0, 1000, met), met), "biomass drain admitted"


def test_a_forward_producer_still_counts():
    met = _Met()
    assert census._can_produce(_Rxn(+1, 0, 1000, met), met)
    assert census._can_produce(_Rxn(+1, -1000, 1000, met), met)


def test_a_blocked_reaction_produces_nothing():
    """Both bounds zero: the reaction cannot run at all, either way."""
    met = _Met()
    assert not census._can_produce(_Rxn(+1, 0, 0, met), met)
    assert not census._can_produce(_Rxn(-1, 0, 0, met), met)


def test_an_underivable_pool_is_reported_as_such_not_as_zero_designs():
    """`n_designs: 0` means searched-and-found-nothing; an empty pool means never searched.

    VERIFIED ON THE REAL SURFACE 2026-12-29 (server2, iML1515) -- the authoritative check, because a
    first version of this guard passed every unit test and then died with `NameError: name 'out' is
    not defined` on the real run: it wrote through a file handle the runner does not have (the
    runner opens `--out` per record). Emitted record for EX_enlipa_e:
        {"target": "EX_enlipa_e", "n_candidates": 0, "pool_size": 0, "n_designs": null,
         "best": null, "status": "no_pool_derivable", "seconds": 0.1}

    This test pins the source because a test cannot reach that host; it is a drift guard on an
    already-verified behaviour, NOT the evidence that the behaviour is right.
    """
    src = _SRC.read_text(encoding="utf-8")
    assert 'status="no_pool_derivable"' in src, "the no-pool status is gone"
    assert "n_designs=None" in src, (
        "a no-pool target must NOT carry a design count -- 0 would read as a measured negative")
    assert "out.write" not in src, (
        "the runner opens --out per record and has no long-lived `out` handle; a block writing "
        "through one raises NameError at runtime while passing every unit test")


def test_targets_file_and_targets_are_exclusive_and_one_is_required():
    """A shard is launched from a file: building a comma string over ssh is the known quoting trap."""
    src = _SRC.read_text(encoding="utf-8")
    assert '--targets-file' in src, "the shard launch path is gone"
    assert 'give exactly one of --targets or --targets-file' in src, (
        "neither-or-both must be refused -- an empty --targets would silently census nothing")
    assert 'required=True, help="comma-separated EX_ ids"' not in src, (
        "--targets must no longer be required, or --targets-file can never be used alone")
