"""The depth-complete search's pool classification must partition, or it measures the wrong thing.

Three lists drive this search: DELETABLE / UNSCREENED / BLOCKED. If a reaction appeared in two
of them, or none, the arms would silently overlap or under-cover and a zero would mean nothing.
Pinned here because that failure is invisible in the output.
"""
import json
import pathlib
from math import comb

from scripts.fba_depth_complete_search import BLOCKED, DELETABLE, UNSCREENED

FULL_POOL_13 = {"PFL", "ALCD2x", "ACALD", "FRD2", "FRD3", "ACKr", "PTAr", "PTA2",
                "POX", "MGSA", "LDH_D2", "L_LACD2", "L_LACD3"}


def test_the_three_classes_are_disjoint():
    assert not set(DELETABLE) & set(UNSCREENED)
    assert not set(DELETABLE) & set(BLOCKED)
    assert not set(UNSCREENED) & set(BLOCKED)


def test_together_they_are_exactly_the_curated_13_reaction_pool():
    assert set(DELETABLE) | set(UNSCREENED) | set(BLOCKED) == FULL_POOL_13


def test_the_permissive_arm_is_the_complement_of_the_blocked_set():
    """This is what licenses the 'blocked reactions are NECESSARY' headline."""
    assert set(DELETABLE) | set(UNSCREENED) == FULL_POOL_13 - set(BLOCKED)


def test_an_unscreened_reaction_is_never_called_deletable():
    """pta (b2297) and lldPRD are NOT covered by the Orth screen -- unknown, not dispensable."""
    for rid in ("PTAr", "PTA2", "L_LACD2", "L_LACD3"):
        assert rid in UNSCREENED and rid not in DELETABLE


def test_the_committed_artifact_is_exhaustive_by_its_own_arithmetic():
    art = pathlib.Path("wiki/fba_depth_complete_2026-12-29.json")
    if not art.exists():
        import pytest
        pytest.skip("artifact not present on this host")
    r = json.loads(art.read_text(encoding="utf-8"))
    for arm in ("strict", "permissive"):
        n = r[arm]["pool_size"]
        assert r[arm]["n_subsets_tested"] == 2 ** n - 1
        per = r[arm]["exhaustive"]["per_depth"]
        assert sum(per.values()) == 2 ** n - 1
        for k in range(1, n + 1):
            assert per[str(k)] == comb(n, k)


def test_the_artifact_records_a_matching_control():
    art = pathlib.Path("wiki/fba_depth_complete_2026-12-29.json")
    if not art.exists():
        import pytest
        pytest.skip("artifact not present on this host")
    r = json.loads(art.read_text(encoding="utf-8"))
    assert r["control"]["matches_row_800"] is True
    assert r["control"]["n"] == 63
    assert abs(r["control"]["best"] - 13.42495) < 1e-4
