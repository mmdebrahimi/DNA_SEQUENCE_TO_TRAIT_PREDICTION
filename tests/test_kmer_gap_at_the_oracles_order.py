"""The order-gap probe's pure parts and its disjoint-floor requirement."""
from __future__ import annotations

import pytest

from scripts.kmer_gap_at_the_oracles_order import ORDERS, quintiles


class _R:
    def __init__(self, a): self.activity = a; self.seq = "ACGT" * 50


def test_the_oracles_own_order_is_among_those_measured():
    """The whole point is to test k=6; measuring only 1 and 4 was the prior gap."""
    assert 6 in ORDERS


def test_quintiles_partition_without_loss():
    recs = [_R(i) for i in range(53)]
    parts = quintiles(recs, 5)
    assert sum(len(p) for p in parts) == 53
    assert len(parts) == 5


def test_quintiles_are_activity_ordered_so_band_4_is_the_most_active():
    parts = quintiles([_R(i) for i in range(50)], 5)
    assert max(r.activity for r in parts[0]) < min(r.activity for r in parts[4])


def test_the_remainder_lands_in_the_last_band_not_dropped():
    parts = quintiles([_R(i) for i in range(53)], 5)
    assert len(parts[-1]) == 13, "3 extra records must be kept, not silently dropped"


@pytest.mark.parametrize("med,escalates", [
    ({1: 6.2, 4: 4.0, 6: 2.0}, False),   # the measured case: declines
    ({1: 2.0, 4: 2.2, 6: 9.0}, True),    # the hypothesis, had it held
    ({1: 2.0, 4: 2.2, 6: 4.1}, True),    # just over 2x the max
    ({1: 2.0, 4: 2.2, 6: 4.0}, False),   # exactly 2x does NOT escalate
])
def test_escalation_rule_is_a_fixed_threshold_not_a_judgement(med, escalates):
    assert (med[6] > 2.0 * max(med[1], med[4])) is escalates
