from __future__ import annotations

import sys
from types import SimpleNamespace

from scripts.human_locus_capability_probe import shared_activity_summary


def test_two_tissue_loci_cannot_meet_the_30_row_floor():
    records = {}
    for cell in ("HepG2", "K562"):
        records[cell] = [
            SimpleNamespace(name=f"x{i}", activity=float(i), seq="A" * 200, fold=1)
            for i in range(100)
        ]
    summary = shared_activity_summary(records)
    assert summary["n_shared_elements"] == 100
    assert summary["n_loci_meeting_min_n"] == 0
    assert summary["observations_per_shared_locus"]["median"] == 2
    assert summary["per_locus_tissue_counts"] == {"2": 100}


def test_shared_element_probe_refuses_missing_side():
    try:
        shared_activity_summary({"HepG2": []})
    except ValueError as exc:
        assert "exactly HepG2 and K562" in str(exc)
    else:
        raise AssertionError("missing K562 was not refused")
