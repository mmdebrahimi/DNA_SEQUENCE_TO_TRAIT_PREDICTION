"""The producer must emit every field the grader reads. This is the gap that cost the arm a verdict.

`scripts/regulatory_arm_score.py` reads a result record. `scripts/regulatory_arm_first_score.py`
produces one. Nothing checked that the second emits what the first requires, and on 2026-11-30 it
did not: `regulatory_association` returned `min_n`, `n_loci_below_min` and `below_min` on every call,
the panel-cache sidecar persisted them, and the report's `fig()` helper dropped them. Grading the
committed report refused with "the metric returned status 'None'", and the arm went two days with no
verdict over three scalars and an empty mapping.

The test DERIVES the required field set from the grader's own source rather than restating it, so a
grader that starts reading a new field fails here instead of at the next grading attempt. Restating
the list would reproduce the original defect in test form: two hand-maintained copies that can drift.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

GRADER = ROOT / "scripts" / "regulatory_arm_score.py"
PRODUCER = ROOT / "scripts" / "regulatory_arm_first_score.py"


def _fields_the_grader_reads() -> set[str]:
    src = GRADER.read_text(encoding="utf-8")
    got = set(re.findall(r'result\.get\("([a-z_]+)"\)', src))
    got |= set(re.findall(r'result\["([a-z_]+)"\]', src))
    return got


def test_the_grader_reads_a_nonempty_field_set():
    """Non-vacuity: if the regex matched nothing, every assertion below would pass for free."""
    fields = _fields_the_grader_reads()
    assert len(fields) >= 5, f"only found {fields}; the extraction regex has probably gone stale"
    assert "status" in fields and "within_locus" in fields


def test_the_producers_grading_block_covers_every_field_the_grader_reads():
    fields = _fields_the_grader_reads()
    src = PRODUCER.read_text(encoding="utf-8")
    block = re.search(r'"primary_record_for_grading": \((.*?)\n        \),', src, re.S)
    assert block, "the producer has no primary_record_for_grading block"
    emitted = set(re.findall(r'"([a-z_]+)":', block.group(1)))
    missing = sorted(fields - emitted)
    assert not missing, (
        f"the grader reads {missing} but the producer's grading block does not emit them. This is "
        f"the 2026-11-30 defect: fields the metric computed, that the report dropped."
    )


@pytest.mark.parametrize("field", ["min_n", "n_loci_below_min", "below_min"])
def test_the_three_dropped_floor_fields_are_now_kept_per_panel_member(field):
    """They were computed on every call and survived only in the sidecar."""
    src = PRODUCER.read_text(encoding="utf-8")
    fig = re.search(r"def fig\(name\):(.*?)\n    scored =", src, re.S)
    assert fig, "fig() not found"
    assert f'"{field}": rec.get("{field}")' in fig.group(1), (
        f"fig() does not keep {field}; a panel member's floor provenance is dropped again"
    )
