"""The audit's load-bearing decision is SAFE-vs-UNSAFE, so that is what these pin.

A bug here is asymmetric and only one direction is dangerous. Classifying a done row UNSAFE merely
leaves a stale candidate listed (costs one redo). Classifying a LIVE row SAFE invites a `[done:]`
marker that makes `advance_ranker` skip it deterministically, which deletes real work from the plan.
So the tests that matter are the ones proving live rows are never called safe.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "audit_candidate_markers", Path(__file__).resolve().parents[1] / "scripts" / "audit_candidate_markers.py"
)
aud = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(aud)


class TestRowEvidence:
    """`row_asserts_completion` is the whole gate between report-only and actionable."""

    @pytest.mark.parametrize(
        "row",
        [
            "~~Build the disjoint train/eval window split (CPU, NOW)~~ **DELIVERED 2026-10-31**",
            "~~WAIT on the sampling sweep~~ **DISCHARGED 2026-10-31**",
            "~~(on unblock) LoRA fine-tune at fp32~~ **RAN 2026-10-31, 15.7 min on a Kaggle T4**",
        ],
    )
    def test_an_annotated_row_carries_its_own_evidence(self, row: str) -> None:
        assert aud.row_asserts_completion(row) is True

    @pytest.mark.parametrize(
        "row",
        [
            # Real rows carrying no completion annotation. The first is labelled `(ACTIVE)` by its
            # ledger and is in fact DONE (stale label), so this list is 'un-annotated', NOT
            # 'pending' -- the distinction an earlier version of this file got wrong.
            "(ACTIVE) Populate NT cache for N=40 cipro cohort",
            "If Stage 1 PASS: Databricks setup + N=150 cohort build",
            "RefSeq vs Bakta vs Roary annotation source decision",
            "**Acquire a non-public wet-lab/clinical measured-label source**",
            "G0 - fungal BLAST caller works (laptop)",
            "sequence_withheld re-score of both preserved v5 checkpoints",
            # FIRED is deliberately NOT a done-word. The real row continues "...; row now
            # means RE-RUN PERIODICALLY" -- it fired once and is now recurring, so retiring
            # it would delete a standing action. My first draft of this file asserted the
            # opposite and the regex refused it, which is the test being wrong, not the code.
            "**Prospective-lock accrual** **FIRED 2026-08-24**",
        ],
    )
    def test_an_unannotated_row_is_NEVER_called_re_journalable(self, row: str) -> None:
        """The dangerous direction. Bold alone must not count -- only a bold DONE-WORD does.

        NAMED CAREFULLY. These rows carry no completion annotation, which is NOT the same as
        being pending: two of them were later checked against the repo record and ARE done
        (G0's caller ships and gated G1; the N=40 cache is populated with a result packet, so
        its `(ACTIVE)` label is stale). The assertion is about the ROW's evidence, not its
        truth -- which is exactly why a marker must never be added from the ratio alone.
        """
        assert aud.row_asserts_completion(row) is False

    def test_bold_emphasis_is_not_evidence_of_completion(self) -> None:
        """`**Acquire ...**` is bold but says nothing about being done; `**DONE**` does."""
        assert aud.row_asserts_completion("**Acquire a label source**") is False
        assert aud.row_asserts_completion("Acquire a label source **DONE**") is True

    def test_a_recurring_action_that_already_FIRED_is_not_done(self) -> None:
        """Firing once is not completion when the row's own text makes it periodic."""
        row = (
            "**Prospective-lock accrual - FIRED 2026-08-24; row now means RE-RUN PERIODICALLY**"
        )
        assert aud.row_asserts_completion(row) is False


class TestRowParsing:
    def test_numbered_and_unnumbered_tables_both_yield_the_action_cell(self) -> None:
        numbered = (
            "### Candidate next actions\n"
            "| # | Action | Class |\n|---|---|---|\n"
            "| 1 | Do the thing | propose |\n"
            "<!-- project-state:end:candidate-actions -->\n"
        )
        unnumbered = (
            "### Candidate next actions\n"
            "| Action | Class |\n|---|---|\n"
            "| Do the thing | propose |\n"
            "<!-- project-state:end:candidate-actions -->\n"
        )
        assert aud.candidate_rows(numbered) == ["Do the thing"]
        assert aud.candidate_rows(unnumbered) == ["Do the thing"]

    def test_the_header_and_separator_rows_are_not_candidates(self) -> None:
        text = (
            "### Candidate next actions\n"
            "| # | Action | Class |\n|---|---|---|\n"
            "| 1 | Real row | propose |\n"
            "<!-- project-state:end:candidate-actions -->\n"
        )
        assert aud.candidate_rows(text) == ["Real row"]

    def test_rows_after_the_end_marker_are_not_candidates(self) -> None:
        """The marker bounds the table; an Action Log row below it must not be ranked."""
        text = (
            "### Candidate next actions\n"
            "| # | Action |\n|---|---|\n"
            "| 1 | In the table |\n"
            "<!-- project-state:end:candidate-actions -->\n"
            "## Action Log\n"
            "| 1 | 2026-12-03 | propose | Not a candidate | ok |\n"
        )
        assert aud.candidate_rows(text) == ["In the table"]

    def test_a_ledger_with_no_candidate_section_yields_nothing(self) -> None:
        assert aud.candidate_rows("## Action Log\n| 1 | x |\n") == []


class TestRealLedgers:
    """Non-vacuity: the audit must actually find rows in this repo, or it proves nothing."""

    def test_the_audit_finds_candidate_rows_in_the_real_ledgers(self) -> None:
        root = Path(__file__).resolve().parents[1]
        total = sum(
            len(aud.candidate_rows(p.read_text(encoding="utf-8")))
            for p in sorted((root / "project_state").glob("*.md"))
        )
        assert total > 50, f"expected the real ledgers to carry many candidates, found {total}"
