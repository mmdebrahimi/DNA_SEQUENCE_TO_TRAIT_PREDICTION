"""Tie the Arm A result artifact to the raw grid it claims to summarise.

The result JSON was hand-typed from an interactive session. Every number in it must be
RECOMPUTABLE from `wiki/glm_cds_cond_matched_raw_grid_2026-12-13.json`, which carries all 30 cells
including the per-seed noise ceilings. Without this, a transcription slip in the headline table is
undetectable -- and the headline is what a reader quotes.

The grid is the committed substrate precisely because the PREDECESSOR run's raw files were never
kept, so its ceilings could not be re-derived by anyone afterwards.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_GRID = _ROOT / "wiki" / "glm_cds_cond_matched_raw_grid_2026-12-13.json"
_RESULT = _ROOT / "wiki" / "glm_cds_cond_matched_result_2026-12-13.json"
_SEEDS = [7, 11, 13, 17, 19]
_MODE = "codon"
_ARMS = ("base", "finetuned", "finetuned_bare_padmasked")


@pytest.fixture(scope="module")
def grid() -> dict:
    assert _GRID.exists(), f"raw grid missing at {_GRID}"
    return json.loads(_GRID.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def result() -> dict:
    assert _RESULT.exists(), f"result missing at {_RESULT}"
    return json.loads(_RESULT.read_text(encoding="utf-8"))


def _cell(grid, arm, natural_set, seed):
    return grid["grid"][f"{arm}|{natural_set}|{seed}"][_MODE]


def _pct(grid, arm, natural_set, seed):
    """Percent of headroom closed, per seed, against THAT seed's own chain and ceiling."""
    e = _cell(grid, arm, natural_set, seed)
    return (e["null"] - e["model"]) / (e["null"] - e["ceiling"]) * 100.0


def _gap(grid, arm, natural_set, seed):
    e = _cell(grid, arm, natural_set, seed)
    return e["model"] - e["null"]


def test_the_grid_is_complete(grid):
    """30 cells. A missing cell is not a neutral absence -- one cost a false positive already."""
    assert grid["n_cells"] == 30
    for arm in _ARMS:
        for ns in ("cds", "cds_frameshift1"):
            for s in _SEEDS:
                key = f"{arm}|{ns}|{s}"
                assert key in grid["grid"], f"missing cell {key}"
                cell = grid["grid"][key][_MODE]
                for field in ("model", "null", "ceiling"):
                    assert cell.get(field) is not None, f"{key} has no {field}"


def test_every_cell_carries_the_ceiling_the_summary_drops(grid):
    """The denominator. The kernel's summary keeps model and null only."""
    for key, modes in grid["grid"].items():
        c = modes[_MODE]
        assert c["ceiling"] is not None
        # The five natural-vs-natural values behind the max must ship too, or the
        # max cannot be audited.
        assert isinstance(c.get("ceiling_values"), list) and len(c["ceiling_values"]) == 5, key
        assert abs(max(c["ceiling_values"]) - c["ceiling"]) < 1e-9, (
            f"{key}: stored ceiling is not the max of its own values"
        )


def test_null_identity_holds_on_BOTH_natural_sets(grid, result):
    """Three arms share one natural corpus, so a differing null breaks every paired contrast."""
    for ns in ("cds", "cds_frameshift1"):
        for s in _SEEDS:
            nulls = {round(_cell(grid, a, ns, s)["null"], 9) for a in _ARMS}
            assert len(nulls) == 1, f"{ns} s{s}: nulls differ across arms {nulls}"
            ceils = {round(_cell(grid, a, ns, s)["ceiling"], 9) for a in _ARMS}
            assert len(ceils) == 1, f"{ns} s{s}: ceilings differ across arms {ceils}"
    assert result["THE_RUN_ITSELF_WAS_CLEAN"]["null_identical_across_arms"] is True


@pytest.mark.parametrize("arm,key", [
    ("base", "base_untrained"),
    ("finetuned", "finetuned_conditioned"),
    ("finetuned_bare_padmasked", "finetuned_bare_padmasked"),
])
def test_primary_table_is_recomputable_from_the_grid(grid, result, arm, key):
    """The headline table, re-derived rather than trusted."""
    claimed = result["PRIMARY_NUMBERS"][key]
    recomputed = [round(_pct(grid, arm, "cds", s), 2) for s in _SEEDS]
    assert claimed["per_seed"] == recomputed, f"{arm}: {claimed['per_seed']} != {recomputed}"
    assert abs(claimed["mean"] - sum(recomputed) / len(recomputed)) < 0.011


def test_base_reproduces_the_committed_predecessor_figures(grid):
    """An untouched base model scored on the same corpus must give the same numbers.

    This is the cross-run reproducibility check, and it is also why the cross-run comparison is an
    IDENTITY rather than independent corroboration.
    """
    recomputed = [round(_pct(grid, "base", "cds", s), 2) for s in _SEEDS]
    assert recomputed == [18.11, 10.82, 7.79, 12.97, 6.92]


def test_the_paired_contrasts_are_recomputable_and_all_fail_the_range_rule(grid, result):
    """Every five-seed contrast: unanimous in sign, and mean below max-minus-min."""
    contrasts = result["WHY_NO_CLAIM_SURVIVES"]["contrasts"]

    pc = [_pct(grid, "base", "cds", s) - _pct(grid, "finetuned", "cds", s) for s in _SEEDS]
    claimed = contrasts["positive_control_base_minus_finetuned"]
    assert [round(x, 2) for x in pc] == claimed["per_seed_points"]
    assert abs(sum(pc) / 5 - claimed["mean"]) < 0.011
    assert abs((max(pc) - min(pc)) - claimed["range"]) < 0.011
    assert claimed["mean_exceeds_range"] is (abs(sum(pc) / 5) > max(pc) - min(pc)) is False
    assert claimed["unanimous"] is all(x > 0 for x in pc) is True

    at = [_pct(grid, "finetuned", "cds", s) - _pct(grid, "finetuned_bare_padmasked", "cds", s)
          for s in _SEEDS]
    claimed = contrasts["attribution_finetuned_minus_bare_padmasked"]
    assert [round(x, 2) for x in at] == claimed["per_seed_points"]
    assert abs(sum(at) / 5 - claimed["mean"]) < 0.011
    assert abs((max(at) - min(at)) - claimed["range"]) < 0.011
    assert claimed["mean_exceeds_range"] is False
    # And in raw gaps, the second pinned unit.
    ag = [_gap(grid, "finetuned", "cds", s) - _gap(grid, "finetuned_bare_padmasked", "cds", s)
          for s in _SEEDS]
    assert abs(sum(ag) / 5 - claimed["gaps_mean"]) < 1e-4
    assert abs((max(ag) - min(ag)) - claimed["gaps_range"]) < 1e-4
    assert claimed["gaps_mean_exceeds_range"] is False


def test_the_seed_19_cell_is_what_flips_the_attribution_gate(grid):
    """The near miss, pinned. Grading on 28 of 30 files cleared this gate decisively.

    The absent file was the bare arm at seed 19 -- the seed carrying the dispersion. On four seeds
    the margin beats its range; on five it does not. This asserts BOTH, so the hazard stays visible.
    """
    deltas = {s: _pct(grid, "finetuned", "cds", s) - _pct(grid, "finetuned_bare_padmasked", "cds", s)
              for s in _SEEDS}
    four = [deltas[s] for s in (7, 11, 13, 17)]
    assert abs(sum(four) / 4) > (max(four) - min(four)), "on 4 seeds the gate CLEARS"
    five = [deltas[s] for s in _SEEDS]
    assert abs(sum(five) / 5) < (max(five) - min(five)), "on all 5 seeds the gate FAILS"
    assert deltas[19] < 1.0, "seed 19 is the weak seed that carries the range"


def test_the_frame_control_fails_the_range_rule_for_EVERY_arm(grid, result):
    """Including the untrained base, which is why the control's failure is not about the arm."""
    for arm in _ARMS:
        band = [_gap(grid, arm, "cds_frameshift1", s) - _gap(grid, arm, "cds", s) for s in _SEEDS]
        mean, rng = sum(band) / 5, max(band) - min(band)
        assert not (mean > rng), f"{arm}: frame band unexpectedly separates under the range rule"
        # ...while being unanimous in sign, which is the whole standard conflict.
        assert all(x > 0 for x in band), f"{arm}: frame band not unanimous"
    assert result["WHY_NO_CLAIM_SURVIVES"]["contrasts"][
        "frame_control_band_finetuned"]["separates_paired"] is False


def test_the_sign_standard_reading_is_recorded_and_recomputable(result, grid):
    """The sign reading stays on the record after being SUPERSEDED, not deleted.

    Updated 2026-12-13: the standard choice was delegated and resolved -- the frozen
    spread rule was KEPT -- so this block is now nested inside the correction that
    superseded it. The content must survive the move.
    """
    key = "CORRECTION_2026-12-13_THE_BAR_SAYS_NO_GATE_DECISION_NOT_NOT_WARRANTED"
    assert key in result, "the superseding correction must be on the record"
    corr = result[key]["superseded_block_retained_for_the_record"]
    assert "WARRANTED" in corr["measured_under_the_sign_standard"]["resulting_outcome"]
    assert "NOT authorized" in corr["measured_under_the_sign_standard"]["resulting_outcome"]
    # 5/5 unanimity is p = 1/32 one-sided; the bar's own floor is derived from exactly this.
    assert abs(0.5 ** 5 - 0.03125) < 1e-12
    # The vacuity argument must survive the move...
    assert "VACUOUSLY" in corr["a_substantive_argument_AGAINST_the_sign_standard_on_this_run"]
    # ...and its WITHDRAWAL must be recorded, because it was mis-aimed: the frame band
    # separates for base under any standard, so that is a readout property, not a
    # defect of either standard.
    dec = json.loads((_ROOT / "wiki" / "glm_cds_cond_standard_decision_2026-12-13.json").read_text())
    assert "withdrawn_from_my_earlier_framing" in dec[
        "THE_ARGUMENT_AGAINST_THE_SPREAD_RULE_IS_REAL_AND_IS_NOT_BEING_USED_HERE"]

    # Arm B must still not be reported as settled BY THE BAR -- now stated more
    # precisely than "DEPENDS": the bar declines to decide.
    arm_b = result["ARM_B_CONSEQUENCE"]
    assert "DECLINES TO DECIDE" in arm_b["warranted"]
    assert "NO GATE DECISION IS MADE" in arm_b["under_the_range_standard"]
    # ...while the authority that DOES settle it is recorded separately.
    assert "Arm B RUNS" in arm_b["authorization_RESOLVED_2026-12-13"]


def test_the_result_reports_the_mechanical_verdict_first_and_unedited(result):
    assert result["MECHANICAL_VERDICT"] == "INDETERMINATE_UNDERPOWERED"
    assert result["bar_files_byte_unchanged_after_grading"] is True
    # The bar's own suggested remedy is inapplicable here and the artifact must say so.
    cost = result["THE_RUN_ITSELF_WAS_CLEAN"]["scoring_cost_measured"]
    assert "does NOT apply" in cost["consequence_for_the_bars_own_remedy"]
