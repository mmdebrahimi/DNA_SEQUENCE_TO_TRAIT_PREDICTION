"""The ladder's counting rule and its scale-free statistic, pinned.

A defect in `_freq` would invalidate every rung of the curve while still producing a plausible
monotone shape, so the rule is pinned rather than trusted: a k-mer counts when its START index is a
generated position, it is dropped when it runs off the end, and non-ACGT is excluded.

The last test is the one that justifies the method fix. It shows the k-mer noise floor RISES as the
number of counted k-mers falls, which is why the floor is recomputed at every rung instead of being
measured once: a fixed floor would make the curve's shape partly a function of how many positions
each rung generates rather than of fidelity. That is the same scale defect that made a frozen k=5
threshold unreachable by any generator.
"""
from __future__ import annotations

import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from glm_infill_ladder import _freq, _l1, match_counts  # noqa: E402

SCRIPT = ROOT / "scripts" / "glm_infill_ladder.py"


def test_a_kmer_counts_only_when_its_start_index_is_generated():
    seq = "ACGTACGT"
    f, n, vocab = _freq([(seq, [0])], 4)
    assert n == 1
    assert f["ACGT"] == 1.0
    f2, n2, _ = _freq([(seq, [1])], 4)
    assert n2 == 1 and f2["CGTA"] == 1.0


def test_a_kmer_running_off_the_end_is_dropped_not_truncated():
    seq = "ACGTAC"           # length 6; start index 3 would need indices 3..6
    f, n, _ = _freq([(seq, [3])], 4)
    assert n == 0 and f is None, "a partial k-mer must not be counted"
    f2, n2, _ = _freq([(seq, [2, 3])], 4)
    assert n2 == 1, "index 2 fits (GTAC), index 3 does not"


def test_non_acgt_is_excluded():
    f, n, _ = _freq([("ACNTACGT", [0, 4])], 4)
    assert n == 1, "the N-bearing k-mer at index 0 must be excluded, the one at 4 kept"
    assert f["ACGT"] == 1.0


def test_empty_position_set_returns_none_rather_than_a_zero_vector():
    """A zero vector would read as a measured frequency distribution and score a finite L1."""
    f, n, _ = _freq([("ACGTACGT", [])], 4)
    assert f is None and n == 0


def test_the_position_statistic_is_zero_at_the_floor_and_one_at_uniform():
    floor, uniform = 0.10, 0.30
    for observed, want in ((floor, 0.0), (uniform, 1.0), ((floor + uniform) / 2, 0.5)):
        assert (observed - floor) / (uniform - floor) == pytest.approx(want)


def test_l1_is_zero_for_identical_vectors_and_two_for_disjoint_ones():
    vocab = ["AAAA", "CCCC"]
    p = {"AAAA": 1.0, "CCCC": 0.0}
    q = {"AAAA": 0.0, "CCCC": 1.0}
    assert _l1(p, p, vocab) == 0.0
    assert _l1(p, q, vocab) == pytest.approx(2.0)


def test_the_floor_rises_as_the_counted_kmer_count_falls():
    """WHY the floor is recomputed per rung. Two disjoint natural samples, same source, different n."""
    rng = random.Random(0)
    seqs = ["".join(rng.choice("ACGT") for _ in range(150)) for _ in range(200)]
    measured = {}
    for frac in (1.0, 0.25, 0.05):
        step = max(1, int(1 / frac))
        pos = list(range(0, 140, step))
        a = [(s, pos) for s in seqs[:100]]
        b = [(s, pos) for s in seqs[100:]]
        fa, na, vocab = _freq(a, 4)
        fb, _, _ = _freq(b, 4)
        measured[frac] = (_l1(fa, fb, vocab), na)
    floors = [measured[f][0] for f in (1.0, 0.25, 0.05)]
    counts = [measured[f][1] for f in (1.0, 0.25, 0.05)]
    assert counts[0] > counts[1] > counts[2], f"counts must fall: {counts}"
    assert floors[0] < floors[2], (
        f"the floor must RISE as the count falls; got {floors} at counts {counts}. If this ever "
        f"stops holding, the per-rung floor is unnecessary and the method note should be revised."
    )


# ---------------------------------------------------------------------------------------------
# Count matching, added 2026-12-02 after the first ladder run was WITHDRAWN as confounded.
#
# The per-rung floor (tested above) was necessary and NOT sufficient. The position statistic is
# biased toward zero at small counted totals, so a ladder whose counted total rises tenfold across
# its rungs produces a rising curve whether or not the model's behaviour changes at all. These tests
# pin the fix: every rung must count exactly the same number of positions per window.
# ---------------------------------------------------------------------------------------------


def test_every_matched_window_holds_exactly_the_budget():
    """The whole point: equal counts per window, so the counted total is equal across rungs."""
    pos = [list(range(20)), list(range(50)), list(range(7, 100))]
    kept, dropped = match_counts(pos, budget=15, seed=0)
    assert dropped == 0
    assert [len(p) for p in kept] == [15, 15, 15]


def test_a_window_below_the_budget_is_dropped_and_counted_not_padded():
    """Padding or counting a window short would reintroduce exactly the variation this removes."""
    pos = [list(range(5)), list(range(30)), list(range(2))]
    kept, dropped = match_counts(pos, budget=10, seed=0)
    assert dropped == 2, "both short windows must be dropped"
    assert [len(p) for p in kept] == [10]


def test_matching_is_deterministic_for_a_seed_and_responsive_to_it():
    """Deterministic, or a rung is not reproducible; seed-responsive, or it is not really sampling."""
    pos = [list(range(100)) for _ in range(4)]
    a1, _ = match_counts(pos, budget=12, seed=5)
    a2, _ = match_counts(pos, budget=12, seed=5)
    b, _ = match_counts(pos, budget=12, seed=6)
    assert a1 == a2, "same seed must give the same subsample"
    assert a1 != b, "a different seed must give a different subsample"


def test_matched_positions_stay_sorted_and_remain_a_subset_of_the_input():
    """The k-mer counter walks start indices, so order matters; and no position may be invented."""
    src = [3, 9, 14, 22, 31, 40, 55, 61]
    kept, _ = match_counts([src], budget=4, seed=1)
    assert kept[0] == sorted(kept[0])
    assert set(kept[0]) <= set(src)
    assert len(set(kept[0])) == 4, "sampling must be without replacement"


def test_matching_equalises_a_deliberately_unequal_set_of_rungs():
    """The non-vacuity check: show the counted total really does vary without matching, then equalise.

    This is the confound in miniature -- three rungs whose natural counted totals differ 10x, which
    is the range the withdrawn ladder run actually spanned.
    """
    rungs = {0.1: [list(range(15)) for _ in range(6)],
             0.5: [list(range(75)) for _ in range(6)],
             1.0: [list(range(150)) for _ in range(6)]}
    unmatched = {t: sum(len(p) for p in v) for t, v in rungs.items()}
    assert len(set(unmatched.values())) == 3, "control: unmatched totals must genuinely differ"
    assert max(unmatched.values()) / min(unmatched.values()) == 10.0

    matched = {}
    for t, v in rungs.items():
        kept, dropped = match_counts(v, budget=15, seed=0)
        assert dropped == 0
        matched[t] = sum(len(p) for p in kept)
    assert len(set(matched.values())) == 1, f"matched totals must be equal, got {matched}"


def test_the_script_defaults_to_matching_and_names_the_legacy_curve_uninterpretable():
    """A flag that silently restores a confounded measurement is a trap; it must say what it does."""
    src = SCRIPT.read_text(encoding="utf-8")
    assert '"--no-match-counts"' in src, "the opt-out must be the flag, so matching is the default"
    assert "NOT interpretable" in src, "the legacy path must be labelled where it is selected"


# ---------------------------------------------------------------------------------------------
# The power guard, added 2026-12-03 after the COUNT-MATCHED re-run turned out to be unreadable for
# the opposite reason to the first one. Matching the counts worked -- 329 to 331 k-mers at every rung
# against 719 to 7,056 before -- but the matched budget collapsed to 7 positions per window, leaving
# 1.29 observations per 4-mer cell. At that density natural-vs-natural (0.93) and uniform-vs-natural
# (0.98) are nearly equidistant, the floor-to-uniform span collapses, and `position` divides by a
# number 20x to 330x smaller than its own seed spread. The resulting flat curve is blindness, and
# flat-because-blind and flat-because-no-effect are the same output.
# ---------------------------------------------------------------------------------------------


def _rung(t0, n_kmers, spread, floor=0.15, uniform=0.31):
    return {"t0": t0, "n_kmers_median": n_kmers, "position_spread": spread,
            "per_seed": [{"floor": floor, "uniform": uniform}]}


def test_the_guard_rejects_too_few_observations_per_kmer_cell():
    """The real failure: 329 k-mers over 256 cells is 1.29 per cell and resolves nothing."""
    from glm_infill_ladder import power_check
    reason = power_check([_rung(t, 329, 0.05) for t in (0.1, 0.5, 1.0)], 4)
    assert reason is not None
    assert "obs/cell" in reason and "1.29" in reason


def test_the_guard_rejects_a_span_smaller_than_the_seed_spread_even_when_counts_are_ample():
    """The second, independent failure mode: plenty of data, but the denominator is noise.

    40,000 k-mers is 156 observations per cell, so the count check passes outright. The span here is
    0.16 against a seed spread of 3.0 -- the shape of the real run, where the ratio ran 0.003 to 0.055.
    """
    from glm_infill_ladder import power_check
    rungs = [_rung(t, 40000, 3.0) for t in (0.1, 0.5, 1.0)]
    reason = power_check(rungs, 4)
    assert reason is not None
    assert "span" in reason and "obs/cell" not in reason, (
        "this case must be caught by the span check alone, or the two modes are not independent"
    )


def test_the_guard_passes_an_adequately_powered_ladder():
    """Non-vacuity in the other direction: a guard that rejects everything is not a guard."""
    from glm_infill_ladder import power_check
    assert power_check([_rung(t, 40000, 0.05) for t in (0.1, 0.5, 1.0)], 4) is None


def test_the_guard_rejects_the_real_committed_underpowered_run():
    """Measured, not synthetic: the guard must reject the artifact that motivated it."""
    import json
    from glm_infill_ladder import power_check
    art = ROOT / "wiki" / "glm_infill_ladder_2026-12-02.json"
    if not art.exists():
        pytest.skip("ladder artifact absent")
    d = json.loads(art.read_text(encoding="utf-8"))
    reason = power_check(d["rungs"], d.get("k", 4))
    assert reason is not None, "the guard must reject the run it was written for"
    assert d["verdict"].startswith("UNDERPOWERED"), (
        "and the committed artifact must carry the withheld verdict, not the arithmetic one"
    )
    assert d.get("verdict_as_computed") or d.get("power_diagnosis"), (
        "the arithmetic verdict must be preserved beside the override, not erased"
    )


def test_the_guard_overrides_the_verdict_BEFORE_the_artifact_is_written():
    """Ordering is the whole point: a guard that runs after the write cannot withhold anything."""
    src = SCRIPT.read_text(encoding="utf-8")
    assert src.index("power_check(rungs") < src.index("OUT.write_text"), (
        "the guard must be evaluated before the artifact is serialised"
    )
    assert "verdict_as_computed" in src, "the computed verdict must be recorded, not discarded"
