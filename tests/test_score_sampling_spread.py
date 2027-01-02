"""The sampling-spread scorer's refusals and its pre-registered band.

The refusals are the point of this module: a spread computed over draws that do NOT share
weights answers a different question while looking identical in the output, and a band computed
from too few draws cannot fail. Both are pinned here.
"""
from __future__ import annotations

import json
import pytest

from scripts.score_sampling_spread import (
    MIN_DRAWS, PREDICTED_NULL_SD, SpreadError, assert_weights_are_shared, load_draws, verdict,
)


def _man(seed, ckpt="a.pt", step=36000, cfg=None):
    return {"manifest": {"seed": seed, "sampled_from_checkpoint": ckpt,
                         "checkpoint_step": step, "config": cfg or {"d_model": 256}}}


def test_shared_weights_accepts_draws_from_one_checkpoint():
    shared = assert_weights_are_shared([_man(1), _man(2), _man(3)])
    assert shared["checkpoint"] == "a.pt"
    assert shared["step"] == 36000
    assert shared["seeds"] == [1, 2, 3]


def test_refuses_when_the_draws_come_from_different_checkpoints():
    with pytest.raises(SpreadError) as e:
        assert_weights_are_shared([_man(1, "a.pt"), _man(2, "b.pt")])
    # the message must say WHY, not merely that it refused
    assert "training variance" in str(e.value)
    assert "sampling variance" in str(e.value)


def test_refuses_on_a_missing_checkpoint_field_rather_than_treating_none_as_shared():
    """A set of draws that all record None would otherwise look like one shared checkpoint."""
    with pytest.raises(SpreadError):
        assert_weights_are_shared([_man(1, None), _man(2, None)])


def test_refuses_when_the_step_disagrees_even_if_the_filename_matches():
    with pytest.raises(SpreadError) as e:
        assert_weights_are_shared([_man(1, "a.pt", 100), _man(2, "a.pt", 200)])
    assert "checkpoint_step" in str(e.value)


def test_refuses_when_the_model_config_differs():
    with pytest.raises(SpreadError) as e:
        assert_weights_are_shared([_man(1, cfg={"d_model": 256}), _man(2, cfg={"d_model": 128})])
    assert "same model" in str(e.value)


def test_refuses_duplicate_sampling_seeds_because_they_are_not_independent():
    with pytest.raises(SpreadError) as e:
        assert_weights_are_shared([_man(7), _man(7), _man(8)])
    assert "repeat" in str(e.value)


def test_min_draws_is_at_least_three():
    """Two points give a range, not an estimate of a spread."""
    assert MIN_DRAWS >= 3


def test_band_narrows_as_draws_increase_which_is_the_whole_argument_for_eight():
    widths = []
    for k in (3, 5, 8):
        lo, hi = verdict(PREDICTED_NULL_SD, k, PREDICTED_NULL_SD, 4000, 1)[
            "acceptance_band_%d_draws" % k]
        widths.append(hi / lo)
    assert widths[0] > widths[1] > widths[2], widths


def test_a_spread_equal_to_the_null_lands_inside_the_band():
    v = verdict(PREDICTED_NULL_SD, 8, PREDICTED_NULL_SD, 4000, 1)
    assert "CONSISTENT_WITH" in v["verdict"]


def test_a_far_smaller_spread_calls_the_training_seed_effect_real():
    v = verdict(0.0005, 8, PREDICTED_NULL_SD, 4000, 1)
    assert "TRAINING_SEED_EFFECT_IS_REAL" in v["verdict"]


def test_a_far_larger_spread_is_not_quietly_called_consistent():
    v = verdict(0.40, 8, PREDICTED_NULL_SD, 4000, 1)
    assert "EXCEEDS_THE_NULL" in v["verdict"]


def test_load_draws_refuses_a_manifest_with_no_samples_beside_it(tmp_path):
    (tmp_path / "run_manifest_x.json").write_text(json.dumps({"seed": 1}), encoding="utf-8")
    with pytest.raises(SpreadError) as e:
        load_draws(tmp_path)
    assert "no samples file" in str(e.value)


def test_load_draws_refuses_an_empty_directory(tmp_path):
    with pytest.raises(SpreadError):
        load_draws(tmp_path)
