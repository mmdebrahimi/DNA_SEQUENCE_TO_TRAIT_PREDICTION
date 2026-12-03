"""Tests for the axis-resolution instrument's pure parts.

The thing worth pinning here is not the arithmetic, it is the DESIGN claim: each axis is replicated
over its own noise source and the standard deviations are never pooled. The plan asked for all three
axes replicated across generation seeds, and the density bound does not take a generation seed as an
input at all -- so that replication would report a standard deviation of exactly zero and read as a
perfectly precise axis. These tests pin the correction, including the demonstration of the wrong case.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "glm_axis_resolution.py"
sys.path.insert(0, str(ROOT / "scripts"))


def _load():
    spec = importlib.util.spec_from_file_location("_axis_res", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_axis_res"] = mod
    spec.loader.exec_module(mod)
    return mod


def test_sd_is_none_below_two_observations_never_a_silent_zero():
    """A single replicate has no spread. Reporting 0.0 would read as perfect precision."""
    m = _load()
    assert m._sd([]) is None
    assert m._sd([0.5]) is None
    assert m._sd([0.5, 0.7]) == pytest.approx(0.1414, abs=1e-4)


def test_summarise_requires_a_noise_source_and_carries_it():
    """A standard deviation without "over what?" is unreadable, so the source is not optional."""
    m = _load()
    out = m.summarise("x", [0.1, 0.2, 0.3], "generation seed", True)
    assert out["noise_source"] == "generation seed"
    assert out["n_replicates"] == 3
    assert out["observed_range"] == pytest.approx(0.2)
    with pytest.raises(TypeError):
        m.summarise("x", [0.1, 0.2])            # noise_source omitted


def test_summarise_reports_range_beside_sd_because_sd_is_poorly_estimated_at_small_n():
    m = _load()
    out = m.summarise("x", [0.40, 0.42, 0.90], "mask seed", True)
    assert out["sd"] is not None and out["observed_range"] == pytest.approx(0.50)
    assert out["max"] == pytest.approx(0.90), "the outlier must stay visible, not be smoothed"


def test_the_script_gives_the_density_axis_a_DIFFERENT_noise_source_from_the_generated_axes():
    """The design claim, checked at the source: generation seed for the sample-derived axes, mask
    seed for the density bound. If these ever collapse to one source, the zero-SD trap is back."""
    src = SCRIPT.read_text(encoding="utf-8")
    assert 'summarise("kmer_l1_vs_natural", kmer_vals, "generation seed' in src
    assert 'summarise("density_bound_E_t_c_t_nats", dens_vals,' in src
    assert '"MASK seed (corrupt generator) -- NOT the generation seed"' in src


def test_the_script_demonstrates_the_wrong_noise_source_rather_than_only_warning():
    """It must SHOW that a fixed mask seed yields zero spread, because that is the trap's signature."""
    src = SCRIPT.read_text(encoding="utf-8")
    assert "wrong_noise_source_demonstration" in src
    assert "density_bound(0), density_bound(0)" in src, (
        "the demonstration must call the bound twice at the SAME mask seed"
    )
    assert src.index("wrong_source = [density_bound(0)") < src.index('"record": "glm-axis-resolution"')


def test_the_script_refuses_fewer_than_two_seeds():
    """A resolution from one replicate is not a resolution."""
    src = SCRIPT.read_text(encoding="utf-8")
    assert "if a.seeds < 2:" in src and "cannot yield a spread" in src


def test_a_scorer_failure_is_an_INDETERMINATE_row_not_a_silent_drop():
    """CLAUDE.md records a smoke runner whose try/except dropped a third of its rows silently."""
    src = SCRIPT.read_text(encoding="utf-8")
    assert "INDETERMINATE_SCORER_PRODUCED_NO_ARTIFACT" in src
    assert "INDETERMINATE_NO_BOTH_MODE_ROW_IN_SCORER_ARTIFACT" in src
    assert "n_indeterminate" in src, "indeterminate rows must be counted, not merely recorded"


def test_skipping_distinguishability_reports_NOT_MEASURED_rather_than_omitting_the_axis():
    """An absent axis and an unmeasured axis read identically unless one of them says so."""
    src = SCRIPT.read_text(encoding="utf-8")
    assert "NOT_MEASURED_BY_REQUEST" in src
    assert "not the same as having no spread" in src


def test_the_artifact_states_that_deviations_are_never_pooled():
    src = SCRIPT.read_text(encoding="utf-8")
    assert "standard_deviations_are_never_pooled" in src
    assert "different units" in src, "the reason pooling is meaningless must be stated"


def test_the_artifact_path_is_keyed_on_N_so_two_runs_cannot_clobber_each_other():
    """A resolution is a FUNCTION of N -- that is this script's subject -- so a fixed output path
    lets a run at one N silently overwrite a run at another. That is the documented shared-key
    overwrite trap landing on the single variable that changes the answer, and it nearly cost the
    N=60 measurement when the N=120 re-run was launched.
    """
    m = _load()
    a, b = m.out_path(60), m.out_path(120)
    assert a != b, "two different N must not resolve to the same artifact"
    assert "n60" in a.name and "n120" in b.name
    src = SCRIPT.read_text(encoding="utf-8")
    assert "artifact_is_keyed_on_n" in src, "the artifact must declare this property"


def test_a_scorer_size_refusal_names_the_remedy_not_just_the_failure():
    """The scorer REFUSES any sample size but the one its null-reproduction gate was calibrated on.

    That is a contract, not a defect -- scoring a differently-sized sample against those
    calibrations is not comparable to anything -- so the output must name the required size and
    must NOT suggest relaxing the scorer.
    """
    src = SCRIPT.read_text(encoding="utf-8")
    assert "scorer_required_n" in src and '"remedy"' in src
    assert "Do NOT " in src and "relax the scorer" in src
    # the pattern must match the REAL refusal text the scorer emits, not a paraphrase of it
    import re as _re
    hit = _re.search(r're\.search\(r"([^"]+)"', src)
    assert hit, "remedy regex not found"
    assert _re.search(hit.group(1), "REFUSED sample-shape: expected 120 sequences, found 60"), (
        "the remedy regex must match the scorer's actual refusal string"
    )
