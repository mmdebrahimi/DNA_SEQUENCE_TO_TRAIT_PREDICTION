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
    # The original INDETERMINATE_NO_BOTH_MODE_ROW status is gone on purpose: mode alone was the
    # defect, since the first "both" row is the markov null. The replacements carry their REASON,
    # which the old flat status did not.
    assert "INDETERMINATE_{type(e).__name__}" in src and '"reason": str(e)' in src
    assert "INDETERMINATE_ROW_CARRIES_NO_AUROC" in src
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


# --------------------------------------------------------------------------- the parser fixes
_REAL_ARTIFACT = ROOT / "wiki" / ".step_sweep_work" / "score_steps256.json"


def _real_art():
    import json
    if not _REAL_ARTIFACT.exists():
        pytest.skip(f"no committed scorer artifact at {_REAL_ARTIFACT}")
    return json.loads(_REAL_ARTIFACT.read_text(encoding="utf-8"))


def test_the_parser_picks_the_diffusion_row_and_NOT_the_markov_null():
    """THE LOAD-BEARING REGRESSION. The scorer artifact carries six rows -- three candidates crossed
    with two feature modes -- and the FIRST row whose feature_mode is "both" is `markov-k3`, the
    NULL. The original parser took the first mode match, so it would have reported the null's
    distinguishability on every generation seed: a value that barely moves, reads as a precise axis,
    and is not the quantity named. Measured on the real artifact: old rule 0.6679, new rule 0.905.
    """
    art = _real_art()
    first_mode_match = [r for r in art["rows"] if r.get("feature_mode") == "both"][0]
    assert first_mode_match["candidate"] == "markov-k3", (
        "the premise of this test is that the first mode-match is the NULL; if the artifact's row "
        "order changed, re-check the parser rather than relaxing this"
    )
    picked = _load().select_diffusion_row(art)
    assert picked["candidate"] == "diffusion-masked-150bp"
    assert picked["distinguishability_auroc_LOWER_IS_BETTER"] != \
        first_mode_match["distinguishability_auroc_LOWER_IS_BETTER"], (
        "the two rules must give DIFFERENT numbers, or this test proves nothing"
    )


def test_the_parser_refuses_an_absent_or_ambiguous_row_rather_than_guessing():
    m, art = _load(), _real_art()
    with pytest.raises(KeyError, match="no row for candidate"):
        m.select_diffusion_row(art, candidate="no-such-candidate")
    dup = {"rows": [r for r in art["rows"]
                    if r.get("candidate") == "diffusion-masked-150bp"
                    and r.get("feature_mode") == "both"] * 2}
    with pytest.raises(KeyError, match="ambiguous"):
        m.select_diffusion_row(dup)
    with pytest.raises(KeyError, match="no `rows` list"):
        m.select_diffusion_row({})


def test_the_null_reproduction_gate_passes_real_data_and_refuses_an_absent_block():
    """Shown in BOTH directions: a gate only demonstrated to pass has not been demonstrated."""
    m, art = _load(), _real_art()
    m.check_null_reproduction(art)                       # must not raise on real data
    with pytest.raises(KeyError, match="no `null_reproduction` block"):
        m.check_null_reproduction({"rows": art["rows"]})
    faked = {"null_reproduction": {"both": {"reproduces": False, "measured": 0.9,
                                            "recorded": 0.6679}}}
    with pytest.raises(KeyError, match="did not reproduce"):
        m.check_null_reproduction(faked)


def test_the_step_sweep_reads_the_key_the_scorer_actually_writes():
    """THE VACUOUS-GUARD REGRESSION, as a cross-file contract.

    The step sweep read `null_reproduced` while the scorer writes `null_reproduction`, so
    `art.get("null_reproduced", {})` returned an empty dict and the for-loop below it ran ZERO times
    on every one of the four committed artifacts. A guard documented as "what licenses cross-run
    comparison" had never compared anything -- a universal quantifier over an empty set. This
    compares the two files rather than either file to itself.
    """
    sweep = (ROOT / "scripts" / "glm_diffusion_step_sweep.py").read_text(encoding="utf-8")
    scorer = (ROOT / "scripts" / "glm_diffusion_first_score.py").read_text(encoding="utf-8")
    assert 'art.get("null_reproduction"' in sweep
    assert 'art.get("null_reproduced"' not in sweep, "the vacuous key is back"
    assert '"null_reproduction"' in scorer, "the scorer no longer writes the key the sweep reads"
    art = _real_art()
    assert art.get("null_reproduction"), "a real artifact must carry the block the sweep now reads"


def test_position_is_marked_derived_because_it_is_the_l1_axis_rescaled():
    """position_sd == l1_sd / span exactly, the span being estimated once, so it is not a second
    measurement. Verified against the preserved N=60 run: 0.014517 / 0.127664 == 0.113711.
    """
    import json
    m = _load()
    ax = m._mark_derived(m.summarise("kmer_position_floor_to_uniform", [0.1, 0.2],
                                     "generation seed", True), derived_from="kmer_l1_vs_natural")
    assert ax["is_derived_not_independent"] is True
    assert ax["derived_from"] == "kmer_l1_vs_natural"
    assert "LARGER" in ax["do_not_read_as_corroboration"], (
        "it must say the true spread is larger, since floor/anchor noise is not propagated"
    )
    real = ROOT / "wiki" / "glm_axis_resolution_n60_2026-12-03.json"
    if real.exists():
        d = json.loads(real.read_text(encoding="utf-8"))
        a = {x["axis"]: x for x in d["axes"]}
        assert abs(a["kmer_l1_vs_natural"]["sd"] / d["floor_to_uniform_span"]
                   - a["kmer_position_floor_to_uniform"]["sd"]) < 1e-5


def test_the_prereg_is_read_and_its_scale_compared_not_merely_existence_checked():
    """Reading it refuted half my reason for the N=120 re-run: comparability is a property of the
    natural SET, not of N. The prereg records k=4 floor 0.1542 / uniform 0.3105; the run measured
    0.2061 / 0.3338. The prereg's own text says multiples from different runs must never be compared.
    """
    src = SCRIPT.read_text(encoding="utf-8")
    assert "PREREG.read_text" in src, "the pre-registration must be READ"
    assert "prereg_scale_comparison" in src and "same_scale" in src
    assert src.index("PREREG.read_text") < src.index("prereg_scale_comparison")


def test_every_axis_row_carries_a_resolution_SCOPE():
    """A resolution is only a resolution for comparisons that vary what the replicates varied.

    The generic wording misled me on this script's own output: the density row varies the MASK seed,
    so its spread is the error of re-scoring the same model on the same windows, and I read it as the
    axis's resolution against a model-versus-chain margin -- which is governed by which WINDOWS were
    drawn. Every row must now state its own scope.
    """
    m = _load()
    out = m.summarise("x", [0.1, 0.2], "generation seed", True)
    assert "resolution_scope" in out
    assert noise_in_text(out), "the smallest-resolvable text must name the source it varied"


def noise_in_text(ax: dict) -> bool:
    return ax["noise_source"] in ax["smallest_resolvable_difference"]


def test_the_density_row_DISCLAIMS_the_model_vs_chain_comparison_it_does_not_license():
    """The specific over-claim this fixes, pinned as text in the shipped artifact."""
    src = SCRIPT.read_text(encoding="utf-8")
    i = src.index('summarise("density_bound_E_t_c_t_nats"')
    block = src[i:i + 1200]
    assert "does NOT license" in block
    assert "WHICH WINDOWS" in block
    assert "glm_density_axis_noise.py" in block, "it must point at the measurement that does"
    assert "overstates it" in block, "it must say the direction of the error"


def test_a_scope_naming_the_wrong_source_would_be_visible_not_silent():
    """Non-vacuity: the scope must actually vary with the argument, or the field is decoration."""
    m = _load()
    a = m.summarise("x", [0.1, 0.2], "mask seed", True, scope="only same-model same-windows")
    b = m.summarise("x", [0.1, 0.2], "generation seed", True)
    assert a["resolution_scope"] != b["resolution_scope"]
    assert "same-windows" in a["resolution_scope"]
