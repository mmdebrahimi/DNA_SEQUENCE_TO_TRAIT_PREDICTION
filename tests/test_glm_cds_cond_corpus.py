"""`build_conditioned_cds_pairs` — the training-side half of the conditioned comparison.

The arm's whole claim is that ONLY conditioning moved, so these tests pin the two things that could
silently break that claim: the prompt must come from the same `window_context` the SCORING path uses,
and a window whose context runs off the contig must be SKIPPED AND COUNTED rather than truncated. A
truncated prompt changes the pair geometry without changing anything observable downstream.
"""
from __future__ import annotations

import pytest

from dna_decode.glm.corpus import (
    ConditioningFrameError,
    UpstreamWindow,
    build_conditioned_cds_pairs,
    revcomp,
    window_context,
)

CTX, LEN = 6, 9  # both multiples of 3, small enough to read by eye


def _w(seqid, strand, start, end, seq):
    return UpstreamWindow(gene_id="g", seqid=seqid, strand=strand, start=start, end=end, seq=seq)


def test_plus_strand_pair_is_the_bases_immediately_upstream_then_the_cds():
    contig = "AAACCC" + "GGGTTTAAA" + "TTTTTT"          # 6 ctx | 9 cds | tail
    genome = {"c1": contig}
    w = _w("c1", "+", 6, 15, "GGGTTTAAA")
    pairs, st = build_conditioned_cds_pairs(genome, [w], context=CTX, length=LEN)
    assert pairs == ["AAACCC" + "GGGTTTAAA"]
    assert len(pairs[0]) == CTX + LEN == st["pair_bp"]
    assert st["n_pairs"] == 1 and st["n_skipped_no_context"] == 0


def test_minus_strand_pair_uses_the_revcomp_of_the_bases_on_the_OTHER_side():
    """A minus-strand window's 5-prime neighbour is to its RIGHT and also flips."""
    contig = "TTTTTT" + "AAATTTCCC" + "GGGAAA"
    genome = {"c1": contig}
    w = _w("c1", "-", 6, 15, "CDSSEQCDS"[:LEN])
    pairs, st = build_conditioned_cds_pairs(genome, [w], context=CTX, length=LEN)
    expected_ctx = revcomp(contig[15:15 + CTX])
    assert expected_ctx == window_context(genome, w, CTX)
    assert pairs[0][:CTX] == expected_ctx
    assert pairs[0][:CTX] != contig[:CTX], "a minus-strand window must not take the plus-strand side"


def test_a_window_too_close_to_the_contig_edge_is_skipped_and_counted():
    genome = {"c1": "GGGTTTAAA" + "TTTTTT"}
    w = _w("c1", "+", 0, 9, "GGGTTTAAA")          # nothing upstream of position 0
    pairs, st = build_conditioned_cds_pairs(genome, [w], context=CTX, length=LEN)
    assert pairs == []
    assert st["n_skipped_no_context"] == 1
    assert st["n_pairs"] == 0


def test_the_prompt_is_never_truncated_to_fit():
    """Every surviving pair is exactly context+length; a short prompt is a skip, not a trim."""
    contig = "AC" + "GGGTTTAAA" + "TTTTTT"        # only 2 bases upstream, fewer than CTX
    genome = {"c1": contig}
    w = _w("c1", "+", 2, 11, "GGGTTTAAA")
    pairs, st = build_conditioned_cds_pairs(genome, [w], context=CTX, length=LEN)
    assert pairs == [] and st["n_skipped_no_context"] == 1
    assert all(len(p) == CTX + LEN for p in pairs)


def test_a_short_cds_is_skipped_separately_from_a_missing_context():
    genome = {"c1": "AAACCC" + "GGG" + "TTTTTT"}
    w = _w("c1", "+", 6, 9, "GGG")               # CDS shorter than `length`
    pairs, st = build_conditioned_cds_pairs(genome, [w], context=CTX, length=LEN)
    assert pairs == []
    assert st["n_skipped_short_cds"] == 1 and st["n_skipped_no_context"] == 0


def test_a_context_not_divisible_by_three_is_refused():
    """Mirrors knob_contract so the training and scoring ends cannot drift into different frames."""
    genome = {"c1": "A" * 60}
    w = _w("c1", "+", 20, 29, "GGGTTTAAA")
    for bad in (7, 8, 301, 302):
        with pytest.raises(ConditioningFrameError) as e:
            build_conditioned_cds_pairs(genome, [w], context=bad, length=LEN)
        assert "multiple of 3" in str(e.value)


def test_nonpositive_geometry_is_refused():
    genome = {"c1": "A" * 60}
    w = _w("c1", "+", 20, 29, "GGGTTTAAA")
    for ctx, ln in ((0, LEN), (-3, LEN), (CTX, 0)):
        with pytest.raises(ConditioningFrameError):
            build_conditioned_cds_pairs(genome, [w], context=ctx, length=ln)


def test_the_real_geometry_the_arm_will_use_is_frame_legal():
    assert 300 % 3 == 0 and 300 % 3 == 0
    genome = {"c1": "ACGT" * 400}
    w = _w("c1", "+", 300, 600, "ACG" * 100)
    pairs, st = build_conditioned_cds_pairs(genome, [w], context=300, length=300)
    assert st["pair_bp"] == 600 and len(pairs[0]) == 600


# --- the conditioned kernel template: only conditioning may have moved ----------------------

import ast as _ast
import importlib.util as _ilu
from pathlib import Path as _P

_ROOT = _P(__file__).resolve().parents[1]
_BASE_T = _ROOT / "scripts" / "kaggle" / "cds_capacity_kernel_template.py"
_COND_T = _ROOT / "scripts" / "kaggle" / "cds_cond_kernel_template.py"

#: Knobs whose value defines the comparison. If any of these drifts, the arm is no longer a
#: one-variable contrast against the committed comparator and its number cannot be read.
FROZEN_KNOBS = ("MODEL_ID", "LENGTH", "CONTEXT", "MIN_CDS_LEN", "N_GEN", "LIMIT_NATURAL", "BINS",
                "SEEDS", "MODES", "PRIMARY_MODE", "LORA", "EPOCHS", "LR", "PROMOTER_ARM_GAP",
                "TIME_BUDGET_MIN", "EVAL_PREFIX", "EVAL_ACC", "DATASET_HINT")

#: The three places the conditioned template is ALLOWED to differ, plus its own output filenames.
EXPECTED_TO_DIFFER = ("MAX_SEQ", "STEP_CAP", "RESULTS", "MANIFEST", "CORPUS_TXT")


def _consts(path):
    tree = _ast.parse(path.read_text(encoding="utf-8"))
    out = {}
    for node in tree.body:
        if isinstance(node, _ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], _ast.Name):
            try:
                out[node.targets[0].id] = _ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                # Not a literal (e.g. `RESULTS = OUT + "/x.json"`). Keep the SOURCE form: for the
                # frozen-knob comparison that is strictly stricter, and it is what lets the
                # output-name test see values that are built by concatenation.
                out[node.targets[0].id] = _ast.unparse(node.value)
    return out


def test_every_frozen_knob_is_identical_between_the_two_templates():
    base, cond = _consts(_BASE_T), _consts(_COND_T)
    for k in FROZEN_KNOBS:
        assert k in base, f"{k} vanished from the comparator template"
        assert k in cond, f"{k} missing from the conditioned template"
        assert base[k] == cond[k], f"FROZEN KNOB DRIFTED: {k} {base[k]!r} -> {cond[k]!r}"


def test_the_drift_test_is_not_vacuous():
    """It must actually be reading values, and they must be the real geometry."""
    base = _consts(_BASE_T)
    assert base["CONTEXT"] == 300 and base["LENGTH"] == 300 and base["SEEDS"] == [7, 11, 13, 17, 19]
    assert base["PRIMARY_MODE"] == "codon"
    assert len(FROZEN_KNOBS) >= 15


def test_max_seq_and_step_cap_start_UNSET_so_a_guess_cannot_ship():
    cond = _consts(_COND_T)
    assert cond["MAX_SEQ"] is None, "MAX_SEQ must come from the sizing probe, not a default"
    assert cond["STEP_CAP"] is None, "STEP_CAP must be set per-arm, not defaulted"


def test_the_conditioned_template_writes_to_its_own_output_names():
    base, cond = _consts(_BASE_T), _consts(_COND_T)
    for k in ("RESULTS", "MANIFEST", "CORPUS_TXT"):
        assert base[k] != cond[k], f"{k} collides with the comparator's artifact"


def test_the_builder_emits_a_parseable_kernel_from_the_conditioned_template(tmp_path):
    """End-to-end: the Step 2 parameterization must actually accept this template."""
    spec = _ilu.spec_from_file_location("_b", _ROOT / "scripts" / "kaggle" / "build_glm_cds_capacity_kernel.py")
    mod = _ilu.module_from_spec(spec)
    spec.loader.exec_module(mod)
    body, n = mod.build_body(_COND_T)
    _ast.parse(body)                      # the gate the builder exists to enforce
    assert n > 1000 and "__PAYLOAD__" not in body
