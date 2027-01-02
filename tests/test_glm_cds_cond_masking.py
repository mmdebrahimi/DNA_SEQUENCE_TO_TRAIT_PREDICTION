"""Context masking for the conditioned arm, and the unpack-order defect that cost a Kaggle run.

THE DECISION THIS PINS. The plan defaulted to NOT masking the conditioning context, on a "parity
with the comparator" argument that is backwards. The comparator trained on bare CDS, so every token
it scored was a CDS token; leaving the context in the loss would make half the scored tokens upstream
non-coding -- a signal the comparator never had. Masking preserves parity and keeps the per-step
gradient budget equal, which is the only reading under which "matched at 6792 steps" means a matched
amount of learning.
"""
from __future__ import annotations

import ast
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
COND = ROOT / "scripts" / "kaggle" / "cds_cond_kernel_template.py"
PROBE = ROOT / "scripts" / "kaggle" / "cds_sizing_probe_template.py"


def _load_fn(path, name):
    """Exec one function out of a kernel template, with `note` stubbed."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
    ns = {"note": lambda *a, **k: None, "SystemExit": SystemExit}
    exec(compile(ast.Module(body=[fn], type_ignores=[]), "<fn>", "exec"), ns)
    return ns[name]


class FakeTok:
    """One token per 3 bases, so token boundaries are predictable and checkable."""
    pad_token_id = 0

    def __call__(self, s, add_special_tokens=False):
        return {"input_ids": [1 + (i // 3) % 7 for i in range(0, len(s), 3)]}


def test_the_context_is_excluded_from_the_loss_and_the_cds_is_not():
    enc = _load_fn(COND, "encode_conditioned")
    pairs = ["A" * 30 + "C" * 30]                 # 30 bp ctx, 30 bp cds -> 10 + 10 tokens
    ids, lab, att, st = enc(FakeTok(), pairs, 30, 128)
    assert st["ctx_tokens_median"] == 10
    assert (lab[0, :10] == -100).all(), "context tokens must be masked out of the loss"
    assert (lab[0, 10:20] != -100).all(), "CDS tokens must be scored"
    assert st["scored_tokens_total"] == 10


def test_scored_tokens_equal_the_cds_half_exactly():
    """The parity argument in numbers: scored tokens == CDS tokens, never the whole pair."""
    enc = _load_fn(COND, "encode_conditioned")
    pairs = ["G" * 300 + "T" * 300 for _ in range(4)]
    ids, lab, att, st = enc(FakeTok(), pairs, 300, 512)
    assert st["scored_tokens_total"] == 4 * 100          # 300 bp / 3 = 100 CDS tokens each
    assert st["scored_tokens_total"] * 2 == 4 * 200      # exactly half the pair, not all of it


def test_padding_is_excluded_from_both_attention_and_the_loss():
    """The comparator did neither: it padded to 512 and passed labels=input_ids with no mask."""
    enc = _load_fn(COND, "encode_conditioned")
    pairs = ["A" * 30 + "C" * 60, "A" * 30 + "C" * 30]   # different CDS lengths -> real padding
    ids, lab, att, st = enc(FakeTok(), pairs, 30, 128)
    pad_cols = att[1] == 0
    assert pad_cols.any(), "this fixture must actually produce padding"
    assert (lab[1][pad_cols] == -100).all(), "pad positions must not be scored"
    assert st["pad_fraction"] > 0


def test_padding_is_near_zero_on_the_real_uniform_geometry():
    """Every conditioned pair is exactly CONTEXT+LENGTH bp, so longest-padding is structurally ~0."""
    enc = _load_fn(COND, "encode_conditioned")
    pairs = ["A" * 300 + "C" * 300 for _ in range(16)]
    ids, lab, att, st = enc(FakeTok(), pairs, 300, 512)
    assert st["pad_fraction"] == 0.0


def test_truncating_the_cds_half_is_refused_not_tolerated():
    enc = _load_fn(COND, "encode_conditioned")
    pairs = ["A" * 300 + "C" * 300]
    with pytest.raises(SystemExit) as e:
        enc(FakeTok(), pairs, 300, 50)            # 200 tokens needed, 50 allowed
    assert "TRUNCATED" in str(e.value)


def test_the_boundary_is_exact_because_the_two_halves_are_tokenized_separately():
    """A joined tokenization could put one token across the split and shift the mask."""
    src = COND.read_text(encoding="utf-8")
    fn = src[src.index("def encode_conditioned"):src.index("def step5_train")]
    assert 's[:context_bp]' in fn and 's[context_bp:]' in fn
    assert 'tok(s, ' not in fn, "the joined string must never be tokenized as one unit"


def test_no_call_site_still_passes_labels_equal_to_input_ids():
    """The comparator's defect must not survive anywhere in the conditioned template.

    Checked on the AST, not the text: the helper's docstring deliberately QUOTES the comparator's
    call to explain what was wrong, and a substring scan cannot tell a quotation from a call. A
    naive text filter failed exactly that way when this test was first written.
    """
    tree = ast.parse(COND.read_text(encoding="utf-8"))
    bad, masked = [], 0
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        kw = {k.arg: k.value for k in node.keywords if k.arg}
        lab = kw.get("labels")
        if isinstance(lab, ast.Name) and lab.id == "b":
            bad.append(getattr(node, "lineno", "?"))
        if isinstance(kw.get("attention_mask"), ast.Name):
            masked += 1
    assert not bad, f"labels=input_ids survives at line(s) {bad}"
    assert masked == 2, f"both training loops must pass an attention mask (found {masked})"


def test_that_ast_check_is_not_vacuous():
    """It must actually find the calls it scans for, and the quotation must still be present."""
    tree = ast.parse(COND.read_text(encoding="utf-8"))
    calls = [n for n in ast.walk(tree)
             if isinstance(n, ast.Call) and any(k.arg == "labels" for k in n.keywords if k.arg)]
    assert len(calls) == 2, f"expected the two training calls, found {len(calls)}"
    assert "labels=b)" in COND.read_text(encoding="utf-8"), "the docstring quotation is the point"

def test_the_probe_unpacks_the_payload_before_importing_from_it():
    """A real defect on 2026-12-09: a rewritten main() dropped unpack() and died at 33 s."""
    src = PROBE.read_text(encoding="utf-8")
    body = src[src.index("def main("):]
    i_unpack, i_import = body.index("unpack()"), body.index("step1_imports()")
    assert i_unpack < i_import, "unpack() must precede step1_imports()"


def test_every_kernel_template_that_imports_from_the_payload_calls_unpack_first():
    """Generalised so a third template cannot repeat it."""
    for tpl in (COND, PROBE, ROOT / "scripts" / "kaggle" / "cds_capacity_kernel_template.py"):
        src = tpl.read_text(encoding="utf-8")
        body = src[src.index("def main("):]
        if "step1_imports()" in body:
            assert "unpack()" in body, f"{tpl.name}: main() imports from the payload without unpacking it"
            assert body.index("unpack()") < body.index("step1_imports()"), tpl.name


# --- the ATG frame-sanity guard must read at the CDS start, not at index 0 ------------------

def test_the_atg_guard_reads_at_the_context_offset_not_index_zero():
    """Demonstrates the error rather than asserting the fix.

    A conditioned pair is CONTEXT bases of upstream NON-CODING sequence followed by the CDS, so
    codon position 0 sits at index CONTEXT. Measured on a real Kaggle run on 2026-12-09, the
    inherited index-0 check reported 1.4% ATG against the comparator's 80.7% and REFUSED the run.
    1.4% is almost exactly 1/64 -- the chance rate for any 3-mer in random DNA. The guard was
    right; its offset was wrong for this corpus.
    """
    import random
    rng = random.Random(7)
    ctx = 300
    pairs = ["".join(rng.choice("ACGT") for _ in range(ctx)) + "ATG" + "A" * 297
             for _ in range(2000)]
    at_zero = sum(1 for s in pairs if s[:3] == "ATG") / len(pairs)
    at_ctx = sum(1 for s in pairs if s[ctx:ctx + 3] == "ATG") / len(pairs)
    assert at_ctx == 1.0, "every pair here starts its CDS with ATG by construction"
    assert at_zero < 0.05, f"index 0 should sit near the 1/64 chance rate, got {at_zero}"
    # and that is the gap the real run saw: 0.0142 vs 0.8073
    assert abs(at_zero - 1 / 64) < 0.02


def _cds_templates():
    """Every kernel template that builds a CDS corpus. DERIVED, never a hardcoded file list.

    The first version of this rule pinned ONE file. The sibling probe template had its own copy of
    the index-0 check, so a second Kaggle run refused on the identical 1.4% ATG reading a day after
    the fix. A test that names a file cannot see a duplicate; a test that derives its subjects can.
    """
    kdir = ROOT / "scripts" / "kaggle"
    return [p for p in sorted(kdir.glob("*_template.py"))
            if "corpus_mod.corpus_geometry(" in p.read_text(encoding="utf-8")]


def test_no_template_computes_its_own_frame_check_or_geometry():
    """THE RULE, in the form that survives the fix: the offset is not re-derivable per template.

    Pinning the CORRECT literal was the previous shape of this test, and it could only ever hold
    while each template kept its own copy. The duplicated code is now DELETED -- geometry and the
    frame rail come from `dna_decode.glm.corpus`, where `cds_offset` is derived from `context_bp`
    and cannot be defaulted to 0 by a caller. So the rule to enforce is the ABSENCE of a local
    computation, which no amount of copy-paste can satisfy accidentally.
    """
    subjects = _cds_templates()
    assert len(subjects) >= 3, (
        "expected all three CDS templates to route through the corpus helpers, found "
        f"{[p.name for p in subjects]} -- a shrinking subject set is how instance 3 slipped through"
    )
    for p in subjects:
        src = p.read_text(encoding="utf-8")
        assert '== "ATG"' not in src, (
            f"{p.name} computes its own ATG check again; it must call corpus_mod.frame_sanity"
        )
        assert "corpus_mod.frame_sanity(seqs, cds_offset=geom[\"cds_offset\"])" in src, (
            f"{p.name} must take the offset from the geometry helper, never from a literal"
        )
        assert 'corpus_bp": len(seqs) * geom["pair_bp"]' in src, (
            f"{p.name} must size the corpus from geometry.pair_bp, not from a bare LENGTH"
        )


def test_each_template_declares_the_geometry_it_actually_builds():
    """Bare comparator at context_bp=0; both conditioned arms at context_bp=CONTEXT."""
    kdir = ROOT / "scripts" / "kaggle"
    bare = (kdir / "cds_capacity_kernel_template.py").read_text(encoding="utf-8")
    assert "corpus_geometry(context_bp=0, length_bp=LENGTH" in bare, (
        "the comparator's corpus IS the CDS, so its declared context is 0 and index 0 is codon "
        "position 0 -- this must stay behaviour-neutral under the extraction"
    )
    for name in ("cds_cond_kernel_template.py", "cds_sizing_probe_template.py"):
        src = (kdir / name).read_text(encoding="utf-8")
        assert "corpus_geometry(context_bp=CONTEXT, length_bp=LENGTH" in src, name
        assert "build_conditioned_cds_pairs" in src, name


def test_every_template_fires_the_corpus_bytes_invariant():
    """The single assertion that would have caught instance 3, present wherever a manifest lands."""
    for p in _cds_templates():
        src = p.read_text(encoding="utf-8")
        assert "corpus_mod.assert_manifest_matches_corpus(man, CORPUS_TXT)" in src, p.name


def test_no_template_still_claims_kmer_and_both_are_frame_blind():
    """A refuted claim, pinned absent. Measured: kmer and both score HIGHER on a frame-PRESERVING
    rotate-by-3 than on a frame-breaking rotate-by-1 (0.9715 vs 0.8561, 0.9042 vs 0.8294), so they
    are frame-INSENSITIVE and artifact-SENSITIVE, not blind.
    wiki/glm_cds_capacity_mode_audit_2026-12-08.json.
    """
    kdir = ROOT / "scripts" / "kaggle"
    subjects = sorted(kdir.glob("*_template.py"))
    assert len(subjects) >= 3, [p.name for p in subjects]
    for p in subjects:
        src = p.read_text(encoding="utf-8")
        assert "blind to a frame shift" not in src, p.name
        assert "FRAME-BLIND by construction" not in src, p.name


def test_the_frame_blind_absence_test_is_not_vacuous():
    """The refuted phrasings must be things that CAN appear in these files -- otherwise the test
    above asserts nothing. Checked against the correction that replaced them."""
    src = (ROOT / "scripts" / "kaggle" / "cds_capacity_kernel_template.py").read_text(encoding="utf-8")
    assert "frame-INSENSITIVE and artifact-SENSITIVE" in src
    assert "glm_cds_capacity_mode_audit_2026-12-08.json" in src


def test_the_conditioned_manifest_reports_pair_length_not_cds_length():
    src = COND.read_text(encoding="utf-8")
    assert "len(seqs) * (CONTEXT + LENGTH)" in src
    assert "corpus_bp\": len(seqs) * LENGTH" not in src


# ---------------------------------------------------------------------------
# Step 6: the session-cap correction. The artifact must not assert a RESOLVED cap, because this
# repo's own provenance artifact records it as UNRESOLVED and names the 12.0 h code comment as an
# unverified claim. The plan that scheduled this fix asked for the 12.0 h figure; adopting it would
# have swapped one unverified constant for another while upgrading its provenance to "documented".
# ---------------------------------------------------------------------------
import json as _json

SIZING = ROOT / "wiki" / "glm_cds_sizing_probe_2026-12-10.json"
LIMITS = ROOT / "wiki" / "kaggle_session_limits_2026-11-15.json"


def test_the_sizing_artifact_reparses():
    """The standing guard against a hand-edited unparseable artifact."""
    assert isinstance(_json.loads(SIZING.read_text(encoding="utf-8")), dict)


def test_the_cap_claim_is_retracted_and_not_replaced_by_another_unverified_one():
    d = _json.loads(SIZING.read_text(encoding="utf-8"))
    key = "CORRECTION_2026-12-12_THE_CAP_IS_UNRESOLVED_NOT_12H"
    assert key in d, "the cap correction block is missing"
    blob = _json.dumps(d[key])
    assert "UNRESOLVED" in blob
    assert "8.57" in blob, "the demonstrated ceiling must be stated"
    # The old assertion is gone from the live limits.
    lims = " ".join(d["honest_limits_2026-12-10"])
    assert "~9 h session cap" not in lims
    # And no 12.0 h cap is asserted as fact anywhere in the live limits.
    assert "12.0 h" not in lims and "12 h cap" not in lims


def test_the_demonstrated_ceiling_reconciles_arithmetically():
    """8.87 h projected against 8.57 h demonstrated is a 0.30 h overshoot, not a cap margin."""
    d = _json.loads(SIZING.read_text(encoding="utf-8"))
    arm_b = d["HEADLINE_2026-12-10"]["arm_B_full_3_epochs_h"]
    blk = d["CORRECTION_2026-12-12_THE_CAP_IS_UNRESOLVED_NOT_12H"]["what_IS_verified"]
    demonstrated = blk["longest_session_actually_completed_h"]
    assert arm_b == 8.87 and demonstrated == 8.57
    assert round(arm_b - demonstrated, 2) == 0.30
    assert blk["weekly_gpu_quota_h"] == 30.0


def test_the_correction_agrees_with_the_provenance_artifact_it_cites():
    """Written FROM the artifact, so the two cannot drift into disagreeing about the same fact."""
    limits = _json.loads(LIMITS.read_text(encoding="utf-8"))
    assert limits["gpu_session_cap"]["status"] == "UNRESOLVED"
    assert limits["weekly_gpu_quota"]["total_hours"] == 30.0
    named = " ".join(limits["gpu_session_cap"]["unverified_claims_in_this_repo"].keys())
    assert "build_promoteratlas_finetune_kernel.py" in named, (
        "the 12.0 h comment must still be the thing that artifact flags as unverified; if this "
        "changes, the correction block above needs re-reading rather than trusting"
    )


def test_the_12h_comment_still_says_what_the_correction_quotes_it_as_saying():
    """Non-vacuity for the quote: if the comment is ever edited, this fails rather than drifting."""
    src = (ROOT / "scripts" / "kaggle" / "build_promoteratlas_finetune_kernel.py").read_text(
        encoding="utf-8")
    assert "Kaggle's batch GPU session cap is 12.0 h" in src


# ---------------------------------------------------------------------------
# Step 4: the BOS mismatch and the bare-CDS control arm, measured with the REAL tokenizer.
#
# The measurements come from `tests/support/tokenizer_probe.py` via the session-scoped `tok_facts`
# fixture, which runs it in a SUBPROCESS. That is not a stub -- the probe loads the real cached
# DNAKmerTokenizer and really drives `encode_conditioned`; only the process boundary moved, because
# an in-process load of this remote-code tokenizer crashes pytest's own tmp_path fixture on this
# host (see tests/conftest.py for the measurement).
#
# These are the checks FakeTok cannot support at all. It emits one token per 3 bases and carries no
# special tokens, so any test written against it is blind to BOS BY CONSTRUCTION -- which is how the
# mismatch survived into a pushed kernel.
# ---------------------------------------------------------------------------


def test_the_tokenizer_is_the_real_one_with_bos_enabled(tok_facts):
    assert tok_facts["tokenizer_class"] == "DNAKmerTokenizer"
    assert tok_facts["add_bos_token"] is True
    assert tok_facts["add_eos_token"] is False
    assert tok_facts["bos_token_id"] is not None
    assert tok_facts["padding_side"] == "right"


def test_the_training_token_count_matches_the_inference_convention(tok_facts):
    """THE Arm-A blocker. generate.py:229 tokenizes every prompt with defaults and this tokenizer
    sets add_bos_token=True, so inference ALWAYS supplies a leading BOS. Trained without it, the
    model never sees the token that leads every prompt it is asked to continue.
    """
    assert tok_facts["len_ctx_default"] == 51          # 50 context tokens + BOS
    assert tok_facts["len_cds_nospecial"] == 50
    assert tok_facts["len_ctx_default"] + tok_facts["len_cds_nospecial"] == 101
    assert tok_facts["len_pair_default"] == 101        # the Kaggle-measured figure, reproduced
    assert tok_facts["len_pair_nospecial"] == 100
    # The identity that lets the fix add BOS WITHOUT moving the mask boundary.
    assert tok_facts["halves_concat_equals_whole"] is True
    assert tok_facts["cond"]["attn_row0_sum"] == 101
    assert tok_facts["cond"]["stats"]["width_tokens"] == 101


def test_exactly_one_bos_leads_every_example(tok_facts):
    assert tok_facts["pair_first_token_is_bos"] is True
    assert tok_facts["pair_bos_count"] == 1
    assert tok_facts["cond"]["all_rows_single_leading_bos"] is True
    assert tok_facts["cond"]["stats"]["n_rows_with_wrong_bos"] == 0
    assert tok_facts["cond"]["stats"]["bos_id"] == tok_facts["bos_token_id"]


def test_bos_is_masked_and_the_scored_count_is_the_cds_half(tok_facts):
    """BOS is supplied at inference, not predicted, so scoring it would teach the model to emit a
    token it is always given. Masking leaves the gradient budget per step unchanged, which is what
    keeps "matched at 6792 steps" meaning a matched amount of learning."""
    st = tok_facts["cond"]["stats"]
    assert st["bos_is_masked"] is True
    assert tok_facts["cond"]["label_col0_all_masked"] is True
    assert st["ctx_tokens_median"] == 51, "BOS + the 300 bp context are masked together"
    n = tok_facts["cond"]["n_examples"]
    assert st["scored_tokens_total"] == n * tok_facts["len_cds_nospecial"]
    assert st["context_bp"] == 300
    assert "conditioned" in st["geometry"]


def test_the_bare_cds_arm_degenerates_cleanly_at_context_zero(tok_facts):
    """`tok("")` is exactly [BOS], so context_bp=0 needs no special case and therefore adds no
    second code path to keep in sync. That was checked before the control arm relied on it."""
    assert tok_facts["empty_string_default"] == [tok_facts["bos_token_id"]]
    st = tok_facts["bare"]["stats"]
    assert st["context_bp"] == 0
    assert "bare CDS" in st["geometry"]
    assert st["ctx_tokens_median"] == 1, "only BOS is masked in the bare arm"
    assert st["n_rows_with_wrong_bos"] == 0
    assert st["width_tokens"] == tok_facts["len_cds_nospecial"] + 1
    n = tok_facts["bare"]["n_examples"]
    assert st["scored_tokens_total"] == n * tok_facts["len_cds_nospecial"]
    assert tok_facts["bare"]["label_col0_all_masked"] is True
    # Token-identical to tokenizing the bare CDS with defaults.
    assert tok_facts["bare"]["row0_equals_default_tokenization"] is True


def test_the_two_arms_score_the_same_tokens_per_example(tok_facts):
    """The matched-duration contract: conditioning changes WHAT is masked, never HOW MUCH is scored."""
    cond = tok_facts["cond"]["stats"]
    bare = tok_facts["bare"]["stats"]
    per_cond = cond["scored_tokens_total"] / tok_facts["cond"]["n_examples"]
    per_bare = bare["scored_tokens_total"] / tok_facts["bare"]["n_examples"]
    assert per_cond == per_bare == tok_facts["len_cds_nospecial"]


def test_a_missing_bos_is_REFUSED_not_silently_trained(tok_facts):
    """Non-vacuity for the BOS rail: a tokenizer that never emits BOS must be refused outright."""
    assert tok_facts["nobos_refused"] is True
    assert "exactly one BOS" in (tok_facts["nobos_message"] or "")


def test_faketok_could_not_have_caught_this(tok_facts):
    """Why the real tokenizer is load-bearing rather than a nicety."""
    assert tok_facts["faketok_len_for_600bp"] != tok_facts["len_pair_default"]


def test_the_two_training_arms_are_declared_and_differ_in_one_variable():
    """Read off the template's own declaration rather than restated here."""
    src = COND.read_text(encoding="utf-8")
    ns = {}
    tree = ast.parse(src)
    for node in tree.body:
        # SHUFFLE_SEED and ARM_CATALOGUE joined the names this must exec: TRAIN_ARMS is now a
        # selection FROM the catalogue (the chain needs to pick arms per link), so exec'ing it
        # alone raises NameError. Collecting them in source order resolves the references without
        # restating any value here, which is the whole point of reading the declaration.
        if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", "") in (
                "SHUFFLE_SEED", "ARM_CATALOGUE", "TRAIN_ARMS", "ARM_COMPARABILITY", "CONTEXT"):
            exec(compile(ast.Module(body=[node], type_ignores=[]), "<c>", "exec"), ns)
    arms = ns["TRAIN_ARMS"]
    assert len(arms) == 2, arms
    assert arms[0]["name"] == "cond" and arms[0]["context_bp"] is None
    assert arms[1]["name"] == "bare_padmasked" and arms[1]["context_bp"] == 0
    # The primary arm MUST keep the label step7_verdict grades, or a frozen bar is silently re-graded.
    assert arms[0]["score_label"] == "finetuned"
    assert arms[1]["score_label"] != "finetuned"
    assert 'summary.get("finetuned/cds")' in src
    # The catalogue may offer MORE arms than Arm A trains -- the chain's coverage control lives
    # there -- but the DEFAULT selection must stay these two, because that selection is what the
    # code-identity gate (bar AMENDMENT_7) is about.
    assert "cond_shuffled" in ns["ARM_CATALOGUE"], "the coverage control must be declared"
    assert "cond_shuffled" not in [a["name"] for a in arms], (
        "the coverage control must NOT be in the default selection; Arm A trains two arms")


def test_the_unattributable_comparison_is_named_as_such():
    """The confound the control arm exists to replace must be recorded as DO-NOT-ATTRIBUTE, so a
    later reader cannot rebuild it by differencing Arm A against the committed -0.28%."""
    src = COND.read_text(encoding="utf-8")
    ns = {}
    for node in ast.parse(src).body:
        if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", "") == "ARM_COMPARABILITY":
            exec(compile(ast.Module(body=[node], type_ignores=[]), "<c>", "exec"), ns)
    comp = ns["ARM_COMPARABILITY"]
    bad = [k for k, v in comp.items() if "DO NOT ATTRIBUTE" in v.get("status", "")]
    assert len(bad) == 1, comp.keys()
    assert "glm-cds-capacity-v1" in bad[0] and "finetuned vs" in bad[0]
    good = comp["finetuned vs finetuned_bare_padmasked"]
    assert "conditioning" in good["one_variable"]


def test_each_arm_trains_from_a_FRESH_base_model():
    """merge_and_unload folds the adapter INTO the base weights and returns that object, so reusing
    it would start the control from the first arm's trained weights -- the control would measure
    cond-then-bare and nothing downstream could see it.

    Rewritten 2026-12-12 to read the AST instead of slicing between two substrings.

    The original sliced `main_src` from "for _arm in TRAIN_ARMS:" to "step6_score" -- and the moment
    a COMMENT above the loop mentioned step6_score, the end boundary moved before the start and the
    slice became the empty string. The assertion then failed with "the base model must be re-loaded
    inside the arm loop" on code where it still was. A right verdict for a wrong reason is worse than
    a wrong verdict: it sends the reader to the loop body, which is fine, instead of to the test.
    Structural facts belong at the structure's level, where a comment cannot move them.
    """
    import ast as _a
    tree = _a.parse(COND.read_text(encoding="utf-8"))
    main_fn = next(n for n in tree.body
                   if isinstance(n, _a.FunctionDef) and n.name == "main")

    def _loops(node):
        for n in _a.walk(node):
            if isinstance(n, _a.For) and isinstance(n.iter, _a.Name) \
                    and n.iter.id == "TRAIN_ARMS":
                yield n

    loops = list(_loops(main_fn))
    assert len(loops) == 1, "expected exactly one arm loop in main(), found %d" % len(loops)
    calls = [n.func.id for n in _a.walk(loops[0])
             if isinstance(n, _a.Call) and isinstance(n.func, _a.Name)]
    assert "step4_model" in calls, (
        "the base model must be RE-LOADED inside the arm loop: merge_and_unload folds the adapter "
        "into the base weights and returns that object, so a reused model would start the control "
        "arm from the first arm's trained weights")
    assert "step5_train" in calls, "the arm loop must train"
    assert calls.index("step4_model") < calls.index("step5_train"), (
        "the fresh load must precede training, not follow it")


def test_the_fresh_base_check_is_not_vacuous():
    """It must fail on a loop that hoists the model load out, which is the bug it guards."""
    import ast as _a
    broken = _a.parse(
        "def main():\n"
        "    tok, model, dev = step4_model()\n"
        "    for _arm in TRAIN_ARMS:\n"
        "        step5_train(tok, model, dev, seqs, arm=_arm)\n")
    main_fn = next(n for n in broken.body if isinstance(n, _a.FunctionDef))
    loop = next(n for n in _a.walk(main_fn)
                if isinstance(n, _a.For) and getattr(n.iter, "id", None) == "TRAIN_ARMS")
    calls = [n.func.id for n in _a.walk(loop)
             if isinstance(n, _a.Call) and isinstance(n.func, _a.Name)]
    assert "step4_model" not in calls, (
        "the hoisted-load bug must be detectable by the same check the real test performs")
