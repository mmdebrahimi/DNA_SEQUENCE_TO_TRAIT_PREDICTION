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
