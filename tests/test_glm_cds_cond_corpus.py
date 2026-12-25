"""`build_conditioned_cds_pairs` — the training-side half of the conditioned comparison.

The arm's whole claim is that ONLY conditioning moved, so these tests pin the two things that could
silently break that claim: the prompt must come from the same `window_context` the SCORING path uses,
and a window whose context runs off the contig must be SKIPPED AND COUNTED rather than truncated. A
truncated prompt changes the pair geometry without changing anything observable downstream.
"""
from __future__ import annotations
import re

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
#: SEEDS was REMOVED 2026-12-25. It is not geometry -- it is the SCORING-seed set, and
#: user-ratified amendment 12 FREEZES a design that uses a deliberately NON-DEFAULT one ("the
#: first 45 primes greater than 19, DISJOINT from the published 7/11/13/17/19 by construction").
#: Demanding equality with the comparator's literal therefore contradicted a ratified decision,
#: and the test had been red on that contradiction since 2026-12-15. It is replaced below by two
#: NARROWER checks rather than deleted: the asymmetry must be the ratified one, and the value a
#: run actually USED must stay resolvable. Comparing DEFAULTS alone would have been the wrong
#: repair -- every live run overrides this knob, so default parity would read as coverage while
#: verifying nothing about any run. The other 17 knobs are unchanged and stay frozen.
FROZEN_KNOBS = ("MODEL_ID", "LENGTH", "CONTEXT", "MIN_CDS_LEN", "N_GEN", "LIMIT_NATURAL", "BINS",
                "MODES", "PRIMARY_MODE", "LORA", "EPOCHS", "LR", "PROMOTER_ARM_GAP",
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


def test_the_seed_set_is_a_RATIFIED_per_run_parameter_not_frozen_geometry():
    """Replaces SEEDS' membership in FROZEN_KNOBS. Asserts the asymmetry is the RATIFIED one."""
    base_src = _BASE_T.read_text(encoding="utf-8")
    cond_src = _COND_T.read_text(encoding="utf-8")

    # The comparator is a hard literal and must stay one: it has no override to be given.
    assert _consts(_BASE_T)["SEEDS"] == [7, 11, 13, 17, 19]
    assert "CDS_SEEDS" not in base_src, (
        "the comparator template acquired a CDS_SEEDS override. Then BOTH arms are configurable "
        "and 'the published five' is no longer pinned anywhere.")

    # The conditioned side must BE configurable -- amendment 12's design cannot run otherwise.
    m = re.search(r'SEED_LIST\s*=\s*os\.environ\.get\(\s*"CDS_SEEDS"\s*,\s*"([^"]*)"', cond_src)
    assert m, (
        "the conditioned template no longer derives its seeds from CDS_SEEDS. User-ratified "
        "amendment 12 freezes a 45-seed design, which that template cannot express without it.")

    # UNCONFIGURED, the two must still agree -- that is the part of 'same geometry' that survives.
    assert [int(x) for x in m.group(1).split(",") if x.strip()] == [7, 11, 13, 17, 19], (
        "the conditioned template's CDS_SEEDS DEFAULT drifted from the comparator's literal. The "
        "override is ratified; a different DEFAULT is not -- it would silently change what an "
        "unconfigured run means.")

    # And the override must be RATIFIED, not merely present. This is what distinguishes a decided
    # capability from drift, and it is the whole reason SEEDS left FROZEN_KNOBS.
    amd = _ROOT / "wiki" / "glm_cds_cond_arm_b_bar_amendment12_2026-12-15.json"
    assert amd.is_file(), "amendment 12 is the ratification this exemption rests on; it is absent"
    assert "first 45 primes greater than 19" in amd.read_text(encoding="utf-8"), (
        "amendment 12 no longer specifies the non-default seed set, so nothing ratifies the "
        "override and SEEDS should go back into FROZEN_KNOBS")


def test_the_seed_set_a_RUN_USED_is_resolvable_from_its_pinned_kernel():
    """Pin the value the run USED, not the default it declares.

    The run ledger carries no seed field, so the audit path is slug -> kernel -> pinned bytes ->
    baked CDS_SEEDS default. That path must stay intact, or the seeds a published number rests on
    become unrecoverable. Adding a seed field to the ledger would duplicate the kernel source and
    could disagree with it; resolving THROUGH the pin cannot.
    """
    import json
    led = json.loads((_ROOT / "wiki" / "kaggle_run_ledger.json").read_text(encoding="utf-8"))
    runs = led["runs"] if isinstance(led, dict) and "runs" in led else led
    resolved = {}
    for r in runs:
        kern = r.get("kernel") or ""
        f = _ROOT / "scripts" / "kaggle" / kern if kern else None
        if not kern or f is None or not f.is_file():
            continue
        m = re.search(r'os\.environ\.get\(\s*"CDS_SEEDS"\s*,\s*"([^"]*)"', f.read_text(encoding="utf-8"))
        if not m:
            continue
        seeds = [int(x) for x in m.group(1).split(",") if x.strip()]
        assert seeds and len(set(seeds)) == len(seeds), (
            "run %s resolves to an empty or duplicated seed list %r -- a duplicate scores the same "
            "deterministic cell twice and inflates n" % (r.get("slug"), m.group(1)))
        resolved[r.get("slug")] = seeds
    assert resolved, (
        "NO run in the ledger resolved a seed list through its kernel, so this check examined "
        "nothing. Either the `kernel` field stopped naming files on disk or the baked CDS_SEEDS "
        "line changed shape -- in both cases the audit path is broken, which is the point.")


def test_the_drift_test_is_not_vacuous():
    """It must actually be reading values, and they must be the real geometry."""
    base = _consts(_BASE_T)
    assert base["CONTEXT"] == 300 and base["LENGTH"] == 300 and base["SEEDS"] == [7, 11, 13, 17, 19]
    assert base["PRIMARY_MODE"] == "codon"
    assert len(FROZEN_KNOBS) >= 15


def test_max_seq_and_step_cap_are_MEASURED_not_guessed():
    """Retargeted 2026-12-12, and deliberately not weakened.

    This test used to require both constants be None, on the reasoning that an unset value cannot be
    a guess. That was right while nothing had measured them. The sizing probe has now measured the
    token geometry (tokens_min == tokens_max == 101, zero spread, reproduced locally on an
    11,884-pair corpus), so requiring None would force the kernel to keep refusing against a
    measurement that exists -- the test would be enforcing ignorance.

    The guard it is replaced with is stricter in the direction that matters: a SET value must equal
    the measured token length exactly, and the source must name where the number came from. A bare
    number with no provenance still fails, which is the case the original test existed to catch.
    """
    cond = _consts(_COND_T)
    src = _COND_T.read_text(encoding="utf-8")

    assert cond["MAX_SEQ"] == 101, (
        "MAX_SEQ must equal the probe's measured tokens_max (101) exactly. Headroom is NOT free "
        "here: MAX_SEQ is only the truncation-refusal threshold and never the padded width, so a "
        "larger value lets a drifted geometry train silently instead of refusing.")
    assert "sizing probe" in src and "tokens_max" in src.replace("tokens_min", ""), (
        "the MAX_SEQ provenance comment must name the measurement it came from")

    # STEP_CAP is the comparator's optimizer-step count -- the matched-duration contract, not a
    # tuning knob. It is shared by BOTH training arms, which is what duration-matches the control.
    assert cond["STEP_CAP"] == 6792, "STEP_CAP must be the comparator's 6792 for a matched contrast"
    assert "comparator" in src


def test_the_max_seq_provenance_guard_is_not_vacuous():
    """A provenance check that passes on a bare number would be theatre."""
    src = _COND_T.read_text(encoding="utf-8")
    i = src.index("MAX_SEQ = 101")
    preamble = src[max(0, i - 1200):i]
    assert "sizing probe" in preamble, (
        "the provenance words must sit in the comment block ABOVE the assignment, not merely "
        "somewhere in a 900-line file")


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


# ---------------------------------------------------------------------------
# Step 1 of the dry-run-harness plan: manifest geometry, the frame-sanity rail, and the
# corpus-bytes invariant. These are the helpers the three forked kernel templates now call
# instead of each computing their own -- see the module comment in `corpus.py` for the four
# Kaggle runs that paid for them.
# ---------------------------------------------------------------------------
import io as _io
import json as _json

import pytest as _pytest

from dna_decode.glm.corpus import (
    assert_manifest_matches_corpus,
    corpus_content_bytes,
    corpus_geometry,
    frame_sanity,
)


def _synthetic_pairs(n, *, context, length, seed=7):
    """`n` pairs whose CDS half begins with ATG BY CONSTRUCTION."""
    import random
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        ctx = "".join(rng.choice("ACGT") for _ in range(context))
        cds = "ATG" + "".join(rng.choice("ACGT") for _ in range(length - 3))
        out.append(ctx + cds)
    return out


def test_cds_offset_is_derived_not_passed_in():
    """Bare geometry offsets at 0, conditioned at context_bp -- read from the helper's OWN output.

    Asserting against a literal would re-encode the very constant the forked templates got wrong.
    """
    bare = corpus_geometry(context_bp=0, length_bp=300)
    cond = corpus_geometry(context_bp=300, length_bp=300)
    assert bare["cds_offset"] == 0
    assert bare["pair_bp"] == bare["length_bp"]
    assert bare["conditioned"] is False
    assert cond["cds_offset"] == cond["context_bp"]
    assert cond["pair_bp"] == cond["context_bp"] + cond["length_bp"]
    assert cond["conditioned"] is True
    # The layout STRING must differ, because it is what a human reads off the manifest.
    assert bare["layout"] != cond["layout"]
    assert "index 0" in bare["layout"]
    assert "CONTEXT" in cond["layout"]


def test_corpus_geometry_refuses_nonsense():
    with _pytest.raises(ValueError):
        corpus_geometry(context_bp=-3, length_bp=300)
    with _pytest.raises(ValueError):
        corpus_geometry(context_bp=300, length_bp=0)


def test_frame_sanity_reproduces_the_historical_offset_defect():
    """1.0 at the context offset, ~1/64 at index 0 -- the instance-2 signature, both directions."""
    pairs = _synthetic_pairs(600, context=300, length=300)
    good = frame_sanity(pairs, cds_offset=300)
    bad = frame_sanity(pairs, cds_offset=0)
    assert good["fraction_starting_with_ATG"] == 1.0
    assert good["n_starting_with_ATG"] == 600
    assert good["n_sequences_checked"] == 600
    # The real Kaggle run reported 0.014 against the comparator's 0.807. Anything at the chance
    # rate is the wrong-offset reading; bound it generously so the test is about the REGIME.
    assert bad["fraction_starting_with_ATG"] < 0.10, bad
    assert good["measured_at_index"] == 300
    assert bad["measured_at_index"] == 0


def test_frame_sanity_requires_the_offset_as_a_keyword():
    """A positional or defaulted offset is how instance 2 and instance 3 both happened."""
    pairs = _synthetic_pairs(10, context=300, length=300)
    with _pytest.raises(TypeError):
        frame_sanity(pairs)          # no default
    with _pytest.raises(TypeError):
        frame_sanity(pairs, 300)     # not positional


def test_corpus_content_bytes_is_identical_under_lf_and_crlf(tmp_path):
    """A Windows dry-run must not disagree with a Linux Kaggle run about corpus size."""
    seqs = _synthetic_pairs(50, context=30, length=30)
    lf = tmp_path / "lf.txt"
    crlf = tmp_path / "crlf.txt"
    with _io.open(lf, "w", encoding="utf-8", newline="\n") as fh:
        for s in seqs:
            fh.write(s + "\n")
    with _io.open(crlf, "w", encoding="utf-8", newline="\r\n") as fh:
        for s in seqs:
            fh.write(s + "\n")
    assert lf.stat().st_size != crlf.stat().st_size      # the files really do differ on disk
    assert corpus_content_bytes(lf) == corpus_content_bytes(crlf) == 50 * 60


def test_assert_manifest_matches_corpus_catches_the_committed_mismatch(tmp_path):
    """The real defect, at scale: n*length on a corpus of n*(context+length)-long rows.

    The committed artifact reports corpus_bp 17,657,400 for a 35,373,658-byte file
    (58,858 rows x 601 bytes incl. newline => 35,314,800 content bytes). 17,657,400 is
    58,858 x 300 -- the bare-CDS comparator's formula. Exactly half. Reproduced here at
    tractable size with the identical arithmetic error.
    """
    n, context, length = 200, 300, 300
    seqs = _synthetic_pairs(n, context=context, length=length)
    corpus = tmp_path / "corpus.txt"
    with _io.open(corpus, "w", encoding="utf-8", newline="\n") as fh:
        for s in seqs:
            fh.write(s + "\n")

    geo = corpus_geometry(context_bp=context, length_bp=length)
    wrong = {"geometry": geo, "corpus_bp": n * length}             # the inherited formula
    right = {"geometry": geo, "corpus_bp": n * geo["pair_bp"]}     # derived from geometry

    with _pytest.raises(ValueError) as ei:
        assert_manifest_matches_corpus(wrong, corpus)
    msg = str(ei.value)
    assert "MISMATCH" in msg
    assert f"{n * length:,}" in msg and f"{n * geo['pair_bp']:,}" in msg

    ok = assert_manifest_matches_corpus(right, corpus)
    assert ok["agrees"] is True
    assert ok["corpus_bp_actual"] == n * (context + length)

    # And the real committed numbers reconcile under the same arithmetic.
    assert 58_858 * 300 == 17_657_400
    assert 58_858 * 601 == 35_373_658
    assert 35_373_658 - 58_858 == 58_858 * 600


def test_assert_manifest_matches_corpus_refuses_a_manifest_with_no_corpus_bp(tmp_path):
    corpus = tmp_path / "c.txt"
    corpus.write_text("ACGT\n", encoding="utf-8")
    with _pytest.raises(ValueError, match="no 'corpus_bp'"):
        assert_manifest_matches_corpus({"geometry": {}}, corpus)


def test_build_conditioned_cds_pairs_reports_its_own_offset():
    """The code that CREATES the layout is the code that REPORTS it."""
    from dna_decode.glm.corpus import UpstreamWindow, build_conditioned_cds_pairs
    import random
    rng = random.Random(3)
    contig = "".join(rng.choice("ACGT") for _ in range(5000))
    genome = {"c1": contig}
    windows = [
        UpstreamWindow(gene_id="g1", seqid="c1", strand="+",
                       start=1000, end=1600, seq=contig[1000:1600])
    ]
    pairs, stats = build_conditioned_cds_pairs(genome, windows, context=300, length=300)
    assert stats["cds_offset"] == stats["context_bp"] == 300
    assert corpus_geometry(context_bp=stats["context_bp"],
                           length_bp=stats["length_bp"])["cds_offset"] == stats["cds_offset"]
