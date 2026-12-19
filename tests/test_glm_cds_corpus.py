"""The frame-aligned CDS corpus seam: `extract_cds_windows`, `kind="cds"`, and the codon-phase guard.

These pin the ONE definition that `scripts/glm_frame_headroom_probe.py::load_cds` now delegates to,
so the committed frame-headroom verdict stays reproducible, and they pin the guard that refuses a
prompt length which would silently compare two different reading frames.
"""
from __future__ import annotations

import pytest

from dna_decode.glm.corpus import extract_cds_windows, build_natural_set
from dna_decode.glm.knob_contract import validate_comparison_mode, ComparisonModeError

TAB = chr(9)
NL = chr(10)

# positions 1-9 = ATGAAATAA (plus strand); 10 = C; 11-19 = TTAGGGCAT, whose revcomp is ATGCCCTAA
GENOME = {"c1": "ATGAAATAA" + "C" + "TTAGGGCAT"}


def _gff(rows: list[tuple], tmp_path):
    out = []
    for seqid, start, end, strand, ident in rows:
        out.append(TAB.join([seqid, ".", "CDS", str(start), str(end), ".", strand, "0", f"ID={ident}"]))
    p = tmp_path / "annotations.gff3"
    p.write_text("##gff-version 3" + NL + NL.join(out) + NL, encoding="utf-8")
    return p


def test_plus_strand_cds_is_extracted_verbatim(tmp_path):
    g = _gff([("c1", 1, 9, "+", "cds1")], tmp_path)
    wins, st = extract_cds_windows(GENOME, g, min_len=9)
    assert [w.seq for w in wins] == ["ATGAAATAA"]
    assert wins[0].start == 0 and wins[0].end == 9, "0-based half-open forward coords"
    assert st.n_windows == 1 and st.n_cds_total == 1


def test_minus_strand_cds_is_reverse_complemented_so_index0_is_codon0(tmp_path):
    """The whole point of the extractor. Without the revcomp the 'CDS' is the reverse complement."""
    g = _gff([("c1", 11, 19, "-", "cds2")], tmp_path)
    wins, _ = extract_cds_windows(GENOME, g, min_len=9)
    assert [w.seq for w in wins] == ["ATGCCCTAA"]
    assert wins[0].seq[:3] == "ATG", "codon position 0 must be the start codon, not the forward slice"
    assert wins[0].seq != GENOME["c1"][10:19], "a missing revcomp would return the forward slice"


def test_joined_cds_is_dropped_and_counted_never_concatenated(tmp_path):
    """A shared ID= is the programmed-frameshift shape; a wrong join silently corrupts the frame."""
    g = _gff([("c1", 1, 3, "+", "cdsX"), ("c1", 5, 7, "+", "cdsX")], tmp_path)
    wins, st = extract_cds_windows(GENOME, g, min_len=3)
    assert wins == []
    assert st.n_skipped_joined == 2 and st.n_skipped_frame == 0


def test_length_not_divisible_by_three_is_dropped_as_frame(tmp_path):
    g = _gff([("c1", 1, 8, "+", "cds4")], tmp_path)
    wins, st = extract_cds_windows(GENOME, g, min_len=3)
    assert wins == [] and st.n_skipped_frame == 1


def test_sequences_are_upper_cased_because_load_fasta_does_not(tmp_path):
    """Relocation hazard: corpus.load_fasta does NOT upper-case; the original script's reader did."""
    g = _gff([("c1", 1, 9, "+", "cds1")], tmp_path)
    wins, _ = extract_cds_windows({"c1": GENOME["c1"].lower()}, g, min_len=9)
    assert [w.seq for w in wins] == ["ATGAAATAA"]


def test_ambiguous_bases_are_dropped_and_counted(tmp_path):
    g = _gff([("c1", 1, 9, "+", "cds1")], tmp_path)
    wins, st = extract_cds_windows({"c1": "ATGNAATAA"}, g, min_len=9)
    assert wins == [] and st.n_skipped_ambiguous == 1


def test_empty_genome_refuses(tmp_path):
    g = _gff([("c1", 1, 9, "+", "cds1")], tmp_path)
    with pytest.raises(ValueError):
        extract_cds_windows({}, g, min_len=9)


def test_as_dict_gained_the_two_cds_fields_without_losing_the_old_ones(tmp_path):
    g = _gff([("c1", 1, 9, "+", "cds1")], tmp_path)
    _, st = extract_cds_windows(GENOME, g, min_len=9)
    d = st.as_dict()
    for k in ("n_cds_total", "n_windows", "n_skipped_edge", "n_skipped_ambiguous",
              "n_overlapping_cds", "strand_counts", "n_skipped_joined", "n_skipped_frame"):
        assert k in d, k


def test_build_natural_set_no_longer_raises_on_cds(tmp_path):
    (tmp_path / "genome.fna").write_text(">c1" + NL + GENOME["c1"] + NL, encoding="utf-8")
    _gff([("c1", 1, 9, "+", "cds1")], tmp_path)
    wins, _ = build_natural_set(tmp_path, length=9, limit=None, seed=0, kind="cds")
    assert [w.seq for w in wins] == ["ATGAAATAA"]


def test_build_natural_set_still_refuses_an_unknown_kind(tmp_path):
    (tmp_path / "genome.fna").write_text(">c1" + NL + GENOME["c1"] + NL, encoding="utf-8")
    _gff([("c1", 1, 9, "+", "cds1")], tmp_path)
    with pytest.raises(ValueError, match="cds"):
        build_natural_set(tmp_path, length=9, limit=None, seed=0, kind="nonsense")


# ----------------------------------------------------------------- the codon-phase guard

def test_cds_requires_conditional():
    with pytest.raises(ComparisonModeError, match="conditional"):
        validate_comparison_mode("cds", False, context=300)


def test_cds_refuses_a_missing_context_rather_than_assuming_one():
    with pytest.raises(ComparisonModeError, match="context"):
        validate_comparison_mode("cds", True)


@pytest.mark.parametrize("ctx", [298, 299, 301, 302])
def test_cds_refuses_a_context_that_is_not_a_multiple_of_three(ctx):
    """NON-VACUITY: these are the lengths that make the continuation start mid-codon."""
    with pytest.raises(ComparisonModeError, match="multiple of 3"):
        validate_comparison_mode("cds", True, context=ctx)


@pytest.mark.parametrize("ctx", [third * 3 for third in (99, 100, 101)])
def test_cds_accepts_a_codon_aligned_context(ctx):
    assert validate_comparison_mode("cds", True, context=ctx) is None


def test_the_other_three_natural_sets_behave_exactly_as_before():
    assert validate_comparison_mode("promoter", True) is None
    for args, kw in ((("promoter", False), {}), (("genomic", True), {}),
                     (("genomic", False), {}), (("both", True), {})):
        with pytest.raises(ComparisonModeError):
            validate_comparison_mode(*args, **kw)


def test_the_probe_script_delegation_keeps_its_own_contract(tmp_path):
    """`load_cds` must still return list[str] and still raise ProbeError, or the committed
    frame-headroom verdict is no longer reproducible from its own entry point."""
    import importlib.util, sys
    spec = importlib.util.spec_from_file_location("_fhp", "scripts/glm_frame_headroom_probe.py")
    m = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = m
    spec.loader.exec_module(m)
    fna = tmp_path / "genome.fna"
    fna.write_text(">c1" + NL + GENOME["c1"] + NL, encoding="utf-8")
    g = _gff([("c1", 1, 9, "+", "cds1")], tmp_path)
    got = m.load_cds(g, fna, min_len=9)
    assert got == ["ATGAAATAA"] and all(isinstance(x, str) for x in got)
    g2 = _gff([("c1", 1, 8, "+", "cds4")], tmp_path)
    with pytest.raises(m.ProbeError):
        m.load_cds(g2, fna, min_len=9)


# ----------------------------------------------------------------- the frame-phase control

def test_frameshift1_control_preserves_composition_but_destroys_codon_register(tmp_path):
    (tmp_path / "genome.fna").write_text(">c1" + NL + GENOME["c1"] + NL, encoding="utf-8")
    _gff([("c1", 1, 9, "+", "cds1")], tmp_path)
    real, _ = build_natural_set(tmp_path, length=9, limit=None, seed=0, kind="cds")
    ctrl, _ = build_natural_set(tmp_path, length=9, limit=None, seed=0, kind="cds_frameshift1")
    assert [w.seq for w in real] == ["ATGAAATAA"]
    assert [w.seq for w in ctrl] == ["TGAAATAAA"], "rotated by exactly one base"
    assert sorted(ctrl[0].seq) == sorted(real[0].seq), "base composition identical"
    assert ctrl[0].seq[:3] != "ATG", "codon register must be destroyed"
    assert len(ctrl) == len(real) and len(ctrl[0].seq) == len(real[0].seq)


def test_the_control_is_a_distinct_corpus_not_an_alias(tmp_path):
    """NON-VACUITY: if the two kinds returned the same sequences the control would prove nothing."""
    (tmp_path / "genome.fna").write_text(">c1" + NL + GENOME["c1"] + NL, encoding="utf-8")
    _gff([("c1", 1, 9, "+", "cds1"), ("c1", 11, 19, "-", "cds2")], tmp_path)
    real, _ = build_natural_set(tmp_path, length=9, limit=None, seed=0, kind="cds")
    ctrl, _ = build_natural_set(tmp_path, length=9, limit=None, seed=0, kind="cds_frameshift1")
    assert {w.seq for w in real} != {w.seq for w in ctrl}


def test_cds_natural_set_is_truncated_to_a_fixed_codon_aligned_length(tmp_path):
    """Variable-length naturals vs fixed-length candidates would be separable on LENGTH alone."""
    long_cds = "ATG" + "AAA" * 30 + "TAA"          # 96 bp
    (tmp_path / "genome.fna").write_text(">c1" + NL + long_cds + NL, encoding="utf-8")
    _gff([("c1", 1, 96, "+", "cdsL")], tmp_path)
    wins, _ = build_natural_set(tmp_path, length=9, limit=None, seed=0, kind="cds")
    assert [len(w.seq) for w in wins] == [9], "every window must be exactly `length`"
    assert wins[0].seq == "ATGAAAAAA", "truncated from the START so index 0 stays codon 0"


def test_cds_refuses_a_length_not_divisible_by_three(tmp_path):
    (tmp_path / "genome.fna").write_text(">c1" + NL + GENOME["c1"] + NL, encoding="utf-8")
    _gff([("c1", 1, 9, "+", "cds1")], tmp_path)
    with pytest.raises(ValueError, match="divisible by 3"):
        build_natural_set(tmp_path, length=10, limit=None, seed=0, kind="cds")
