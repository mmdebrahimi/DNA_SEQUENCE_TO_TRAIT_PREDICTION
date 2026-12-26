"""Offline tests for the dependency-free bigWig reader.

The point of these is that they need NO network and NO fixture file: `build_bigwig` assembles a
complete, valid, little-endian bigWig in memory -- header, chromosome B+ tree, R-tree index and a
zlib-deflated fixedStep section -- so `RemoteBigWig` is exercised end to end through the same
`read(offset, size)` seam the real probe uses. A parser validated only against a live remote file
cannot be re-checked when that file moves.
"""

from __future__ import annotations

import math
import struct

import pytest

from dna_decode.eval.bigwig_reader import (
    BIGWIG_MAGIC,
    BTREE_MAGIC,
    RTREE_MAGIC,
    BigWigError,
    RemoteBigWig,
    _overlaps,
    decode_section,
    find_blocks,
    interval_stats,
    parse_header,
    parse_total_summary,
    read_chrom_list,
)

CHROM = "chr1"
CHROM_ID = 0
CHROM_SIZE = 248_956_422


def _fixedstep_section(chrom_start=1000, item_step=10, item_span=10, values=(1.0, 2.0, 3.0, 4.0, 5.0)):
    head = struct.pack(
        "<IIIIIBBH",
        CHROM_ID,
        chrom_start,
        chrom_start + item_step * len(values),
        item_step,
        item_span,
        3,  # fixedStep
        0,
        len(values),
    )
    return head + b"".join(struct.pack("<f", v) for v in values)


def build_bigwig(section_raw=None, compress=True):
    """Assemble a minimal but structurally valid bigWig; return (bytes, read_callable)."""
    import zlib

    section_raw = _fixedstep_section() if section_raw is None else section_raw
    section = zlib.compress(section_raw) if compress else section_raw
    uncompress_buf_size = len(section_raw) if compress else 0

    key_size = len(CHROM)
    # chrom B+ tree: 32-byte header + one leaf node (4-byte node header + one 12-byte item)
    btree = struct.pack("<IIIIQQ", BTREE_MAGIC, 1, key_size, 8, 1, 0)
    btree += struct.pack("<BBH", 1, 0, 1)
    btree += CHROM.encode() + struct.pack("<II", CHROM_ID, CHROM_SIZE)

    header_size = 64
    total_summary_offset = header_size
    chrom_tree_offset = total_summary_offset + 40
    full_data_offset = chrom_tree_offset + len(btree)
    section_offset = full_data_offset + 8  # fullDataOffset holds a u64 item count first
    index_offset = section_offset + len(section)

    total_summary = struct.pack("<Qdddd", 50, 1.0, 5.0, 150.0, 550.0)

    # The R-tree index header is EXACTLY 48 bytes: magic(4) blockSize(4) itemCount(8)
    # startChromIx(4) startBase(4) endChromIx(4) endBase(4) endFileOffset(8) itemsPerSlot(4)
    # reserved(4). `reserved` is a u32, not a u64 -- packing it as "Q" makes a 52-byte header, and
    # the node header then reads 4 bytes into the padding and decodes a garbage child count.
    rtree = struct.pack(
        "<IIQIIIIQII",
        RTREE_MAGIC,
        1,  # blockSize
        1,  # itemCount
        CHROM_ID,
        1000,
        CHROM_ID,
        1050,
        index_offset,
        1,  # itemsPerSlot
        0,  # reserved (u32)
    )
    assert len(rtree) == 48, "R-tree header must be 48 bytes, got %d" % len(rtree)
    rtree += struct.pack("<BBH", 1, 0, 1)
    rtree += struct.pack("<IIIIQQ", CHROM_ID, 1000, CHROM_ID, 1050, section_offset, len(section))

    header = struct.pack(
        "<IHHQQQHHQQIQ",
        BIGWIG_MAGIC,
        4,
        0,  # zoomLevels
        chrom_tree_offset,
        full_data_offset,
        index_offset,
        0,
        0,
        0,
        total_summary_offset,
        uncompress_buf_size,
        0,
    )

    buf = bytearray(header)
    buf += total_summary
    buf += btree
    buf += struct.pack("<Q", 5)  # item count at fullDataOffset
    buf += section
    buf += rtree
    blob = bytes(buf)

    def read(offset, size):
        return blob[offset : offset + size]

    return blob, read


# --- header / magic ------------------------------------------------------------------


def test_header_round_trips_through_the_builder():
    _blob, read = build_bigwig()
    h = parse_header(read(0, 64))
    assert h["endian"] == "<"
    assert h["version"] == 4
    assert h["zoom_levels"] == 0
    assert h["uncompress_buf_size"] > 0


def test_a_big_endian_magic_is_detected_not_refused():
    """Endianness is DETECTED from the magic. A big-endian bigWig is valid and must parse."""
    be = struct.pack(
        ">IHHQQQHHQQIQ", BIGWIG_MAGIC, 4, 0, 1, 2, 3, 0, 0, 0, 0, 0, 0
    )
    assert parse_header(be)["endian"] == ">"


def test_a_non_bigwig_magic_is_refused_and_names_what_it_saw():
    with pytest.raises(BigWigError, match="not a bigWig"):
        parse_header(b"\x00" * 64)


def test_a_truncated_header_is_refused_rather_than_padded():
    with pytest.raises(BigWigError, match="header needs"):
        parse_header(b"&\xfc\x8f\x88" + b"\x00" * 10)


def test_total_summary_reports_mean_and_does_not_divide_by_a_zero_count():
    buf = struct.pack("<Qdddd", 0, 0.0, 0.0, 0.0, 0.0)
    assert parse_total_summary(buf, "<")["mean"] is None
    buf = struct.pack("<Qdddd", 50, 1.0, 5.0, 150.0, 550.0)
    assert parse_total_summary(buf, "<")["mean"] == pytest.approx(3.0)


# --- chromosome B+ tree -------------------------------------------------------------


def test_chrom_list_resolves_the_name_to_its_id_and_size():
    _blob, read = build_bigwig()
    chroms = read_chrom_list(read, parse_header(read(0, 64))["chrom_tree_offset"], "<")
    assert chroms == {CHROM: {"id": CHROM_ID, "size": CHROM_SIZE}}


def test_a_wrong_chrom_tree_magic_is_refused():
    _blob, read = build_bigwig()
    with pytest.raises(BigWigError, match="chrom tree magic"):
        read_chrom_list(read, 0, "<")  # offset 0 is the file header, not the tree


# --- R-tree -------------------------------------------------------------------------


def test_find_blocks_locates_the_single_leaf_block():
    _blob, read = build_bigwig()
    h = parse_header(read(0, 64))
    blocks = find_blocks(read, h["full_index_offset"], "<", CHROM_ID, 1000, 1050)
    assert len(blocks) == 1 and blocks[0]["size"] > 0


def test_find_blocks_returns_nothing_for_a_non_overlapping_window():
    _blob, read = build_bigwig()
    h = parse_header(read(0, 64))
    assert find_blocks(read, h["full_index_offset"], "<", CHROM_ID, 500_000, 500_100) == []


def test_find_blocks_refuses_a_reversed_window():
    _blob, read = build_bigwig()
    h = parse_header(read(0, 64))
    with pytest.raises(ValueError, match="start must be <"):
        find_blocks(read, h["full_index_offset"], "<", CHROM_ID, 1050, 1000)


def test_overlap_is_chromosome_aware_not_base_only():
    """A span ending on chr1 must not match a window on chr2 merely because the bases overlap.

    Comparing bases alone is the standard way to wrongly drop or admit blocks at a chromosome
    boundary, so the (chrom, base) pair comparison is pinned here directly.
    """
    # item spans chrom 0 base 900 .. chrom 0 base 1100
    assert _overlaps(0, 900, 0, 1100, 0, 1000, 1010) is True
    # same bases, but the query is on chrom 1
    assert _overlaps(0, 900, 0, 1100, 1, 1000, 1010) is False
    # item spans across the boundary chrom0:900 -> chrom1:50, query chrom1:0-10 overlaps
    assert _overlaps(0, 900, 1, 50, 1, 0, 10) is True


# --- section decoding ---------------------------------------------------------------


def test_fixedstep_decodes_to_evenly_spaced_intervals():
    out = decode_section(_fixedstep_section(), "<", 0)
    assert out[0] == (1000, 1010, pytest.approx(1.0))
    assert out[-1] == (1040, 1050, pytest.approx(5.0))
    assert len(out) == 5


def test_bedgraph_and_varstep_both_decode():
    bed = struct.pack("<IIIIIBBH", CHROM_ID, 0, 0, 0, 0, 1, 0, 2)
    bed += struct.pack("<IIf", 10, 20, 1.5) + struct.pack("<IIf", 30, 40, 2.5)
    assert decode_section(bed, "<", 0) == [
        (10, 20, pytest.approx(1.5)),
        (30, 40, pytest.approx(2.5)),
    ]

    var = struct.pack("<IIIIIBBH", CHROM_ID, 0, 0, 0, 5, 2, 0, 2)
    var += struct.pack("<If", 100, 3.0) + struct.pack("<If", 200, 4.0)
    assert decode_section(var, "<", 0) == [
        (100, 105, pytest.approx(3.0)),
        (200, 205, pytest.approx(4.0)),
    ]


def test_an_unknown_section_type_is_refused_rather_than_guessed():
    bad = struct.pack("<IIIIIBBH", CHROM_ID, 0, 0, 0, 0, 9, 0, 0)
    with pytest.raises(BigWigError, match="unknown bigWig section type 9"):
        decode_section(bad, "<", 0)


def test_a_section_that_does_not_inflate_is_refused():
    with pytest.raises(BigWigError, match="failed to inflate"):
        decode_section(b"not zlib at all", "<", 128)


def test_a_truncated_body_is_refused_rather_than_silently_short():
    short = struct.pack("<IIIIIBBH", CHROM_ID, 1000, 1050, 10, 10, 3, 0, 5) + struct.pack("<f", 1.0)
    with pytest.raises(BigWigError, match="fixedStep body needs"):
        decode_section(short, "<", 0)


# --- interval stats -----------------------------------------------------------------


def test_mean_is_coverage_weighted_across_partially_covered_intervals():
    intervals = [(1000, 1010, 1.0), (1010, 1020, 2.0)]
    stats = interval_stats(intervals, 1005, 1015)
    assert stats["covered_bases"] == 10
    assert stats["mean"] == pytest.approx(1.5)


def test_no_data_returns_mean_none_and_never_zero():
    """`None` and `0.0` are different facts and conflating them is this arm's whole failure mode."""
    stats = interval_stats([(1000, 1010, 5.0)], 50_000, 50_100)
    assert stats["covered_bases"] == 0
    assert stats["mean"] is None
    assert stats["window_bases"] == 100


def test_a_genuine_zero_signal_window_reports_mean_zero_not_none():
    stats = interval_stats([(1000, 1010, 0.0)], 1000, 1010)
    assert stats["covered_bases"] == 10
    assert stats["mean"] == 0.0


def test_nan_values_are_skipped_and_do_not_poison_the_mean():
    intervals = [(1000, 1010, 2.0), (1010, 1020, float("nan"))]
    stats = interval_stats(intervals, 1000, 1020)
    assert stats["covered_bases"] == 10
    assert stats["mean"] == pytest.approx(2.0)
    assert not math.isnan(stats["mean"])


def test_sd_is_zero_on_a_constant_window_and_positive_otherwise():
    flat = interval_stats([(0, 100, 3.0)], 0, 100)
    assert flat["sd"] == pytest.approx(0.0)
    varied = interval_stats([(0, 50, 1.0), (50, 100, 5.0)], 0, 100)
    assert varied["sd"] > 0


# --- end to end ---------------------------------------------------------------------


def test_remote_bigwig_queries_the_synthetic_file_end_to_end():
    _blob, read = build_bigwig()
    bw = RemoteBigWig(read)
    assert bw.chroms[CHROM]["id"] == CHROM_ID
    assert bw.total_summary["valid_count"] == 50

    stats = bw.query(CHROM, 1000, 1050)
    assert stats["n_blocks"] == 1
    assert stats["covered_bases"] == 50
    assert stats["mean"] == pytest.approx(3.0)
    assert stats["sd"] > 0


def test_an_uncompressed_file_also_queries_end_to_end():
    _blob, read = build_bigwig(compress=False)
    assert RemoteBigWig(read).query(CHROM, 1000, 1050)["mean"] == pytest.approx(3.0)


def test_an_unknown_chromosome_raises_instead_of_reading_as_empty_signal():
    """The expensive failure: a naming mismatch must not look like a locus with no signal."""
    _blob, read = build_bigwig()
    bw = RemoteBigWig(read)
    with pytest.raises(BigWigError, match="not in this file"):
        bw.query("1", 1000, 1050)


def test_a_window_with_no_blocks_reports_zero_coverage_and_a_none_mean():
    _blob, read = build_bigwig()
    stats = RemoteBigWig(read).query(CHROM, 900_000, 900_100)
    assert stats["n_blocks"] == 0
    assert stats["covered_bases"] == 0
    assert stats["mean"] is None


def test_read_must_be_callable():
    with pytest.raises(TypeError, match="read must be callable"):
        RemoteBigWig(b"not a callable")
