"""Dependency-free bigWig reader over an injectable byte-range seam.

WHY THIS EXISTS. The regulatory arm needs to know how many independent observations a locus
actually carries on a real multi-biosample substrate (`rows per locus` against the acceptance bar's
frozen `minimum_rows_per_locus`). The only existing ENCODE signal reader here
(`scripts/kaggle/encode_h3k27ac_signal_probe.py`) queries through `pyBigWig`, and **pyBigWig cannot
be built on this host** -- its `setup.py` shells out for link flags, gets `None`, and dies on
`'NoneType' object has no attribute 'split'`. Downloading the tracks instead is not an option
either: the curated 30-track manifest is 25.2 GB against 59 GB free on C:.

So this module parses the bigWig container itself, using nothing but the standard library, and it
reads through a **seam** rather than a socket:

    read(offset: int, size: int) -> bytes

Every function here is pure with respect to that callable, which is what makes the format logic
testable with no network and no fixture file: a test passes a closure over an in-memory `bytes`.
`scripts/encode_rows_per_locus_probe.py` supplies an HTTP-range implementation of the same seam.

SCOPE, stated because a partial parser that looks complete is the hazard. This reads the header,
the total-summary block, the chromosome B+ tree and the R-tree index, and decodes the three bigWig
section encodings (bedGraph / varStep / fixedStep) plus zoom records. It does NOT write bigWig, does
NOT handle bigBed, and does NOT implement the full zoom-level selection policy a viewer would need.
Format reference: Kent et al. 2010, `bbiFile.h` / `bwgInternal.h` in the UCSC source tree.
"""

from __future__ import annotations

import struct
import zlib

BIGWIG_MAGIC = 0x888FFC26
BTREE_MAGIC = 0x78CA8C91
RTREE_MAGIC = 0x2468ACE0

HEADER_SIZE = 64
ZOOM_HEADER_SIZE = 24
TOTAL_SUMMARY_SIZE = 40
RTREE_HEADER_SIZE = 48
SECTION_HEADER_SIZE = 24
ZOOM_RECORD_SIZE = 32

# A leaf block in a dense signal track is normally tens of KiB. A block far above that is either a
# pathological file or a mis-parsed offset, and fetching it would turn a bounded probe into a
# download. Refuse instead of silently pulling it.
MAX_BLOCK_BYTES = 8 * 1024 * 1024

SECTION_BEDGRAPH = 1
SECTION_VARSTEP = 2
SECTION_FIXEDSTEP = 3


class BigWigError(RuntimeError):
    """The container could not be parsed, or a parsed value is not usable."""


def _endian_prefix(buf: bytes) -> str:
    """Return the struct prefix the file's own magic implies.

    bigWig is written in the producing machine's byte order and the magic is the discriminator, so
    endianness is DETECTED, never assumed. Everything downstream threads this prefix.
    """
    if len(buf) < 4:
        raise BigWigError("need at least 4 bytes to read the magic, got %d" % len(buf))
    if struct.unpack("<I", buf[:4])[0] == BIGWIG_MAGIC:
        return "<"
    if struct.unpack(">I", buf[:4])[0] == BIGWIG_MAGIC:
        return ">"
    raise BigWigError(
        "not a bigWig: magic is 0x%08X little-endian, expected 0x%08X"
        % (struct.unpack("<I", buf[:4])[0], BIGWIG_MAGIC)
    )


def parse_header(buf: bytes) -> dict:
    """Parse the 64-byte bigWig header from `buf` (which must start at file offset 0)."""
    if len(buf) < HEADER_SIZE:
        raise BigWigError("header needs %d bytes, got %d" % (HEADER_SIZE, len(buf)))
    e = _endian_prefix(buf)
    (
        _magic,
        version,
        zoom_levels,
        chrom_tree_offset,
        full_data_offset,
        full_index_offset,
        field_count,
        defined_field_count,
        autosql_offset,
        total_summary_offset,
        uncompress_buf_size,
        _reserved,
    ) = struct.unpack(e + "IHHQQQHHQQIQ", buf[:HEADER_SIZE])
    return {
        "endian": e,
        "version": version,
        "zoom_levels": zoom_levels,
        "chrom_tree_offset": chrom_tree_offset,
        "full_data_offset": full_data_offset,
        "full_index_offset": full_index_offset,
        "field_count": field_count,
        "defined_field_count": defined_field_count,
        "autosql_offset": autosql_offset,
        "total_summary_offset": total_summary_offset,
        "uncompress_buf_size": uncompress_buf_size,
    }


def parse_zoom_headers(buf: bytes, endian: str, zoom_levels: int) -> list[dict]:
    """Parse `zoom_levels` 24-byte zoom headers from `buf` (starting at file offset 64)."""
    need = zoom_levels * ZOOM_HEADER_SIZE
    if len(buf) < need:
        raise BigWigError("zoom headers need %d bytes, got %d" % (need, len(buf)))
    out = []
    for i in range(zoom_levels):
        chunk = buf[i * ZOOM_HEADER_SIZE : (i + 1) * ZOOM_HEADER_SIZE]
        reduction, _res, data_offset, index_offset = struct.unpack(endian + "IIQQ", chunk)
        out.append(
            {
                "reduction_level": reduction,
                "data_offset": data_offset,
                "index_offset": index_offset,
            }
        )
    return out


def parse_total_summary(buf: bytes, endian: str) -> dict:
    """Parse the 40-byte total-summary block.

    `valid_count` is the number of bases carrying data in the WHOLE file, which is the cheapest
    honest answer to "does this track have signal at all" -- one range request, no index walk.
    """
    if len(buf) < TOTAL_SUMMARY_SIZE:
        raise BigWigError(
            "total summary needs %d bytes, got %d" % (TOTAL_SUMMARY_SIZE, len(buf))
        )
    valid_count, min_val, max_val, sum_data, sum_squares = struct.unpack(
        endian + "Qdddd", buf[:TOTAL_SUMMARY_SIZE]
    )
    mean = (sum_data / valid_count) if valid_count else None
    return {
        "valid_count": valid_count,
        "min": min_val,
        "max": max_val,
        "sum_data": sum_data,
        "sum_squares": sum_squares,
        "mean": mean,
    }


def read_chrom_list(read, chrom_tree_offset: int, endian: str) -> dict:
    """Walk the chromosome B+ tree and return {name: {"id", "size"}}.

    Traversal is iterative over an explicit stack rather than recursive: a corrupt or hostile
    `child_offset` could otherwise drive unbounded recursion, and this parser runs against remote
    bytes nobody here controls.
    """
    head = read(chrom_tree_offset, 32)
    if len(head) < 32:
        raise BigWigError("chrom B+ tree header truncated")
    magic, _block_size, key_size, val_size, _item_count, _res = struct.unpack(
        endian + "IIIIQQ", head[:32]
    )
    if magic != BTREE_MAGIC:
        raise BigWigError(
            "chrom tree magic 0x%08X, expected 0x%08X" % (magic, BTREE_MAGIC)
        )
    if val_size != 8:
        raise BigWigError("unexpected chrom B+ tree val_size %d (expected 8)" % val_size)

    chroms: dict[str, dict] = {}
    stack = [chrom_tree_offset + 32]
    seen: set[int] = set()
    while stack:
        node_offset = stack.pop()
        if node_offset in seen:
            raise BigWigError("chrom B+ tree has a cycle at offset %d" % node_offset)
        seen.add(node_offset)

        node_head = read(node_offset, 4)
        if len(node_head) < 4:
            raise BigWigError("chrom B+ tree node truncated at %d" % node_offset)
        is_leaf, _res, count = struct.unpack(endian + "BBH", node_head)
        item_size = key_size + (val_size if is_leaf else 8)
        body = read(node_offset + 4, count * item_size)
        if len(body) < count * item_size:
            raise BigWigError("chrom B+ tree node body truncated at %d" % node_offset)

        for i in range(count):
            item = body[i * item_size : (i + 1) * item_size]
            raw_key = item[:key_size]
            name = raw_key.split(b"\x00", 1)[0].decode("utf-8", "replace")
            if is_leaf:
                chrom_id, chrom_size = struct.unpack(endian + "II", item[key_size:])
                chroms[name] = {"id": chrom_id, "size": chrom_size}
            else:
                (child_offset,) = struct.unpack(endian + "Q", item[key_size:])
                stack.append(child_offset)
    return chroms


def _overlaps(
    start_chrom: int,
    start_base: int,
    end_chrom: int,
    end_base: int,
    chrom_id: int,
    start: int,
    end: int,
) -> bool:
    """Does an R-tree item's (chrom, base) span intersect [start, end) on `chrom_id`?

    R-tree spans are chromosome-aware: an item may begin on one chromosome and end on a later one,
    so this is a comparison of (chrom, base) PAIRS, not of bases. Comparing bases alone is the
    classic way to drop blocks at chromosome boundaries.
    """
    if (end_chrom, end_base) <= (chrom_id, start):
        return False
    if (start_chrom, start_base) >= (chrom_id, end):
        return False
    return True


def find_blocks(read, index_offset: int, endian: str, chrom_id: int, start: int, end: int) -> list[dict]:
    """Return the data blocks whose span overlaps [start, end) on `chrom_id`.

    Iterative for the same reason `read_chrom_list` is, and it de-duplicates by (offset, size)
    because a block legitimately reachable from two parents must not be fetched or counted twice.
    """
    if start >= end:
        raise ValueError("start must be < end, got %d >= %d" % (start, end))
    head = read(index_offset, RTREE_HEADER_SIZE)
    if len(head) < RTREE_HEADER_SIZE:
        raise BigWigError("R-tree header truncated")
    magic = struct.unpack(endian + "I", head[:4])[0]
    if magic != RTREE_MAGIC:
        raise BigWigError("R-tree magic 0x%08X, expected 0x%08X" % (magic, RTREE_MAGIC))

    blocks: list[dict] = []
    found: set[tuple[int, int]] = set()
    stack = [index_offset + RTREE_HEADER_SIZE]
    seen: set[int] = set()
    while stack:
        node_offset = stack.pop()
        if node_offset in seen:
            raise BigWigError("R-tree has a cycle at offset %d" % node_offset)
        seen.add(node_offset)

        node_head = read(node_offset, 4)
        if len(node_head) < 4:
            raise BigWigError("R-tree node truncated at %d" % node_offset)
        is_leaf, _res, count = struct.unpack(endian + "BBH", node_head)
        item_size = 32 if is_leaf else 24
        body = read(node_offset + 4, count * item_size)
        if len(body) < count * item_size:
            raise BigWigError("R-tree node body truncated at %d" % node_offset)

        for i in range(count):
            item = body[i * item_size : (i + 1) * item_size]
            s_chrom, s_base, e_chrom, e_base = struct.unpack(endian + "IIII", item[:16])
            if not _overlaps(s_chrom, s_base, e_chrom, e_base, chrom_id, start, end):
                continue
            if is_leaf:
                data_offset, data_size = struct.unpack(endian + "QQ", item[16:32])
                key = (data_offset, data_size)
                if key in found:
                    continue
                found.add(key)
                blocks.append({"offset": data_offset, "size": data_size})
            else:
                (child_offset,) = struct.unpack(endian + "Q", item[16:24])
                stack.append(child_offset)
    return blocks


def decode_section(raw: bytes, endian: str, uncompress_buf_size: int) -> list[tuple[int, int, float]]:
    """Decode one bigWig data section into [(start, end, value), ...].

    A non-zero `uncompress_buf_size` in the header means every section is zlib-deflated.
    """
    if uncompress_buf_size:
        try:
            raw = zlib.decompress(raw)
        except zlib.error as exc:
            raise BigWigError("section failed to inflate: %s" % exc) from exc
    if len(raw) < SECTION_HEADER_SIZE:
        raise BigWigError("section header needs %d bytes, got %d" % (SECTION_HEADER_SIZE, len(raw)))
    (
        _chrom_id,
        chrom_start,
        _chrom_end,
        item_step,
        item_span,
        section_type,
        _res,
        item_count,
    ) = struct.unpack(endian + "IIIIIBBH", raw[:SECTION_HEADER_SIZE])

    body = raw[SECTION_HEADER_SIZE:]
    out: list[tuple[int, int, float]] = []
    if section_type == SECTION_BEDGRAPH:
        need = item_count * 12
        if len(body) < need:
            raise BigWigError("bedGraph body needs %d bytes, got %d" % (need, len(body)))
        for i in range(item_count):
            s, e, v = struct.unpack(endian + "IIf", body[i * 12 : (i + 1) * 12])
            out.append((s, e, v))
    elif section_type == SECTION_VARSTEP:
        need = item_count * 8
        if len(body) < need:
            raise BigWigError("varStep body needs %d bytes, got %d" % (need, len(body)))
        for i in range(item_count):
            s, v = struct.unpack(endian + "If", body[i * 8 : (i + 1) * 8])
            out.append((s, s + item_span, v))
    elif section_type == SECTION_FIXEDSTEP:
        need = item_count * 4
        if len(body) < need:
            raise BigWigError("fixedStep body needs %d bytes, got %d" % (need, len(body)))
        for i in range(item_count):
            (v,) = struct.unpack(endian + "f", body[i * 4 : (i + 1) * 4])
            s = chrom_start + i * item_step
            out.append((s, s + item_span, v))
    else:
        raise BigWigError("unknown bigWig section type %d" % section_type)
    return out


def interval_stats(intervals, start: int, end: int) -> dict:
    """Coverage-weighted stats for [start, end) over decoded (s, e, value) intervals.

    `covered_bases` is reported ALONGSIDE the mean, deliberately. A mean over three covered bases
    and a mean over a thousand are different claims, and a consumer that cannot tell them apart will
    treat a near-empty window as a measurement. `mean` is None when nothing overlaps -- never 0.0,
    because "no data here" and "signal is zero here" are different facts and the regulatory arm's
    whole failure mode is the two being conflated.
    """
    if start >= end:
        raise ValueError("start must be < end, got %d >= %d" % (start, end))
    covered = 0
    weighted = 0.0
    weighted_sq = 0.0
    vmin = None
    vmax = None
    for s, e, v in intervals:
        lo = s if s > start else start
        hi = e if e < end else end
        if hi <= lo:
            continue
        if v != v:  # NaN carries no information and must not enter a weighted sum
            continue
        width = hi - lo
        covered += width
        weighted += v * width
        weighted_sq += v * v * width
        vmin = v if vmin is None or v < vmin else vmin
        vmax = v if vmax is None or v > vmax else vmax
    if not covered:
        return {
            "covered_bases": 0,
            "window_bases": end - start,
            "mean": None,
            "min": None,
            "max": None,
            "sd": None,
        }
    mean = weighted / covered
    var = max(weighted_sq / covered - mean * mean, 0.0)
    return {
        "covered_bases": covered,
        "window_bases": end - start,
        "mean": mean,
        "min": vmin,
        "max": vmax,
        "sd": var**0.5,
    }


class RemoteBigWig:
    """A bigWig addressed through a byte-range `read(offset, size) -> bytes` seam.

    Header, zoom headers, total summary and the chromosome list are fetched once and cached, so a
    multi-locus query over one track costs one setup plus the blocks each locus actually needs.
    """

    def __init__(self, read):
        if not callable(read):
            raise TypeError("read must be callable as read(offset, size) -> bytes")
        self._read = read
        self.header = parse_header(read(0, HEADER_SIZE))
        e = self.header["endian"]
        self.zooms = (
            parse_zoom_headers(
                read(HEADER_SIZE, self.header["zoom_levels"] * ZOOM_HEADER_SIZE),
                e,
                self.header["zoom_levels"],
            )
            if self.header["zoom_levels"]
            else []
        )
        self.total_summary = (
            parse_total_summary(read(self.header["total_summary_offset"], TOTAL_SUMMARY_SIZE), e)
            if self.header["total_summary_offset"]
            else None
        )
        self.chroms = read_chrom_list(read, self.header["chrom_tree_offset"], e)

    def query(self, chrom: str, start: int, end: int) -> dict:
        """Coverage-weighted stats for one interval, plus how many blocks it touched.

        An unknown chromosome RAISES rather than returning an empty result: a name that is not in
        this file's own B+ tree (`chr1` against a `1`-style naming, say) would otherwise read as a
        locus with no signal, which is the single most expensive way this could be wrong.
        """
        if chrom not in self.chroms:
            raise BigWigError(
                "chromosome %r not in this file (it has %d, e.g. %s)"
                % (chrom, len(self.chroms), ", ".join(sorted(self.chroms)[:3]))
            )
        chrom_id = self.chroms[chrom]["id"]
        e = self.header["endian"]
        blocks = find_blocks(
            self._read, self.header["full_index_offset"], e, chrom_id, start, end
        )
        intervals: list[tuple[int, int, float]] = []
        for b in blocks:
            if b["size"] > MAX_BLOCK_BYTES:
                raise BigWigError(
                    "data block at %d is %d bytes, above the %d-byte probe ceiling"
                    % (b["offset"], b["size"], MAX_BLOCK_BYTES)
                )
            raw = self._read(b["offset"], b["size"])
            intervals.extend(decode_section(raw, e, self.header["uncompress_buf_size"]))
        stats = interval_stats(intervals, start, end)
        stats["n_blocks"] = len(blocks)
        return stats
