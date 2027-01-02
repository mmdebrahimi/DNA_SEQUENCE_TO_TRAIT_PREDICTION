"""The NATURAL reference corpus — real regulatory sequence, extracted from a real genome.

Every falsifier claim about a generator needs something real to be compared against, and this supplies it
without a download: the committed MG1655 reference plus its GFF3 give thousands of genuine *E. coli*
promoter regions, which are the windows immediately upstream of annotated CDS starts.

**Strand is the whole difficulty and it is where this kind of code silently goes wrong.** "Upstream" means
*5-prime of the start codon*, which is to the LEFT in genome coordinates for a plus-strand gene and to the
RIGHT for a minus-strand gene — and the minus-strand window must then be reverse-complemented, or the
extracted "promoter" is the reverse complement of a real one. A promoter set that is 50% reverse-complement
noise still looks like DNA, still has plausible GC content, and would quietly destroy every downstream
comparison, so `test_glm_corpus.py` pins both strands against hand-computed slices of a synthetic genome
and against the real reference.

**GFF3 is 1-BASED INCLUSIVE; Python slices are 0-based half-open.** That off-by-one is the second trap, so
the conversion happens in exactly one place here (`_upstream_slice`) rather than at each call site.

Honest scope: an upstream window is a *proxy* for a promoter, not a mapped transcription start site. Some
windows overlap the preceding gene (operons; tight genomes), which is biology, not a bug — so overlap is
MEASURED and reported (`n_overlapping_cds`) and optionally excluded, never silently ignored.
"""
from __future__ import annotations

from dataclasses import dataclass, field

_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

_DNA = frozenset("ACGT")


def revcomp(seq: str) -> str:
    """Reverse complement. Pure."""
    return seq.translate(_COMPLEMENT)[::-1]


@dataclass(frozen=True)
class UpstreamWindow:
    """One extracted upstream (candidate promoter) region."""

    gene_id: str
    seqid: str
    strand: str
    #: 0-based half-open span on the FORWARD strand, before any reverse-complement.
    start: int
    end: int
    seq: str
    overlaps_cds: bool = False

    @property
    def length(self) -> int:
        return len(self.seq)


@dataclass
class CorpusStats:
    """What the extraction actually produced — reported, so a degraded corpus is visible."""

    n_cds_total: int = 0
    n_windows: int = 0
    n_skipped_edge: int = 0
    n_skipped_ambiguous: int = 0
    n_overlapping_cds: int = 0
    #: CDS-only: multi-segment (joined) CDS dropped because reading frame is not reconstructable.
    n_skipped_joined: int = 0
    #: CDS-only: dropped for length < min_len or length not divisible by 3.
    n_skipped_frame: int = 0
    strand_counts: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        return {
            "n_cds_total": self.n_cds_total,
            "n_windows": self.n_windows,
            "n_skipped_edge": self.n_skipped_edge,
            "n_skipped_ambiguous": self.n_skipped_ambiguous,
            "n_overlapping_cds": self.n_overlapping_cds,
            "n_skipped_joined": self.n_skipped_joined,
            "n_skipped_frame": self.n_skipped_frame,
            "strand_counts": dict(self.strand_counts),
        }


def _upstream_slice(start_1b: int, end_1b: int, strand: str, length: int) -> tuple[int, int]:
    """PURE: GFF3 1-based-inclusive CDS bounds -> the 0-based half-open upstream window.

    Plus strand: the window ends where the CDS begins, so it is `[start-1-length, start-1)`.
    Minus strand: the gene reads right-to-left, so 5-prime is PAST `end` — `[end, end+length)`.
    Returns forward-strand coordinates; the caller reverse-complements for the minus strand.
    """
    if strand == "+":
        s = start_1b - 1 - length
        return s, start_1b - 1
    if strand == "-":
        return end_1b, end_1b + length
    raise ValueError(f"strand must be '+' or '-', got {strand!r}")


def as_rows(table) -> list[dict]:
    """Normalise `parse_gff3` output to a list of dicts.

    `AnnotationTable` is an aliased **pandas DataFrame**, and `list(df)` yields COLUMN NAMES rather than
    rows — a silent shape error that surfaces only as `'str' object has no attribute 'get'` further down.
    Accepting both shapes here means no call site has to remember which it was handed.
    """
    if hasattr(table, "to_dict") and hasattr(table, "columns"):
        return table.to_dict("records")
    return list(table)


def extract_upstream_windows(
    genome: dict[str, str],
    rows,
    *,
    length: int = 150,
    feature_type: str = "CDS",
    exclude_overlapping: bool = False,
    require_unambiguous: bool = True,
) -> tuple[list[UpstreamWindow], CorpusStats]:
    """Pull the `length`-bp region 5-prime of every `feature_type` start.

    `rows` is `dna_decode.data.annotations.parse_gff3` output (1-based inclusive, with `strand`) — either
    the DataFrame itself or a list of dicts; `as_rows` normalises both.
    A window running off a contig end is SKIPPED and counted, never truncated — a short window would
    silently change the length distribution the discriminator keys on.
    """
    if length <= 0:
        raise ValueError("length must be positive")
    stats = CorpusStats()
    rows = as_rows(rows)
    cds = [r for r in rows if r.get("type") == feature_type and r.get("strand") in ("+", "-")]
    stats.n_cds_total = len(cds)

    # Interval index per contig, for the overlap measurement. Built once, not per window.
    spans: dict[str, list[tuple[int, int]]] = {}
    for r in cds:
        spans.setdefault(r["seqid"], []).append((r["start"] - 1, r["end"]))
    for v in spans.values():
        v.sort()

    out: list[UpstreamWindow] = []
    for r in cds:
        seqid = r["seqid"]
        contig = genome.get(seqid)
        if contig is None:
            continue
        s, e = _upstream_slice(r["start"], r["end"], r["strand"], length)
        if s < 0 or e > len(contig):
            stats.n_skipped_edge += 1
            continue
        fwd = contig[s:e].upper()
        if require_unambiguous and set(fwd) - _DNA:
            stats.n_skipped_ambiguous += 1
            continue
        seq = fwd if r["strand"] == "+" else revcomp(fwd)
        # Overlap with ANY other CDS. Common and real in a compact genome (operons), so it is counted.
        ov = False
        for (cs, ce) in spans.get(seqid, ()):
            if cs < e and s < ce and not (cs == r["start"] - 1 and ce == r["end"]):
                ov = True
                break
        if ov:
            stats.n_overlapping_cds += 1
            if exclude_overlapping:
                continue
        stats.strand_counts[r["strand"]] = stats.strand_counts.get(r["strand"], 0) + 1
        out.append(UpstreamWindow(
            gene_id=r.get("gene_id") or r.get("locus_tag") or f"{seqid}:{s}",
            seqid=seqid, strand=r["strand"], start=s, end=e, seq=seq, overlaps_cds=ov,
        ))
    stats.n_windows = len(out)
    return out, stats


def window_context(genome: dict[str, str], w: UpstreamWindow, ctx: int) -> str | None:
    """The `ctx` bases immediately PRECEDING `w` in the window's own orientation — a generation prompt.

    This is what makes a CONDITIONAL comparison possible, and that turned out to be necessary rather than
    optional. Measured: against unaligned random genomic windows an order-3 Markov null scores 0.5086
    against a 0.5255 ceiling — i.e. BELOW its own noise floor, so that reference has no discriminating
    power at all. Only the ALIGNED promoter set separates (0.6560 vs 0.5292), because its positional
    structure is anchored to the CDS start. An unconditional sample cannot be scored against an aligned
    set fairly, so the meaningful task is *given the genomic context, continue into the promoter*.

    Returns None when the context would run off the contig — skipped, never truncated, so prompt length
    stays constant across the set.
    """
    contig = genome.get(w.seqid)
    if contig is None or ctx <= 0:
        return None
    if w.strand == "+":
        s = w.start - ctx
        if s < 0:
            return None
        out = contig[s:w.start]
    else:
        # the window was reverse-complemented, so its 5-prime neighbour is to the RIGHT and also flips
        e = w.end + ctx
        if e > len(contig):
            return None
        out = revcomp(contig[w.end:e])
    out = out.upper()
    return None if set(out) - _DNA else out


class ConditioningFrameError(ValueError):
    """A conditioned training pair whose prompt length would break the reading frame."""


def build_conditioned_cds_pairs(
    genome: dict[str, str],
    windows,
    *,
    context: int,
    length: int,
) -> tuple[list[str], dict]:
    """`context` upstream bases + the first `length` in-frame CDS bases, per window.

    WHY THIS EXISTS, and it is a correction rather than a feature. The CDS-capacity arm trained on
    BARE CDS unconditionally and then scored CONDITIONALLY against a `context`-bp upstream prompt.
    That mismatch is one of the two confounds in the `glm-cds-capacity-v1` verdict, and it can only
    be closed from the TRAINING side: `knob_contract.validate_comparison_mode` refuses an
    UNCONDITIONAL score against the CDS reference, because an unanchored sample's codon phase is
    arbitrary and smears frame-periodic structure across all three phases.

    The upstream bases come from `window_context`, which is the SAME function the scoring path uses
    to build its prompts -- deliberately, so the two ends of the comparison cannot drift apart. A
    second implementation here would be exactly the one-definition breach this module guards against.

    A window whose context would run off the contig is SKIPPED and COUNTED, never truncated: a short
    prompt would silently change the pair geometry, and a zero skip count is itself the signal that
    the conditioned path never engaged.

    Returns `(pairs, stats)`; every pair has length exactly `context + length`.
    """
    if context % 3 != 0:
        raise ConditioningFrameError(
            f"context={context} is refused: the prompt length MUST be a multiple of 3. The CDS "
            "continuation is trained against a reference whose index 0 is codon position 0, so a "
            "prompt of length 3k+1 or 3k+2 makes the continuation start mid-codon and the model "
            "learns a DIFFERENT reading frame from the one it is scored in. This mirrors "
            "knob_contract.validate_comparison_mode so the training and scoring ends cannot drift."
        )
    if context <= 0 or length <= 0:
        raise ConditioningFrameError(f"context={context} and length={length} must both be positive")

    pairs: list[str] = []
    n_short = 0
    n_no_context = 0
    for w in windows:
        if len(w.seq) < length:
            n_short += 1
            continue
        ctx = window_context(genome, w, context)
        if ctx is None:
            n_no_context += 1
            continue
        pairs.append(ctx + w.seq[:length])

    stats = {
        "n_windows_in": len(list(windows)) if not hasattr(windows, "__len__") else len(windows),
        "n_pairs": len(pairs),
        "n_skipped_short_cds": n_short,
        "n_skipped_no_context": n_no_context,
        "context_bp": context,
        "length_bp": length,
        "pair_bp": context + length,
        "context_divisible_by_3": context % 3 == 0,
        # The code that CREATES the layout reports the offset, so no downstream manifest writer has
        # to re-derive it and get it wrong (it did, in two forked templates, for three Kaggle runs).
        "cds_offset": context,
    }
    return pairs, stats


# ---------------------------------------------------------------------------
# Manifest geometry + the frame-sanity rail.
#
# WHY THESE LIVE HERE AND NOT IN EACH KERNEL TEMPLATE, and it is a correction paid for four times.
# Three CDS kernel templates each computed their own `in_frame_atg` and wrote their own `geometry`
# block. The probe template was forked from the BARE-CDS comparator and kept its manifest while
# switching to CONDITIONED pairs, so it read ATG at index 0 of a pair whose CDS starts at index
# `context` -- reporting 1.4% (almost exactly 1/64, the chance rate) against the comparator's 80.7%
# and correctly REFUSING two consecutive Kaggle runs. The first fix edited the sibling template and
# pinned the one FILE it had just edited, so the third run refused on the identical reading.
#
# The rule the three copies could not hold: THE CODE THAT CREATES THE LAYOUT MUST BE THE CODE THAT
# REPORTS IT. `cds_offset` is therefore DERIVED from `context_bp` and is never a caller argument,
# and `frame_sanity` takes `cds_offset` as a REQUIRED keyword so no caller can default it to 0 in
# silence. The same fork also left `corpus_bp = n * length` on a corpus whose rows are
# `context + length` long -- a committed artifact reports 17,657,400 bp for a 35,373,658-byte file --
# which is what `assert_manifest_matches_corpus` exists to make impossible to commit again.
# ---------------------------------------------------------------------------


def corpus_geometry(*, context_bp: int, length_bp: int, min_cds_len: int | None = None) -> dict:
    """The manifest `geometry` block for a CDS corpus, with `cds_offset` DERIVED.

    `context_bp=0` is the BARE-CDS comparator geometry (codon position 0 at index 0);
    `context_bp>0` is a CONDITIONED pair. Callers pass what they BUILT, never the offset -- the
    offset is this function's output, which is the single-definition property the three forked
    templates could not maintain by hand.
    """
    if context_bp < 0:
        raise ValueError(f"context_bp={context_bp} must be >= 0 (0 means bare CDS)")
    if length_bp <= 0:
        raise ValueError(f"length_bp={length_bp} must be positive")
    conditioned = context_bp > 0
    g = {
        "length_bp": length_bp,
        "context_bp": context_bp,
        "cds_offset": context_bp,
        "pair_bp": context_bp + length_bp,
        "conditioned": conditioned,
        "layout": (
            "CONTEXT upstream non-coding bases THEN the CDS, so codon position 0 is at index "
            "CONTEXT -- not at index 0 as in the bare-CDS comparator"
            if conditioned else
            "bare CDS truncated from the START, so index 0 IS codon position 0"
        ),
        "length_divisible_by_3": length_bp % 3 == 0,
        "context_divisible_by_3": context_bp % 3 == 0,
    }
    if min_cds_len is not None:
        g["min_cds_len"] = min_cds_len
    return g


def frame_sanity(seqs, *, cds_offset: int) -> dict:
    """The ATG-initiation rail, measured at `cds_offset` rather than at index 0.

    `cds_offset` is REQUIRED and keyword-only on purpose: the defect this rail exists to catch is
    precisely a caller reading the wrong offset, and a default of 0 would reintroduce it silently.
    Pass `corpus_geometry(...)["cds_offset"]`, never a literal.
    """
    if cds_offset < 0:
        raise ValueError(f"cds_offset={cds_offset} must be >= 0")
    seqs = list(seqs)
    n = sum(1 for s in seqs if s[cds_offset:cds_offset + 3] == "ATG")
    return {
        "n_starting_with_ATG": n,
        "fraction_starting_with_ATG": round(n / max(1, len(seqs)), 4),
        "n_sequences_checked": len(seqs),
        "measured_at_index": cds_offset,
        "measured_at": (
            "CONTEXT (the CDS start inside the conditioned pair)" if cds_offset
            else "0 (the CDS start in the bare-CDS comparator)"
        ),
        "reading": (
            "a frame-aligned CDS set should be heavily ATG-initiated; a low fraction means the "
            "extractor or the GFF3 phase handling is wrong -- or, if it sits near 1/64 (~0.016), "
            "that the check is reading the wrong OFFSET"
        ),
    }


def corpus_content_bytes(corpus_path) -> int:
    """Content bytes of a one-sequence-per-line corpus, excluding line terminators.

    Counted as the sum of STRIPPED line lengths rather than `file size - n_lines`, so the figure is
    identical whether the file was written LF or CRLF. The writers pin `newline="\n"`, but a
    comparison that silently depends on that would pass remotely and fail on a Windows dry-run --
    which is the class of defect this whole harness exists to surface locally.
    """
    total = 0
    with open(corpus_path, "r", encoding="utf-8") as fh:
        for line in fh:
            total += len(line.rstrip("\r\n"))
    return total


def assert_manifest_matches_corpus(manifest: dict, corpus_path) -> dict:
    """Raise unless `manifest["corpus_bp"]` equals the corpus file's content byte count.

    This is the one assertion that would have caught the probe template's inherited
    `corpus_bp = n * length` on a corpus of `context + length`-long rows.
    """
    if "corpus_bp" not in manifest:
        raise ValueError("manifest has no 'corpus_bp' field to check")
    # int(None) raises TypeError, not ValueError, and a JSON manifest carrying "corpus_bp": null is
    # an entirely ordinary way for an interrupted kernel to leave the field. The docstring promises
    # a raise, and callers catch what the docstring names -- so a stray TypeError escaped the
    # dry-run driver's own invariant handler and exited the process 1, a code outside its declared
    # 0/3/4 contract. Normalising here keeps the promise at the place that makes it.
    try:
        claimed = int(manifest["corpus_bp"])
    except (TypeError, ValueError):
        raise ValueError(
            "manifest 'corpus_bp' is %r, which is not an integer byte count. An absent or null "
            "value usually means the kernel was interrupted before it finished the manifest."
            % (manifest["corpus_bp"],)) from None
    actual = corpus_content_bytes(corpus_path)
    if claimed != actual:
        geo = manifest.get("geometry", {})
        raise ValueError(
            f"corpus_bp MISMATCH: manifest claims {claimed:,} bp, the corpus file holds "
            f"{actual:,} content bytes (difference {actual - claimed:+,}). "
            f"geometry.pair_bp={geo.get('pair_bp')} geometry.cds_offset={geo.get('cds_offset')}. "
            "A conditioned corpus has rows of context+length bases; computing corpus_bp as "
            "n_sequences * length is the bare-CDS comparator's formula and under-reports it."
        )
    return {"corpus_bp_claimed": claimed, "corpus_bp_actual": actual, "agrees": True}


def random_genomic_windows(
    genome: dict[str, str],
    *,
    length: int = 150,
    n: int = 2000,
    seed: int = 0,
    require_unambiguous: bool = True,
) -> tuple[list[UpstreamWindow], CorpusStats]:
    """Uniformly-sampled windows from anywhere in the genome — the reference for an UNCONDITIONAL generator.

    **Why this exists, and it is a correctness issue, not a nicety.** An unprompted sample from a genome
    language model is drawn from the model's whole-genome prior, and a prokaryotic genome is mostly CODING
    (the first real GENERator sample began `ATGCTGCAA…` — a start codon). Scoring such a sample against a
    PROMOTER set would therefore largely measure "coding vs non-coding", not whether the generator produces
    realistic DNA. The matching reference for unconditional generation is the genome's own distribution.

    The promoter set (`extract_upstream_windows`) stays the right reference for a *conditional* promoter
    generator; these two are not interchangeable and the artifact records which was used.
    """
    import random as _random
    if length <= 0:
        raise ValueError("length must be positive")
    rng = _random.Random(seed)
    stats = CorpusStats()
    names = [c for c, s in genome.items() if len(s) > length]
    if not names:
        return [], stats
    weights = [len(genome[c]) for c in names]
    out: list[UpstreamWindow] = []
    attempts = 0
    while len(out) < n and attempts < n * 20:
        attempts += 1
        c = rng.choices(names, weights=weights, k=1)[0]
        contig = genome[c]
        s = rng.randrange(0, len(contig) - length)
        seq = contig[s:s + length].upper()
        if require_unambiguous and set(seq) - _DNA:
            stats.n_skipped_ambiguous += 1
            continue
        strand = rng.choice("+-")
        if strand == "-":
            seq = revcomp(seq)
        stats.strand_counts[strand] = stats.strand_counts.get(strand, 0) + 1
        out.append(UpstreamWindow(gene_id=f"{c}:{s}", seqid=c, strand=strand,
                                  start=s, end=s + length, seq=seq))
    stats.n_windows = len(out)
    stats.n_cds_total = 0
    return out, stats


def load_fasta(path) -> dict[str, str]:
    """Minimal FASTA reader -> {first_token_of_header: sequence}. No biopython needed."""
    from pathlib import Path
    seqs: dict[str, str] = {}
    name: str | None = None
    buf: list[str] = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def gc_fraction(seq: str) -> float:
    """GC content of a sequence. Returns 0.0 for an empty string rather than raising."""
    if not seq:
        return 0.0
    return (seq.count("G") + seq.count("C") + seq.count("g") + seq.count("c")) / len(seq)


def _replace_seq(window: UpstreamWindow, seq: str) -> UpstreamWindow:
    """UpstreamWindow is frozen, so a derived corpus needs a copy rather than a mutation."""
    from dataclasses import replace as _dc_replace
    return _dc_replace(window, seq=seq)

def extract_cds_windows(
    genome: dict[str, str],
    gff_path,
    *,
    min_len: int = 300,
) -> tuple[list[UpstreamWindow], CorpusStats]:
    """In-frame CDS sequences, strand-corrected so index 0 IS codon position 0.

    **This body used to live in `scripts/glm_frame_headroom_probe.py::load_cds`.** It was moved here
    for the same reason `build_natural` became `build_natural_set`: the probe that measured the frame
    headroom and the runner that scores a generator on CDS must read the SAME corpus definition. A
    second copy written for the runner would have been the one-definition breach this module's
    docstring exists to prevent, so the script now delegates here and keeps its own return contract.

    Why the filters are strict rather than salvaging: a JOINED (multi-segment) CDS shares one `ID=`
    across rows -- the programmed-frameshift shape this repo has documented at `dnaX` -- and a wrong
    join silently corrupts the reading frame, which is the ONE variable a frame probe measures. Such
    rows are DROPPED and counted (`n_skipped_joined`), never concatenated. Likewise a CDS whose length
    is not divisible by 3 cannot be frame-aligned at all (`n_skipped_frame`).

    Sequences are upper-cased here. `load_fasta` deliberately does not upper-case, and the original
    script's reader did; doing it in this function keeps the relocation behaviour-identical for the
    probe AND correct for any other caller.
    """
    from collections import defaultdict
    from pathlib import Path

    contigs = {k: v.upper() for k, v in genome.items()}
    if not contigs:
        raise ValueError("extract_cds_windows: empty genome")

    seen: dict[str, int] = defaultdict(int)
    rows: list[tuple[str, int, int, str, str]] = []
    for line in Path(gff_path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split("	")
        if len(f) < 9 or f[2] != "CDS":
            continue
        key = ""
        for part in f[8].split(";"):
            if part.startswith("ID="):
                key = part[3:]
                break
        seen[key] += 1
        rows.append((f[0], int(f[3]), int(f[4]), f[6], key))

    stats = CorpusStats()
    stats.n_cds_total = len(rows)
    out: list[UpstreamWindow] = []
    for contig, start_1b, end_1b, strand, key in rows:
        if key and seen[key] > 1:
            stats.n_skipped_joined += 1
            continue
        seq = contigs.get(contig)
        if seq is None:
            continue
        sub = seq[start_1b - 1:end_1b]
        if len(sub) < min_len or len(sub) % 3 != 0:
            stats.n_skipped_frame += 1
            continue
        if strand == "-":
            sub = sub.translate(_COMPLEMENT)[::-1]
        if any(c not in _DNA for c in sub):
            stats.n_skipped_ambiguous += 1
            continue
        out.append(UpstreamWindow(
            gene_id=key, seqid=contig, strand=strand,
            start=start_1b - 1, end=end_1b, seq=sub,
        ))
        stats.strand_counts[strand] = stats.strand_counts.get(strand, 0) + 1
    stats.n_windows = len(out)
    return out, stats


def build_natural_set(reference_dir, *, length: int, limit: int | None, seed: int,
                      kind: str = "promoter"):
    """The ONE definition of the natural reference set. `kind` MATTERS.

    promoter = upstream-of-CDS windows (the reference for a CONDITIONAL promoter generator)
    genomic  = uniform windows from anywhere (the reference for an UNCONDITIONAL generator, because an
               unprompted genome-LM sample is drawn from the whole-genome prior, which is mostly coding)
    cds      = frame-aligned protein-coding sequence, codon position 0 at index 0 (the reference for a
               generator being tested for CODON-FRAME capacity). Here `length` is the MINIMUM CDS
               length, not a fixed window width -- CDS are variable-length by nature.

    This body used to live in `scripts/glm_generator_falsifier.py::build_natural`, which is still the
    runner's entry point but is now a thin delegation to here. It was moved so the probes that measure the
    instrument read the SAME corpus the runner scores on. Two parallel descriptions of one corpus build is
    the precise hazard `geometry_from_args` exists to kill -- it was created after two hand-written
    descriptions of the run geometry diverged on a single field -- and a second copy written for the probes
    would have rebuilt it one layer down.

    Returns `(windows, stats)`. No behaviour change from the original: same calls, same order, same
    shuffle-then-truncate, so a window sequence from here is identical to one from the old body.
    """
    import random as _random
    from pathlib import Path as _Path

    ref = _Path(reference_dir)
    genome = load_fasta(ref / "genome.fna")
    if kind == "genomic":
        wins, stats = random_genomic_windows(genome, length=length, n=limit or 2000, seed=seed)
    elif kind == "promoter":
        from dna_decode.data.annotations import parse_gff3
        rows = parse_gff3(ref / "annotations.gff3")   # a pandas DataFrame; as_rows normalises it
        wins, stats = extract_upstream_windows(genome, rows, length=length)
    elif kind in ("cds", "cds_frameshift1"):
        # FIXED-LENGTH, CODON-ALIGNED TRUNCATION. CDS are variable-length by nature while generated
        # candidates are produced at exactly `length` bp, so an untruncated natural set would let the
        # discriminator separate real from generated ON LENGTH ALONE -- and positional features would
        # be computed over different spans. Truncating from the START keeps index 0 at codon position
        # 0, which is the one property this reference exists to carry; `length` must therefore be a
        # multiple of 3 or the truncation itself would break frame for every sequence.
        if length % 3 != 0:
            raise ValueError(
                f"natural-set {kind!r} needs a length divisible by 3 (got {length}); truncating a "
                "frame-aligned CDS to a non-multiple of 3 leaves a partial trailing codon and makes "
                "the reference's frame meaningless"
            )
        wins, stats = extract_cds_windows(genome, ref / "annotations.gff3", min_len=length)
        wins = [_replace_seq(w, w.seq[:length]) for w in wins]
        if kind == "cds_frameshift1":
            # THE FRAME-PHASE CONTROL. Rotating by ONE base preserves base and 3-mer composition
            # almost exactly while destroying the codon register, so index 0 is no longer codon
            # position 0. A model that learned only composition scores the SAME against this set as
            # against the real one; a model that learned FRAME scores worse here. Without this
            # control a win on `cds` is uninterpretable -- it could be composition alone.
            wins = [
                _replace_seq(w, w.seq[1:] + w.seq[:1])
                for w in wins
            ]
    else:
        raise ValueError(f"natural-set must be 'promoter', 'genomic' or 'cds', got {kind!r}")
    _random.Random(seed).shuffle(wins)
    if limit:
        wins = wins[:limit]
    return wins, stats


def fit_eval_halves(windows) -> tuple[list[str], list[str]]:
    """Split a natural window list into the FIT half and the EVAL half, exactly as the runner does.

    `half = len(windows) // 2`, fit first, eval second. Exported because every probe that wants to measure
    the instrument has to score the SAME eval half the runner scores on; while this lived inline in the
    runner's `main` a probe could only re-derive it, and a re-derivation that drifts by one window changes
    every ceiling it reports.
    """
    h = len(windows) // 2
    seqs = [w.seq for w in windows]
    return seqs[:h], seqs[h:]
