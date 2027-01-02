"""Turn one activity-banded shard row into (input_ids, labels) for a conditional GENERator run.

WHY THIS IS A MODULE AND NOT INLINE IN A KERNEL. The Kaggle kernels are single-file payloads by
necessity (the repo is private and the wheel ships no `scripts/`), so anything living only inside one
cannot be unit-tested on this host and cannot be reused by the next arm. The three decisions below
are each the kind that fails SILENTLY -- a wrong alphabet order still produces valid ids, a wrong
mask still trains, a mis-framed length still tokenizes -- so they belong somewhere a test can reach.

THE ALPHABET ORDER IS "ATCG", READ FROM THE PRODUCER, NOT REMEMBERED. The packaged tokenizer builds
its table as `itertools.product("ATCG", repeat=k)` and then `enumerate(special_tokens + kmers)`
(verified by reading `tokenizer.py` as TEXT in the cached snapshot rather than executing it, since
that file runs on load under trust_remote_code and is unaudited here). "ACGT" is the order a human
writes from habit and it is WRONG: `ATCGAT` is id 465 under the real order and 899 under the naive
one. Every id stays in range and loss still falls, so the only symptom is a model that learned a
scrambled code. Hence `ALPHABET` carries its provenance in-line and nothing retypes the table.

THE BAND PREFIX USES THE TOKENIZER'S OWN RESERVE SLOTS, SO THERE IS NO VOCABULARY RESIZE. The prefix
is masked out of the loss, so a band token is never PREDICTED, only read -- and a token that is never
predicted needs no row in the output head, which is the half that makes `tie_word_embeddings=false`
awkward to resize. Only the input embedding matters, and ids 29/30/31 (`<sp0>`/`<sp1>`/`<sp2>`) are
unused reserves. Two-token prefixes over three symbols give 3**2 = 9 states for 5 bands.
MEASURED on BOTH checkpoints (`wiki/band_token_mechanism_2026-12-31.json`): the reserve rows sit in
the same cluster as every other untrained special and far below the k-mer rows.

THE LENGTH REFUSAL IS THE POINT OF `encode_row`, and it was named-but-unwritten for two days. A
200 bp element is NOT a whole number of 6-mers (200 % 6 == 2), so the last two bases fall outside the
table and tokenize to `<oov>`; the packaged tokenizer maps an unknown k-mer to `<oov>` rather than
raising (`self.vocab.get(token, self.vocab["<oov>"])`), so EVERY training row would silently end in a
token the model must never emit. The export side can emit a framed shard, but an exporter flag is
opt-in and an unframed shard is still loadable -- so the refusal belongs HERE, in the consumer, at
the boundary that actually cares.
"""
from __future__ import annotations

import itertools

#: Read from the packaged tokenizer's own construction. NEVER retype this; see the module docstring.
ALPHABET = "ATCG"
KMER_K = 6
#: ids 0..31 are the tokenizer's special tokens; k-mers are enumerated after them.
N_SPECIAL = 32
BOS_ID = 1
#: The tokenizer's unused reserve slots, usable as band symbols without growing the vocabulary.
RESERVE_IDS = (29, 30, 31)
#: Masked positions contribute no loss, matching the convention every HF causal head uses.
IGNORE_INDEX = -100


class BandEncodeError(ValueError):
    """Refuse a row rather than encode it into something that trains quietly and wrongly."""


def kmer_table(k: int = KMER_K) -> dict[str, int]:
    """`{kmer: token_id}` reproducing the packaged tokenizer's construction exactly."""
    return {"".join(t): N_SPECIAL + i
            for i, t in enumerate(itertools.product(ALPHABET, repeat=k))}


def band_prefix_ids(band: int, n_bands: int, *, reserve: tuple[int, ...] = RESERVE_IDS) -> list[int]:
    """Two reserve tokens encoding `band` in base-len(reserve). REFUSES an unrepresentable band.

    Two tokens rather than one because the reserve holds three symbols and the regulatory arm needs
    five bands: one token could only ever carry three. The width is checked against the ACTUAL band
    count so a sixth band cannot silently alias onto an existing prefix.
    """
    base = len(reserve)
    if n_bands < 1:
        raise BandEncodeError("n_bands must be >= 1, got %r" % (n_bands,))
    if not 0 <= band < n_bands:
        raise BandEncodeError("band %r outside 0..%d" % (band, n_bands - 1))
    if n_bands > base * base:
        raise BandEncodeError(
            "%d bands cannot be encoded by two tokens over %d reserve symbols (max %d). Widen the "
            "prefix deliberately rather than letting bands alias onto each other."
            % (n_bands, base, base * base))
    return [reserve[band // base], reserve[band % base]]


def encode_row(seq: str, band: int, n_bands: int, *, k: int = KMER_K,
               table: dict[str, int] | None = None,
               prefix_bos: bool = True) -> tuple[list[int], list[int]]:
    """One shard row -> `(input_ids, labels)`, with the prefix masked out of the loss.

    REFUSES, rather than coerces, on each of the three silent failures: a length that is not a whole
    number of k-mers, a base outside the alphabet, and an unrepresentable band. A refusal here is
    cheap; the same row accepted produces a model that trains and is wrong.

    BOS leads the row by default because the tokenizer prepends it at inference, so a model trained
    without it never sees the token every real prompt will start with. It is MASKED: inference
    SUPPLIES bos rather than predicting it, so scoring it would train the model to emit a token it is
    always given.
    """
    if k < 1:
        raise BandEncodeError("k must be >= 1, got %r" % (k,))
    n = len(seq)
    if n == 0:
        raise BandEncodeError("empty sequence")
    if n % k:
        raise BandEncodeError(
            "sequence length %d is not a multiple of k=%d (remainder %d). The packaged tokenizer "
            "maps an unknown k-mer to <oov> instead of raising, so the trailing %d base(s) would "
            "become an <oov> token at the END of every row -- a token the model must never emit. "
            "Frame the shard at export (--kmer-frame) or trim here deliberately."
            % (n, k, n % k, n % k))
    tbl = kmer_table(k) if table is None else table
    ids: list[int] = []
    for i in range(0, n, k):
        chunk = seq[i:i + k]
        tid = tbl.get(chunk)
        if tid is None:
            bad = sorted(set(chunk) - set(ALPHABET))
            raise BandEncodeError(
                "k-mer %r at offset %d is not in the table%s" % (
                    chunk, i,
                    "; characters %r are outside the alphabet %r" % (bad, ALPHABET) if bad else ""))
        ids.append(tid)

    prefix = ([BOS_ID] if prefix_bos else []) + band_prefix_ids(band, n_bands)
    input_ids = prefix + ids
    labels = [IGNORE_INDEX] * len(prefix) + ids
    return input_ids, labels


def scored_token_count(labels: list[int]) -> int:
    """How many positions actually carry loss. The gradient budget per row, made checkable."""
    return sum(1 for x in labels if x != IGNORE_INDEX)
