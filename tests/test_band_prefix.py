"""The band-prefix encoder: the three silent failures must REFUSE, and the table must match source.

Each test here targets a failure that produces a model which trains normally and is wrong, so a
passing suite is the only place the difference is visible.
"""
from __future__ import annotations

import itertools

import pytest

from dna_decode.glm.band_prefix import (
    ALPHABET, BOS_ID, IGNORE_INDEX, KMER_K, N_SPECIAL, RESERVE_IDS,
    BandEncodeError, band_prefix_ids, encode_row, kmer_table, scored_token_count,
)


def test_alphabet_order_is_the_producers_not_the_habitual_one():
    """ATCG, not ACGT. A wrong order yields valid ids and a scrambled code -- silent."""
    assert ALPHABET == "ATCG"
    t = kmer_table(6)
    assert t["ATCGAT"] == 465, "the real order puts ATCGAT at 465"
    naive = {"".join(x): N_SPECIAL + i
             for i, x in enumerate(itertools.product("ACGT", repeat=6))}
    assert naive["ATCGAT"] == 899, "fixture check: the habitual order would say 899"
    assert t["ATCGAT"] != naive["ATCGAT"], "the two orders must actually differ here"


def test_table_covers_the_whole_dna_id_range_and_nothing_else():
    t = kmer_table(6)
    assert len(t) == 4096
    assert min(t.values()) == N_SPECIAL == 32
    assert max(t.values()) == 4127, "ids must stop below the 4128 vocab, needing no resize"


def test_length_that_is_not_a_whole_number_of_kmers_is_REFUSED():
    """200 bp is the real case: 200 % 6 == 2, so two bases would become a trailing <oov>."""
    seq = "ATCG" * 50  # 200 bp
    assert len(seq) % KMER_K == 2
    with pytest.raises(BandEncodeError) as e:
        encode_row(seq, 0, 5)
    assert "not a multiple" in str(e.value) and "<oov>" in str(e.value)


def test_a_framed_length_is_accepted_and_shaped_right():
    seq = "ATCG" * 49 + "AT"  # 198 bp, the exporter's framed geometry
    assert len(seq) % KMER_K == 0
    ids, labels = encode_row(seq, 2, 5)
    assert len(ids) == len(labels) == 3 + 198 // KMER_K == 36
    assert ids[0] == BOS_ID
    assert labels[:3] == [IGNORE_INDEX] * 3, "bos and both band tokens must be masked"
    assert labels[3:] == ids[3:], "every DNA token is scored"
    assert scored_token_count(labels) == 33


def test_non_alphabet_base_is_REFUSED_and_names_the_character():
    with pytest.raises(BandEncodeError) as e:
        encode_row("ATCGAN" * 33, 0, 5)
    assert "'N'" in str(e.value) and ALPHABET in str(e.value)


def test_band_prefix_is_injective_over_the_declared_band_count():
    seen = {tuple(band_prefix_ids(b, 9)) for b in range(9)}
    assert len(seen) == 9, "two tokens over three reserves must give nine distinct prefixes"
    assert all(i in RESERVE_IDS for p in seen for i in p)


def test_more_bands_than_the_prefix_can_carry_is_REFUSED_not_aliased():
    with pytest.raises(BandEncodeError) as e:
        band_prefix_ids(0, 10)
    assert "alias" in str(e.value)
    with pytest.raises(BandEncodeError):
        band_prefix_ids(5, 5)       # band out of range
    with pytest.raises(BandEncodeError):
        band_prefix_ids(-1, 5)


def test_no_token_id_reaches_the_resize_range():
    """The whole point of the reserve-slot design: nothing exceeds the existing 4128 vocab."""
    ids, _ = encode_row("ATCG" * 49 + "AT", 4, 5)
    assert max(ids) <= 4127
    assert all(0 <= i < 4128 for i in ids)
