"""Baseline panel for continuous sequence-to-regulatory-activity prediction."""
from __future__ import annotations

import numpy as np
from sklearn.linear_model import Ridge

from dna_decode.eval.regulatory_metric import mean_profile_predictor


def gc_content(sequence):
    s = str(sequence).upper()
    return float(sum(s.count(b) for b in ("G", "C")) / len(s)) if s else 0.0


def kmer_counts(sequence, k=4):
    s = str(sequence).upper()
    n_bases = 4**k
    encode = {"A": 0, "C": 1, "G": 2, "T": 3}
    out = np.zeros(n_bases, dtype=float)
    for i in range(len(s) - k + 1):
        word = s[i:i+k]
        if any(b not in encode for b in word):
            continue
        idx = 0
        for b in word:
            idx = idx * 4 + encode[b]
        out[idx] += 1.0
    total = float(np.sum(out))
    return out / total if total else out


def gc_baseline_predictor(train_sequences, train_signal, test_sequences):
    train_x = np.asarray([[gc_content(s)] for s in train_sequences], dtype=float)
    test_x = np.asarray([[gc_content(s)] for s in test_sequences], dtype=float)
    model = Ridge(alpha=10.0).fit(train_x, np.asarray(train_signal, dtype=float))
    return model.predict(test_x)


def kmer_ridge_predictor(train_sequences, train_signal, test_sequences, k=4):
    train_x = np.asarray([kmer_counts(s, k=k) for s in train_sequences], dtype=float)
    test_x = np.asarray([kmer_counts(s, k=k) for s in test_sequences], dtype=float)
    model = Ridge(alpha=10.0).fit(train_x, np.asarray(train_signal, dtype=float))
    return model.predict(test_x)


def locus_label_shuffled_null(signal, loci, seed=0):
    """Shuffle locus labels while preserving the value vector and tissue/row positions."""
    y = np.asarray(signal, dtype=float).copy()
    g = np.asarray(loci).copy()
    rng = np.random.default_rng(seed)
    rng.shuffle(g)
    return y, g


def tissue_label_shuffled_null(signal, loci, tissues, seed=0):
    """Within each locus, permute tissue labels while leaving the value vector in row order."""
    y = np.asarray(signal, dtype=float).copy()
    g = np.asarray(loci)
    t = np.asarray(tissues).copy()
    rng = np.random.default_rng(seed)
    for locus in np.unique(g):
        idx = np.flatnonzero(g == locus)
        shuffled = t[idx].copy()
        rng.shuffle(shuffled)
        t[idx] = shuffled
    return y, t


def panel_is_complete(record):
    members = ("gc_content", "kmer_ridge", "mean_profile", "locus_label_shuffled",
               "tissue_label_shuffled")
    return isinstance(record, dict) and all(m in record for m in members)
