"""Tests for `dna_decode.glm.kmer` -- the extracted k-mer distance math.

The load-bearing test here is the equivalence one. The module was extracted from
`scripts/glm_kmer_floor_scale_probe.py`, whose numbers are already committed to
`wiki/glm_eval_axis_preregistration_v2_2026-12-02.json`, so an extraction that quietly changed the
arithmetic would move a published figure. The two implementations differ in shape -- the probe builds
a DENSE dict over all 4**k keys and indexes it directly, the module returns a SPARSE Counter and uses
`.get(km, 0.0)` -- so they are not obviously the same function, and the test compares them on the real
corpus rather than on a toy input.
"""

from __future__ import annotations

import importlib.util
import itertools
import sys
from pathlib import Path

import pytest

from dna_decode.glm.kmer import BASES, freq, l1, position

ROOT = Path(__file__).resolve().parents[1]
CORPUS = ROOT / "wiki" / "glm_training_corpus_2026-11-21.txt"
PROBE = ROOT / "scripts" / "glm_kmer_floor_scale_probe.py"


def _load_probe():
    """Import the probe script as a module.

    This is only possible because the probe carries an `if __name__ == "__main__"` guard. Without
    one, `sys.exit(main())` runs at import and takes the test session down with it -- which is how
    the missing guard was found.
    """
    spec = importlib.util.spec_from_file_location("_floor_probe", PROBE)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_floor_probe"] = mod
    spec.loader.exec_module(mod)
    return mod


def _natural(n: int) -> list[str]:
    lines = [ln.strip().upper() for ln in CORPUS.read_text().splitlines() if ln.strip()]
    return lines[:n]


needs_corpus = pytest.mark.skipif(
    not CORPUS.exists(), reason="training corpus absent (gitignored); equivalence needs real data"
)
needs_probe = pytest.mark.skipif(not PROBE.exists(), reason="floor-scale probe script absent")


@needs_corpus
@needs_probe
@pytest.mark.parametrize("k", [3, 4, 5])
def test_module_freq_and_l1_match_the_probes_dense_implementation_on_the_real_corpus(k):
    """The extraction must not move a number that is already published.

    Compared on two real halves of the corpus, which is exactly the floor measurement the committed
    pre-registration reports -- not on synthetic input, where a sparse-vs-dense disagreement over
    absent keys would not arise.
    """
    probe = _load_probe()
    seqs = _natural(120)
    a, b = seqs[: len(seqs) // 2], seqs[len(seqs) // 2 :]

    p_dense, n_a, vocab = probe.freq(a, k)
    q_dense, n_b, _ = probe.freq(b, k)
    probe_l1 = probe.l1(p_dense, q_dense, vocab)

    p_sparse, q_sparse = freq(a, k), freq(b, k)
    module_l1 = l1(p_sparse, q_sparse, vocab)

    assert n_a > 0 and n_b > 0, "nothing counted -- the comparison would be vacuous"
    assert module_l1 == pytest.approx(probe_l1, abs=1e-12), (
        f"k={k}: module {module_l1!r} != probe {probe_l1!r}; the extraction changed the arithmetic"
    )
    # and the per-key frequencies agree, not just their aggregate
    for km in vocab:
        assert p_sparse.get(km, 0.0) == pytest.approx(p_dense[km], abs=1e-12)


def test_l1_sums_over_the_full_vocabulary_not_just_one_sides_keys():
    """A k-mer in one distribution and absent from the other must contribute its full mass.

    Iterating over `p`'s keys alone is the tempting shortcut and it silently drops everything unique
    to `q`. Here the two distributions are disjoint, so the true L1 is 2.0; a one-sided sum gives 1.0.
    """
    vocab = ["".join(t) for t in itertools.product(BASES, repeat=2)]
    p = freq(["AAAA"], 2)   # all mass on AA
    q = freq(["CCCC"], 2)   # all mass on CC
    assert l1(p, q, vocab) == pytest.approx(2.0)
    one_sided = sum(abs(p.get(km, 0.0) - q.get(km, 0.0)) for km in p)
    assert one_sided == pytest.approx(1.0), "control: the shortcut really does halve the answer"


def test_freq_skips_kmers_containing_anything_but_acgt():
    """An N, a stray mask token or a lowercase base must be skipped, never folded into a cell."""
    counted = freq(["AAAA"], 2)
    assert sum(counted.values()) == pytest.approx(1.0)
    assert counted["AA"] == pytest.approx(1.0)

    # 'AANA' yields windows AA, AN, NA -- only AA is countable
    mixed = freq(["AANA"], 2)
    assert set(mixed) == {"AA"}
    assert mixed["AA"] == pytest.approx(1.0), "the single countable k-mer carries all the mass"

    assert freq(["NNNN"], 2) == {}, "nothing countable must give an empty result, not a crash"


def test_position_is_zero_at_the_floor_and_one_at_the_uniform_anchor():
    """The statistic's two endpoints are definitional; if these move, the scale is not what it says."""
    assert position(0.15, 0.15, 0.31) == pytest.approx(0.0)
    assert position(0.31, 0.15, 0.31) == pytest.approx(1.0)
    assert position(0.23, 0.15, 0.31) == pytest.approx(0.5)
    # and it is signed: better than the floor reads negative rather than clamping to 0
    assert position(0.10, 0.15, 0.31) < 0.0


def test_position_refuses_a_degenerate_interval_instead_of_returning_zero():
    """When the floor meets or exceeds the uniform anchor the sample cannot resolve the two ends.

    Returning 0.0 there would read as 'indistinguishable from natural' -- the most flattering possible
    answer -- from a measurement that in fact resolves nothing.
    """
    assert position(0.5, 0.6, 0.6) is None
    assert position(0.5, 0.7, 0.6) is None


@needs_corpus
def test_the_floor_rises_with_k_at_fixed_n_which_is_why_multiples_are_not_comparable():
    """The module's whole justification, measured rather than asserted.

    At a fixed sample size the noise floor grows with k, because the same sequences spread over 4x
    more k-mer cells at each increment. That is what makes a 'multiple of the floor' shrink with k for
    mechanical reasons, and it is what made a frozen k=5 threshold unreachable by any generator.
    """
    seqs = _natural(120)
    a, b = seqs[: len(seqs) // 2], seqs[len(seqs) // 2 :]
    floors = {}
    for k in (3, 4, 5):
        vocab = ["".join(t) for t in itertools.product(BASES, repeat=k)]
        floors[k] = l1(freq(a, k), freq(b, k), vocab)
    assert floors[3] < floors[4] < floors[5], (
        f"floor did not rise with k: {floors} -- the module docstring's premise would be wrong"
    )
