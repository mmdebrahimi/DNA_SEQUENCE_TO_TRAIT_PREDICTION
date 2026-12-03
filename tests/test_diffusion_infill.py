"""`infill` -- generation from REAL context, and the RNG discipline that makes it readable.

The load-bearing test is `test_infill_at_t0_one_is_identical_to_sample`. Corruption consumes from a
generator even at t0=1.0, where masking is deterministic (every position masks regardless of the
draw), so a SHARED generator would advance the generation stream and desynchronise infill from
sample. The two paths would then differ for a reason that has nothing to do with the model, and the
difference would read as a modelling result. Two streams is what makes the equality true, and this
test is what keeps them separate.

Second in weight is `test_infill_schedule_starts_at_t0_not_at_one`. The reveal probability
`(t - s) / t` is the correct conditional *given that a fraction t is still masked*; starting the
schedule at 1.0 while only t0 is masked under-reveals every step and dumps the remainder on the
forced final step. That is a silent correctness bug -- the output is still complete sequence, so
nothing errors.
"""
from __future__ import annotations

import pytest

torch = pytest.importorskip("torch")

from dna_decode.glm.diffusion import (  # noqa: E402
    BASES, MASK_ID, DiffusionConfig, build_model, encode, infill, sample,
)

CFG = DiffusionConfig(length=24, d_model=32, n_layers=2, n_heads=2, d_ff=64, dropout=0.0)
REAL = ["ACGT" * 6, "TTTTGGGGCCCCAAAATTTTGGGG", "GCGCGCGCATATATATCGCGCGCG", "AAAACCCCGGGGTTTTAAAACCCC"]


@pytest.fixture(scope="module")
def model():
    m = build_model(CFG)
    m.eval()
    return m


def test_infill_at_t0_one_is_identical_to_sample(model):
    """The RNG-stream pin: at t0=1.0 everything masks, so generation must see an untouched stream."""
    x0 = encode(REAL, CFG.length)
    got, mask = infill(model, x0, 1.0, steps=8, seed=0)
    want = sample(model, len(REAL), CFG, steps=8, seed=0)
    assert got == want, "infill(t0=1.0) must reproduce sample() -- the mask RNG leaked into generation"
    assert bool(mask.all()), "t0=1.0 must mask every position"


def test_infill_schedule_starts_at_t0_not_at_one(model, monkeypatch):
    """Structural: capture the schedule handed to the reveal loop."""
    import dna_decode.glm.diffusion as D

    seen = {}
    real = D._reverse_from

    def spy(m, x, ts, g, temperature, dev):
        seen["ts"] = ts.clone()
        return real(m, x, ts, g, temperature, dev)

    monkeypatch.setattr(D, "_reverse_from", spy)
    D.infill(model, encode(REAL, CFG.length), 0.5, steps=8, seed=0)
    assert float(seen["ts"][0]) == pytest.approx(0.5), "schedule must start at t0"
    assert float(seen["ts"][-1]) == pytest.approx(0.0), "schedule must end at 0"


def test_infill_leaves_no_mask_token(model):
    for t0 in (0.1, 0.5, 1.0):
        seqs, _ = infill(model, encode(REAL, CFG.length), t0, steps=8, seed=0)
        for s in seqs:
            assert set(s) <= set(BASES), f"t0={t0} left a non-base in the output"
            assert len(s) == CFG.length


def test_small_t0_mostly_preserves_the_real_sequence(model):
    """The premise of the ladder: at a low masking fraction most of the output IS the input."""
    x0 = encode(REAL, CFG.length)
    seqs, mask = infill(model, x0, 0.1, steps=8, seed=0)
    kept = sum(a == b for orig, new in zip(REAL, seqs) for a, b in zip(orig, new))
    total = len(REAL) * CFG.length
    assert kept / total > 0.75, f"only {kept}/{total} positions preserved at t0=0.1"
    assert int(mask.sum()) < total * 0.4, "t0=0.1 masked far too much"


def test_changed_positions_are_a_subset_of_the_reported_mask(model):
    """A generated position may redraw its own base, so changed is a SUBSET of mask, never equal."""
    x0 = encode(REAL, CFG.length)
    seqs, mask = infill(model, x0, 0.5, steps=8, seed=0)
    for row, (orig, new) in enumerate(zip(REAL, seqs)):
        for col, (a, b) in enumerate(zip(orig, new)):
            if a != b:
                assert bool(mask[row, col]), f"position ({row},{col}) changed but is not in the mask"


def test_mask_count_tracks_t0(model):
    x0 = encode(REAL, CFG.length)
    counts = {t0: int(infill(model, x0, t0, steps=8, seed=0)[1].sum()) for t0 in (0.1, 0.5, 0.9)}
    assert counts[0.1] < counts[0.5] < counts[0.9], f"mask count must rise with t0, got {counts}"


@pytest.mark.parametrize("bad", [0.0, -0.1, 1.5])
def test_infill_rejects_t0_outside_the_half_open_unit_interval(model, bad):
    with pytest.raises(ValueError, match="t0 must be in"):
        infill(model, encode(REAL, CFG.length), bad, steps=8, seed=0)


def test_sample_is_deterministic_per_seed_and_varies_across_seeds(model):
    """Weak but non-vacuous: the refactor must not have broken seeding. Bit-identity against the
    PRE-refactor implementation is verified separately against git, which a test cannot do."""
    a = sample(model, 4, CFG, steps=8, seed=0)
    b = sample(model, 4, CFG, steps=8, seed=0)
    c = sample(model, 4, CFG, steps=8, seed=1)
    assert a == b
    assert a != c
