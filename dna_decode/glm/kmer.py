"""k-mer frequency comparison on the scale-free statistic.

WHY THIS MODULE EXISTS, AND WHY THE STATISTIC IS NOT A NOISE-FLOOR MULTIPLE.

Two scripts needed the same two functions (`scripts/glm_kmer_floor_scale_probe.py` and
`scripts/glm_temperature_sweep.py`), so they live here once. `scripts/glm_infill_ladder.py` has a
THIRD function that looks like a duplicate and is not: its `_freq` counts a k-mer only when the
k-mer's START index falls in a given position set, because the ladder scores only the positions the
model generated. That is a different function with a different signature, and folding it in here
would mean one of the two callers silently counting the wrong k-mers. It stays where it is.

The extraction also fixes a reporting error that cost this project a frozen threshold.

The obvious way to report a k-mer distance is as a MULTIPLE of the noise floor -- the floor being the
L1 distance between two halves of the natural set, which is what "indistinguishable from natural"
costs at a finite sample size. That multiple is NOT comparable across k, and it is not comparable
across natural sets either. The floor scales as roughly sqrt(4**k / N): it RISES with k at fixed N,
because the same N sequences are spread over four times as many k-mer cells at every increment of k.
The distance to a uniform-random generator does NOT rise that way -- it is a fixed distributional
quantity. So "multiple of the floor" SHRINKS as k grows for purely mechanical reasons. Measured on
this project's own corpus at N=120: the uniform anchor sits at 2.01x the floor at k=4, 1.56x at k=5
and 1.28x at k=6. A threshold of "within 1.96x the floor" is therefore unreachable at k=5 by the
WORST POSSIBLE generator, which is how a bar can be written that no data can satisfy.

`position()` is the fix. It maps a raw L1 onto the interval between the floor and the uniform anchor:

    position = (observed - floor) / (uniform - floor)

0.0 means indistinguishable from natural at this sample size; 1.0 means as far from natural as a
uniform-random generator. Report this, and report the raw L1 beside it so nothing is lost -- but do
not report a floor multiple, and never compare one run's multiple against another's.

IT IS INVARIANT TO k. IT IS *NOT* INVARIANT TO N, AND AN EARLIER VERSION OF THIS DOCSTRING CLAIMED IT
WAS. Measured 2026-12-02 on a generator whose true distance from natural is constant by construction
(natural windows with 35% of bases randomised), holding everything but the sample size fixed:

    N=24   3,528 k-mers   floor 0.3209   position 0.0556
    N=48   7,056 k-mers   floor 0.2605   position 0.1473
    N=60   8,820 k-mers   floor 0.2061   position 0.2602
    N=120 17,640 k-mers   floor 0.1558   position 0.4600
    N=400 58,800 k-mers   floor 0.0753   position 0.4557

An eight-fold swing with nothing about the generator changing. The cause: the observed L1 and the
floor carry the SAME sampling noise, and L1 distances combine closer to in-quadrature than
additively, so at small N the observed L1 collapses onto the floor and the numerator goes to zero
whatever the real difference is. The bias is TOWARD ZERO, and zero reads as "indistinguishable from
natural" -- so it is FLATTERING, which is the direction that matters.

TWO CONSEQUENCES, both of which bit real artifacts here.

(1) NEVER compare positions measured at different N. The infill ladder's 48-window t0=1.0 rung
reported 0.1833 where the 120-window pre-registration reported 0.688 for the same quantity, and the
whole gap is this bias -- both instruments' floors were independently verified correct for their own N.

(2) RECOMPUTING THE FLOOR PER RUNG IS NECESSARY BUT NOT SUFFICIENT. If a sweep's counted k-mer total
varies across its rungs, the per-rung floor makes each floor correct while leaving the positions
incomparable, so the sweep's SHAPE is partly the bias above. Hold the counted k-mer total CONSTANT
across rungs -- subsample the counted positions to a fixed budget -- or the curve measures sample
size as much as it measures the model.
"""

from __future__ import annotations

from collections import Counter
from typing import Iterable, Sequence

BASES = "ACGT"


def freq(seqs: Iterable[str], k: int) -> Counter:
    """Count k-mer frequencies over `seqs`, normalised to sum to 1.

    Only k-mers drawn entirely from `BASES` are counted; anything else (an N, a mask token that
    escaped, a lowercase base) is skipped rather than folded into a wrong cell.
    """
    counts: Counter = Counter()
    total = 0
    for s in seqs:
        for i in range(len(s) - k + 1):
            kmer = s[i : i + k]
            if all(c in BASES for c in kmer):
                counts[kmer] += 1
                total += 1
    if total == 0:
        return Counter()
    return Counter({km: c / total for km, c in counts.items()})


def l1(p: Counter, q: Counter, vocab: Sequence[str]) -> float:
    """Total-variation-style L1 distance between two normalised k-mer distributions.

    Summed over the FULL vocabulary, not over observed keys only: a k-mer present in one
    distribution and absent from the other must contribute its full mass, and iterating over just
    one side's keys would silently drop the other side's unique k-mers.
    """
    return sum(abs(p.get(km, 0.0) - q.get(km, 0.0)) for km in vocab)


def position(observed_l1: float, floor_l1: float, uniform_l1: float) -> float | None:
    """Place a raw L1 on the floor-to-uniform interval. See the module docstring.

    Returns None when the interval is degenerate (uniform at or below the floor), which means the
    sample is too small for the two endpoints to be distinguishable at this k -- a refusal, not a 0.
    """
    span = uniform_l1 - floor_l1
    if span <= 0:
        return None
    return (observed_l1 - floor_l1) / span
