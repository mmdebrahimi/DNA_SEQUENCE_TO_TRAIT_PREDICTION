"""Does the activity conditioning reach the OUTPUT DISTRIBUTION, independently of the oracle?

WHY THIS EXISTS. The oracle says the generator does not order its samples by requested activity
(seed 0: 0.0332, seed 1: 0.0948, against a matched uniform control of 0.0301 and a 4-mer null of
0.2073). That is ONE instrument. Before promoting a longer-training or larger-model arm it is worth
asking a question that instrument cannot answer: does the requested band change the sequences AT
ALL, by a statistic the oracle plays no part in?

THE READINGS ARE FIXED HERE, BEFORE ANY NUMBER IS COMPUTED, so that whatever comes out cannot be
rationalised afterwards. Two measurements, and the SECOND one is what makes the first interpretable:

  (A) REAL training sequences, GC fraction by their own activity band. This establishes whether a
      compositional gradient EXISTS to be learned. Without it the probe is meaningless -- a flat
      generated profile would be the correct imitation of a flat real one.

  (B) GENERATED sequences, GC fraction by REQUESTED band.

  real gradient PRESENT and generated gradient PRESENT, same sign
      -> the conditioning reaches the output distribution. The generator learned a real
         compositional correlate of activity and still did not order by activity under the oracle.
         That is consistent with an undertrained or under-capacity model, so DURATION and SIZE
         remain live arms.
  real gradient PRESENT and generated gradient ABSENT
      -> the conditioning does NOT reach the output. The band embedding moves the logits (measured
         in both runs' preflight) and the output distribution does not move with it. More steps at
         the same size would not fix that, so the duration arm is the WRONG next move and the
         conditioning MECHANISM is where to look.
  real gradient PRESENT and generated gradient PRESENT but OPPOSITE in sign
      -> the model inverted the correlate. Not a capacity story; a conditioning-wiring story.
  real gradient ABSENT
      -> GC is the wrong probe. Report that and say so; do NOT reach for a different statistic in
         the same run and quote whichever one speaks, which is fishing.

HONEST LIMITS, fixed here too. GC fraction is a crude summary -- a real relationship could live in
dinucleotides or motifs and be invisible to it, so an ABSENT generated gradient under a PRESENT real
one bounds what the model reproduced, never what it could ever reproduce. The real-side gradient is
measured on the training folds the generator actually saw. And this says nothing about in-vivo
activity: it is a statement about sequence composition, not function.
"""
from __future__ import annotations

import json
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.glm_human_activity_oracle import (  # noqa: E402
    ADAPTOR, LOCAL_DIR, GENERATOR_FOLDS, load_cell,
)
from scripts.glm_human_stratified_null import quintiles  # noqa: E402

N_BINS = 5


def gc(seq: str) -> float:
    s = seq.upper()
    return (s.count("G") + s.count("C")) / len(s) if s else float("nan")


def _strip(seq: str) -> str:
    return seq[ADAPTOR:len(seq) - ADAPTOR]


def real_gc_by_band(cell: str, data_dir: Path) -> dict:
    recs, _ = load_cell(cell, data_dir)
    train = [r for r in recs if r.fold in GENERATOR_FOLDS]
    strata = quintiles(train, N_BINS)
    out = []
    for i, stratum in enumerate(strata):
        vals = [gc(_strip(r.seq)) for r in stratum]
        out.append({"band": i, "n": len(vals), "mean_gc": round(statistics.fmean(vals), 5),
                    "sd": round(statistics.stdev(vals), 5) if len(vals) > 1 else 0.0})
    return {"n_train": len(train), "by_band": out,
            "span": round(out[-1]["mean_gc"] - out[0]["mean_gc"], 5)}


def generated_gc_by_band(samples: Path) -> dict:
    rows = [l.rstrip("\n") for l in samples.open(encoding="utf-8")]
    hdr = rows[0].split("\t")
    if hdr != ["target_bin", "sequence"]:
        raise SystemExit("REFUSE: %s header is %r" % (samples.name, hdr))
    by: dict[int, list[float]] = {}
    for line in rows[1:]:
        if not line:
            continue
        b, seq = line.split("\t")
        if len(seq) != 200:
            raise SystemExit("REFUSE: %s has a %d bp sequence, expected 200" % (samples.name, len(seq)))
        by.setdefault(int(b), []).append(gc(seq))
    out = [{"band": b, "n": len(v), "mean_gc": round(statistics.fmean(v), 5),
            "sd": round(statistics.stdev(v), 5) if len(v) > 1 else 0.0}
           for b, v in sorted(by.items())]
    return {"n": sum(len(v) for v in by.values()), "by_band": out,
            "span": round(out[-1]["mean_gc"] - out[0]["mean_gc"], 5)}


# ---------------------------------------------------------------------------------------------
# SECOND QUESTION, added after the first returned a clean PRESENT/PRESENT. This is not fishing for
# a statistic that speaks -- the first probe answered, and this asks a DIFFERENT question with its
# own reading fixed before computing.
#
# WHY ASK IT. The generator reproduces ~75-80% of the real GC-by-band gradient, yet scores 0.03-0.09
# under the oracle against a STRATIFIED 4-MER MARKOV null at 0.2073. That null reproduces 4-mer
# statistics per activity stratum BY CONSTRUCTION. So the comparison the generator loses is
# specifically against higher-order conditional composition, while the statistic it demonstrably
# learned is first-order.
#
# READINGS, FIXED HERE:
#   generated 4-mer profiles track the real ones per band about as well as GC does
#       -> the deficit is NOT in conditional composition at this order either, and the oracle is
#          reading something further from composition. Duration/size stay live but the mechanism
#          account above gets no support.
#   generated 4-mer profiles track the real ones MUCH WORSE than GC does
#       -> the model learned first-order conditional structure and not fourth-order. That is a
#          CAPACITY/DURATION story with a concrete shape, and it predicts the duration arm should
#          move the 4-mer agreement before it moves the oracle score -- a cheap mid-run check.
#   no difference measurable at n=240 per band
#       -> say so. 240 sequences is thin for a 256-dimensional profile and that is a real limit.
#
# HONEST LIMIT: a k-mer profile distance is not the oracle's quantity. Agreement here would not mean
# the generator designs to spec, and disagreement would not prove capacity is the binding constraint.
# It bounds WHERE the reproduction stops, nothing more.

def kmer_profile(seqs: list[str], k: int) -> dict[str, float]:
    counts: dict[str, int] = {}
    total = 0
    for s in seqs:
        u = s.upper()
        for i in range(len(u) - k + 1):
            w = u[i:i + k]
            if set(w) <= set("ACGT"):
                counts[w] = counts.get(w, 0) + 1
                total += 1
    return {w: c / total for w, c in counts.items()} if total else {}


def profile_distance(a: dict[str, float], b: dict[str, float]) -> float:
    """Total variation distance: half the L1 between two frequency profiles. 0 = identical."""
    keys = set(a) | set(b)
    return 0.5 * sum(abs(a.get(w, 0.0) - b.get(w, 0.0)) for w in keys)
