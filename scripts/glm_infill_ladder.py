"""Sweep how much real context the model is given, and watch sample fidelity move. P4-v2.

THE QUESTION. Free-running generation sits at 0.49 of the distance from natural to uniform-random on
4-mer frequencies, while density evaluation -- every prediction conditioned on real sequence -- puts
the model slightly AHEAD of an order-3 chain in-distribution. Those are the two extremes of one axis.
`infill` interpolates: mask a fraction t0 of real sequence and fill only those positions. If fidelity
degrades smoothly as t0 rises, small conditional errors are COMPOUNDING once the model conditions on
itself. If the curve is flat, the per-position marginals are simply wrong. Different defects,
different fixes, and the arm cannot choose between them without this.

TWO METHOD FIXES, each of which would otherwise have produced a curve shape that was an ARTIFACT:

(1) THE FLOOR IS RECOMPUTED AT EVERY RUNG, from the REAL bases at the SAME masked positions. The
    count of generated k-mers varies by an order of magnitude across the grid -- a t0=0.1 rung
    generates a tenth of what t0=1.0 does -- and the k-mer noise floor scales as sqrt(4^k / N). A
    FIXED floor therefore makes the curve partly a function of count rather than of fidelity, which
    is the same scale defect that made a frozen k=5 threshold unreachable by any generator (see
    wiki/glm_eval_axis_preregistration_v2_2026-12-02.json). Recomputing per rung matches the count by
    construction.

(2) SEVERAL MASK SEEDS. One seed gives NESTED masks across rungs -- a single draw dressed as a sweep.
    Monotonicity is read across seeds, and "monotone" means monotone beyond the measured spread.

THE STATISTIC IS SCALE-FREE: position = (observed - floor) / (uniform - floor), where all three are
measured on the SAME positions at the SAME count. 0.0 is indistinguishable from natural, 1.0 is as
far from natural as uniform random.

COUNTING RULE: a k-mer counts when its START index is a GENERATED position. Restricting to k-mers
lying ENTIRELY inside generated runs was considered and rejected: at low t0 the generated positions
are scattered singletons, so almost no k-mer qualifies and the rung collapses to noise. The start
rule keeps the count proportional to the number of generated positions, which is what makes the
per-rung floor meaningful. Every vector in a rung is counted by this identical rule.
"""
from __future__ import annotations

import itertools
import json
import random
import statistics
import sys
import time
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

CKPT = ROOT / "data" / "glm_diffusion_ckpt" / "latest.pt"
OUT = ROOT / "wiki" / "glm_infill_ladder_2026-12-02.json"
PREREG = ROOT / "wiki" / "glm_eval_axis_preregistration_v2_2026-12-02.json"

BASES = "ACGT"
K = 4
T0_GRID = (0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.0)
MASK_SEEDS = (0, 1, 2, 3, 4)
EVAL_FRACTION, SPLIT_SEED = 0.02, 0


def _freq(seqs_positions, k):
    """k-mer frequencies counting a k-mer when its START index is in the given position set."""
    vocab = ["".join(t) for t in itertools.product(BASES, repeat=k)]
    c, n = Counter(), 0
    for seq, pos in seqs_positions:
        for i in pos:
            if i + k <= len(seq):
                kmer = seq[i:i + k]
                if set(kmer) <= set(BASES):
                    c[kmer] += 1
                    n += 1
    return ({v: c[v] / n for v in vocab} if n else None), n, vocab


def _l1(p, q, vocab):
    return sum(abs(p[v] - q[v]) for v in vocab)


def main() -> int:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n-windows", type=int, default=48)
    ap.add_argument("--steps", type=int, default=64)
    ap.add_argument("--k", type=int, default=K)
    a = ap.parse_args()

    if not PREREG.exists():
        print(f"REFUSING: no pre-registration at {PREREG}; the reading rule must be frozen BEFORE "
              f"any number from this script is read", file=sys.stderr)
        return 2

    import torch
    torch.set_num_threads(1)
    from dna_decode.glm.diffusion import (DiffusionConfig, build_model, corrupt, decode,
                                          encode, infill)
    from glm_beyond_kmer import CORPUS, load_corpus_windows
    from glm_train_diffusion import split_train_eval

    if not CKPT.exists():
        print(f"REFUSING: no checkpoint at {CKPT}", file=sys.stderr)
        return 4

    corpus = load_corpus_windows(CORPUS)
    _, heldout = split_train_eval(corpus, EVAL_FRACTION, SPLIT_SEED)
    blob = torch.load(CKPT, map_location="cpu", weights_only=False)
    cfg = DiffusionConfig(**{k: v for k, v in blob["config"].items()
                             if k in DiffusionConfig.__dataclass_fields__})
    model = build_model(cfg)
    model.load_state_dict(blob["model"])
    model.eval()

    real = heldout[:a.n_windows * 2]            # doubled: half A / half B gives the floor
    if len(real) < a.n_windows * 2:
        print(f"REFUSING: need {a.n_windows*2} held-out windows, have {len(real)}", file=sys.stderr)
        return 5
    half = a.n_windows
    x_all = encode(real, cfg.length)
    rng_u = random.Random(12345)

    print(f"infill ladder: k={a.k}, {half}+{half} held-out windows, steps={a.steps}, "
          f"{len(MASK_SEEDS)} mask seeds, grid {T0_GRID}")
    rungs, t_start = [], time.time()
    for t0 in T0_GRID:
        per_seed = []
        for ms in MASK_SEEDS:
            gen_a, mask_a = infill(model, x_all[:half], t0, steps=a.steps, seed=ms, mask_seed=ms + 7)
            pos_a = [[int(i) for i in row.nonzero().flatten().tolist()] for row in mask_a]
            real_a = decode(x_all[:half])
            # The SAME masking rule applied to the OTHER half, so the floor is natural-vs-natural
            # at the same count and the same positional structure. `corrupt` is called directly
            # rather than via infill(steps=1): only the MASK is wanted here, and generating half B
            # would spend a model forward pass whose output is discarded. The generator is seeded
            # exactly as infill seeds its own mask stream, so the two halves are masked comparably.
            g_b = torch.Generator().manual_seed(ms + 7)
            _, mask_b = corrupt(x_all[half:2 * half],
                                torch.full((half,), float(t0)), generator=g_b)
            pos_b = [[int(i) for i in row.nonzero().flatten().tolist()] for row in mask_b]
            real_b = decode(x_all[half:2 * half])

            f_gen, n_gen, vocab = _freq(list(zip(gen_a, pos_a)), a.k)
            f_ra, n_ra, _ = _freq(list(zip(real_a, pos_a)), a.k)
            f_rb, _, _ = _freq(list(zip(real_b, pos_b)), a.k)
            uni = ["".join(rng_u.choice(BASES) for _ in range(cfg.length)) for _ in range(half)]
            f_un, _, _ = _freq(list(zip(uni, pos_a)), a.k)
            if None in (f_gen, f_ra, f_rb, f_un):
                continue
            floor = _l1(f_ra, f_rb, vocab)
            observed = _l1(f_gen, f_ra, vocab)
            uniform = _l1(f_un, f_ra, vocab)
            span = uniform - floor
            per_seed.append({
                "mask_seed": ms, "n_kmers": n_gen, "floor": round(floor, 4),
                "observed": round(observed, 4), "uniform": round(uniform, 4),
                "position": (round((observed - floor) / span, 4) if span > 1e-9 else None),
            })
        poss = [r["position"] for r in per_seed if r["position"] is not None]
        rung = {
            "t0": t0, "n_seeds": len(per_seed),
            "n_kmers_median": int(statistics.median(r["n_kmers"] for r in per_seed)) if per_seed else 0,
            "position_median": round(statistics.median(poss), 4) if poss else None,
            "position_min": round(min(poss), 4) if poss else None,
            "position_max": round(max(poss), 4) if poss else None,
            "position_spread": round(max(poss) - min(poss), 4) if len(poss) > 1 else None,
            "floor_median": round(statistics.median(r["floor"] for r in per_seed), 4) if per_seed else None,
            "per_seed": per_seed,
        }
        rungs.append(rung)
        print(f"  t0={t0:<4} position {rung['position_median']}  "
              f"[{rung['position_min']}, {rung['position_max']}]  "
              f"floor {rung['floor_median']}  n_kmers {rung['n_kmers_median']:,}  "
              f"({time.time()-t_start:.0f}s)")

    meds = [(r["t0"], r["position_median"]) for r in rungs if r["position_median"] is not None]
    spreads = [r["position_spread"] for r in rungs if r["position_spread"] is not None]
    typ_spread = statistics.median(spreads) if spreads else None
    monotone = all(b >= aa for (_, aa), (_, b) in zip(meds, meds[1:])) if len(meds) > 1 else None
    rise = (meds[-1][1] - meds[0][1]) if len(meds) > 1 else None
    if len(meds) < 3:
        verdict = "INDETERMINATE_TOO_FEW_RUNGS"
    elif typ_spread is not None and rise is not None and abs(rise) <= typ_spread:
        verdict = "FLAT_WITHIN_SEED_SPREAD_COMPOUNDING_NOT_SUPPORTED"
    elif monotone and rise > 0:
        verdict = "MONOTONE_RISE_COMPOUNDING_SUPPORTED"
    elif rise > 0:
        verdict = "RISES_BUT_NOT_MONOTONE"
    else:
        verdict = "FALLS_WITH_T0_UNEXPECTED"

    OUT.write_text(json.dumps({
        "record": "glm-infill-ladder-v1", "date": "2026-12-02",
        "prediction_being_tested": "P4-v2 in " + str(PREREG.name),
        "k": a.k, "n_windows_per_half": half, "steps": a.steps,
        "mask_seeds": list(MASK_SEEDS), "t0_grid": list(T0_GRID),
        "statistic": "position = (observed - floor) / (uniform - floor), all three on the SAME "
                     "positions at the SAME count; 0 = indistinguishable from natural, 1 = uniform",
        "counting_rule": "a k-mer counts when its START index is a GENERATED position",
        "verdict": verdict,
        "rise_across_grid": rise, "typical_seed_spread": typ_spread,
        "monotone_in_medians": monotone,
        "rungs": rungs,
        "honest_limits": [
            "The floor is recomputed per rung from the real bases at the same masked positions, so "
            "the curve's shape is not a function of how many k-mers each rung generates. A FIXED "
            "floor would have made it one.",
            "Monotonicity is judged against the measured seed-to-seed spread, not against zero.",
            "The t0=1.0 rung is free-running generation and should land near the committed 0.49.",
            "One checkpoint, one k, one corpus split. This measures sample fidelity on k-mer "
            "marginals, which is NOT the same as the distinguishability axis and must not replace it.",
        ],
    }, indent=2), encoding="utf-8")
    print(f"\nverdict: {verdict}  (rise {rise}, typical seed spread {typ_spread})\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
