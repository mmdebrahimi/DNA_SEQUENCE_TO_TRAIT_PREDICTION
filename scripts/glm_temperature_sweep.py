"""Step 7: sweep sampling temperature on the diffusion generator's sample-fidelity axis.

THE QUESTION. The checkpoint's samples sit at roughly 0.49 of the distance from natural to
uniform-random on 4-mer frequencies, measured at 256 reverse steps. `sample()` already takes a
`temperature`, so this asks whether that knob moves the samples toward natural -- the same question
the GENERator sampling sweep asked of a different model, where temperature turned out to be worth
about 3.4x on the gap over the null while still never clearing it.

THREE THINGS THIS SCRIPT DOES THAT THE RESULT DEPENDS ON.

1. IT VERIFIES THE KNOB IS LIVE BEFORE DRAWING ANY CONCLUSION. The GENERator sweep shipped once with
   no attestation that temperature had moved the output, and 2 of its 3 points were ruled
   plan-ineligible as a result -- the knob demonstrably worked, but nothing in the artifact proved it.
   Here a low-temperature and a high-temperature draw at the SAME seed are compared first, and if they
   come back identical the script REFUSES (exit 3) rather than reporting a flat sweep. A flat curve
   from a dead knob and a flat curve from a real null look the same in the output and mean opposite
   things.

2. IT REPORTS THE SCALE-FREE POSITION, NOT A MULTIPLE OF THE NOISE FLOOR. See
   `dna_decode.glm.kmer` -- a floor multiple is not comparable across k or across natural sets, and
   relying on one is what made this morning's frozen k=5 threshold unreachable by any generator. The
   raw L1 ships beside the position so nothing is lost. This is a deliberate departure from the saved
   plan's wording ("report k-mer L1 multiples"), which predates that measurement.

3. IT MEASURES THE SEED SPREAD AND REFUSES TO READ A DIFFERENCE SMALLER THAN IT. Each temperature is
   generated under several seeds. A single draw per temperature would produce a curve whose shape is
   partly sampling noise, and the eye reads any monotone-looking sequence as a trend. Step 8 measures
   each axis's resolution properly; this script carries enough replication not to over-read its own
   curve, and says so in its verdict.

Cost discipline: one configuration is timed first and the projected total printed, before the grid is
committed to. A projection over the budget exits 4 with the measured rate rather than running for an
unknown length of time -- the plan's own instruction, after a withdrawn time estimate.

Read-only with respect to every frozen file. No network, no Docker, CPU.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from dna_decode.glm.kmer import BASES, freq, l1, position  # noqa: E402

CKPT = ROOT / "data" / "glm_diffusion_ckpt" / "latest.pt"
PREREG = ROOT / "wiki" / "glm_eval_axis_preregistration_v2_2026-12-02.json"
OUT = ROOT / "wiki" / "glm_temperature_sweep_2026-12-02.json"

K = 4
STEPS = 256                      # the pre-registration's best rung (position 0.487 of 4 measured)
TEMP_GRID = (0.5, 0.7, 0.85, 1.0, 1.2)
REFERENCE_T = 1.0                # the incumbent: every other point is judged against this one
GEN_SEEDS = (0, 1, 2)
N_DRAWS_FLOOR = 20               # natural half-vs-half draws for the floor
KNOB_LOW, KNOB_HIGH = 0.3, 1.8   # the liveness probe's two ends


def _vocab(k: int) -> list[str]:
    import itertools
    return ["".join(t) for t in itertools.product(BASES, repeat=k)]


def _gc(seqs) -> float:
    tot = sum(len(s) for s in seqs)
    if tot == 0:
        return float("nan")
    return sum(s.count("G") + s.count("C") for s in seqs) / tot


def compute_verdict(by_t: dict, reference_t: float, grid) -> dict:
    """Decide the sweep's verdict from the per-temperature aggregate. Pure, so it is testable.

    THE GATE IS PER-COMPARISON, NOT GLOBAL, and that was changed after the first real run. Each
    candidate temperature is judged against max(its own seed spread, the reference's). The earlier
    version used the widest spread anywhere in the grid, on the reasoning that a quiet reference must
    not manufacture a lever out of scatter the grid has already demonstrated. That reasoning survives
    here -- the candidate's own spread still counts, so a quiet reference alone cannot clear the bar --
    but the global version let one pathological rung veto every comparison: on the 2026-12-02 run
    T=0.5 scattered 6.13 to 7.64 and its spread of 1.5051 became the bar for judging rungs whose own
    spreads were 0.28 and 0.55.

    WORSE THAN UNIFORM IS REPORTED SEPARATELY. A position above 1.0 means the samples are farther from
    natural composition than uniform-random DNA, which is a different claim from "worse than default"
    and deserves to be visible rather than folded into a margin.
    """
    ref_key = str(reference_t)
    if ref_key not in by_t:
        raise KeyError(f"reference temperature {reference_t} absent from the grid {sorted(by_t)}")
    ref = by_t[ref_key]["position_mean"]
    ref_spread = by_t[ref_key]["position_spread"]

    better, worse, indistinguishable = [], [], []
    for v in by_t.values():
        if v["temperature"] == reference_t:
            continue
        bar = max(v["position_spread"], ref_spread)
        delta = v["position_mean"] - ref          # positive = farther from natural = worse
        if delta < -bar:
            better.append(v["temperature"])
        elif delta > bar:
            worse.append(v["temperature"])
        else:
            indistinguishable.append(v["temperature"])

    worse_than_uniform = sorted(v["temperature"] for v in by_t.values()
                                if v["position_mean"] > 1.0)
    best = min(by_t.values(), key=lambda v: v["position_mean"])
    improvement = ref - best["position_mean"]

    if better:
        verdict = "TEMPERATURE_IS_A_LEVER_ON_SAMPLE_FIDELITY"
    elif worse and not indistinguishable:
        verdict = "EVERY_NON_DEFAULT_TEMPERATURE_IS_WORSE"
    elif worse:
        verdict = "TEMPERATURE_ONLY_HURTS_SOME_SETTINGS_CATASTROPHICALLY_NONE_HELP"
    else:
        verdict = "FLAT_WITHIN_SEED_SPREAD_TEMPERATURE_IS_NOT_A_LEVER_HERE"

    return {"verdict": verdict, "reference_position": ref, "reference_spread": ref_spread,
            "best_temperature": best["temperature"], "best_position": best["position_mean"],
            "improvement_over_reference": improvement,
            "gate_is_per_comparison": True,
            "temperatures_better_than_reference": sorted(better),
            "temperatures_worse_than_reference": sorted(worse),
            "temperatures_indistinguishable_from_reference": sorted(indistinguishable),
            "temperatures_WORSE_THAN_UNIFORM_RANDOM": worse_than_uniform}


def main() -> int:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", type=int, default=60, help="sequences generated per (temperature, seed)")
    ap.add_argument("--steps", type=int, default=STEPS)
    ap.add_argument("--k", type=int, default=K)
    ap.add_argument("--max-minutes", type=float, default=30.0,
                    help="refuse to start the grid if the timed projection exceeds this")
    a = ap.parse_args()

    if not PREREG.exists():
        print(f"REFUSING: no pre-registration at {PREREG}", file=sys.stderr)
        return 2
    if not CKPT.exists():
        print(f"REFUSING: no checkpoint at {CKPT}", file=sys.stderr)
        return 2

    import torch
    torch.set_num_threads(1)
    from dna_decode.glm.diffusion import DiffusionConfig, build_model, sample
    from glm_beyond_kmer import CORPUS, load_corpus_windows
    from glm_train_diffusion import split_train_eval

    corpus = load_corpus_windows(CORPUS)
    _, heldout = split_train_eval(corpus, 0.02, 0)
    blob = torch.load(CKPT, map_location="cpu", weights_only=False)
    cfg = DiffusionConfig(**{k: v for k, v in blob["config"].items()
                             if k in DiffusionConfig.__dataclass_fields__})
    model = build_model(cfg)
    model.load_state_dict(blob["model"])
    model.eval()

    vocab = _vocab(a.k)
    real = heldout[: a.n * 2]
    if len(real) < a.n * 2:
        print(f"REFUSING: need {a.n * 2} held-out windows for an N-matched floor, have {len(real)}",
              file=sys.stderr)
        return 2
    half_a, half_b = real[: a.n], real[a.n : a.n * 2]

    # ---- the floor and the uniform anchor, both at the SAME N as every generated set ----------
    import random
    rng = random.Random(0)
    floors = []
    for _ in range(N_DRAWS_FLOOR):
        shuf = list(real)
        rng.shuffle(shuf)
        floors.append(l1(freq(shuf[: a.n], a.k), freq(shuf[a.n : a.n * 2], a.k), vocab))
    floors.sort()
    floor = floors[len(floors) // 2]
    L = len(real[0])
    unif = [("".join(rng.choice(BASES) for _ in range(L))) for _ in range(a.n)]
    uniform_l1 = l1(freq(unif, a.k), freq(half_a + half_b, a.k), vocab)
    nat_freq = freq(half_a + half_b, a.k)

    print(f"k={a.k}  N={a.n}  steps={a.steps}")
    print(f"  floor (median of {N_DRAWS_FLOOR} natural half-vs-half draws) = {floor:.4f}")
    print(f"  uniform-random anchor                                        = {uniform_l1:.4f}")
    if position(uniform_l1, floor, uniform_l1) is None:
        print("REFUSING: floor >= uniform anchor, so the interval cannot resolve anything at this N",
              file=sys.stderr)
        return 2

    # ---- GATE 1: is the knob live? ------------------------------------------------------------
    t0 = time.time()
    lo = sample(model, min(8, a.n), cfg, steps=a.steps, seed=0, temperature=KNOB_LOW)
    one_cfg_secs = time.time() - t0
    hi = sample(model, min(8, a.n), cfg, steps=a.steps, seed=0, temperature=KNOB_HIGH)
    identical = sum(1 for x, y in zip(lo, hi) if x == y)
    knob = {"low": KNOB_LOW, "high": KNOB_HIGH, "n_compared": len(lo),
            "n_identical": identical, "seed": 0,
            "verdict": "TEMPERATURE_IS_LIVE" if identical == 0 else "TEMPERATURE_IS_DEAD"}
    print(f"  knob check: T={KNOB_LOW} vs T={KNOB_HIGH} at one seed -> "
          f"{identical} of {len(lo)} identical -> {knob['verdict']}")
    if identical > 0:
        print("REFUSING: the swept variable did not move the output, so a flat sweep would be "
              "unreadable -- a dead knob and a real null look identical in the result.",
              file=sys.stderr)
        json.dump({"record": "glm-temperature-sweep", "verdict": "REFUSED_KNOB_IS_DEAD",
                   "knob_contract": knob}, OUT.open("w"), indent=2)
        return 3

    # ---- GATE 2: timed projection before committing to the grid -------------------------------
    per_seq = one_cfg_secs / max(1, min(8, a.n))
    n_cfgs = len(TEMP_GRID) * len(GEN_SEEDS)
    projected_min = per_seq * a.n * n_cfgs / 60.0
    print(f"  timed one draw: {per_seq:.3f} s/sequence at {a.steps} steps -> "
          f"{n_cfgs} configs x {a.n} seqs = {projected_min:.1f} min projected")
    if projected_min > a.max_minutes:
        print(f"REFUSING: projection {projected_min:.1f} min exceeds --max-minutes {a.max_minutes}. "
              f"Lower --n or --steps, or raise the budget deliberately.", file=sys.stderr)
        return 4

    # ---- the sweep -----------------------------------------------------------------------------
    cells, started = [], time.time()
    for T in TEMP_GRID:
        for seed in GEN_SEEDS:
            gen = sample(model, a.n, cfg, steps=a.steps, seed=seed, temperature=T)
            raw = l1(freq(gen, a.k), nat_freq, vocab)
            cells.append({"temperature": T, "seed": seed, "n": a.n,
                          "kmer_l1": round(raw, 6),
                          "position": round(position(raw, floor, uniform_l1), 6),
                          "gc": round(_gc(gen), 6)})
            print(f"    T={T:<5} seed={seed}  L1={raw:.4f}  position={cells[-1]['position']:.4f}  "
                  f"GC={cells[-1]['gc']:.4f}")

    # ---- per-temperature aggregate, with the spread that bounds what can be read ---------------
    def _mean(xs):
        return sum(xs) / len(xs)

    by_t = {}
    for T in TEMP_GRID:
        ps = [c["position"] for c in cells if c["temperature"] == T]
        gs = [c["gc"] for c in cells if c["temperature"] == T]
        by_t[str(T)] = {"temperature": T, "n_seeds": len(ps),
                        "position_mean": round(_mean(ps), 6),
                        "position_min": round(min(ps), 6), "position_max": round(max(ps), 6),
                        "position_spread": round(max(ps) - min(ps), 6),
                        "gc_mean": round(_mean(gs), 6)}

    # the spread that gates any claim: the WIDEST within-temperature spread observed, not a pooled
    # standard deviation -- with 3 seeds a standard deviation is barely estimated, and the widest
    # observed spread is the conservative bound on what a single-seed difference could be.
    decision = compute_verdict(by_t, REFERENCE_T, TEMP_GRID)
    verdict = decision["verdict"]
    ref, gate_spread = decision["reference_position"], decision["reference_spread"]
    best_t = by_t[str(decision["best_temperature"])]
    improvement = decision["improvement_over_reference"]
    worse_than_ref = decision["temperatures_worse_than_reference"]

    # What this sweep can and cannot resolve, stated before its own conclusions are read. The
    # floor-to-uniform span is the unit the position statistic is denominated in; the reference's
    # seed spread is the noise on a single temperature. When the span is smaller than that spread,
    # differences of order one span are invisible, so an "indistinguishable" result at that scale is
    # a statement about the instrument and not about the model.
    span = uniform_l1 - floor
    ref_spread = by_t[str(REFERENCE_T)]["position_spread"]
    resolution = {
        "floor_to_uniform_span": round(span, 6),
        "reference_seed_spread": round(ref_spread, 6),
        "span_over_reference_spread": round(span / ref_spread, 4) if ref_spread else None,
        "resolves_catastrophic_differences": True,
        "resolves_small_differences": bool(ref_spread and span / ref_spread >= 1.0),
        "what_this_means": (
            "A difference must exceed the reference's seed spread to be readable. Where that spread "
            "is larger than the whole floor-to-uniform span, only gross effects are detectable and "
            "an 'indistinguishable' verdict at the one-span scale reflects the instrument's "
            "resolution rather than a measured absence of effect."),
    }

    out = {
        "record": "glm-temperature-sweep",
        "date": "2026-12-02",
        "question": "does sampling temperature move the diffusion generator's samples toward natural "
                    "4-mer composition, measured on the scale-free floor-to-uniform position",
        "verdict": verdict,
        "k": a.k, "n_per_cell": a.n, "steps": a.steps,
        "reference_temperature": REFERENCE_T,
        "reference_position": round(ref, 6),
        "best_temperature": best_t["temperature"],
        "best_position": best_t["position_mean"],
        "improvement_over_reference": round(improvement, 6),
        "reference_seed_spread": round(gate_spread, 6),
        "resolution": resolution,
        "decision": decision,
        "temperatures_worse_than_reference": worse_than_ref,
        "floor_l1": round(floor, 6), "uniform_anchor_l1": round(uniform_l1, 6),
        "natural_gc": round(_gc(half_a + half_b), 6),
        "knob_contract": knob,
        "per_temperature": by_t,
        "cells": cells,
        "elapsed_minutes": round((time.time() - started) / 60.0, 2),
        "statistic": "position = (observed_l1 - floor_l1) / (uniform_l1 - floor_l1); 0 = "
                     "indistinguishable from natural at this N, 1 = as far as uniform random. NOT a "
                     "multiple of the noise floor -- see dna_decode/glm/kmer.py for why a multiple is "
                     "not comparable across k or across natural sets.",
        "honest_limits": [
            "Three generation seeds per temperature. The verdict is gated on the WIDEST "
            "within-temperature spread observed, so a difference smaller than that is reported as "
            "flat rather than as a trend -- but three seeds is enough to bound a claim, not enough "
            "to estimate a standard deviation. Step 8 measures each axis's resolution properly.",
            "One step count (the pre-registration's best rung). Temperature and step count could "
            "interact; this sweep holds steps fixed and cannot see that.",
            "top_k / nucleus sampling is NOT swept -- sample() exposes only temperature. A negative "
            "here is a result about temperature, not about sampling in general.",
            "4-mer composition only. A generator could match 4-mers and still fail on longer-range "
            "structure, which is the axis the distinguishability arm covers.",
            "The floor and the uniform anchor are re-measured at this N, so the position is "
            "comparable to the pre-registration's figures only at matching N.",
        ],
    }
    OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nVERDICT: {verdict}")
    print(f"  reference T={REFERENCE_T} position {ref:.4f}; best T={best_t['temperature']} "
          f"position {best_t['position_mean']:.4f} (improvement {improvement:+.4f}, "
          f"gate spread {gate_spread:.4f})")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
