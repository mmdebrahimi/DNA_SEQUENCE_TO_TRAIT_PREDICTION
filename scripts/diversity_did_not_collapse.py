#!/usr/bin/env python
"""Did longer training buy band-conditioning by COLLAPSING diversity?

A GAP IN MY OWN PRE-REGISTRATION, found before the duration data existed and closed here rather
than noted. The primary statistic is `spearman(band index, oracle score)` over the pooled draws.
That statistic is BLIND to within-band variety: a generator that emitted the SAME band-typical
sequence 1920 times per band would score a near-perfect monotonicity and be worthless for design.
So a rising curve is not self-evidently a win, and nothing registered so far could tell the two
apart.

THE SCALE IS MEASURED, NOT ASSERTED. Real K562 fold-9 held-out elements, 200 nt, per band:
distinct fraction 1.0000 in every band, mean pairwise Hamming 0.7495 / 0.7494 / 0.7500 / 0.7509 /
0.7454 (sd ~0.033 over sampled pairs). That is 0.75 -- the maximum for four equiprobable letters --
so real MPRA elements are mutually unrelated, and the reference is effectively band-independent.

TWO READINGS, deliberately of different strengths:

  distinct fraction   DERIVED, needs no threshold. Real is exactly 1.0000, so ANY exact duplicate
                      is collapse and the magnitude speaks for itself.
  pairwise Hamming    the bar is ASSERTED and labelled so: below 0.90 x real (0.6741) sequences
                      share 32.5% of positions instead of 25%, which is materially more alike.
                      A significance test would be the WRONG bar here -- with 3000 sampled pairs
                      the SE of the mean is ~0.0006, so almost any drop is "significant" while
                      only a large one matters for design.

THE VERDICT THAT MATTERS IS THE CONTRADICTION. `RHO_ROSE_WHILE_DIVERSITY_FELL` means the duration
curve's apparent win was bought by the generator narrowing, and in that case the primary verdict
must be reported WITH this one, never alone. This readout can contradict the primary; it can never
rescue it -- a healthy diversity reading adds nothing to a flat score.

Free by construction: it reads the SAME draw directories the other two scorers read, so it costs
no GPU and no extra sampling.
"""
from __future__ import annotations

import argparse
import json
import random
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.glm_human_activity_oracle import (  # noqa: E402
    ADAPTOR, LOCAL_DIR, WORKING_HELD_OUT_FOLDS,
)
from scripts.glm_human_stratified_null import quintiles  # noqa: E402
from dna_decode.glm.lentimpra import load_cell  # noqa: E402
from scripts.kmer_gap_at_the_oracles_order import generated_by_band  # noqa: E402
from scripts.score_sampling_spread import assert_weights_are_shared, load_draws  # noqa: E402

N_BINS = 5
#: Measured on real K562 fold-9 held-out elements, per band, 3000 sampled pairs each.
REAL_HAMMING_BY_BAND = (0.7495, 0.7494, 0.7500, 0.7509, 0.7454)
REAL_HAMMING = round(statistics.fmean(REAL_HAMMING_BY_BAND), 4)   # 0.7490
REAL_DISTINCT = 1.0000
#: ASSERTED, and labelled as such in the record. See the module docstring for why a significance
#: test is the wrong instrument for this question.
COLLAPSE_FRACTION = 0.90
PAIR_SAMPLES = 3000
PAIR_SEED = 7


def band_diversity(seqs: list[str], rng: random.Random) -> dict:
    """Distinct fraction and mean pairwise Hamming (sampled) for one band."""
    if len(seqs) < 2:
        return {"n": len(seqs), "distinct_fraction": None, "mean_pairwise_hamming": None}
    distinct = len(set(seqs)) / len(seqs)
    d = []
    for _ in range(PAIR_SAMPLES):
        i, j = rng.randrange(len(seqs)), rng.randrange(len(seqs))
        if i == j:
            continue
        a, b = seqs[i], seqs[j]
        n = min(len(a), len(b))
        d.append(sum(1 for x, y in zip(a[:n], b[:n]) if x != y) / n)
    return {"n": len(seqs), "distinct_fraction": round(distinct, 4),
            "mean_pairwise_hamming": round(statistics.fmean(d), 4) if d else None}


def summarise(by_band: dict[int, list[str]], rng: random.Random) -> dict:
    per = {qi: band_diversity(by_band[qi], rng) for qi in sorted(by_band)}
    ham = [p["mean_pairwise_hamming"] for p in per.values()
           if p["mean_pairwise_hamming"] is not None]
    dis = [p["distinct_fraction"] for p in per.values() if p["distinct_fraction"] is not None]
    return {"per_band": {str(k): v for k, v in per.items()},
            "mean_pairwise_hamming": round(statistics.fmean(ham), 4) if ham else None,
            "min_distinct_fraction": round(min(dis), 4) if dis else None,
            "ratio_to_real_hamming": round(statistics.fmean(ham) / REAL_HAMMING, 4) if ham else None}


def classify(per_step: dict[int, dict], rho: dict[int, float] | None = None) -> tuple[str, dict]:
    """Verdict over the checkpoint series. First match wins."""
    steps = sorted(per_step)
    ham = [per_step[s]["mean_pairwise_hamming"] for s in steps]
    dis = [per_step[s]["min_distinct_fraction"] for s in steps]
    floor = COLLAPSE_FRACTION * REAL_HAMMING
    facts = {"steps": steps, "hamming": ham, "min_distinct": dis,
             "collapse_floor": round(floor, 4), "real_hamming": REAL_HAMMING,
             "hamming_fell": round(ham[0] - ham[-1], 4) if len(ham) > 1 else None}
    if any(h is None for h in ham):
        return "INCONCLUSIVE_A_CHECKPOINT_HAD_NO_MEASURABLE_DIVERSITY", facts
    if any(d is not None and d < 1.0 for d in dis):
        return "DUPLICATES_PRESENT_REAL_SEQUENCES_HAVE_NONE", facts
    below = [s for s, h in zip(steps, ham) if h < floor]
    if below:
        facts["below_floor"] = below
        if rho and len(steps) > 1 and rho[steps[-1]] > rho[steps[0]]:
            return "RHO_ROSE_WHILE_DIVERSITY_FELL", facts
        return "DIVERSITY_BELOW_THE_COLLAPSE_FLOOR", facts
    if len(ham) > 1 and ham[-1] < ham[0] and rho and rho[steps[-1]] > rho[steps[0]]:
        return "DIVERSITY_DRIFTED_DOWN_BUT_STAYED_ABOVE_THE_FLOOR", facts
    return "DIVERSITY_HELD", facts


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--real-only", action="store_true",
                    help="re-measure the real reference and exit (no draws needed)")
    ap.add_argument("--draws-root", default=None,
                    help="directory holding draws_step<N>/ subdirectories")
    ap.add_argument("--draws-prefix", default="draws_step",
                    help="directory-name prefix before the step number; the shuffled-label arm "
                         "writes draws_shuffled_step<N>")
    ap.add_argument("--steps", default="54000,72000,90000,108000")
    ap.add_argument("--rho", default=None,
                    help='optional JSON {"54000": 0.07, ...} so the contradiction verdict can fire')
    ap.add_argument("--cell", default="K562")
    ap.add_argument("--data-dir", default=str(LOCAL_DIR))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    rng = random.Random(PAIR_SEED)
    recs, _ = load_cell(a.cell, Path(a.data_dir))
    held = [r for r in recs if r.fold == sorted(WORKING_HELD_OUT_FOLDS)[0]]
    real = {qi: [r.seq[ADAPTOR:len(r.seq) - ADAPTOR] for r in st]
            for qi, st in enumerate(quintiles(held, N_BINS))}
    rs = summarise(real, rng)
    print("REAL reference (%s held fold %d):" % (a.cell, sorted(WORKING_HELD_OUT_FOLDS)[0]))
    print("  mean pairwise Hamming %.4f | min distinct fraction %.4f"
          % (rs["mean_pairwise_hamming"], rs["min_distinct_fraction"]))
    print("  pinned constant REAL_HAMMING %.4f | collapse floor %.4f (%.2f x real, ASSERTED)"
          % (REAL_HAMMING, COLLAPSE_FRACTION * REAL_HAMMING, COLLAPSE_FRACTION))
    drift = abs(rs["mean_pairwise_hamming"] - REAL_HAMMING)
    print("  pinned-vs-remeasured drift %.4f %s" % (drift, "OK" if drift < 0.01 else "DRIFTED"))
    if a.draws_root:
        root = Path(a.draws_root)
        steps = [int(x) for x in a.steps.split(",") if x.strip()]
        rho = {int(k): v for k, v in json.loads(a.rho).items()} if a.rho else None
        per_step: dict[int, dict] = {}
        print("\nper-checkpoint diversity:")
        for st in steps:
            d = root / ("%s%d" % (a.draws_prefix, st))
            if not d.is_dir():
                print("REFUSE: missing %s" % d)
                return 3
            # Inherit the shared-weights refusal: a directory mixing checkpoints would give a
            # diversity number pooled across weight states, which answers nothing.
            assert_weights_are_shared(load_draws(d))
            gen = generated_by_band(sorted(d.glob("samples_*.tsv")))
            if sorted(gen) != list(range(N_BINS)):
                print("REFUSE: %s covers bands %s, expected 0..%d" % (d, sorted(gen), N_BINS - 1))
                return 3
            per_step[st] = summarise(gen, random.Random(PAIR_SEED))
            print("  step %6d  hamming %.4f (%.3f x real)  min distinct %.4f  n/band %d"
                  % (st, per_step[st]["mean_pairwise_hamming"],
                     per_step[st]["ratio_to_real_hamming"], per_step[st]["min_distinct_fraction"],
                     min(v["n"] for v in per_step[st]["per_band"].values())))
        verdict, facts = classify(per_step, rho)
        print("\nDIVERSITY VERDICT: %s" % verdict)
        if verdict == "RHO_ROSE_WHILE_DIVERSITY_FELL":
            print("  the duration curve's rise was bought by narrowing. Report the primary verdict "
                  "WITH this one, never alone.")
        if a.out:
            Path(a.out).write_text(json.dumps(
                {"record": "diversity-did-not-collapse-2026-12-31", "verdict": verdict,
                 "cell": a.cell, "facts": facts, "real": rs,
                 "per_checkpoint": {str(k): v for k, v in per_step.items()},
                 "rho_supplied": rho is not None,
                 "collapse_fraction_is": "ASSERTED, not derived",
                 "it_can_contradict_the_primary_never_rescue_it": True}, indent=2) + "\n",
                encoding="utf-8")
            print("wrote %s" % a.out)
        return 0

    if a.out:
        Path(a.out).write_text(json.dumps(
            {"record": "diversity-reference-2026-12-31", "cell": a.cell,
             "real": rs, "real_hamming_pinned": REAL_HAMMING,
             "collapse_floor": round(COLLAPSE_FRACTION * REAL_HAMMING, 4),
             "collapse_fraction_is": "ASSERTED, not derived -- see the module docstring",
             "distinct_fraction_bar_is": "DERIVED: real is exactly 1.0000, so any duplicate is collapse",
             "why_this_exists": ("the monotonicity statistic is blind to within-band variety; a "
                                 "generator emitting one band-typical sequence per band would score "
                                 "near-perfectly and be useless for design"),
             "it_can_contradict_the_primary_never_rescue_it": True},
            indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
