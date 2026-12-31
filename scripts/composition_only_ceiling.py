"""How much of the judge's score is reachable by BASE COMPOSITION ALONE?

The conditioned generator reproduces 94% of the real per-band GC gradient (+0.0541 against the
real +0.0576, at +15.7 SE) yet the oracle scores it at 0.0631 against a 0.5094 ceiling. Those two
facts are only reconcilable one way or another, and nobody has measured which.

So: build sequences that have the real per-band composition EXACTLY RIGHT and nothing else right
-- independent bases drawn at each band's measured GC -- and score them with the same frozen
judge. That is the composition-only ceiling.

PRE-REGISTERED READING, written before the run (ordered, first match wins):

  COMPOSITION_IS_NEARLY_ALL_OF_IT    composition-only >= 0.80 x the real ceiling. The judge is
                                     essentially a GC reader; the generator's remaining gap is a
                                     composition gap after all and more training should close it.

  GENERATOR_IS_AT_ITS_COMPOSITION_CEILING
                                     composition-only lands within 2 SE of run A's 0.0631. The
                                     generator has already extracted what composition is worth,
                                     and the gap to 0.5094 needs HIGHER-ORDER structure. A
                                     duration curve then tests whether more training buys that.

  GENERATOR_IS_BELOW_ITS_OWN_COMPOSITION
                                     composition-only exceeds run A by more than 2 SE while
                                     staying under 0.80 x ceiling. The generator's sequences are
                                     WORSE than their own base composition implies -- something
                                     beyond composition is actively hurting them.

  COMPOSITION_BUYS_NOTHING           composition-only is within the control band of zero. The GC
                                     agreement is not what earns run A its 0.0631 either, and the
                                     94% figure is decoration rather than mechanism.

REFUSAL: the flat control (independent bases at the POOLED GC, no gradient at all) must land near
zero. If it does not, the instrument is reading something other than the gradient and no verdict
is reported.
"""
from __future__ import annotations

import argparse
import json
import random
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.glm_human_activity_oracle import LOCAL_DIR, WORKING_HELD_OUT_FOLDS  # noqa: E402
from scripts.score_generated_design_bar import (  # noqa: E402
    N_BINS, ReconcileFailed, fit_and_reconcile, score_arm,
)

# Measured on the real training folds, reported in wiki/conditioning_real_composition_not_the_gap
REAL_GC_BY_BAND = (0.50897, 0.49714, 0.50480, 0.52128, 0.56662)
ELEMENT_NT = 200          # the frozen primary geometry, adaptors stripped
PER_BAND = 240            # matches one generated draw
N_DRAWS = 8               # matches the eight draws measured for run A and for the control
SEED = 20261231
RUN_A_MEAN, RUN_A_SE = 0.0631, 0.0109
CONTROL_BAND = 0.03       # the shipped control band's lower bound, in rho units


def iid_sequence(rng: random.Random, gc: float, n: int) -> str:
    """Independent bases at a target GC: G and C each gc/2, A and T each (1-gc)/2."""
    letters = "GCAT"
    weights = [gc / 2.0, gc / 2.0, (1.0 - gc) / 2.0, (1.0 - gc) / 2.0]
    return "".join(rng.choices(letters, weights=weights, k=n))


def draw(rng: random.Random, gc_by_band) -> dict[int, list[str]]:
    return {qi: [iid_sequence(rng, gc_by_band[qi], ELEMENT_NT) for _ in range(PER_BAND)]
            for qi in range(N_BINS)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", default="K562")
    ap.add_argument("--data-dir", default=str(LOCAL_DIR))
    ap.add_argument("--held-fold", type=int, default=sorted(WORKING_HELD_OUT_FOLDS)[0])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    try:
        oracle, reconcile, _ctx = fit_and_reconcile(a.cell, Path(a.data_dir), a.held_fold)
    except ReconcileFailed as exc:
        print("REFUSE: oracle did not reconcile: %s" % exc)
        return 3
    print("  reconcile delta %.4f" % reconcile.get("delta", float("nan")))

    pooled = statistics.fmean(REAL_GC_BY_BAND)
    flat = tuple([pooled] * N_BINS)
    arms = {"composition_matched": REAL_GC_BY_BAND, "composition_flat": flat}

    out: dict[str, dict] = {}
    for name, gcs in arms.items():
        rng = random.Random(SEED if name == "composition_matched" else SEED + 1)
        rhos = []
        for d in range(N_DRAWS):
            s = score_arm(oracle, draw(rng, gcs))
            r = s["target_monotonicity_spearman"]
            rhos.append(r)
            print("  %-20s draw %d  rho %+.4f" % (name, d, r))
        m = statistics.fmean(rhos)
        sd = statistics.stdev(rhos)
        out[name] = {"rhos": rhos, "mean": m, "sd": sd, "se": sd / (len(rhos) ** 0.5),
                     "gc_by_band": list(gcs)}
        print("  %-20s MEAN %+.4f  sd %.4f  SE %.4f" % (name, m, sd, sd / (len(rhos) ** 0.5)))

    # The key is "committed". An earlier version read "committed_ceiling"/"ceiling", neither of
    # which the reconcile dict carries, so ceiling was always None and the first branch of the
    # pre-registered ladder could NEVER fire. Found by the field printing "unknown"; on the
    # first run it was not outcome-determinative (0.0276 against a 0.3930 bar) but a branch that
    # cannot fire is a pre-registration that quietly covers one outcome fewer than it claims.
    ceiling = reconcile.get("committed")
    matched, flat_arm = out["composition_matched"], out["composition_flat"]

    # The refusal fires BEFORE any verdict: a flat control that moves means the instrument is not
    # reading the gradient, and then the matched arm's number means something else.
    if abs(flat_arm["mean"]) > CONTROL_BAND:
        verdict = "REFUSED_FLAT_CONTROL_IS_NOT_NEAR_ZERO"
    else:
        gap = matched["mean"] - RUN_A_MEAN
        se_diff = (matched["se"] ** 2 + RUN_A_SE ** 2) ** 0.5
        if ceiling and matched["mean"] >= 0.80 * ceiling:
            verdict = "COMPOSITION_IS_NEARLY_ALL_OF_IT"
        elif abs(gap) <= 2 * se_diff:
            verdict = "GENERATOR_IS_AT_ITS_COMPOSITION_CEILING"
        elif gap > 2 * se_diff:
            verdict = "GENERATOR_IS_BELOW_ITS_OWN_COMPOSITION"
        elif abs(matched["mean"]) <= CONTROL_BAND:
            verdict = "COMPOSITION_BUYS_NOTHING"
        else:
            verdict = "GENERATOR_EXCEEDS_ITS_OWN_COMPOSITION"

    rec = {
        "record": "composition-only-ceiling-2026-12-31",
        "verdict": verdict,
        "cell": a.cell, "held_fold": a.held_fold,
        "geometry": "element_%dnt_iid_bases_at_measured_per_band_GC" % ELEMENT_NT,
        "per_band": PER_BAND, "n_draws": N_DRAWS, "seed": SEED,
        "committed_ceiling": ceiling,
        "run_A_for_comparison": {"mean": RUN_A_MEAN, "se": RUN_A_SE},
        "arms": out,
        "reconcile": reconcile,
        "honest_limits": [
            "independent bases are a LOWER bound on what composition is worth: a real sequence's "
            "k-mer profile carries more than its GC, so a smarter composition-only generator "
            "could score higher than this arm does.",
            "the oracle is a 6-mer ridge, so it CAN read composition; this measures how much of "
            "its score that reading accounts for, not whether composition is biologically causal.",
            "one cell, one held fold, one judge.",
        ],
    }
    Path(a.out).write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    print("-> %s" % a.out)
    print()
    print("VERDICT: %s" % verdict)
    print("  composition-only %+.4f +- %.4f | run A %+.4f +- %.4f | ceiling %s"
          % (matched["mean"], matched["se"], RUN_A_MEAN, RUN_A_SE,
             ("%.4f" % ceiling) if ceiling else "unknown"))
    return 0 if not verdict.startswith("REFUSED") else 3


if __name__ == "__main__":
    raise SystemExit(main())
