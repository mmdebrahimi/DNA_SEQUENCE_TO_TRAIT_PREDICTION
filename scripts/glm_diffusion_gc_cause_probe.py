"""Is the diffusion generator's GC gap the MODEL's marginal or the SAMPLER's drift? One forward pass.

WHY THIS EXISTS, and why it runs BEFORE any retraining. The first score
(`wiki/glm_diffusion_first_score_2026-12-02.json`) found the trained masked-diffusion model emitting
GC 0.5399 against its OWN training corpus's 0.5045 -- a miss of 0.0354 where uniform random misses by
0.0021, i.e. uniform is 16.9x closer to the training distribution than the trained model is. The
obvious response is "train it longer" (~3 h of CPU to double the budget). But that spends hours on
one of TWO possible causes, and they have opposite fixes:

  * MODEL cause  -- the network's own predicted base distribution is GC-shifted. Then the weights are
                    wrong and more training is exactly the remedy.
  * SAMPLER cause -- the network's marginal is right while the reverse-diffusion sampler drifts away
                    from it (schedule, independence assumption, step count, or the multinomial draw).
                    Then NO amount of training fixes it, and three hours would buy nothing.

A fully-masked input is the model's unconditional prediction, so ONE forward pass reads the marginal
directly. This is the cheap premise that should be resolved before escalating the decision.

WHAT IT MEASURES
  1. MARGINAL GC -- softmax over a fully-MASK input, averaged across positions and the batch. This is
     what the model believes before any context exists.
  2. POSITIONAL marginal GC -- the same per position, so a model that is right on average while wrong
     at the window edges is visible rather than averaged away.
  3. SAMPLER SENSITIVITY -- GC of freshly drawn samples at several step counts. If GC moves with the
     step count, the discrepancy is in the reverse process, not the weights. The committed sample set
     is included as a fourth row so this run is anchored to the number that raised the question.

READING RULE, fixed here before the numbers are read (the ordering is the point -- a rule written
afterwards is a reading, not a test):
  * |marginal_gc - corpus_gc| <= TOL and sampled GC off by > TOL        -> SAMPLER_DRIFT
  * |marginal_gc - corpus_gc| >  TOL and sampled GC in the same direction -> MODEL_MARGINAL
  * both within TOL                                                     -> NO_GAP_REPRODUCED (then the
    first score's GC figure needs re-deriving before anything is built on it)
  * marginal and samples disagree in DIRECTION                          -> INDETERMINATE_CONFLICTING
TOL is 0.01 absolute GC: a tenth of the observed 0.0354 gap and ~5x uniform's 0.0021 reference miss,
so it is loose enough not to fire on sampling noise and tight enough to resolve this gap.

Run: `uv run --extra forward python scripts/glm_diffusion_gc_cause_probe.py`  (CPU, no network)
"""

from __future__ import annotations

import argparse
import json
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WIKI = ROOT / "wiki"
CKPT = ROOT / "data" / "glm_diffusion_ckpt" / "latest.pt"
TRAIN_CORPUS = WIKI / "glm_training_corpus_2026-11-21.txt"
COMMITTED_SAMPLES = WIKI / "glm_diffusion_samples_2026-11-21.txt"

TOL = 0.01
SAMPLE_STEP_COUNTS = (16, 64, 256)
N_SAMPLE = 120
SEED = 0
BATCH_MARGINAL = 64


class Refusal(Exception):
    """A premise failed. No number is produced."""


def gc_of(seqs: list[str]) -> float:
    total = sum(len(s) for s in seqs)
    if not total:
        raise Refusal("REFUSED: empty sequence set, GC undefined")
    return round(sum(s.count("G") + s.count("C") for s in seqs) / total, 4)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--ckpt", default=str(CKPT))
    p.add_argument("--out", default=None)
    a = p.parse_args(argv)

    import torch
    from dna_decode.glm.diffusion import (BASES, MASK_ID, DiffusionConfig, assert_no_mask_remains,
                                          build_model, decode, sample)

    ckpt_path = Path(a.ckpt)
    if not ckpt_path.exists():
        raise Refusal(f"REFUSED: checkpoint absent at {ckpt_path}")
    blob = torch.load(ckpt_path, map_location="cpu", weights_only=False)
    cfg = DiffusionConfig(**{k: v for k, v in blob["config"].items()
                             if k in DiffusionConfig.__dataclass_fields__})
    model = build_model(cfg)
    model.load_state_dict(blob["model"])
    model.eval()
    step = blob.get("step")
    print(f"loaded step {step} from {ckpt_path.name}  (length {cfg.length}, d_model {cfg.d_model})")

    corpus = [ln.strip().upper() for ln in TRAIN_CORPUS.read_text().splitlines() if ln.strip()]
    gc_corpus = gc_of(corpus)
    committed = [ln.strip().upper() for ln in COMMITTED_SAMPLES.read_text().splitlines() if ln.strip()]
    gc_committed = gc_of(committed)

    # ---- 1 + 2. the MODEL's own marginal, from a fully-masked input
    gi = BASES.index("G")
    ci = BASES.index("C")
    with torch.no_grad():
        x = torch.full((BATCH_MARGINAL, cfg.length), MASK_ID, dtype=torch.long)
        logits = model(x)
        probs = torch.softmax(logits.float(), dim=-1)          # (batch, length, 4)
        per_pos = probs.mean(dim=0)                             # (length, 4)
        gc_per_pos = (per_pos[:, gi] + per_pos[:, ci]).tolist()
    marginal_gc = round(sum(gc_per_pos) / len(gc_per_pos), 4)
    print(f"MARGINAL GC (fully-masked, {BATCH_MARGINAL} rows): {marginal_gc}")
    print(f"  positional range: min {round(min(gc_per_pos),4)}  max {round(max(gc_per_pos),4)}")

    # ---- 3. sampler sensitivity
    # `sample` returns DECODED strings and runs assert_no_mask_remains internally -- it is not an id
    # tensor. Calling decode() on its output silently compared a list to an int and the mask assertion
    # degraded to a bool, so the first version of this probe crashed at exactly the right place.
    sampled = {}
    for steps in SAMPLE_STEP_COUNTS:
        seqs = sample(model, N_SAMPLE, cfg, steps=steps, seed=SEED)
        if not (isinstance(seqs, list) and seqs and isinstance(seqs[0], str)):
            raise Refusal(f"REFUSED: sample() returned {type(seqs)!r}, expected list[str]")
        bad = {len(s) for s in seqs} - {cfg.length}
        if bad:
            raise Refusal(f"REFUSED: sampled lengths other than {cfg.length}: {sorted(bad)}")
        stray = sorted(set("".join(seqs)) - set(BASES))
        if stray:
            raise Refusal(f"REFUSED: sampled non-{BASES} symbols {stray} -- a leftover absorbing state "
                          "would be scored as a base")
        sampled[steps] = gc_of(seqs)
        print(f"SAMPLED GC @ steps={steps:<4}: {sampled[steps]}")

    # ---- reading rule, applied as written above
    marg_off = round(abs(marginal_gc - gc_corpus), 4)
    samp_vals = list(sampled.values()) + [gc_committed]
    samp_off = round(max(abs(v - gc_corpus) for v in samp_vals), 4)
    marg_dir = 0 if marg_off <= TOL else (1 if marginal_gc > gc_corpus else -1)
    worst = max(samp_vals, key=lambda v: abs(v - gc_corpus))
    samp_dir = 0 if samp_off <= TOL else (1 if worst > gc_corpus else -1)

    if marg_off <= TOL and samp_off > TOL:
        verdict = "SAMPLER_DRIFT"
    elif marg_off > TOL and samp_off > TOL and marg_dir == samp_dir:
        verdict = "MODEL_MARGINAL"
    elif marg_off <= TOL and samp_off <= TOL:
        verdict = "NO_GAP_REPRODUCED"
    else:
        verdict = "INDETERMINATE_CONFLICTING"

    readings = {
        "SAMPLER_DRIFT": "The weights already encode the right base composition; the REVERSE PROCESS "
                         "loses it. More training does NOT address this -- the step schedule, the "
                         "independent-unmasking approximation or the draw does. Retraining would have "
                         "spent hours on the wrong cause.",
        "MODEL_MARGINAL": "The network's own unconditional prediction is GC-shifted, so the weights are "
                          "the defect and more training IS the indicated remedy. This is the case in "
                          "which resuming from step 6000 is the right next spend.",
        "NO_GAP_REPRODUCED": "Neither the marginal nor fresh samples reproduce the gap. Then the first "
                             "score's 0.5399 needs re-deriving before any conclusion rests on it -- "
                             "possibly a stale sample file.",
        "INDETERMINATE_CONFLICTING": "The marginal and the samples disagree in DIRECTION, which no "
                                     "single cause explains. Diagnose before spending anything.",
    }

    art = {
        "record": "glm-diffusion-gc-cause-probe-v1",
        "date": date.today().isoformat(),
        "question": "Is the diffusion generator's GC gap the MODEL's marginal or the SAMPLER's drift?",
        "why_before_retraining": "The two causes have opposite fixes and only one is addressed by the "
                                 "~3 h CPU retrain the first score's diagnosis pointed at. One forward "
                                 "pass separates them.",
        "checkpoint": {"path": str(ckpt_path), "step": step, "config": blob.get("config")},
        "reading_rule_fixed_before_numbers": {
            "tolerance_abs_gc": TOL,
            "tolerance_rationale": "a tenth of the observed 0.0354 gap and ~5x uniform random's 0.0021 "
                                   "reference miss against the same corpus",
            "rule": "marginal within TOL and samples outside -> SAMPLER_DRIFT; both outside and same "
                    "direction -> MODEL_MARGINAL; both within -> NO_GAP_REPRODUCED; directions "
                    "disagree -> INDETERMINATE_CONFLICTING",
        },
        "measured": {
            "gc_training_corpus": gc_corpus,
            "gc_model_marginal_fully_masked": marginal_gc,
            "gc_marginal_positional_min": round(min(gc_per_pos), 4),
            "gc_marginal_positional_max": round(max(gc_per_pos), 4),
            "gc_sampled_by_step_count": sampled,
            "gc_committed_sample_file": gc_committed,
            "marginal_abs_error_vs_corpus": marg_off,
            "worst_sampled_abs_error_vs_corpus": samp_off,
            "sampler_shift_vs_the_models_OWN_marginal": {
                str(k): round(v - marginal_gc, 4) for k, v in sampled.items()
            },
            "sampler_shift_committed_file_vs_marginal": round(gc_committed - marginal_gc, 4),
            "why_that_field_matters": "it is the quantity the corpus comparison cannot show: how far the "
                                      "reverse process moves GC away from what the network itself "
                                      "predicts. A large shift here implicates the sampler whatever the "
                                      "corpus comparison says, and it is reported as an OBSERVATION -- "
                                      "the verdict below comes only from the rule frozen before the run.",
        },
        "verdict": verdict,
        "reading": readings[verdict],
        "honest_limits": [
            "ONE checkpoint at ONE step count (6000) of ONE architecture. This locates the cause of THIS "
            "model's GC gap; it is not a statement about masked diffusion.",
            "GC is ONE statistic. A model can match GC exactly and still be a poor generator -- the "
            "first score's discriminator result stands independently of this probe. Matching GC is "
            "NECESSARY, not sufficient, and this probe cannot see motif or spacing structure at all.",
            "The marginal is read at a FULLY masked input. A model can be correct there and still drift "
            "once partial context exists, which is a third mechanism this probe does not separate from "
            "the sampler.",
            "The committed sample file's generation step count is not recorded in its artifact, so the "
            "comparison between it and the fresh step counts here is indicative, not controlled.",
        ],
    }

    out = Path(a.out) if a.out else WIKI / f"glm_diffusion_gc_cause_{date.today().isoformat()}.json"
    out.write_text(json.dumps(art, indent=1))
    print(f"\ncorpus {gc_corpus} | marginal {marginal_gc} (off {marg_off}) | worst sampled {worst} (off {samp_off})")
    print(f"VERDICT: {verdict}")
    print(readings[verdict])
    print(f"artifact -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
