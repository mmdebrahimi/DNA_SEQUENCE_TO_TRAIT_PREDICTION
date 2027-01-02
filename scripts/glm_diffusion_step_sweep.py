"""Does the diffusion generator's distinguishability improve with reverse-diffusion STEP COUNT?

WHY THIS EXISTS. The first score (`wiki/glm_diffusion_first_score_2026-12-02.json`) measured the
trained masked-diffusion model at distinguishability 0.9574 (mode `both`) -- at uniform random, and
so uninformative as a verdict on the generator family. The GC-cause probe
(`wiki/glm_diffusion_gc_cause_2026-12-02.json`) then found that most of the sample-level GC error is
SAMPLER-side, not weights-side: the model's own marginal is 0.4914, BELOW the 0.5045 training corpus,
while its samples sit above it, and sampled GC falls monotonically as the step count rises
(0.5427 @16 -> 0.5399 @64 -> 0.5239 @256).

That raises a question the first score cannot answer and a retrain cannot either: **is the 0.9574 a
property of the WEIGHTS, or of how few steps the sampler took?** It costs no training to find out.

WHAT VARIES, AND WHAT DOES NOT. Only the step count. Same checkpoint, same seed, same n, same
length, and -- critically -- the scoring is the COMMITTED scorer invoked as a subprocess
(`scripts/glm_diffusion_first_score.py --samples <file>`), not a reimplementation. That script owns
the natural-window construction, the fit/eval split, the leak gate, the Markov null, the uniform
control, the instrument check and the null-reproduction gate; re-deriving any of those here would be
a second reader of the same resources and would inherit none of its refusals.

READING RULE, FIXED HERE BEFORE ANY NUMBER IS READ. Let d(s) be distinguishability at step count s
(LOWER IS BETTER) in mode `both`, and let d* = min over the swept s.

  * d* <= 0.85 and falling with s                  -> SAMPLER_WAS_THE_BOTTLENECK. The first score
    under-measured the model; 0.9574 is not the generator's quality and must not be quoted as it.
  * d* > 0.90 and |d(max s) - d(min s)| <= 0.03    -> SAMPLER_EXONERATED_ON_DISTINGUISHABILITY. The
    step count moves GC but not separability, so the model itself is at noise and the WEIGHTS are the
    lever -- this is the case in which resuming training is the indicated spend.
  * anything between                               -> PARTIAL_SAMPLER_EFFECT. Report the curve; do
    not convert it into a verdict about the family.

0.85 is not arbitrary: it is below the uniform-random control (0.9641 in mode `both`) by a margin
larger than the swept range of the GC effect, and above the autoregressive LoRA arm's 0.8058, so a
d* clearing it would place diffusion between "noise" and "the incumbent" rather than merely off the
ceiling. 0.03 is the first score's own `NULL_TOLERANCE` (0.02) plus a step of slack, so a "flat"
call cannot be manufactured by scoring noise.

SATURATION IS EXPECTED AND IS NOT A FAILURE. At 150 positions, a step count far above 150 unmasks
less than one position per step, so the reverse process approaches one-site-at-a-time and further
steps change little. A curve that flattens between 512 and 1024 is the sampler running out of room,
which is information: it bounds how much of the gap the sampler could ever have explained.

Run: `uv run --extra forward python scripts/glm_diffusion_step_sweep.py`   (CPU, no network)
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WIKI = ROOT / "wiki"
CKPT = ROOT / "data" / "glm_diffusion_ckpt" / "latest.pt"
SCORER = ROOT / "scripts" / "glm_diffusion_first_score.py"

# Held identical to the committed first score so the rows are comparable.
LENGTH = 150
N_SAMPLE = 120
SEED = 0                       # the sampling seed the GC-cause probe used
STEP_COUNTS = (64, 256, 512, 1024)
MODE_OF_RECORD = "both"        # the mode the reading rule is written against

D_STAR_BAR = 0.85
FLATNESS_BAR = 0.03
RECORDED_FIRST_SCORE = {"kmer": 0.9627, "both": 0.9574}
RECORDED_UNIFORM = {"kmer": 0.9408, "both": 0.9641}


class Refusal(Exception):
    """A premise failed. No number is produced."""


def gc_of(seqs: list[str]) -> float:
    total = sum(len(s) for s in seqs)
    if not total:
        raise Refusal("REFUSED: empty sequence set, GC undefined")
    return round(sum(s.count("G") + s.count("C") for s in seqs) / total, 4)


def sample_at(model, cfg, steps: int, bases: str) -> list[str]:
    """Draw N_SAMPLE sequences at `steps`, refusing anything malformed.

    `sample` returns DECODED strings and asserts no mask survives internally -- do NOT call
    decode()/assert_no_mask_remains() on its output (that misuse crashed the first version of the
    GC-cause probe, where the mask assertion silently degraded to a bool).
    """
    from dna_decode.glm.diffusion import sample

    seqs = sample(model, N_SAMPLE, cfg, steps=steps, seed=SEED)
    if not (isinstance(seqs, list) and seqs and isinstance(seqs[0], str)):
        raise Refusal(f"REFUSED: sample() returned {type(seqs)!r}, expected list[str]")
    if len(seqs) != N_SAMPLE:
        raise Refusal(f"REFUSED: got {len(seqs)} sequences, expected {N_SAMPLE}")
    bad = {len(s) for s in seqs} - {LENGTH}
    if bad:
        raise Refusal(f"REFUSED: sampled lengths other than {LENGTH}: {sorted(bad)}")
    stray = sorted(set("".join(seqs)) - set(bases))
    if stray:
        raise Refusal(f"REFUSED: sampled non-{bases} symbols {stray} -- a leftover absorbing "
                      "state would be scored as a base")
    return seqs


def score_file(samples_path: Path, out_path: Path) -> dict:
    """Invoke the COMMITTED scorer and read its artifact. No scoring logic lives here."""
    proc = subprocess.run(
        [sys.executable, str(SCORER), "--samples", str(samples_path), "--out", str(out_path)],
        cwd=str(ROOT), capture_output=True, text=True,
    )
    if not out_path.exists():
        raise Refusal(f"REFUSED: scorer produced no artifact at {out_path}\n"
                      f"exit={proc.returncode}\nstderr tail:\n{proc.stderr[-1500:]}")
    art = json.loads(out_path.read_text())

    # The scorer's own null-reproduction gate is what licenses cross-run comparison. If it did not
    # reproduce, this row cannot be placed beside the committed rows -- surface, never silently use.
    # The scorer writes `null_reproduction`; this read said `null_reproduced` and so returned
    # an empty dict, making the loop below run zero times. The gate never checked anything in
    # any of the four committed artifacts. Fixing the key changes no recorded verdict: all of
    # them carry reproduces=True for both modes, which is why this is safe to correct in place.
    repro = art.get("null_reproduction", {})
    if not repro:
        raise Refusal("REFUSED: scorer artifact carries no `null_reproduction` block, so the "
                      "cross-run comparison it licenses cannot be checked")
    for mode, rec in repro.items():
        if not rec.get("reproduces"):
            raise Refusal(f"REFUSED: the Markov null did not reproduce in mode {mode} "
                          f"(measured {rec.get('measured')} vs recorded {rec.get('recorded')}); "
                          "this row is not comparable to the committed rows")
    return art


def diffusion_rows(art: dict) -> dict[str, float | None]:
    """Pull the diffusion candidate's distinguishability per feature mode out of a scorer artifact."""
    out: dict[str, float | None] = {}
    for row in art.get("rows", []):
        if str(row.get("candidate", "")).startswith("diffusion"):
            out[row["feature_mode"]] = row["distinguishability_auroc_LOWER_IS_BETTER"]
    if not out:
        raise Refusal("REFUSED: scorer artifact carries no diffusion candidate row")
    return out


def read_verdict(curve: dict[int, float | None]) -> tuple[str, str]:
    """Apply the reading rule exactly as written in the module docstring."""
    pts = {s: v for s, v in curve.items() if v is not None}
    if len(pts) < 2:
        return ("INDETERMINATE_TOO_FEW_POINTS",
                "Fewer than two step counts produced a comparable score; nothing to read a trend "
                "from. This is a plumbing outcome, not a finding about the sampler.")
    d_star = min(pts.values())
    lo_s, hi_s = min(pts), max(pts)
    span = abs(pts[hi_s] - pts[lo_s])
    falling = pts[hi_s] < pts[lo_s]

    if d_star <= D_STAR_BAR and falling:
        return ("SAMPLER_WAS_THE_BOTTLENECK",
                f"Best distinguishability {d_star} clears the {D_STAR_BAR} bar and the curve falls "
                f"from {pts[lo_s]} at {lo_s} steps to {pts[hi_s]} at {hi_s}. The first score's "
                "0.9574 under-measured this checkpoint and must NOT be quoted as the generator's "
                "quality. The indicated next spend is sampling, not training.")
    if d_star > 0.90 and span <= FLATNESS_BAR:
        return ("SAMPLER_EXONERATED_ON_DISTINGUISHABILITY",
                f"Best distinguishability {d_star} stays above 0.90 and the whole swept range moves "
                f"only {round(span, 4)} (<= {FLATNESS_BAR}). The step count moves GC without moving "
                "separability, so the sampler is not what holds this model at noise -- the WEIGHTS "
                "are the lever, and resuming training IS the indicated spend.")
    return ("PARTIAL_SAMPLER_EFFECT",
            f"Best distinguishability {d_star}, swept range {round(span, 4)} from {lo_s} to {hi_s} "
            "steps. The step count matters but does not account for the gap. Report the curve; do "
            "NOT convert it into a verdict about the generator family.")


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--ckpt", default=str(CKPT))
    p.add_argument("--out", default=None)
    p.add_argument("--work", default=None, help="directory for intermediate sample/artifact files")
    a = p.parse_args(argv)

    import torch
    from dna_decode.glm.diffusion import BASES, DiffusionConfig, build_model

    ckpt_path = Path(a.ckpt)
    if not ckpt_path.exists():
        raise Refusal(f"REFUSED: checkpoint absent at {ckpt_path}")
    if not SCORER.exists():
        raise Refusal(f"REFUSED: committed scorer absent at {SCORER}")

    work = Path(a.work) if a.work else ROOT / "wiki" / ".step_sweep_work"
    work.mkdir(parents=True, exist_ok=True)

    blob = torch.load(ckpt_path, map_location="cpu", weights_only=False)
    cfg = DiffusionConfig(**{k: v for k, v in blob["config"].items()
                             if k in DiffusionConfig.__dataclass_fields__})
    if cfg.length != LENGTH:
        raise Refusal(f"REFUSED: checkpoint length {cfg.length} != the scored geometry {LENGTH}")
    model = build_model(cfg)
    model.load_state_dict(blob["model"])
    model.eval()
    print(f"loaded step {blob.get('step')} from {ckpt_path.name} (length {cfg.length})")
    print(f"reading rule frozen: d*<={D_STAR_BAR} & falling -> sampler was the bottleneck; "
          f">0.90 & flat within {FLATNESS_BAR} -> sampler exonerated; else partial\n")

    curve: dict[int, float | None] = {}
    per_step: dict[str, dict] = {}
    for steps in STEP_COUNTS:
        seqs = sample_at(model, cfg, steps, BASES)
        gc = gc_of(seqs)
        spath = work / f"samples_steps{steps}.txt"
        spath.write_text("\n".join(seqs) + "\n")
        apath = work / f"score_steps{steps}.json"
        art = score_file(spath, apath)
        rows = diffusion_rows(art)
        curve[steps] = rows.get(MODE_OF_RECORD)
        per_step[str(steps)] = {
            "gc_sampled": gc,
            "distinguishability_by_mode_LOWER_IS_BETTER": rows,
            "samples_file": str(spath),
            "scorer_artifact": str(apath),
        }
        print(f"steps={steps:<5} GC={gc}   " + "   ".join(
            f"{m}={v}" for m, v in sorted(rows.items())))

    verdict, reading = read_verdict(curve)

    art = {
        "record": "glm-diffusion-step-sweep-v1",
        "date": date.today().isoformat(),
        "question": "Is the diffusion generator's 0.9574 distinguishability a property of the "
                    "WEIGHTS or of the reverse-diffusion STEP COUNT?",
        "why_this_runs_before_any_retrain": "The GC-cause probe located most of the sample-level GC "
            "error on the sampler side. If the step count also moves distinguishability, the first "
            "score under-measured the checkpoint and training is the wrong spend. This costs no "
            "training to settle.",
        "what_varies": "ONLY the reverse-diffusion step count. Same checkpoint, same seed "
                       f"({SEED}), same n ({N_SAMPLE}), same length ({LENGTH}).",
        "scoring_provenance": "the COMMITTED scorer scripts/glm_diffusion_first_score.py invoked as "
            "a subprocess per step count -- natural-window construction, fit/eval split, leak gate, "
            "Markov null, uniform control, instrument check and null-reproduction gate are all its, "
            "not reimplemented here. Any row whose Markov null failed to reproduce is REFUSED "
            "rather than reported.",
        "reading_rule_fixed_before_numbers": {
            "mode_of_record": MODE_OF_RECORD,
            "d_star_bar": D_STAR_BAR,
            "flatness_bar": FLATNESS_BAR,
            "bar_rationale": "0.85 sits below the uniform-random control "
                f"({RECORDED_UNIFORM[MODE_OF_RECORD]}) by more than the swept GC range and above the "
                "autoregressive LoRA arm (0.8058), so clearing it would place diffusion between "
                "noise and the incumbent. 0.03 is the scorer's own NULL_TOLERANCE plus slack.",
            "rule": "d*<=0.85 and falling -> SAMPLER_WAS_THE_BOTTLENECK; d*>0.90 and range<=0.03 -> "
                    "SAMPLER_EXONERATED_ON_DISTINGUISHABILITY; else PARTIAL_SAMPLER_EFFECT",
        },
        "checkpoint": {"path": str(ckpt_path), "step": blob.get("step"), "config": blob.get("config")},
        "step_counts": list(STEP_COUNTS),
        "measured": {
            "per_step": per_step,
            "curve_mode_of_record": {str(k): v for k, v in curve.items()},
            "recorded_first_score": RECORDED_FIRST_SCORE,
            "recorded_uniform_control": RECORDED_UNIFORM,
        },
        "verdict": verdict,
        "reading": reading,
        "honest_limits": [
            "ONE checkpoint at ONE training budget. This bounds how much of THIS model's gap the "
            "sampler explains; it is not a statement about masked diffusion as a family.",
            "The committed sample file's own step count is not recorded in its artifact, so this "
            "sweep cannot reproduce that exact set -- it is internally controlled across its own "
            "step counts, not anchored to the committed file.",
            "Saturation above ~150 steps is expected by construction (fewer than one position "
            "unmasked per step at length 150), so a flat 512-vs-1024 segment is the sampler running "
            "out of room rather than evidence about the weights.",
            "A single seed per step count. The step effect is not separated from seed variance, so "
            "a range smaller than the first score's own tolerance should not be over-read.",
        ],
    }

    out = Path(a.out) if a.out else WIKI / f"glm_diffusion_step_sweep_{date.today().isoformat()}.json"
    out.write_text(json.dumps(art, indent=1))
    print(f"\nVERDICT: {verdict}\n{reading}\nartifact -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
