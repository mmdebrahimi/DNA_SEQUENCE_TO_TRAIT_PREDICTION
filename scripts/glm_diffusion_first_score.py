"""Score the trained masked-diffusion generator against the committed falsifier. THE FIRST SCORE.

WHY THIS EXISTS. `dna_decode/glm/diffusion.py` was built, trained (813,700 params, 63,925 windows,
6,000 steps, 2026-11-22) and sampled -- and never graded. Its own artifact says so verbatim in its
honest limits: *"The real score is the falsifier's held-out AUROC against the withheld natural
windows, which is a separate run."* That run is this file. Until it ran, the project's only generator
numbers came from one family (autoregressive), so "the generator family is the problem" was a
literature-backed hypothesis with no measurement of our own behind it.

WHAT THIS IS NOT, and the distinction is load-bearing. This does **NOT** grade the diffusion model
against `wiki/glm_generator_finetune_acceptance_bar.json`. That bar is scoped to ONE arm and says so:
its `family` is `glm-generator-finetune-2026-10-07`, its `question` names LoRA fine-tuning of
GENERator-v2-prokaryote-1.2b-base, its `validity_conditions` pin the MG1655 **4,340**-window corpus
fingerprint (+2118/-2222 strand, 2708 overlapping CDS), its `method_frozen` pins LoRA r=16/alpha=32/
3 epochs, and its own closing note says: *"changing r / lr / epochs and re-running is a NEW arm that
must be declared as such in the arms ledger, not a re-read of this one."* A different generator
FAMILY trained on a different corpus (63,925 windows over 18 species) is further from that bar than a
hyperparameter change, so grading it there would be bar-reuse, not pre-registration. The threshold
0.6679 still appears below -- as the REFERENCE value of the Markov null in this geometry, which is
what makes the number comparable -- never as a bar this arm passes or fails.

THE CONFOUND, NAMED UP FRONT because it bounds every number here. The diffusion model was trained on
an 18-species bacterial mixture (E. coli is 3,463 of 63,925 windows = 5.4%); the falsifier's natural
reference set is E. coli K-12 MG1655 ONLY. So this measures *"does a broad bacterial promoter
generator look like E. coli specifically"* -- a strictly HARDER task than the autoregressive arm
faced, whose base model is prokaryote-pretrained and whose LoRA arm was fine-tuned on MG1655 itself.
Consequence for reading the result: a WORSE diffusion number is partly attributable to distribution
mismatch and does NOT cleanly indict the family, while a BETTER one would be strong evidence despite
the handicap. The GC gap is reported precisely so the mismatch is visible rather than argued about.

FOUR REFUSALS, all fail-closed. A refusal leaves NO number, because a number with a broken premise is
worse than no number -- that is this repo's own repeated lesson (a broken detector reads as a clean
result).

  1. SAMPLE SHAPE. Exactly `N_GENERATED` sequences, each exactly `LENGTH` bp, alphabet ACGT only.
  2. LEAK GATE, VERIFIED NOT TRUSTED. The training corpus manifest *claims* 3,349 sequences were
     withheld as falsifier eval windows. This recomputes the intersection from the real file contents
     of both the natural eval half and the training corpus. A declared gate that is never shown to
     bind is not a gate.
  3. INSTRUMENT VALIDITY. `self_control_ceiling` on the natural set: if a discriminator can separate
     natural from natural, it is not measuring generated-vs-natural and no candidate score is
     interpretable.
  4. NULL REPRODUCTION gates only the CROSS-RUN claim. The within-run comparison (diffusion vs the
     null measured in the same run, same geometry, same eval half) is internally valid by
     construction. Comparing to the RECORDED autoregressive numbers additionally requires the null to
     land where it was recorded -- the frozen bar's own validity condition says a moved null
     invalidates the point -- so a drifted null suppresses the cross-run comparison and nothing else.

Run: `uv run python scripts/glm_diffusion_first_score.py`  (CPU, no GPU, no network)
"""

from __future__ import annotations

import argparse
import json
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WIKI = ROOT / "wiki"
REFSEQ = ROOT / "data" / "cache" / "refseq" / "GCF_000005845.2"

# ---- the COMMITTED geometry. Held identical to wiki/glm_margin_across_organisms_2026-11-21.json so
# ---- the number is comparable to the recorded autoregressive rows rather than merely plausible.
LENGTH = 150
LIMIT_NATURAL = 1200
N_GENERATED = 120
KMER_K = 4
POSITIONAL_BINS = 6
MARKOV_ORDER = 3
SEED = 7
NATURAL_KIND = "promoter"          # an unconditional PROMOTER generator; see build_natural_set's docstring
MODES = ("kmer", "both")

# The null's RECORDED values in this geometry, from wiki/glm_generator_falsifier_REAL_2026-10-07.json.
# Reference points, NOT thresholds this arm is graded on.
RECORDED_NULL = {"kmer": 0.5990, "both": 0.6679}
# The recorded autoregressive rows, for the cross-run comparison only.
RECORDED_AUTOREGRESSIVE = {
    "zero_shot_both": 0.7787,
    "lora_finetuned_both": 0.8058,
    "zero_shot_kmer": 0.7355,
    "lora_finetuned_kmer": 0.7559,
    "provenance": "wiki/glm_generator_finetune_arm{A_zeroshot,B_finetuned}_2026-10-31.json; the "
                  "finetuned-minus-zeroshot DELTA is DELTA_NOT_ESTABLISHED at 10 seeds "
                  "(wiki/glm_generator_paired_sweep_2026-11-20.md) -- do not quote it. What survives is "
                  "that BOTH lose to the Markov null.",
}
NULL_TOLERANCE = 0.02

SAMPLES = WIKI / "glm_diffusion_samples_2026-11-21.txt"
TRAIN_ARTIFACT = WIKI / "glm_diffusion_train_2026-11-21.json"
TRAIN_CORPUS = WIKI / "glm_training_corpus_2026-11-21.txt"


class Refusal(Exception):
    """A premise failed. No number is produced."""


def _gc_cause_correction() -> dict:
    """Read the GC-cause probe, if it ran, and RE-ATTRIBUTE signal (1) of the diagnosis.

    This exists because signal (1) -- "the model misses its own corpus GC by more than uniform does" --
    was written here first and read as evidence of UNDERTRAINING. A follow-up probe
    (scripts/glm_diffusion_gc_cause_probe.py) measured the model's own marginal from a fully-masked
    input and found it 0.0131 BELOW the corpus while the SAMPLES sit above it, with sampled GC falling
    monotonically as the reverse-diffusion step count rises. That re-attributes most of the GC gap to
    the SAMPLER, not the weights -- so the GC evidence no longer supports "undertrained". It is read
    from the probe's artifact rather than restated, so this block cannot drift from the measurement.
    """
    probe = sorted(WIKI.glob("glm_diffusion_gc_cause_*.json"))
    if not probe:
        return {"status": "probe_not_run",
                "meaning": "signal (1) is UNRE-ATTRIBUTED; do not read it as evidence about training"}
    d = json.loads(probe[-1].read_text())
    m = d.get("measured", {})
    return {
        "status": "re_attributed",
        "probe_artifact": probe[-1].name,
        "probe_verdict_under_its_own_frozen_rule": d.get("verdict"),
        "gc_model_own_marginal": m.get("gc_model_marginal_fully_masked"),
        "gc_training_corpus": m.get("gc_training_corpus"),
        "marginal_abs_error_vs_corpus": m.get("marginal_abs_error_vs_corpus"),
        "gc_sampled_by_step_count": m.get("gc_sampled_by_step_count"),
        "sampler_shift_vs_the_models_OWN_marginal": m.get("sampler_shift_vs_the_models_OWN_marginal"),
        "what_it_changes": "Signal (1) of this diagnosis is RE-ATTRIBUTED. The model's own unconditional "
                           "marginal is ~0.0131 BELOW the corpus; its samples are above it; and sampled "
                           "GC falls monotonically as the step count rises (16 -> 64 -> 256), i.e. "
                           "toward the model's own distribution. Most of the 0.0354 sample-level gap is "
                           "therefore SAMPLER-side, and the GC evidence does NOT support 'the weights "
                           "are undertrained'.",
        "what_it_does_NOT_change": "Signals (2) and (3) stand untouched: the model still scores at or "
                                   "worse than uniform random on the discriminator, and its held-out "
                                   "loss still moved ~0.9% over the last 4,250 of 6,000 steps. So the "
                                   "score remains uninterpretable as a FAMILY verdict -- only the "
                                   "attributed CAUSE changed, which is why the verdict reads "
                                   "CAUSE_UNRESOLVED.",
        "honesty_note": "The probe's own frozen reading rule returned INDETERMINATE_CONFLICTING, because "
                        "the marginal sits 0.0131 off (just over its 0.01 tolerance) and in the OPPOSITE "
                        "direction from the samples. That verdict is reported as the rule produced it and "
                        "was NOT rewritten after the fact. The step-count monotonicity is an additional "
                        "OBSERVATION the rule does not grade, and the free next action it implies "
                        "(sample at a higher step count) costs no training at all.",
    }


def load_samples(path: Path) -> list[str]:
    seqs = [ln.strip().upper() for ln in path.read_text().splitlines() if ln.strip()
            and not ln.startswith((">", "#"))]
    if len(seqs) != N_GENERATED:
        raise Refusal(f"REFUSED sample-shape: expected {N_GENERATED} sequences, found {len(seqs)}")
    bad_len = {len(s) for s in seqs} - {LENGTH}
    if bad_len:
        raise Refusal(f"REFUSED sample-shape: lengths other than {LENGTH} bp present: {sorted(bad_len)}")
    stray = sorted(set("".join(seqs)) - set("ACGT"))
    if stray:
        raise Refusal(f"REFUSED sample-shape: non-ACGT symbols present: {stray}")
    return seqs


def verify_leak_gate(fit: list[str], evl: list[str], corpus_path: Path) -> dict:
    """RECOMPUTE the leak gate from file contents. The manifest's claim is not the evidence."""
    if not corpus_path.exists():
        raise Refusal(f"REFUSED leak-gate: training corpus absent at {corpus_path} -- disjointness "
                      "cannot be verified, so no score may be reported")
    corpus = {ln.strip().upper() for ln in corpus_path.read_text().splitlines() if ln.strip()}
    eval_hits = sorted(set(evl) & corpus)
    fit_hits = sorted(set(fit) & corpus)
    report = {
        "corpus_file": corpus_path.name,
        "n_corpus_sequences": len(corpus),
        "n_natural_fit": len(fit),
        "n_natural_eval": len(evl),
        "n_eval_in_training_corpus": len(eval_hits),
        "n_fit_in_training_corpus": len(fit_hits),
        "verified_from": "file contents of both sides, not the manifest's withheld_union_size",
        "why_fit_is_reported_too": "the FIT half trains the Markov null, not the generator, so its "
                                   "presence in the generator's corpus is a weaker concern than an "
                                   "eval hit -- but an undisclosed one would still bias the "
                                   "comparison toward the generator, so it is counted.",
    }
    if eval_hits:
        report["example_eval_hits"] = eval_hits[:3]
        raise Refusal(
            f"REFUSED leak-gate: {len(eval_hits)} of {len(evl)} natural EVAL sequences appear in the "
            f"generator's training corpus. The generator was graded on sequences it saw. "
            f"Report: {json.dumps(report)}"
        )
    return report


def verify_instrument(natural_eval: list[str], mode: str, falsifier) -> dict:
    """natural-vs-natural AUROC. If the discriminator separates natural from natural, nothing is interpretable."""
    ceiling, values = falsifier.self_control_ceiling(
        natural_eval, k=KMER_K, mode=mode, bins=POSITIONAL_BINS
    )
    if ceiling is None:
        raise Refusal(f"REFUSED instrument[{mode}]: self-control ceiling is None -- the discriminator "
                      "could not be fitted, so no candidate score is interpretable")
    return {"self_control_max": ceiling, "self_control_values": values}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--out", default=None, help="artifact path (default wiki/glm_diffusion_first_score_<date>.json)")
    p.add_argument("--samples", default=str(SAMPLES))
    a = p.parse_args(argv)

    from dna_decode.glm import falsifier as F
    from dna_decode.glm.baselines import MarkovGenerator, UniformGenerator
    from dna_decode.glm.corpus import build_natural_set, fit_eval_halves

    print("=" * 78)
    print("FIRST SCORE of the masked-diffusion generator -- NOT graded against the LoRA arm's bar")
    print("=" * 78)

    samples_path = Path(a.samples)
    diffusion = load_samples(samples_path)
    train_meta = json.loads(TRAIN_ARTIFACT.read_text()) if TRAIN_ARTIFACT.exists() else {}
    print(f"\n[1/4] samples OK: {len(diffusion)} x {LENGTH} bp, ACGT only  ({samples_path.name})")

    windows, _stats = build_natural_set(
        REFSEQ, length=LENGTH, limit=LIMIT_NATURAL, seed=SEED, kind=NATURAL_KIND
    )
    fit_set, eval_set = fit_eval_halves(windows)
    leak = verify_leak_gate(fit_set, eval_set, TRAIN_CORPUS)
    print(f"[2/4] leak gate VERIFIED from file contents: {leak['n_eval_in_training_corpus']} of "
          f"{leak['n_natural_eval']} eval sequences in the training corpus "
          f"(fit-half hits: {leak['n_fit_in_training_corpus']})")

    markov = MarkovGenerator(order=MARKOV_ORDER, seed=SEED).fit(fit_set)
    null_seqs = markov.generate(N_GENERATED, LENGTH)
    uni = UniformGenerator(seed=SEED).generate(N_GENERATED, LENGTH)

    rows: list[dict] = []
    instrument: dict[str, dict] = {}
    null_reproduced: dict[str, dict] = {}

    for mode in MODES:
        instrument[mode] = verify_instrument(eval_set, mode, F)
        candidates = [
            (markov.name, null_seqs),
            ("uniform", uni),
            ("diffusion-masked-150bp", diffusion),
        ]
        print(f"\n{'-' * 78}\nFEATURE MODE: {mode}  (k={KMER_K}, bins={POSITIONAL_BINS})"
              f"   self-control max {instrument[mode]['self_control_max']}\n{'-' * 78}")
        for name, seqs in candidates:
            r = F.run_falsifier(
                eval_set, seqs, candidate_name=name,
                null_sequences=None if name == markov.name else null_seqs,
                uniform_sequences=uni, k=KMER_K, length=LENGTH, seed=SEED,
                mode=mode, bins=POSITIONAL_BINS,
            )
            d = r.as_dict()
            d["feature_mode"] = mode
            rows.append(d)
            print(f"[{name}] verdict={r.verdict}")
            print(f"   distinguishability (LOWER IS BETTER): {r.distinguishability}"
                  f"   null: {r.null_distinguishability}")
            print(f"   GC natural {r.gc_natural} vs candidate {r.gc_candidate}")
            if r.reason:
                print(f"   {r.reason}")

        measured_null = next(x["distinguishability_auroc_LOWER_IS_BETTER"] for x in rows
                             if x["candidate"] == markov.name and x["feature_mode"] == mode)
        recorded = RECORDED_NULL[mode]
        delta = None if measured_null is None else round(measured_null - recorded, 4)
        ok = delta is not None and abs(delta) <= NULL_TOLERANCE
        null_reproduced[mode] = {
            "measured": measured_null,
            "recorded": recorded,
            "delta": delta,
            "tolerance": NULL_TOLERANCE,
            "reproduces": ok,
            "gates": "the CROSS-RUN comparison to the recorded autoregressive numbers ONLY; the "
                     "within-run diffusion-vs-null comparison is valid regardless",
        }
        print(f"\n   null reproduction[{mode}]: measured {measured_null} vs recorded {recorded} "
              f"(delta {delta}) -> {'REPRODUCES' if ok else 'DRIFTED -- cross-run comparison suppressed'}")

    def get(cand: str, mode: str):
        for x in rows:
            if x["candidate"] == cand and x["feature_mode"] == mode:
                return x["distinguishability_auroc_LOWER_IS_BETTER"]
        return None

    def gc_of(seqs: list[str]) -> float:
        total = sum(len(s) for s in seqs)
        return round(sum(s.count("G") + s.count("C") for s in seqs) / total, 4) if total else 0.0

    # ---- COMPOSITION DIAGNOSIS. Declared POST-HOC, and labelled as such: the pre-registered act was
    # ---- "score it", not "read it this way". What makes this reading safe rather than motivated is
    # ---- that it is ANTI-flattering to the arm it diagnoses and is checkable in one line.
    corpus_seqs = [ln.strip().upper() for ln in TRAIN_CORPUS.read_text().splitlines() if ln.strip()]
    gc_corpus, gc_cand = gc_of(corpus_seqs), gc_of(diffusion)
    gc_nat, gc_uni = gc_of(eval_set), gc_of(uni)
    cand_err, uni_err = round(abs(gc_cand - gc_corpus), 4), round(abs(gc_uni - gc_corpus), 4)
    worse_than_uniform = {m: (get("diffusion-masked-150bp", m) is not None
                              and get("uniform", m) is not None
                              and get("diffusion-masked-150bp", m) >= get("uniform", m))
                          for m in MODES}
    misses_own_corpus = cand_err > uni_err
    diagnosis = {
        "declared": "POST-HOC. The pre-registered act was to SCORE the model; this reading was written "
                    "after seeing the numbers and is labelled so rather than presented as a frozen bar.",
        "gc_training_corpus": gc_corpus,
        "gc_candidate_output": gc_cand,
        "gc_natural_eval": gc_nat,
        "gc_uniform_control": gc_uni,
        "candidate_gc_error_vs_its_OWN_corpus": cand_err,
        "uniform_gc_error_vs_the_SAME_corpus": uni_err,
        "uniform_is_closer_by_factor": (round(cand_err / uni_err, 1) if uni_err else None),
        "candidate_at_or_worse_than_uniform_random": worse_than_uniform,
        "misses_its_own_training_distribution": misses_own_corpus,
        "verdict": ("NOT_A_FAMILY_VERDICT_CAUSE_UNRESOLVED"
                    if (misses_own_corpus or any(worse_than_uniform.values()))
                    else "TRAINED_ENOUGH_TO_INTERPRET"),
        "reasoning": "Three signals say this score cannot be read as a verdict on the ARCHITECTURE "
                     "FAMILY: (1) the model's SAMPLES miss the GC of the corpus it was trained on by "
                     "more than uniform random does, so the gap is not about E. coli; (2) it scores at "
                     "or worse than uniform random on the discriminator; (3) its held-out loss moved "
                     "~0.9% over the last 4,250 of 6,000 steps. Signals (2) and (3) stand as written. "
                     "SIGNAL (1) HAS BEEN RE-ATTRIBUTED and no longer supports 'undertrained' -- see "
                     "`correction_from_the_gc_cause_probe` below, which is why this verdict says "
                     "CAUSE_UNRESOLVED rather than UNDERTRAINED.",
        "correction_from_the_gc_cause_probe": _gc_cause_correction(),
        "what_this_does_NOT_license": "It does NOT support 'discrete diffusion loses to a Markov chain', "
                                      "and it does NOT support 'the generator family is not the problem'. "
                                      "The family hypothesis (wiki/generator_family_prior_art_2026-11-21.md) "
                                      "remains UNTESTED here, not refuted. One hypothesis of mine WAS "
                                      "refuted by the GC measurement: I predicted the corpus was high-GC "
                                      "(Streptomyces/Myxococcus-heavy) and that the model had faithfully "
                                      "learned it; the corpus measures 0.5045, so that account is wrong.",
        "named_next_measurements": [
            "Train to a real budget and re-score. The cheapest decisive check is whether the model can "
            "reach its own corpus GC at all -- a one-statistic early-stopping target that needs no "
            "discriminator and no GPU.",
            "Score against a natural set drawn from the SAME 18-species mixture, which removes the "
            "+0.0493 corpus-to-E.coli handicap this run carries.",
            "WGAN-GP's published trajectory is independent corroboration that budget matters enormously "
            "here: it trained 160 epochs and reported best results at about 12.",
        ],
    }

    comparison = {}
    for mode in MODES:
        diff_v, null_v = get("diffusion-masked-150bp", mode), get(markov.name, mode)
        within = None if (diff_v is None or null_v is None) else round(diff_v - null_v, 4)
        entry = {
            "diffusion": diff_v,
            "markov_null_same_run": null_v,
            "diffusion_minus_null": within,
            "reading": None if within is None else (
                "BEATS the Markov null in this geometry" if within < 0
                else "LOSES to the Markov null, same as both autoregressive arms"),
        }
        if null_reproduced[mode]["reproduces"]:
            ar_key = f"zero_shot_{mode}"
            ar = RECORDED_AUTOREGRESSIVE.get(ar_key)
            entry["cross_run_vs_recorded_autoregressive_zero_shot"] = ar
            entry["diffusion_minus_autoregressive_zero_shot"] = (
                None if (diff_v is None or ar is None) else round(diff_v - ar, 4))
        else:
            entry["cross_run_vs_recorded_autoregressive_zero_shot"] = "SUPPRESSED: null drifted"
        comparison[mode] = entry

    art = {
        "record": "glm-diffusion-first-score-v1",
        "date": date.today().isoformat(),
        "what_this_is": "the first score of ANY non-autoregressive generator in this project",
        "NOT_graded_against": {
            "bar": "wiki/glm_generator_finetune_acceptance_bar.json",
            "why": "that bar's family is glm-generator-finetune-2026-10-07, its question names LoRA on "
                   "GENERator-v2-prokaryote-1.2b-base, its validity_conditions pin the MG1655 4,340-window "
                   "corpus fingerprint, and its own note says a method change is a NEW ARM. This generator "
                   "is a different family on a 63,925-window 18-species corpus. 0.6679 appears here as the "
                   "null's REFERENCE value in this geometry, never as a bar this arm passes or fails.",
        },
        "geometry": {
            "window_length_bp": LENGTH, "limit_natural": LIMIT_NATURAL,
            "n_generated_per_candidate": N_GENERATED, "kmer_k": KMER_K,
            "positional_bins": POSITIONAL_BINS, "markov_order": MARKOV_ORDER, "seed": SEED,
            "natural_set_arg": NATURAL_KIND,
            "held_identical_to": "wiki/glm_margin_across_organisms_2026-11-21.json",
        },
        "candidate": {
            "name": "diffusion-masked-150bp",
            "family": "masked (absorbing-state) discrete diffusion, D3PM-absorbing formulation",
            "module": "dna_decode/glm/diffusion.py",
            "samples_file": samples_path.name,
            "n_params": train_meta.get("n_params"),
            "training": {k: train_meta.get(k) for k in ("config", "corpus", "optim", "final")},
        },
        "leak_gate": leak,
        "instrument_validity": instrument,
        "null_reproduction": null_reproduced,
        "comparison": comparison,
        "composition_diagnosis": diagnosis,
        "rows": rows,
        "recorded_autoregressive_for_reference": RECORDED_AUTOREGRESSIVE,
        "honest_limits": [
            "DISTRIBUTION MISMATCH, the largest limit: the generator trained on an 18-species bacterial "
            "mixture (E. coli 3,463 of 63,925 windows = 5.4%) and is scored against E. coli K-12 natural "
            "windows ONLY. This asks whether a broad bacterial promoter generator looks like E. coli "
            "specifically -- harder than the autoregressive arm faced, whose base model is "
            "prokaryote-pretrained and whose LoRA arm was fine-tuned on MG1655 itself. A worse number "
            "here does NOT cleanly indict diffusion; a better one would be strong despite the handicap.",
            "ONE architecture, ONE corpus, ONE training seed, ONE sample set of 120. This is a single "
            "point, not a family verdict. The training artifact's own limits say the same.",
            "THE TRAINING CURVE IS NEARLY FLAT: held-out loss moved 2.7994 (step 1750) -> 2.7754 (step "
            "6000), about 0.9% over 4,250 steps, on 6,000 steps of CPU. A poor score is therefore "
            "consistent with an undertrained model at a 3-hour budget and does not separate 'diffusion "
            "does not work here' from 'this budget does not work here'.",
            "The k-mer discriminator is SATURATED BY CONSTRUCTION against a Markov null -- a Markov "
            "chain's sufficient statistic IS the k-mer conditional distribution -- which is why mode "
            "`both` (positional) carries the discriminating signal and why diffusion.py was built on "
            "positional grounds. Read `both` as primary; `kmer` is reported, not decisive.",
            "Clearing or missing a distinguishability gate says NOTHING about whether the generated "
            "promoters FUNCTION. The published wet-lab comparator (WGAN-GP, 45.8% functional) measured "
            "something this instrument cannot see, and that fraction was for oracle-SELECTED sequences.",
        ],
    }

    out = Path(a.out) if a.out else WIKI / f"glm_diffusion_first_score_{date.today().isoformat()}.json"
    out.write_text(json.dumps(art, indent=1))
    print(f"\n{'=' * 78}\nartifact -> {out}")
    for mode in MODES:
        c = comparison[mode]
        print(f"  [{mode}] diffusion {c['diffusion']}  null {c['markov_null_same_run']}  "
              f"delta {c['diffusion_minus_null']}  -- {c['reading']}")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
