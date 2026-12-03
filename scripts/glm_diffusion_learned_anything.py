"""Did the masked-diffusion checkpoint learn ANYTHING, or is it sitting at the uniform-random floor?

WHY THIS EXISTS. Every number recorded about this arm is a statement about SAMPLES
(distinguishability 0.905-0.957 against a uniform control at 0.9641; GC near 0.5). None of them ask
the prior question: is the trained network a better DENSITY MODEL of held-out E. coli than a trivial
baseline? If it is not, then "does masked diffusion beat an order-3 Markov chain?" is not a question
about the ARCHITECTURE at all -- it is a report on a training run that failed, and no amount of
sampler tuning or step-count sweeping can speak to the family.

THE REPORTED LOSS CANNOT ANSWER IT. `loss_fn` returns a `1/t`-WEIGHTED cross-entropy
(`(ce * (1/t)).sum() / mask.sum()`), so the committed eval_loss of 2.7754 is NOT per-token
cross-entropy and must NOT be compared to an entropy floor. Algebraically it is roughly 2x the true
per-token CE, which would put the real figure near ln(4) = 1.3863 -- but "roughly" is not a
measurement, which is why this script measures the UNWEIGHTED quantity directly.

THE DIAGNOSTIC IS CE AS A FUNCTION OF t, and the shape is the whole point. A masked-diffusion model
predicts hidden positions FROM VISIBLE CONTEXT. At t near 1 almost everything is masked, so even a
perfect model can only emit the marginal base composition -- and E. coli is ~50% GC, so that marginal
IS approximately uniform and CE near ln(4) at high t is CORRECT, not a failure. At low t the model
sees almost the whole sequence, so a model that learned local structure must drop well below ln(4).
  * CE FLAT near ln(4) across all t  -> the network ignores its context: it learned nothing usable.
  * CE sloping DOWN as t falls       -> it learned context, and the sampler/metric story stands.
Reading one t value alone cannot distinguish these, which is why a single loss number never could.

THE CONTROLLED COMPARATOR is the order-3 Markov chain -- the same null the arm's own ceiling
criterion names -- scored as a DENSITY MODEL on the identical held-out sequences using true left
context. That is generous to the chain (it never sees a masked neighbour), so it is an upper bound on
the chain and the comparison is conservative against the network. If the chain is the better density
model, that is a direct mechanical explanation of why its SAMPLES are less distinguishable, with no
appeal to architecture.

RECONCILE GATE. Before any unweighted number is reported, this recomputes the `1/t`-WEIGHTED loss on
the same eval half and REFUSES unless it lands within tolerance of the committed 2.7754. A number
produced by accidentally measuring a different split, a different checkpoint or a different objective
would otherwise look exactly like a finding.

Run: `uv run --extra forward python scripts/glm_diffusion_learned_anything.py`   (CPU, no network)
"""
from __future__ import annotations

import json
import math
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

CKPT = ROOT / "data" / "glm_diffusion_ckpt" / "latest.pt"
CORPUS = ROOT / "wiki" / "glm_training_corpus_2026-11-21.txt"
OUT = ROOT / "wiki" / f"glm_diffusion_learned_anything_{date.today().isoformat()}.json"

EVAL_FRACTION = 0.02          # from the train artifact: 1278 eval of 63925
SPLIT_SEED = 0                # scripts/glm_train_diffusion.py default
COMMITTED_EVAL_LOSS = 2.7754  # wiki/glm_diffusion_train_2026-11-21.json -> final.eval_loss
RECONCILE_TOL = 0.15          # the committed value is one noisy minibatch estimate, not a constant
T_GRID = (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.99)
MARKOV_ORDER = 3
SEED = 0
LN4 = math.log(4)


class Refusal(Exception):
    """A premise failed. No number is produced."""


def markov_conditional_ce(fit_seqs: list[str], eval_seqs: list[str], order: int) -> dict:
    """Per-base CE of an order-k chain on held-out sequence, using TRUE left context."""
    from dna_decode.glm.baselines import MarkovGenerator
    m = MarkovGenerator(order=order, seed=SEED).fit(fit_seqs)
    counts = m._counts
    idx = {b: i for i, b in enumerate("ACGT")}
    tot, n = 0.0, 0
    for s in eval_seqs:
        s = s.upper()
        for i in range(order, len(s)):
            nb = idx.get(s[i])
            if nb is None:
                continue
            row = counts.get(s[i - order:i])
            if row is None:
                row = [1, 1, 1, 1]                      # unseen context -> the smoothing prior
            tot += -math.log(row[nb] / sum(row))
            n += 1
    if not n:
        raise Refusal("REFUSED: Markov comparator scored 0 positions")
    return {"order": order, "per_base_ce_nats": round(tot / n, 4), "n_positions": n,
            "n_contexts_fitted": len(counts)}


def main() -> int:
    import torch
    import torch.nn.functional as F
    from dna_decode.glm.diffusion import (BASES, MASK_ID, VOCAB, DiffusionConfig, build_model,
                                          corrupt, encode)
    from glm_train_diffusion import split_train_eval

    if not CKPT.exists():
        raise Refusal(f"REFUSED: checkpoint absent at {CKPT}")
    if not CORPUS.exists():
        raise Refusal(f"REFUSED: corpus absent at {CORPUS}")

    seqs = [ln.strip() for ln in CORPUS.read_text(encoding="utf-8").splitlines() if ln.strip()]
    tr, ev = split_train_eval(seqs, EVAL_FRACTION, SPLIT_SEED)
    print(f"corpus {len(seqs)}  train {len(tr)}  eval {len(ev)}")

    blob = torch.load(CKPT, map_location="cpu", weights_only=False)
    cfg = DiffusionConfig(**{k: v for k, v in blob["config"].items()
                             if k in DiffusionConfig.__dataclass_fields__})
    model = build_model(cfg)
    model.load_state_dict(blob["model"])
    model.eval()
    print(f"loaded step {blob.get('step')}  length {cfg.length}  VOCAB {VOCAB}  MASK_ID {MASK_ID}  "
          f"head_width {len(BASES)}")
    if len(BASES) != 4:
        raise Refusal(f"REFUSED: expected a 4-base head, got {len(BASES)}; ln(4) would be the wrong floor")

    x0 = encode(ev, cfg.length)

    # ---- RECONCILE GATE: reproduce the committed 1/t-WEIGHTED loss on this same eval half
    g = torch.Generator().manual_seed(SEED)
    wsum, wden = 0.0, 0
    with torch.no_grad():
        for i in range(0, len(x0), 128):
            xb = x0[i:i + 128]
            t = torch.rand(xb.shape[0], generator=g) * (1.0 - 1e-3) + 1e-3
            xt, mask = corrupt(xb, t, generator=g)
            if not bool(mask.any()):
                continue
            ce = F.cross_entropy(model(xt)[mask], xb[mask], reduction="none")
            w = (1.0 / t)[:, None].expand_as(mask)[mask]
            wsum += float((ce * w).sum()); wden += int(mask.sum())
    weighted = wsum / wden
    delta = abs(weighted - COMMITTED_EVAL_LOSS)
    print(f"\nRECONCILE: recomputed 1/t-weighted eval loss = {weighted:.4f} "
          f"vs committed {COMMITTED_EVAL_LOSS} (delta {delta:.4f}, tol {RECONCILE_TOL})")
    if delta > RECONCILE_TOL:
        raise Refusal(
            f"REFUSED: weighted loss {weighted:.4f} is {delta:.4f} from the committed "
            f"{COMMITTED_EVAL_LOSS}, beyond tol {RECONCILE_TOL}. This is measuring a different "
            "object (split / checkpoint / objective) -- no unweighted number is reported.")

    # ---- the diagnostic: UNWEIGHTED per-token CE at each t
    rows = []
    for tv in T_GRID:
        gg = torch.Generator().manual_seed(SEED)
        tot, n = 0.0, 0
        with torch.no_grad():
            for i in range(0, len(x0), 128):
                xb = x0[i:i + 128]
                t = torch.full((xb.shape[0],), float(tv))
                xt, mask = corrupt(xb, t, generator=gg)
                if not bool(mask.any()):
                    continue
                logits = model(xt)[mask]
                tot += float(F.cross_entropy(logits, xb[mask], reduction="sum"))
                n += int(mask.sum())
        rows.append({"t": tv, "per_token_ce_nats": round(tot / n, 4), "n_masked": n,
                     "vs_ln4": round(tot / n - LN4, 4)})
        print(f"  t={tv:<5} CE={tot/n:.4f} nats   (ln4={LN4:.4f}, delta {tot/n - LN4:+.4f})")

    mk = markov_conditional_ce(tr, ev, MARKOV_ORDER)
    best = min(r["per_token_ce_nats"] for r in rows)
    lo_t = min(rows, key=lambda r: r["t"])["per_token_ce_nats"]
    hi_t = max(rows, key=lambda r: r["t"])["per_token_ce_nats"]
    slope = hi_t - lo_t

    print(f"\norder-{MARKOV_ORDER} Markov per-base CE (true left context) = "
          f"{mk['per_base_ce_nats']:.4f} nats  [{mk['n_contexts_fitted']} contexts]")
    print(f"uniform floor ln(4) = {LN4:.4f}")
    print(f"model best CE over the t grid = {best:.4f};  CE(t=hi) - CE(t=lo) = {slope:+.4f}")

    if best >= LN4 - 0.02:
        verdict, reading = ("AT_THE_UNIFORM_FLOOR",
            f"Best per-token CE {best:.4f} is not meaningfully below ln(4)={LN4:.4f} at ANY masking "
            "level, and context buys {:+.4f}. The network does not use its context: this checkpoint "
            "is a near-uniform sampler, so every sample-level number recorded for this arm describes "
            "a FAILED TRAINING RUN, not the masked-diffusion family. Step-count sweeps and acceptance "
            "bars on this checkpoint cannot speak to the architecture.".format(slope))
    elif mk["per_base_ce_nats"] <= best:
        verdict, reading = ("MARKOV_IS_THE_BETTER_DENSITY_MODEL",
            f"The model reaches {best:.4f} nats but the order-{MARKOV_ORDER} chain reaches "
            f"{mk['per_base_ce_nats']:.4f} on the same held-out sequences. The chain being less "
            "distinguishable is then MECHANICAL, not architectural -- it is simply the better density "
            "model, and the network has not yet learned what a 3-mer table already knows.")
    else:
        verdict, reading = ("MODEL_BEATS_THE_CHAIN_ON_DENSITY",
            f"Model best CE {best:.4f} beats the order-{MARKOV_ORDER} chain's "
            f"{mk['per_base_ce_nats']:.4f}, and context buys {slope:+.4f}. The network DID learn "
            "structure the chain lacks, so the sampling-side gap is a genuine generation/sampler "
            "problem rather than a training failure.")

    art = {
        "record": "glm-diffusion-learned-anything-v1",
        "date": date.today().isoformat(),
        "question": "is the trained checkpoint a better density model of held-out E. coli than the "
                    "uniform floor, and than the order-3 Markov chain its ceiling criterion names?",
        "why_the_reported_loss_cannot_answer_it":
            "loss_fn returns a 1/t-WEIGHTED CE ((ce*(1/t)).sum()/mask.sum()), so the committed "
            f"eval_loss {COMMITTED_EVAL_LOSS} is not per-token CE and must not be compared to an "
            "entropy floor. This measures the UNWEIGHTED quantity.",
        "high_t_caveat":
            "CE near ln(4) at HIGH t is correct, not a failure: with almost everything masked even a "
            "perfect model can only emit the marginal composition, and E. coli at ~50% GC makes that "
            "marginal approximately uniform. The diagnostic is the SHAPE across t, never one value.",
        "checkpoint": {"path": str(CKPT), "step": blob.get("step"), "config": blob.get("config")},
        "split": {"source": "the TRAINING corpus (never the falsifier windows)",
                  "fraction": EVAL_FRACTION, "seed": SPLIT_SEED,
                  "n_train": len(tr), "n_eval": len(ev)},
        "reconcile_gate": {"recomputed_weighted_eval_loss": round(weighted, 4),
                           "committed": COMMITTED_EVAL_LOSS, "delta": round(delta, 4),
                           "tolerance": RECONCILE_TOL, "passed": True},
        "why_ln4_is_exactly_the_right_floor":
            "the output head is d_model x len(BASES) = 4 logits, so the model CANNOT place mass on "
            "the mask token; ln(4) is the floor with no 5-token correction needed.",
        "uniform_floor_ln4": round(LN4, 4),
        "unweighted_ce_by_t_LOWER_IS_BETTER": rows,
        "markov_comparator": {**mk,
            "scored_with": "TRUE left context -- generous to the chain, so this is an UPPER bound on "
                           "it and the comparison is conservative against the network"},
        "model_best_ce": round(best, 4),
        "context_gain_hi_t_minus_lo_t": round(slope, 4),
        "verdict": verdict,
        "reading": reading,
        "honest_limits": [
            "One checkpoint, one corpus, one architecture. A training failure here is NOT evidence "
            "about masked diffusion as a family -- that is the whole point of separating the two.",
            "The Markov comparator uses true left context while the model sees a partially masked "
            "sequence, so the two are not scored on identical information. The asymmetry favours the "
            "CHAIN, so it cannot manufacture a win for the network.",
            "Per-base CE on DNA is intrinsically close to ln(4); absolute gaps are small by nature "
            "and the relative comparison against the chain is what carries the reading.",
        ],
    }
    OUT.write_text(json.dumps(art, indent=2) + "\n", encoding="utf-8")
    print(f"\nVERDICT: {verdict}\n{reading}\nartifact -> {OUT}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Refusal as e:
        print(str(e))
        raise SystemExit(2)
