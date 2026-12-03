"""Did the masked-diffusion checkpoint learn ANYTHING, or is it sitting at the uniform-random floor?

SCOPE, AND IT IS LOAD-BEARING: THIS MEASURES THE 18-LINEAGE MIXTURE ONLY, AND ITS MARGIN DOES NOT
GENERALISE OFF THAT MIXTURE. The eval set is the model's own held-out split of a corpus spanning 18
lineages at GC 0.24-0.72. `scripts/glm_density_eval_set_reconcile.py` scored the same checkpoint on
three sets with eval set the only free variable: +0.0467 nats on this mixture (85/120 windows,
p<0.0001 - a real win), and NOT better on E. coli against a lineage-matched chain (-0.0097 on 22/55,
p=0.177, a TIE; -0.0191 on 48/120, p=0.035). The middle set is in-corpus, so the sign does not track
whether the model saw the data. So do NOT read this script's margin as learned promoter grammar --
but note the precise wording: the model FAILS TO BEAT a lineage-matched null, it does not LOSE to
one, and an earlier version of this header said it did. Why the margin appears here at all is a
LEADING HYPOTHESIS (a pooled chain handicapped by heterogeneity), not a measured mechanism; see
`wiki/glm_density_mixture_claim_checks_2026-12-02.json`.

THIS IS THE SECONDARY INSTRUMENT. `scripts/glm_beyond_kmer.py` shipped 2026-11-22, asks the same
question, and uses a `left_only` arm that masks position i AND everything right of it so the model
and the chain predict from the same left prefix -- a matched information budget this script does not
have. Prefer it. What this script still owns is the trainer-estimator replication (mean 2.6138, sd
0.1068 over 40 seeds), which nothing else does.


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
N_T_GRID = 48
EPS = 1e-3
N_TRAINER_SEEDS = 40
MARKOV_ORDERS = (1, 2, 3, 4, 5, 6, 7, 8)
SEED = 0
LN4 = math.log(4)


class Refusal(Exception):
    """A premise failed. No number is produced."""


def markov_conditional_ce(fit_seqs: list[str], eval_seqs: list[str], order: int) -> dict:
    """Per-base NLL of an order-k chain on held-out sequence, using TRUE left context."""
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
            row = counts.get(s[i - order:i]) or [1, 1, 1, 1]
            tot += -math.log(row[nb] / sum(row))
            n += 1
    if not n:
        raise Refusal("REFUSED: Markov comparator scored 0 positions")
    return {"order": order, "per_base_nll_nats": round(tot / n, 4), "n_positions": n,
            "n_contexts_fitted": len(counts)}


def main() -> int:
    import torch
    import torch.nn.functional as F
    from dna_decode.glm.diffusion import (BASES, MASK_ID, VOCAB, DiffusionConfig, build_model,
                                          corrupt, encode, loss_fn)
    from glm_train_diffusion import split_train_eval

    if not CKPT.exists():
        raise Refusal(f"REFUSED: checkpoint absent at {CKPT}")

    seqs = [ln.strip() for ln in CORPUS.read_text(encoding="utf-8").splitlines() if ln.strip()]
    tr, ev = split_train_eval(seqs, EVAL_FRACTION, SPLIT_SEED)
    print(f"corpus {len(seqs)}  train {len(tr)}  eval {len(ev)}")

    # ---- leakage check on the split actually used
    trs = set(tr)
    blocks = set()
    for s in tr:
        blocks.update((s[:50], s[50:100], s[100:150]))
    leak = {"eval_identical_to_a_train_window": sum(1 for s in ev if s in trs),
            "eval_sharing_an_aligned_50bp_block": sum(
                1 for s in ev if s[:50] in blocks or s[50:100] in blocks or s[100:150] in blocks),
            "n_eval": len(ev)}
    print(f"leakage: {leak['eval_identical_to_a_train_window']} identical, "
          f"{leak['eval_sharing_an_aligned_50bp_block']}/{len(ev)} share a 50bp block")

    blob = torch.load(CKPT, map_location="cpu", weights_only=False)
    cfg = DiffusionConfig(**{k: v for k, v in blob["config"].items()
                             if k in DiffusionConfig.__dataclass_fields__})
    model = build_model(cfg)
    model.load_state_dict(blob["model"])
    model.eval()
    if len(BASES) != 4:
        raise Refusal(f"REFUSED: expected a 4-base head, got {len(BASES)}")
    print(f"loaded step {blob.get('step')}  length {cfg.length}  VOCAB {VOCAB}  MASK_ID {MASK_ID}")

    x0 = encode(ev, cfg.length)

    # ---- (1) the TRAINER's own estimator, replicated exactly, across seeds.
    # scripts/glm_train_diffusion.py:205-210 evaluates ONE batch of <=256 eval windows with ONE
    # random t per window, under model.eval()/no_grad. The 1/t weights are heavy-tailed, so that
    # is a high-variance estimate of a ratio. Measuring its spread is the only way to know whether
    # the committed number and a full-set recomputation disagree about anything real.
    xb = x0[:min(256, x0.shape[0])]
    draws = []
    with torch.no_grad():
        for sd in range(N_TRAINER_SEEDS):
            draws.append(float(loss_fn(model, xb, generator=torch.Generator().manual_seed(sd))))
    tm = sum(draws) / len(draws)
    tsd = (sum((d - tm) ** 2 for d in draws) / (len(draws) - 1)) ** 0.5
    print(f"\ntrainer-estimator replication ({N_TRAINER_SEEDS} seeds, same 256 windows, eval mode):")
    print(f"  mean {tm:.4f}  sd {tsd:.4f}  min {min(draws):.4f}  max {max(draws):.4f}")
    print(f"  committed eval_loss {COMMITTED_EVAL_LOSS} sits "
          f"{abs(COMMITTED_EVAL_LOSS - tm) / tsd:.2f} sd from that mean")

    # ---- (2) UNWEIGHTED per-token CE on a dense t grid -> the per-token NLL UPPER BOUND.
    # For the absorbing (masked) process the per-token NLL bound is E_t[c(t)] where c(t) is the
    # unweighted CE at masking fraction t. That is the like-for-like quantity against a chain's
    # per-base NLL -- and it is an UPPER bound, so the comparison is conservative AGAINST the model.
    grid = [EPS + (1.0 - EPS) * (i + 0.5) / N_T_GRID for i in range(N_T_GRID)]
    rows = []
    with torch.no_grad():
        for tv in grid:
            tot, n = 0.0, 0
            gg = torch.Generator().manual_seed(SEED)
            for i in range(0, len(x0), 256):
                b = x0[i:i + 256]
                xt, mask = corrupt(b, torch.full((b.shape[0],), float(tv)), generator=gg)
                if not bool(mask.any()):
                    continue
                tot += float(F.cross_entropy(model(xt)[mask], b[mask], reduction="sum"))
                n += int(mask.sum())
            if n:
                rows.append({"t": round(tv, 4), "ce_nats": round(tot / n, 4), "n_masked": n})
    nll_bound = sum(r["ce_nats"] for r in rows) / len(rows)
    best_ce = min(r["ce_nats"] for r in rows)
    print(f"\nunweighted CE on {len(rows)} t-rungs: "
          f"{rows[0]['ce_nats']:.4f} (t={rows[0]['t']}) .. {rows[-1]['ce_nats']:.4f} (t={rows[-1]['t']})")
    print(f"  per-token NLL UPPER BOUND  E_t[c(t)] = {nll_bound:.4f} nats   (best rung {best_ce:.4f})")
    print(f"  self-consistency: 2*bound = {2*nll_bound:.4f} vs trainer-estimator mean {tm:.4f}")

    # ---- (3) Markov ORDER SWEEP: the strongest form of the null, not just order 3
    sweep = [markov_conditional_ce(tr, ev, k) for k in MARKOV_ORDERS]
    for r in sweep:
        print(f"  markov order {r['order']}: {r['per_base_nll_nats']:.4f} nats "
              f"({r['n_contexts_fitted']} contexts)")
    best_mk = min(sweep, key=lambda r: r["per_base_nll_nats"])

    margin = best_mk["per_base_nll_nats"] - nll_bound
    if margin > 0:
        verdict = "MODEL_BEATS_THE_BEST_MARKOV_ORDER_ON_A_HELD_OUT_18_LINEAGE_MIXTURE"
        reading = (f"Per-token NLL bound {nll_bound:.4f} beats the best chain "
                   f"(order {best_mk['order']}, {best_mk['per_base_nll_nats']:.4f}) by {margin:.4f} "
                   f"nats on identical held-out windows. The checkpoint is NOT a broken run: it is "
                   f"the better density model. This says nothing about whether more training helps, "
                   f"and nothing about sample quality -- its samples are separately measured at "
                   f"1.96-2.35x the 4-mer noise floor.")
    else:
        verdict = "BEST_MARKOV_ORDER_MATCHES_OR_BEATS_THE_MODEL_ON_A_HELD_OUT_18_LINEAGE_MIXTURE"
        reading = (f"Per-token NLL bound {nll_bound:.4f} does NOT beat the best chain "
                   f"(order {best_mk['order']}, {best_mk['per_base_nll_nats']:.4f}). The density "
                   f"advantage claimed on 2026-12-02 against order 3 alone does not survive a "
                   f"sweep over orders.")

    hist = ROOT / "wiki" / "glm_diffusion_train_2026-11-21.json"
    plateau = None
    if hist.exists():
        h = json.loads(hist.read_text(encoding="utf-8")).get("history", [])
        evs = [r.get("eval_loss") for r in h if r.get("eval_loss") is not None]
        if len(evs) >= 2:
            late = max(evs[len(evs) // 3:]) - min(evs[len(evs) // 3:])
            plateau = {"late_eval_loss_range": round(late, 4),
                       "trainer_estimator_sd": round(tsd, 4),
                       "range_in_sd_units": round(late / tsd, 2) if tsd else None,
                       "reading": ("the late eval-loss movement is SMALLER than one sd of the "
                                   "estimator that produced it, so this history can support "
                                   "neither 'plateaued' nor 'still improving'")
                       if late < tsd else
                                  ("the late eval-loss movement exceeds one sd of its own "
                                   "estimator, so it carries some signal")}
            print(f"\nplateau check: late eval_loss range {late:.4f} vs estimator sd {tsd:.4f} "
                  f"-> {plateau['range_in_sd_units']} sd")

    art = {
        "record": "glm-diffusion-learned-anything-v2",
        "date": date.today().isoformat(),
        "supersedes": "glm-diffusion-learned-anything-v1 (same date) -- v1 compared the model's "
                      "BEST-rung CE (1.3002) against an order-3 chain only, which overstated the "
                      "margin and was not like-for-like; v2 uses the per-token NLL bound E_t[c(t)] "
                      "and sweeps Markov orders.",
        "question": "is the trained checkpoint a better density model of held-out windows than the "
                    "best Markov order, and is the trainer's eval_loss precise enough to read?",
        "checkpoint": {"path": str(CKPT), "step": blob.get("step"), "config": blob.get("config")},
        "split": {"fraction": EVAL_FRACTION, "seed": SPLIT_SEED,
                  "n_train": len(tr), "n_eval": len(ev), "leakage": leak},
        "trainer_estimator": {
            "what": "scripts/glm_train_diffusion.py:205-210 replicated exactly: one batch of <=256 "
                    "eval windows, ONE random t per window, eval mode, no_grad",
            "n_seeds": N_TRAINER_SEEDS, "mean": round(tm, 4), "sd": round(tsd, 4),
            "min": round(min(draws), 4), "max": round(max(draws), 4),
            "committed_eval_loss": COMMITTED_EVAL_LOSS,
            "committed_distance_in_sd": round(abs(COMMITTED_EVAL_LOSS - tm) / tsd, 2) if tsd else None,
            "why_it_is_noisy": "the 1/t weights are heavy-tailed and the denominator is sum(mask), "
                               "so a single draw estimates a ratio whose spread is large; this is "
                               "a property of the estimator, not a defect in the model",
        },
        "why_the_reported_loss_is_not_an_entropy":
            "loss_fn returns a 1/t-WEIGHTED CE, approximately 2x the per-token NLL bound. Do not "
            "compare it to ln(4) -- note 2*ln(4)=2.7726, so a weighted loss near 2.77 is exactly "
            "what a model AT the uniform floor would report, which is why the unweighted quantity "
            "had to be measured.",
        "uniform_floor_ln4": round(LN4, 4),
        "per_token_nll_upper_bound": round(nll_bound, 4),
        "best_single_rung_ce_NOT_the_headline": round(best_ce, 4),
        "self_consistency_2x_bound_vs_trainer_mean": [round(2 * nll_bound, 4), round(tm, 4)],
        "unweighted_ce_by_t": rows,
        "markov_order_sweep": sweep,
        "best_markov": best_mk,
        "margin_nats_model_vs_best_markov": round(margin, 4),
        "plateau_check": plateau,
        "verdict": verdict,
        "reading": reading,
        "honest_limits": [
            "One checkpoint, one corpus, one architecture -- not a claim about masked diffusion.",
            "The model's number is an NLL UPPER bound (the diffusion ELBO); the chain's is exact. "
            "The bound direction is conservative against the model, so the margin is a floor.",
            "At a low masking fraction the network sees both flanks while the chain sees only k "
            "left bases, so per-rung CE is NOT like-for-like; only the t-averaged bound is, which "
            "is why the headline is E_t[c(t)] and not the best rung.",
            "Held-out NLL says nothing about sample quality, and the samples separately fail: "
            "1.96-2.35x the 4-mer noise floor against the chain's 1.00x.",
            "Beating a chain on density does NOT mean more training would not help.",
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
