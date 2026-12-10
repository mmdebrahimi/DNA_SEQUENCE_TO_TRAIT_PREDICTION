"""Is the order-3 Markov null correct BY CONSTRUCTION on the discriminator's own feature space?

WHY THIS EXISTS. The diffusion arm's ceiling criterion asks: "does the masked-diffusion generator
capture structure an order-3 Markov chain cannot?" It is scored by SAMPLE DISTINGUISHABILITY, whose
primary feature is the 4-mer frequency vector (`falsifier.kmer_features`, KMER_K=4). But an order-3
chain's conditional P(x_i | x_{i-3..i-1}) EXACTLY determines the 4-mer distribution, so a chain fitted
on real sequence reproduces natural 4-mer frequencies by construction -- no matter how little it
understands. If its samples sit on the natural-vs-natural noise floor for that statistic, then the
metric cannot reward "structure the chain cannot capture": it rewards matching the one statistic the
chain matches perfectly.

THE CONTROL IS LOAD-BEARING. A raw divergence number means nothing without knowing how much
divergence pure sampling noise produces at n=120. So natural held-out sequence is subsampled against
itself 20 times to derive the floor, and every generator is reported as a MULTIPLE of it. Without
that control, 0.10 and 0.20 are just two numbers.

Run: `uv run --extra forward python scripts/glm_kmer_divergence_probe.py`   (CPU, no network)
"""
from __future__ import annotations

import json
import math
import random
import sys
from collections import Counter
from datetime import date
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

CORPUS = ROOT / "wiki" / "glm_training_corpus_2026-11-21.txt"
WORK = ROOT / "wiki" / ".step_sweep_work"
OUT = ROOT / "wiki" / f"glm_kmer_divergence_{date.today().isoformat()}.json"
K, N_SAMPLE, N_CTRL, SEED, ORDER = 4, 120, 20, 0, 3
VOCAB = ["".join(p) for p in product("ACGT", repeat=K)]
VSET = set(VOCAB)


def freq(seqs: list[str]) -> tuple[dict, int]:
    c, n = Counter(), 0
    for s in seqs:
        s = s.upper()
        for i in range(len(s) - K + 1):
            km = s[i:i + K]
            if km in VSET:
                c[km] += 1
                n += 1
    if not n:
        raise SystemExit("REFUSED: zero countable k-mers")
    return {k: c.get(k, 0) / n for k in VOCAB}, n


def l1(p, q): return sum(abs(p[k] - q[k]) for k in VOCAB)


def js(p, q):
    def kl(a, b): return sum(a[k] * math.log(a[k] / b[k]) for k in VOCAB if a[k] > 0)
    m = {k: 0.5 * (p[k] + q[k]) for k in VOCAB}
    return 0.5 * kl(p, m) + 0.5 * kl(q, m)


def main() -> int:
    from dna_decode.glm.baselines import MarkovGenerator
    from glm_train_diffusion import split_train_eval

    corpus = [l.strip() for l in CORPUS.read_text(encoding="utf-8").splitlines() if l.strip()]
    tr, ev = split_train_eval(corpus, 0.02, SEED)
    nat, n_nat = freq(ev)

    rnd = random.Random(SEED)
    ctrl = sorted(l1(freq(rnd.sample(ev, N_SAMPLE))[0], nat) for _ in range(N_CTRL))
    floor = ctrl[len(ctrl) // 2]

    mk = MarkovGenerator(order=ORDER, seed=SEED).fit(tr)
    gens = {f"markov-{ORDER}": mk.generate(N_SAMPLE, 150)}
    # UNIFORM-RANDOM calibration row. Without it, "1.96x the noise floor" has no upper anchor:
    # the reader cannot tell whether that is most of the way to random or a small fraction of it.
    rr = random.Random(SEED + 1)
    gens["uniform-random"] = ["".join(rr.choice("ACGT") for _ in range(150))
                              for _ in range(N_SAMPLE)]
    for st in (64, 256, 512, 1024):
        p = WORK / f"samples_steps{st}.txt"
        if p.exists():
            gens[f"diffusion-steps-{st}"] = [l.strip() for l in
                                             p.read_text(encoding="utf-8").splitlines() if l.strip()]

    rows = []
    for name, seqs in gens.items():
        f, _ = freq(seqs)
        rows.append({"generator": name, "n_seqs": len(seqs), "l1_vs_natural": round(l1(f, nat), 4),
                     "js_vs_natural": round(js(f, nat), 5),
                     "multiple_of_noise_floor": round(l1(f, nat) / floor, 2)})
        print(f"{name:<22} L1={rows[-1]['l1_vs_natural']:.4f}  "
              f"{rows[-1]['multiple_of_noise_floor']:.2f}x floor")

    art = {
        "record": "glm-kmer-divergence-v1", "date": date.today().isoformat(), "k": K,
        "question": "does the order-3 Markov null match natural 4-mer frequencies BY CONSTRUCTION, "
                    "i.e. sit on the noise floor of the discriminator's primary feature?",
        "natural_eval": {"n_seqs": len(ev), "n_kmers": n_nat, "split_fraction": 0.02, "seed": SEED},
        "noise_floor": {"method": f"{N_CTRL} subsamples of {N_SAMPLE} natural held-out seqs vs the "
                                  "full natural held-out frequency vector",
                        "median_l1": round(floor, 4), "max_l1": round(ctrl[-1], 4),
                        "why": "a raw divergence is uninterpretable without the divergence pure "
                               "sampling noise produces at the same n"},
        "generators": rows,
        "why_the_uniform_row_is_here":
            "it is the UPPER anchor. The chain gives the floor (1.00x, correct by construction) and "
            "uniform random gives the ceiling, so a model's multiple can be read as a FRACTION of "
            "the distance from natural to random rather than as a bare number.",
        "honest_limits": [
            "This shows the chain is at the noise floor for 4-mers; it does NOT show the chain is a "
            "good model. Its held-out conditional CE is 1.3545 nats against the network's 1.3002 "
            "(wiki/glm_diffusion_learned_anything_2026-12-02.json) -- it is the WORSE density model "
            "while being indistinguishable on this statistic. That gap is the finding.",
            "One k. 4 is used because it is the deployed discriminator's k; a k>=5 feature is NOT "
            "determined by an order-3 chain and would not be matched by construction.",
            "n=120 per generator, matching the committed scoring geometry.",
        ],
    }
    OUT.write_text(json.dumps(art, indent=2) + "\n", encoding="utf-8")
    print(f"\nnoise floor median L1 = {floor:.4f} (max {ctrl[-1]:.4f})\nartifact -> {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
