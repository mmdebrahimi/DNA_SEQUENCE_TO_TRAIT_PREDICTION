"""MODEL-FREE: does the k-mer noise floor's SCALE break the pre-registered k=5 thresholds?

No model, no chain, no checkpoint -- only natural sequence and uniform random. Run BEFORE any k=5
number exists for a generator, so fixing a mis-scaled bar cannot be fitting it to a result.

The floor is sampling noise and scales ~sqrt(4^k / N): at fixed N it RISES with k. The uniform
anchor is a fixed distributional distance and does NOT. So the uniform anchor expressed as a
MULTIPLE OF THE FLOOR must SHRINK with k -- and if it shrinks below 1.96x, P3's threshold is
unreachable by any generator whatsoever and would fire 'drop k=5' on arithmetic alone.
"""
import itertools, random, statistics, sys
from collections import Counter
from pathlib import Path

ROOT = Path(r"C:/Users/Laptop Portable/pythonprojects/dna_decode")
CORPUS = ROOT / "wiki" / "glm_training_corpus_2026-11-21.txt"
BASES = "ACGT"
N_SAMPLE = 120          # the probe's own N
N_DRAWS = 20            # the probe's own control count
SEED = 0


def freq(seqs, k):
    vocab = ["".join(t) for t in itertools.product(BASES, repeat=k)]
    c = Counter()
    n = 0
    for s in seqs:
        for i in range(len(s) - k + 1):
            kmer = s[i:i + k]
            if set(kmer) <= set(BASES):
                c[kmer] += 1
                n += 1
    return ({v: c[v] / n for v in vocab} if n else {v: 0.0 for v in vocab}), n, vocab


def l1(p, q, vocab):
    return sum(abs(p[v] - q[v]) for v in vocab)


def main():
    nat = [ln.strip().upper() for ln in CORPUS.read_text().splitlines() if ln.strip()]
    nat = [s for s in nat if set(s) <= set(BASES)]
    print(f"corpus: {len(nat)} clean windows of length {len(nat[0])}\n")
    rng = random.Random(SEED)

    print(f"{'k':>2} {'floor med':>10} {'floor max':>10} {'uniform':>9} {'mult':>7} {'kmers/draw':>11} {'distinct':>9}")
    print("-" * 66)
    out = {}
    for k in (4, 5, 6):
        floors, unis = [], []
        n_kmers = None
        for d in range(N_DRAWS):
            pool = rng.sample(nat, min(2 * N_SAMPLE, len(nat)))
            a, b = pool[:N_SAMPLE], pool[N_SAMPLE:2 * N_SAMPLE]
            fa, na, vocab = freq(a, k)
            fb, _, _ = freq(b, k)
            floors.append(l1(fa, fb, vocab))
            n_kmers = na
            ln = len(a[0])
            uni = ["".join(rng.choice(BASES) for _ in range(ln)) for _ in range(N_SAMPLE)]
            fu, _, _ = freq(uni, k)
            unis.append(l1(fa, fu, vocab))
        fm, um = statistics.median(floors), statistics.median(unis)
        out[k] = dict(floor_median=fm, floor_max=max(floors), uniform_median=um,
                      uniform_multiple=um / fm, kmers_per_draw=n_kmers, distinct=len(vocab))
        print(f"{k:>2} {fm:>10.4f} {max(floors):>10.4f} {um:>9.4f} {um/fm:>7.2f}x "
              f"{n_kmers:>11,} {len(vocab):>9,}")

    print()
    m4, m5 = out[4]["uniform_multiple"], out[5]["uniform_multiple"]
    print(f"VERDICT on the frozen k=5 thresholds (P2 chain >1.15x, P3 model >=1.96x):")
    print(f"  uniform anchor k=4 = {m4:.2f}x  ->  k=5 = {m5:.2f}x   (ratio {m5/m4:.2f})")
    if m5 < 1.96:
        print(f"  BAR IS UNREACHABLE: the k=5 uniform anchor {m5:.2f}x is BELOW P3's 1.96x floor,")
        print(f"  so NO generator -- not even uniform random -- could satisfy P3. The threshold is a")
        print(f"  property of the metric's scale, not of any model. P2/P3 must be RESTATED before any")
        print(f"  chain or model k=5 number is computed.")
    else:
        print(f"  thresholds remain reachable at k=5 (uniform anchor {m5:.2f}x >= 1.96x); P2/P3 stand.")
    import json
    print("\nJSON " + json.dumps(out))
    return 0


if __name__ == "__main__":          # guard added 2026-12-02: without it this file cannot be
    sys.exit(main())                # imported at all, so nothing could test or reuse its math.
