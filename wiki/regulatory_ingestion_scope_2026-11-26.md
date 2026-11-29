# Regulatory ingestion scope

This project does not currently have a bigWig-to-binned-tensor ingestion pipeline.
No `pyBigWig` dependency or reader is shipped.  This is an implementation scope
record, not an implementation.

The next pipeline must:

1. Download or attach released ENCODE/DNase and other assay files.
2. Bin signal to 128 bp windows.
3. Aggregate strand-aware coverage without inventing an absent strand convention.
4. Create a per-locus, per-tissue label matrix.
5. Split folds by cell/locus design so a tissue or locus is not leaked.
6. Feed the result to `dna_decode.eval.regulatory_metric`.

The 200 nt lentiMPRA element is not a substitute for a genome-wide bigWig pipeline.
It is currently usable as the first oracle and metric fixture; genome-wide ingestion
is a separate, larger substrate.

The random-read probe below should measure gcsfuse itself.  Sequential throughput is
not a binding measurement, and 9.01 MiB/s is only the single-example requirement
derived from 9.27 MiB at 1028.3 ms.

## Addendum, 2026-11-28 — the random-read probe RAN, and its verdict is `marginal`

The paragraph above says the random-read probe "should measure gcsfuse itself". It now has, twice —
and the second run **withdrew two of the first run's three readings**, so read r2 and not r1.

- **r1** (`wiki/gcsfuse_random_read_probe_2026-11-28.json`): one stream, 40 spans of 9.27 MiB.
- **r2** (`wiki/gcsfuse_read_probe_r2_2026-11-28.json`): 900 distinct spans across 1, 4 and 8
  threads, a true front-to-back whole-file sequential pass, and timing that includes the `open`.

Both ran CPU-only on Kaggle against the same 44.44 GiB `fuse.gcsfuse` mount, with every span read
exactly once so nothing came from the page cache.

**What the reference figures actually are, verified arithmetically rather than inherited as prose.**
14,180 GB ÷ 30 h = **131.30 MB/s** and 505 GB ÷ 30 h = **4.68 MB/s**, both exact against the
technical plan's quoted 131.3 and ~4.7. So they are **not per-step requirements**: they are the rate
needed to make **one pass over the substrate per weekly 30 h GPU allowance**. That reframing is what
exposed r1's error — it answered an aggregate-bandwidth question with a single-stream number.

### The three readings, corrected

1. **The single-example requirement is cleared, and this STANDS.** Single-stream random median
   **32.9446 MiB/s** against the 9.01 MiB/s derived from 9.27 MiB at 1,028.3 ms = **3.66x** (r1 said
   3.05x on 40 spans). The `[unverified]` flag on gcsfuse random-read throughput is retired:
   statements about the data path no longer rest on sequential arithmetic alone.

2. **The TF-ChIP-inclusive substrate is NOT bandwidth-bound. r1's opposite conclusion is WITHDRAWN.**
   r1 reported 21.9% of the 131.30 MB/s figure and called the assay-exclusion lever *load-bearing on
   bandwidth grounds*. That was a single-stream rate answering an aggregate question. Aggregate
   throughput scales **6.66x from 1 to 8 threads** (31.6572 → 107.4468 → 210.8442 MiB/s) while the
   per-span median stays roughly flat (32.94 / 28.08 / 27.16) — each stream is latency-bound, so the
   mount holds bandwidth one reader cannot reach. At 8 threads: **221.09 MB/s = 1.68x** the 131.30
   needed for one TF-ChIP-inclusive pass, and 47.24x the 4.68 needed without it. **The exclusion
   lever may still be worth pulling for storage, cost or ingestion-time reasons; bandwidth is no
   longer one of them.**

3. **Random access costs about two thirds of throughput, not a quarter.** r1's 0.75x is
   **WITHDRAWN**: its "sequential control" read 9.27 MiB at *offset 0* of eight files, which is the
   same operation as the random pass with a different start offset, so it compared start offsets at
   n=8. A true whole-file stream gives **97.9253 MiB/s** aggregate against single-stream random
   **31.6572**, i.e. **0.323x** like-for-like. (r2's own `random_vs_TRUE_sequential` string reports
   2.153x by comparing 8-thread random to 1-thread sequential; that is apples-to-oranges and the
   artifact flags it. The sequential pass was not run multi-threaded, so no 8-vs-8 figure exists.)

**A unit defect was fixed before any number existed.** The two thresholds arrived in different unit
systems: 9.01 is binary (9.27 MiB at 1,028.3 ms) while the TF-ChIP figure is decimal MB/s from a GB
substrate. r1's constant was named `TF_CHIP_MIB_PER_S = 131.3`, which placed the
marginal/comfortable boundary 4.9% too high. It is now converted at the source (131.3 MB/s =
125.2174 MiB/s). Nothing frozen referenced either threshold — the acceptance bar names neither — and
the probe had never run, so no published figure moved.

**What this does NOT license.** Two sessions, one mount, and the substrate is **Wikipedia parquet,
not ENCODE bigWigs**: what transfers is the gcsfuse random-read path and the mount type, not the
file-size distribution. Thread scaling is a property of this mount and this session's CPU
allocation, not a promise about another instance type. The one-pass-per-allowance comparison assumes
the whole substrate must be read once per weekly allowance; a design that caches a binned tensor
reads the bigWigs **once, ever**, which is a much weaker requirement. These runs retire an
`[unverified]` flag. They do not license a build, and the bigWig-to-tensor pipeline named above
still does not exist.
