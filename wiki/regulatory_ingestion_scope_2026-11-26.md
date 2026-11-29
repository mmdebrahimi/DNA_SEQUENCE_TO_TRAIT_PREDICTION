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

The paragraph above says the random-read probe "should measure gcsfuse itself". It now has.
`wiki/gcsfuse_random_read_probe_2026-11-28.json` carries the first real figure this project has for
the regulatory data path, from a CPU-only Kaggle kernel
(`emanueleebrahimi/gcsfuse-random-read-probe-20261128`) against a 44.44 GiB gcsfuse-mounted dataset
(fstype `fuse.gcsfuse`), 40 spans of 9.27 MiB, every span read exactly once so no read came from the
page cache.

**Random-access median 27.4907 MiB/s** (p10 20.273, min 12.4806, max 55.6254; 370.8 MiB of distinct
bytes in 14.278 s). **Sequential control in the same kernel: median 36.5759 MiB/s.**

Three readings, and the second is the one that changes this memo's own argument.

1. **The single-example requirement is cleared with room.** 27.4907 against the 9.01 MiB/s derived
   from 9.27 MiB at 1,028.3 ms is 3.05x, and even the slowest single span (12.4806) clears it. The
   `[unverified]` flag on gcsfuse random-read throughput is retired: statements about the data path
   no longer rest on sequential arithmetic alone.
2. **The TF-ChIP-inclusive requirement is NOT met, so the assay-exclusion lever recorded above is
   LOAD-BEARING rather than an optimisation.** 27.4907 MiB/s is 21.9% of the 125.2174 MiB/s that a
   ~14,180 GB TF-ChIP-inclusive substrate implies. On this measurement, including TF ChIP would make
   the data path bandwidth-bound; excluding it leaves ~3x headroom. That reading inherits every
   scope limit already stated for the exclusion figures — three cell lines, GRCh38, released files
   only, a LOWER bound with three of thirty-six queries errored — and the dominance is a property of
   that cohort, not of ENCODE.
3. **Random access is not catastrophic here.** Random is 0.75x sequential, a cost of about a
   quarter, not an order of magnitude. That is the specific fear Step 4 was redesigned to test, and
   it did not materialise on this mount.

**A unit defect was fixed before the number existed.** The two thresholds arrived in different unit
systems: 9.01 is binary (9.27 MiB at 1,028.3 ms) while the TF-ChIP figure is decimal MB/s from a GB
substrate. The probe's constant was named `TF_CHIP_MIB_PER_S = 131.3`, which placed the
marginal/comfortable boundary 4.9% too high. It is now converted at the source (131.3 MB/s =
125.2174 MiB/s). Nothing frozen referenced either threshold — the acceptance bar names neither — and
the probe had never run, so no published figure moved.

**What this does NOT license.** It is ONE session, ONE mount, 40 spans, and the substrate is
Wikipedia parquet, not ENCODE bigWigs: what transfers is the gcsfuse random-read path and the mount
type, not the file-size distribution. A 9.27 MiB contiguous span models the per-example read the
requirement was derived from; a real bigWig example assembled from several scattered smaller reads
would be strictly harder. It retires an `[unverified]` flag. It does not license a build, and the
bigWig-to-tensor pipeline named above still does not exist.
