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
