**The statistic this plan needs already has an owner, and that is the single most important finding of
the research pass.** `dna_decode/deconfound/deconfound.py` exists precisely for this shape of question.
Its docstring states the pattern: *"center BOTH the phenotype and the feature by group (clade / cell-line
lineage) mean so the between-group offset (population structure) cancels, then measure the residual
association. A within-group permutation null bounds the false-positive rate."* It already names cell-line
grouping as an anticipated use. Verified exports:

- `within_group_r2(X, y, groups, min_n=30, alpha=10.0) -> (float, int)` — note `min_n=30` binds per group.
- `group_centered_association(y, x, groups) -> (global_rho, within_group_rho, n_used)` — **returns the
  pooled number BESIDE the conditioned one in a single call**, which is exactly the contrast this plan
  must report and not a thing to re-implement.
- `group_centered_spearman(y, x, groups) -> (rho, y_resid, x_resid)`, `permutation_null(y, x_resid, groups, n=200)`.

**The pre-registration pattern also already exists.** `wiki/*_acceptance_bar.json` has seven-plus
instances; the schema carries `question`, `criterion`, `primary_measurement`, `secondary_measurements`,
`outcomes`, `reachable_outcomes_equal_check_order`, `refused_comparisons`, `frozen`, `frozen_before`,
`honest_limits_fixed_in_advance`, `anchors`, and a `forecast` block whose `my_record` field states the
author's own calibration ("2 of 6 in this project … Do NOT defer to these priors"). This plan matches
that schema rather than inventing one.

**The shipped mandatory baseline panel does not fit this target.** `wiki/glm_prior_art_synthesis_2026-10-06.md`
§4 requires mutation-count, BLOSUM62, one-hot-ridge, site-independent and a shuffled null beside any GLM
number — every one of which is *variant-effect* shaped. A sequence→signal regression needs defined
analogues, which is Step 2's whole job.

**The ingestion pipeline genuinely does not exist.** `pyBigWig` appears **zero** times in
`pyproject.toml`; `dna_decode/glm/lentimpra.py` mentions bigWig exactly once and only inside a citation
string; `scripts/encode_substrate_census.py` counts files without reading one.

**Measured substrate and compute facts this plan consumes** (all committed): the census
(`wiki/encode_substrate_census_2026-11-24.json`), the sizing sweep
(`wiki/encode_sizing_t4_2026-11-24.json`), the storage/quota measurement
(`wiki/kaggle_storage_limits.md`), and the sourced reference budget with its three explicit refusals
(`wiki/encode_roadmap_training_budget_sources.json`).

### Reusable-Code Survey

- **`dna_decode/deconfound/deconfound.py`** — owns the within-group conditioned statistic and its
  permutation null. Step 1 BINDS to it; it does not reimplement it. Writing a second implementation of
  `group_centered_association` is the duplicate-reader failure this survey exists to prevent.
- **`wiki/*_acceptance_bar.json`** — owns the frozen-bar schema; Step 3 matches it.
- **`dna_decode/eval/cohort_deconfound.py`, `dna_decode/eval/transfer.py`,
  `dna_decode/eval/genomic_prediction.py`** — three further consumers of the same de-confounding idiom,
  read to confirm the call convention (`groups` is the thing whose offset is cancelled) before mapping
  `groups = locus`.
- **`scripts/kaggle/kaggle_limits_probe.py`** — owns the Kaggle session-measurement pattern (CPU-only,
  nested-mount enumeration); Step 4 follows its shape rather than starting fresh.
- Searched: `graphify-out/GRAPH_REPORT.md` (absent), `src/utils`, `src/lib`, `src/common`, `src/helpers`,
  `utils`, `lib`, `common`, `helpers` (none exist in this layout).
