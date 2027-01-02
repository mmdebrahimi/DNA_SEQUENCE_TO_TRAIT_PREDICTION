The score-only path exists and works. `CDS_SCORE_BASE` was added 2026-12-16
(`scripts/kaggle/cds_cond_kernel_template.py`) and its dry-run is green: `score_base: true`,
`n_arms: 1`, `base_arm_KEPT_by_request` fires. The knob is not the defect — the PIN is.

`parse_reconcile(spec)` takes `label:seed:model:null:ceiling` with no restriction on the label,
so base can be pinned at any value including its own score-only one. The gate compares at
tolerance 1e-06 and RAISES `SystemExit` on mismatch (fixed 2026-12-15; a returned `False` had
previously let `main()` continue to `step7_verdict` and stamp COMPLETE over a REFUSED).

The refused run returned `arm_base_cds_s11.json` as a real artifact, not merely a log line.
Verified through the production builder (`scripts/build_cds_grid_from_arms.py`): `base|cds|11`
= model 0.97500 / null 0.99770 / ceiling 0.62260 -> 6.0517 percent-closed. That artifact is the
only score-only base measurement in existence and is currently un-committed.

`scripts/grade_cds_duration_nway.py` REFUSES when the two arms cover different seed sets
("A contrast over mismatched seeds is not paired") and REFUSES a grid holding no seed outside
the published five. Both refusals are correct and neither should be relaxed; the consequence is
that a base-vs-l3 look must be graded on a SEED-MATCHED grid, assembled from arm files, rather
than by extending the grader.

The l3 arm files needed for that grid exist at seeds 11, 23, 29 and 31 from blocks A and B. They
currently sit in the session scratchpad, which is not durable — if cleared they must be re-pulled
with `kaggle_push_poll.py pull glm-cds-scoreonly-a2` and `... glm-cds-scoreonly-b`.

### Reusable-Code Survey

- `scripts/kaggle/cds_cond_kernel_template.py::parse_reconcile` — reused UNCHANGED. Accepts any
  label, so pinning base needs no parser edit.
- `scripts/kaggle/cds_cond_kernel_template.py::SCORE_BASE` + the `base_arm_KEPT_by_request`
  branch — reused UNCHANGED; already dry-run green.
- `scripts/kaggle/build_glm_cds_capacity_kernel.py` — reused as the emitter; one new recipe
  entry, matching the `base-at-blocka-seeds` shape added the same day.
- `scripts/build_cds_grid_from_arms.py` — reused UNCHANGED to turn arm files into a grid; already
  verified on the base arm file this session (exit 0, correct cell).
- `scripts/grade_cds_duration_nway.py` — reused UNCHANGED via `--minuend base --subtrahend
  l3_88287`; both are free-form strings and `seeds_in` reads seeds from the grid.
- `scripts/kaggle/dryrun_kernel.py` — reused UNCHANGED as the mandatory pre-push driver.
- `tests/test_cds_score_only.py` (31 tests) — extended, not replaced.
- searched: `scripts/kaggle/`, `scripts/`, `tests/`, `dna_decode/glm/`, `wiki/glm_cds*`;
  no `graphify-out/GRAPH_REPORT.md` present.
