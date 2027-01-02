# External-validation report card — 2026-12-30

External clinical re-validation of the FROZEN decoder on independent measured-MIC cohorts (different country / lab / AST method than the US-NCBI-PD tuning provenance). **Strict tier (HIGH_R/HIGH_S) is the primary metric**; relaxed (+DECISIVE) is secondary. Raw sens/spec is clonality-inflated — the cluster-weighted block (one vote per lineage, Wilson CI) is the honest companion. This is SEPARATE from the frozen decoder report card.

| cohort | drug | metric | sens | spec | n | lineage-wt sens (CI) | lineage-wt spec (CI) | eff-N R/S | scope |
|---|---|---|---|---|---|---|---|---|---|
| oxford_lipworth_ecoli_mic_arg | ciprofloxacin | strict | 0.935 | 0.991 | 1005 | n/a | n/a | n/a | deployed-decoder |
| oxford_lipworth_ecoli_mic_arg | ceftriaxone | binary | 0.945 | 0.709 | 2868 | n/a | n/a | n/a | deployed-decoder |
| oxford_lipworth_ecoli_mic_arg | gentamicin | binary | 0.922 | 0.995 | 2873 | n/a | n/a | n/a | deployed-decoder |
| sci234_lanellaecoli_PRJNA854358 | ciprofloxacin | binary | 1.0 | 0.984 | 231 | n/a | n/a | n/a | deployed-decoder |
| sci234_lanellaecoli_PRJNA854358 | gentamicin | binary | None | 0.991 | 221 | n/a | n/a | n/a | deployed-decoder |
| sci234_lanellaecoli_PRJNA854358 | ceftriaxone | binary | 0.833 | 1.0 | 231 | n/a | n/a | n/a | deployed-decoder |
| oxford | trimethoprim-sulfamethoxazole | binary | 0.922 | 0.977 | 2866 | n/a | n/a | n/a | EXPERIMENTAL_SCORED (scorer_local) |
| sci234 | trimethoprim-sulfamethoxazole | strict | 0.986 | 0.993 | 223 | n/a | n/a | n/a | EXPERIMENTAL_SCORED (scorer_local) |
