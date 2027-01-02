# Rule gate: the CI step, NOT APPLIED (2026-12-06)

This one step adds tier 1 of the rule gate (`scripts/check_rules.py --tier1`, ~150 tests /
2m07s) to CI, where the time is free. It is NOT applied, and not because it is optional:
GitHub rejected the push with *"refusing to allow an OAuth App to create or update workflow
.github/workflows/tests.yml without workflow scope"*, so the file was split out of the
commit rather than left blocking the rest of the work.

The gate is LIVE without it: tier 0 runs at pre-push via the tracked `.githooks/pre-push`
(enable once per clone with `make hooks`), and `make rules-all` runs tier 1 on demand.
What CI adds is that tier 1 runs even when nobody remembers to.

To apply: grant the token `workflow` scope and re-commit the file, or paste the step in by
hand after the `CLI smoke` step.

```diff
diff --git a/.github/workflows/tests.yml b/.github/workflows/tests.yml
index 305ecd0b..9b97f598 100644
--- a/.github/workflows/tests.yml
+++ b/.github/workflows/tests.yml
@@ -21,6 +21,11 @@ jobs:
         run: pip install -e ".[dev]"
       - name: CLI smoke
         run: dna-decode list
+      - name: Rule gate (tier 0 + tier 1)
+        # Tier 1 runs the rule registry's explicit pytest node ids (~2 min). It lives HERE rather
+        # than in the pre-push hook because a pre-push hook that costs minutes gets routed around
+        # with --no-verify, and in CI the time is free. Tier 0 still runs at pre-push.
+        run: python scripts/check_rules.py --tier1
       - name: Tests
         # The two pipeline-predict e2e files exercise the optional foundation-model
         # ([ml]) extra (xgboost) and are excluded here; the deterministic decoder —
```
