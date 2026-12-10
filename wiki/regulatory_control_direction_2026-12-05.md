# Why destroying the grouping does not move the statistic — the mechanism, and 200 seeds

**Date:** 2026-12-05. Measured on the real substrate. No bar was edited, no verdict published, no
frozen file touched. Artifact: `wiki/regulatory_control_direction_2026-12-05.json`. Reproduce:
`uv run python scripts/regulatory_control_direction_probe.py`.

## CORRECTIONS — the first retracts something I said earlier today

**I claimed "Reading A does not rescue the bar." That was wrong and I retract it.** My argument was
that any predictor would face a control sitting at its own pooled value, so the bar would be
unsatisfiable for everything. It is not: the member is scored on `kmer_pred`, hardcoded, and the
umbrella ledger had already settled the consequence — the 0.2976 threshold **"is constant across
MODELS at the pre-declared 500 kb grouping."** A learned primary therefore faces a fixed number, and
needs a conditioned statistic above 0.2976 against the k-mer's 0.2884. Demanding, not impossible.
I contradicted a ratified record without reading it first.

**Two things I framed as new were already in the ledger, and it deserves the credit.** The
2026-11-30 row records that the member *"keeps the values and the predictions and randomizes ONLY
the grouping -- lands at 0.2976 against its own pooled 0.2958 (+0.0018), so destroying the grouping
does not move the statistic,"* and that the conditioned figure is therefore *"within about one part
in thirty of the POOLED figure the bar itself labels inflated and forbids as a headline."* The
self-comparison was known too: *"a member cannot exceed itself under the strict comparison."*

**What was NOT in the record, and is what this adds:** *why* the statistic does not move, that the
k-mer's failure holds at **every** seed rather than the one that was drawn, and that the correctly
shaped null already exists and already passes — which makes this member redundant as a null.

## Decision — small, and it is a comment, not a bar

`scripts/regulatory_arm_first_score.py:313-317`, verbatim:

```python
# The locus-label null destroys the grouping while preserving the value vector. Scored against
# the best real predictor so "beats its own null" is a like-for-like comparison.
y_sh, loci_sh = locus_label_shuffled_null(y, loci, seed=0)
members["locus_label_shuffled"] = regulatory_association(
    y_sh, kmer_pred, loci_sh, min_n=floor, permutation_draws=draws)
```

Two claims in that comment do not hold. **"The best real predictor"** describes `kmer_pred` only
while the k-mer ridge is the best; the ledger's model-constant reading is the correct one, and a
maintainer who acted on the comment and made the member track a new primary would convert a
satisfiable threshold into an impossible one, for the reason measured below. **"Like-for-like"** is
not right either: the comparison puts the primary's *conditioned* figure against a number that is
its *pooled* figure. The fix is to the comment, in a non-frozen script, and I have not made it —
it states the intent of a frozen acceptance bar, so the wording is the user's to settle.

## The mechanism — why the grouping shuffle does not move the statistic

`locus_label_shuffled_null` shuffles the **grouping vector** and leaves predictor and values in row
order. But the primary residualizes **both** variables by locus mean. Under a random grouping every
locus mean collapses toward the global mean, so the residualization approaches the identity and the
conditioned statistic converges on the **pooled** one. Under the true grouping, locus means carry
real regional structure, real shared variance is removed, and the conditioned statistic falls below
pooled.

That gives the ledger's observation a direction. Requiring `observed > member` is requiring
`conditioned > pooled` — and the gap is exactly the conditioning cost plus the member's small
offset. **The more regional confound the conditioning removes, the further the predictor falls
behind this control.** At 500 kb the cost is only 0.0074, which is the ledger's "nearly inert"
reading of the same facts; on a substrate where conditioning did more work, the shortfall would be
larger, not smaller.

Scope: conditioning costs something *here*, where regional confound is real. A predictor carrying
only within-locus signal could in principle condition upward. This is a measured property of this
substrate and predictor, not a law.

## Measured, on 51,620 rows in 1,251 loci (K562, 500 kb bins, 30-row floor)

The re-derivation reproduces the committed run before anything else is read — pooled **0.295759**
and conditioned **0.288383** against the panel cache's 0.2957587329344478 and 0.2883829383056572.
Same vectors, not a re-derivation that drifted.

| quantity | value |
|---|---|
| pooled | 0.295759 |
| conditioned, TRUE grouping | 0.288383 |
| conditioning cost on true grouping | −0.007376 |
| committed seed-0 member value, reproduced | 0.297568 |
| member distribution over 200 seeds | mean 0.296786, sd 0.000786, range [0.294696, 0.299068] |
| **seeds exceeding the true conditioned statistic** | **200 / 200** |
| member's mean distance from pooled | +0.001027 (max abs 0.003309) |
| correct null shape (predictor permuted within TRUE loci), 50 seeds | mean +0.001970, sd 0.004792 |

**The member is a proxy for pooled, across seeds and not just at seed 0.** It concentrates 0.001027
above pooled with sd 0.000786 and never departs by more than 0.003309 — against a conditioning cost
of 0.007376. It sits closer to pooled than the quantity the bar is trying to measure.

**For the k-mer ridge the check is unsatisfiable, not merely failed.** All 200 seeds exceed the
observed conditioned statistic. The committed 0.297568 sits near the median 0.296836, so the draw was
typical; no reseeding rescues it. A single draw used as a hard threshold is a separate defect, but
fixing it would change nothing here.

**The correct null shape already exists, already passes, and makes this member redundant as a null.**
Permuting the *predictor* within *true* loci destroys signal while preserving the conditioning and
lands at ≈0 (mean +0.001970, sd 0.004792). The observed 0.288383 clears it decisively.
`regulatory_metric.py:94` already runs exactly this as `permutation_null`; it is `check_order` row 3
and the bar already passes it at a two-sided 95th percentile of 0.0095. So the grouping-shuffled
member is not adding a control the bar lacks — it is adding a second, inverted one.

## Where this sits in a pattern

Fourth member of one family — checks that return a verdict the data did not produce — and each fix
hardened the layer in front of the next:

1. **Vacuous PASS** (fixed 2026-11-29) — an empty comparison set, where "exceeds every member" is
   trivially true. The fix hardened panel **completeness**.
2. **Vacuous FAIL** (found 2026-12-02) — the primary listed among its own baselines. Hardening
   completeness could not see it; this is **membership**.
3. **Absence reported where a measurement exists** (found 2026-12-05, commit `38aee457`) — the regime
   map's only cross-organism row was unreachable from its own screening entry point. A
   **reachability** problem, invisible to both fixes above. (That commit and umbrella row 79 call it
   the "third member"; this memo's numbering is the one to use.)
4. **An inverted control** (this record) — a member whose sign is anti-correlated with the primary.
   Nothing checks a member's **direction**.

## Honest limits

- **This says nothing about whether the k-mer ridge has signal worth shipping.** Whether 0.288383 is
  a good conditioned statistic is a separate question this does not address.
- **The unsatisfiability result is scoped to the k-mer ridge**, the only predictor ever scored on
  this arm. Under the ledger's model-constant reading a learned primary faces a fixed 0.2976 and is
  not blocked by it.
- **Most of the arithmetic here was already recorded.** The contribution is the mechanism, the
  200-seed distribution, and the redundancy with `permutation_null` — not the 0.2976 figure or its
  proximity to pooled.
- **One cell type, one substrate, one grouping rule.** The direction argument is structural and the
  probe's synthetic tests show it does not depend on this dataset, but every number above is K562 at
  500 kb.
- **The predictor-permutation null ran at 50 seeds, not 200** — enough to locate it at zero, not a
  tight interval.
- `regulatory_arm_grade_from_cache.py` still refuses with `REFUSED_PRIMARY_IS_ITS_OWN_BASELINE`,
  which remains correct; this adds a second reason that refusal is right.
