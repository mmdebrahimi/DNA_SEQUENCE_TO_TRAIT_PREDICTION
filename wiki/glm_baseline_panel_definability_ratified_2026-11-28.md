# The 2-of-5 baseline-panel definability split — RATIFIED 2026-11-28

**Decides:** the open call recorded in `wiki/decisions_pending_2026-11-28.md` §2.
**Evidence:** `wiki/glm_baseline_panel_ce_2026-11-28.json` (the measured split) ·
`wiki/glm_onehot_ridge_backrun_2026-11-28.json` (where the third member was measured instead).
**Scope:** the per-position masked-nucleotide cross-entropy readout ONLY. Nothing here changes the
panel for any other criterion.

---

## RATIFIED

The split stands as measured. The mandatory panel has five members and, on this readout, they
divide three ways:

| member | status | why |
|---|---|---|
| `site_independent` | measured here | per-position base frequencies, add-one smoothed |
| `shuffled_null` | measured here | positional information destroyed; collapses to global composition |
| `one_hot_ridge` | defined on a DIFFERENT criterion | needs a continuous target; measured on ACTIVITY |
| `mutation_count` | **undefined on this readout** | needs a variant and a reference |
| `blosum62` | **undefined on this readout** | scores amino-acid substitutions |

## Why this is ratified rather than treated as a weakened panel

**The two reasons are facts about what the readout IS, not preferences, and neither is arguable.**
`mutation_count` counts differences between a variant and a reference; the eval windows are natural
held-out sequence, not variants of anything, so there is no second sequence to count against.
`blosum62` scores amino-acid substitutions; promoter windows are non-coding, so there is no residue
to substitute. Satisfying either would mean **inventing** a variant/reference pair or an
amino-acid translation that the substrate does not contain — which is fabrication, not rigour.

**The deeper point, and the reason this is a definability question rather than a coverage gap:**
the mandatory panel was specified for the **variant-effect regime**, where a prediction is scored
against a measured effect for a *substitution*. There, `mutation_count` and `BLOSUM62` are exactly
the right cheap baselines — they are the two things a variant-effect predictor must beat to show it
is doing more than counting edits or reading a substitution matrix. Applying that panel verbatim to
a sequence-**likelihood** readout is a category mismatch: it asks for baselines whose inputs do not
exist here. So the panel is **regime-scoped, not weakened**, and 2 of its 5 members are
regime-specific by construction.

**The panel was not simply shrunk — it was replaced in kind.** The two members that cannot be
defined were substituted by the two nulls that *are* right for a likelihood readout, and both were
measured: a POSITION-only null and a COMPOSITION-only null. That is the same question the original
two members ask in their own regime — *is the model doing more than the cheapest possible thing?* —
asked with inputs this substrate has.

## What this does NOT do, deliberately

**It does not write `wiki/glm_generator_baseline_panel.json`, and that separation is the point.**
That path is simultaneously (a) a mission-gap `file-exists` predicate, (b) the self-firing expiry
argument of the constraint `north-star-step4-animals-deferred`, and (c) one of five non-vacuity
fixtures in `tests/test_mission_gap_predicates.py`. Writing it would close a mission gap, re-open
the north star's step 4, and flip a test fixture **in one stroke** — three substantive consequences
produced as a side effect of a panel-definability call.

Ratifying the split and closing that gap are genuinely separate questions, so they are kept
separate. **The mission gap stays OPEN and north-star step 4 stays DEFERRED.** Per the measured
artifact, the gate can be met by that artifact plus a random-proposal null whenever someone decides
to close it on its own merits — which is a decision about the north star, not about which baselines
are definable on a cross-entropy readout.

## Honest limits

1. **Ratification is about DEFINABILITY, not about the generator's performance.** It says which
   baselines can be computed on this readout. It says nothing about whether the generator beats the
   three that can, which is the measured question the panel artifact itself answers.
2. **`one_hot_ridge` is counted as defined-elsewhere, not as satisfied here.** Its ACTIVITY-criterion
   measurement is real and cited, but a reader must not treat it as a cross-entropy baseline.
3. **This is one readout.** A future criterion with a continuous target or a coding substrate would
   make one or more of these members definable again, and the split would have to be re-derived
   rather than inherited from this file.
