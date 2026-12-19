# The panel's binding threshold was the wrong kind of quantity — retiring `locus_label_shuffled`

**Date:** 2026-12-06
**Authority:** Delegated user authority (two decisions put as authority calls, both delegated back)
**Bar:** `wiki/regulatory_activity_acceptance_bar.json`, sha256 `a62c1af9…` → `4c7c72f9…` → `6e60e1de…`
**Code:** `scripts/amend_regulatory_activity_bar_2026-12-06.py` ·
`dna_decode/eval/regulatory_baselines.py` · `dna_decode/eval/panel_direction.py` ·
`scripts/regulatory_scorer_airtightness_probe.py` · `tests/test_regulatory_bar_contract.py`

---

## DECISIONS TAKEN — both were the user's, both were delegated

**Decision 1 — should the direction verdict become a fifth GATING check? ANSWERED NO.**
`check_order` is **byte-unchanged**. A gate on direction can only fire on a *randomized* member,
and after Decision 2 every member of `panel_order` is a deterministic fit, so the gate would have
been dead vocabulary on the day it shipped — bought with an edit to the single most consequential
frozen key on this bar. This repo already refused exactly this shape once: the `doubt_layer`
renderer was deliberately not written because no cell could trigger it, and
`CONDITIONAL_PANEL_MEMBERS` carries the same note. **A tripwire ships instead**
(`test_NO_panel_member_is_RANDOMIZED__the_fifth_gate_TRIPWIRE`), going red the moment the panel
gains a randomized member — which is the first moment there is anything to answer the question
about. The answer is designed to **expire**, not to persist by default.

**Decision 2 — should `locus_label_shuffled` stay as a figure the primary must exceed? ANSWERED
RETIRE.** It leaves `panel_order` for `retired_panel_members`, stays in `secondary_measurements`,
and keeps its direction declaration and its measured verdict.

---

## CORRECTIONS — two, both to things I said earlier today

**1. I said today's hardening made the 0.2976 figure "trustworthy enough to act on". That is
backwards.** What the hardening established is that the figure is *inverted* — it sits on the
pooled statistic instead of collapsing toward zero. That makes it **less** usable as a threshold.
The guard's contribution is that the inversion is now reliably *detected*.

**2. I told the user that none of the grounds for retirement referenced a model's score. One did.**
"All 200 seeds exceeded the observed statistic" is a statement about the stand-in's score. It is
recorded in the bar under *known at amendment time* rather than among the grounds. The score-free
form of that measurement is: over 200 seeds the member sat within 0.0033 of its own predictor's
pooled figure.

---

**3. The amendment I wrote left the bar's own `amended` key stale at `2026-12-02`.** It listed
every decision-bearing key it must not change and added its own amendment record, but never touched
the one field a reader checks to ask whether what they are looking at is current — so the bar
asserted it had not been amended since 12-02 while carrying a 12-06 retirement. I had read the 12-02
script's head and tail and not its body, where that line lives. Fixed forward by
`scripts/fix_regulatory_bar_amended_key_2026-12-06.py`, which touches exactly that one scalar and
asserts every other key byte-identical; bar sha256 `4c7c72f9…` → `6e60e1de…`.

---

## The measurement

From the committed panel cache `wiki/regulatory_arm_first_score_2026-11-30.json.panel-cache.json`
(K562, 500 kb loci, 51,620 rows / 1,251 loci):

| member | pooled | conditioned | conditioning cost |
|---|---|---|---|
| `gc_content` | 0.2012764060 | 0.1770885215 | −0.024188 |
| `kmer_ridge` | 0.2957587329 | 0.2883829383 | −0.007376 |
| `locus_label_shuffled` | 0.2957587329 | 0.2975678553 | **+0.001809** |

`locus_label_shuffled.pooled` is **bit-identical** to `kmer_ridge.pooled`
(`0.2957587329344478`), and it cannot be otherwise: `locus_label_shuffled_null`
(`dna_decode/eval/regulatory_baselines.py:47-53`) shuffles only the locus vector, and
`scripts/regulatory_arm_first_score.py:330-332` scores it on the same `kmer_pred`. Same response,
same predictor, so the pooled figure is unmovable. **Every real member pays a conditioning cost;
this one gains.**

---

## Why it is not a legitimate threshold — five grounds, none referencing a score

1. **It is not a correctly-shaped null.** It permutes the *grouping* and leaves the predictor alone,
   while the primary residualizes both variables by locus mean. Under a random grouping every locus
   mean collapses toward the global mean, the residualization approaches the identity, and the
   conditioned statistic converges on the pooled one. A null destroys *signal*; this destroys the
   *conditioning*.
2. **Its contracted behaviour is unreachable by construction**, on this substrate and every other.
   Its declared `expected_reference` is `signal_destroyed_zero`, and no substrate, seed or metric
   argument brings a grouping shuffle to zero. This is the identical ground on which `mean_profile`
   was retired on 2026-12-01 and `tissue_label_shuffled` on 2026-12-02. **Third member of one
   family, disposed of the same way.**
3. **The correctly-shaped null is already in this bar and already passes.** `permutation_null`
   permutes the *predictor* within *true* loci — destroying signal while preserving the conditioning
   — and lands at a two-sided 95th percentile of **0.0095**. It is row 3 of `check_order` and it
   passed on 2026-11-30. The member was redundant as a null as well as mis-shaped.
4. **As a threshold it is the wrong kind of quantity.** `primary_measurement` defines exactly one
   quantity, and `_check_primary_decision` compares the primary's value of it against each member's.
   This member's value is contaminated with the pooled figure, so the primary pays the conditioning
   cost and the threshold does not. Same defect class as *two AUROCs on different class balances
   cannot be subtracted*.
5. **Decisive, and independent of every figure above: its height was set by an implementation
   detail.** The member is scored on whichever predictor is hardcoded at
   `regulatory_arm_first_score.py:330-332`. Change that line and the bar's threshold changes with
   it. A threshold that moves with an implementation detail was never a pre-registration.

---

## It is NOT outcome-neutral, and that is stated rather than buffered

**The binding threshold falls from 0.2976 to 0.2884.** Both prior amendments cited an unchanged
`panel_order` as their mechanical legitimacy proof; **this one supersedes that proof rather than
borrowing it**, because unlike the other two retirements this member carried the binding figure.

Known at amendment time and deliberately excluded from the grounds: the stand-in primary fell
**0.0092** short of this member, and every one of the 200 seeds measured on 2026-12-05 exceeded the
stand-in. Those facts are what make the lowering consequential. They are not the case for it — the
case is the five grounds above, which read identically had the stand-in cleared the member.

The amendment window was open: `frozen_before` reads *"any human regulatory-activity model score"*
and **no model has ever been scored against this bar**. That is precisely why it was taken now
rather than after a predictor existed, when it would have been unavailable.

---

## What this does NOT do

- **It does not make the arm grade.** `kmer_ridge` stays in `panel_order` and is still the hardcoded
  stand-in primary, so `REFUSED_PRIMARY_IS_ITS_OWN_BASELINE` still fires. That is a **producer**
  defect — the arm has no primary yet. This amendment makes the threshold correct for whenever one
  arrives; it does not supply one.
- **It does not delete the member or its evidence**, and that risk was the one most worth guarding.
  The disclosure in `regulatory_scorer_airtightness_probe.panel_direction_disclosure` derived its
  member set from `panel_order`, so a naive retirement would have **dropped the member at the exact
  moment its measurement became the evidence for a decision** — leaving a panel with no disclosed
  direction problem and no trace that one had been measured. The disclosure now reports
  `panel_order` **plus retired-but-measurable** members, each flagged `retired_from_panel` and
  `gates_nothing`. `assert_declarations_cover` gained a keyword-only `retired` parameter that widens
  what a declaration table may carry and never what it must, so a stray declaration is still caught.
- **It departs from Reading A** of `wiki/regulatory_arm_graded_from_cache_2026-12-02.json`, which
  names all three members as figures a learned primary must beat. Reading A is right that the
  primary must be a learned predictor and wrong that this member is a legitimate baseline.

---

## Honest limits

- **The arm still returns no verdict.** Nothing here produces a number; it corrects what a number
  would have been compared against.
- **The retirement is reasoned, not measured against an alternative.** No predictor was scored under
  both panels, because none exists. The claim is that the comparison was of the wrong kind, not that
  some specific predictor would now pass.
- **One randomized member exists repo-wide and it is now in no `panel_order`.** So the fifth-gate
  question cannot be answered with evidence today, which is exactly why Decision 1 shipped a tripwire
  instead of a gate.
- **The ironic shape, stated plainly:** the direction guard hardened on 2026-12-06 produced the
  evidence that condemned the only member it could measure. The guard earned its keep by removing
  its own subject.
- The frozen five are byte-unchanged and the active prospective lock still verifies; this bar is not
  a member of either.
