# The nine open questions, closed on delegated authority

Closed 2026-12-05. Authority, verbatim: *"these are all technical questions. Use your best judgement
to answer them. Put your engineering hat on and double check everytjing"* — the same delegation
pattern as 2026-11-23, which closed the two frame-conditioning calls.

**Nothing frozen was edited.** The pinned five are byte-unchanged and the active 2026-08-31 lock still
verifies. One decision (lone-porin) came out as *do not edit the frozen surface*, which needs no
authority to execute.

**Re-deriving live state first was decisive: four of the nine were ALREADY CLOSED** and `NEXT.md` was
6–12 weeks stale on them. One more was closeable from committed evidence that a prior session had
produced and nobody had recorded.

## 1. The one blocking ceiling — RESOLVED NEGATIVE, and this corrects what I reported earlier

**It was never unscoreable.** Earlier today I reported that the generator-ceiling criterion "cannot be
scored" on three obstacles and that "no long run is warranted". The first is **wrong**: the arm's
number already existed.

`ArmsLedger.blocking()` named one ceiling with one unrun arm, `diffusion-masked-150bp-6ksteps-cpu`.
That arm's geometry (masked diffusion, 150 bp, 6000 steps, order-3 comparison) matches
`data/glm_diffusion_ckpt/latest.pt` exactly, and
`wiki/glm_leak_did_n500_2026-11-28/committed_withheld_orthology_free_500x30.json` scored **that
checkpoint** on **the criterion's own eval set** on 2026-11-28.

Measured, null = `markov_ecoli` (the matched order-3 chain), n=500, positions=30, selection_seed=0 —
sign convention `null − model`, so negative means the chain wins:

| checkpoint | left_only | CI95 | bidirectional | CI95 |
|---|---|---|---|---|
| diffusion (this arm) | **−0.0127** | [−0.0181, −0.0074] | −0.0016 | [−0.0068, +0.0036] |
| representative re-pretrain | −0.0135 | [−0.0189, −0.0081] | −0.0018 | [−0.0070, +0.0036] |
| representative reseed | −0.0119 | [−0.0174, −0.0063] | −0.0014 | [−0.0067, +0.0039] |

**RE-EXECUTED**, not taken on trust: re-running the committed scorer reproduced every
figure to 4 dp. This is a **deterministic re-execution** of the committed scorer on an
unchanged checkpoint, so it confirms the code and checkpoint are unchanged since 11-28 — it
is **NOT** a second independent measurement and must not be described as one.

**Answer to the criterion as written: NO.** `left_only`'s CI lies entirely below zero on all three
checkpoints, `bidirectional` straddles zero on all three. Arm recorded `measured`; ceiling verdict is
now `met` (2 measured, 0 planned) and **`blocking()` is EMPTY** — the portfolio has no blocking ceiling.

**Neither confound is excluded, and my earlier wording overstated the leak half.** Excluding
draft E. coli from pretraining leaves the margin statistically indistinguishable — but the
sibling arm's own graded branch is **`LEAK_WAS_REAL_AND_SMALL`** and its leak
difference-in-differences is −0.001897, CI [−0.006801, +0.002813], which **includes zero**. So
the leak is *not separated* from cross-organism cost: unresolved, not absent. Calling the
negative "not a leakage artifact" claimed more than the DiD supports. But the scorer's own caveat is kept: this eval set is MG1655 genes
with **no** draft counterpart, i.e. accessory-biased, so the negative is confounded with
out-of-distribution failure. It answers the criterion as written; it does **not** establish that no
beyond-4-mer structure exists. Say what was tested.

## 2. RETRACTED — the metric mismatch was mine, not the ledger's

**I first recorded this arm as a raw paired delta (-0.0127 nats) and then reported the arms ledger as
defective for comparing it against the incumbent's 0.6535. That was self-inflicted and the claim is
withdrawn.**

The incumbent arm's own evidence string *defines* its basis: `0.6535` is **signal capture as a fraction
of the order-3 E. coli chain's**, below uniform 1.3863, on this very eval set — model margin 0.0198 of
the chain's 0.0303. It is a ratio with its arithmetic stated, on the same set, and therefore
commensurable. My secondary claim that "0.6535 appears nowhere in the cited artifact" was a literal
grep for a **derived** number and is also withdrawn.

Re-recorded on that basis, `withheld_orthology_free`:

| arm | n=120 | n=500 |
|---|---|---|
| diffusion-masked-150bp-6ksteps-cpu | **0.6898** | 0.5243 |
| representative-re-pretrain | 0.6535 | 0.4944 |
| representative reseed | 0.7030 | 0.5543 |

The ordering is the same at both n, so the n=120 reading is not a selection artifact. **No arm is
distinguishable**: 0.6898 sits inside the incumbent arm's own seed spread (0.6535–0.7030), so `best`
naming the diffusion arm is a coin-flip within noise and should not be read as a win.

**Every ratio is below 1.0, and that is the criterion's answer** — no arm captures as much signal as
the matched order-3 chain. Note the window is tiny: total signal above chance is 0.0303 nats against
uniform 1.3863, i.e. **2.2%**.

What survives as a real observation is much weaker than a defect: `measure_arm` takes a **unit-less**
float, so nothing in the ledger would have *stopped* me recording a nats delta beside a ratio. The
repo's own `tests/test_arms_ledger_name_and_unit_hygiene.py` passes in both states, so it does not
check cross-arm commensurability. That is a gap in a guard, not a defect that produced a wrong number
— the wrong number was mine, and the incumbent's evidence string is what caught it.

## 2b. The umbrella `ceiling:` criterion (the >=10,000 bp span arm) — ALREADY MET

Recorded because I named it to the user as blocker #1 and §1 answers a *different* criterion.
`all_ceiling_verdicts()` reports the umbrella ceiling — "best achievable prediction of bacterial
promoter" — as **`met`: 15 arms measured, 0 planned**, including both pyramid rungs
(`pyramid-4scale-1.70decades-150bp` and `pyramid-4scale-2.22decades-499bp-fragments`) and
`substrate-change-constructed-eukaryotic-or-human-panel-UNRUN`. So the `NEXT.md` item-8 framing — one
declared arm substrate-gated and the criterion therefore unresolvable without retiring it or changing
the substrate — **no longer describes the ledger**; nothing is `planned` there and no retirement is
needed. I did not relitigate how that last arm came to be `measured` while named `UNRUN`; flagged, not
touched.

## 3. Publish the *K. pneumoniae*-only meropenem matrix? — NO; the disclosure is already complete

The disclosure already carries every number: report-card cell 16 `species_composition.on_scored_species_only`
= n 37, tp 12, fp 3, tn 22, fn 0, sens 1.000, with 23 of 60 off-species (38.3%) and 16 of 16 false
negatives off-species.

**The decisive argument against promoting it is selection, not authority.** The pneumoniae-only subset
is principled, but it was *identified by looking at where the failures were*. Promoting an
outcome-conditioned subset to the headline is selection on the outcome. The published 0.467 correctly
answers "what does this rule do on this cohort"; the stratified number correctly answers "what does it
do on the species it was validated for". Both are true of different populations and both are reachable.
The lock does **not** cover provdisjoint artifacts, so this never needed lock authority.

## 4. Drop lone-porin counting from the meropenem rule? — NO

Decided against on four measured grounds, not caution:

1. **The benefit is unmeasurable.** The 3 false positives sit in a cohort whose own powering gate
   HARD-FAILED at n=5 susceptibles. A specificity improvement cannot be measured on 5 negatives.
2. **There is a measured counter-example.** `GCA_003951185.1` is called R by `ompK35_G41TfsTer32` as its
   only counted carbapenem determinant, and it is a **true** positive. Dropping lone-porin counting
   converts it to a false negative.
3. **No further measurement is possible ON THIS HOST.** `amrfinder_runs/` is present but empty here,
   and `wiki/data_inventory.md` records it at **0.0 MB** (45 files / 20 dirs) — so the cached runs are
   not on this machine, though the meropenem cell is `reconciled: true`, meaning they existed when that
   audit ran on 2026-10-05. Refining the trade-off needs those runs re-fetched or Docker re-run, so
   this ground is a statement about reachability today, not about the evidence being unobtainable.
4. **The cost is global.** It edits sha256-pinned `amr_rules.py`, retiring the active lock and
   restarting the prospective clock for **every** cell — spending the project's strongest evidence tier
   to chase an unmeasurable gain on 3 isolates.

Note the rule is **not** blind to porin loss, contrary to its own `validated` string: AMRFinder files
`ompK35`/`ompK36` truncations under `Subclass=CARBAPENEM` and the rule counts them.

## 5. Do single-source cells warrant more than disclosure? — NO, and the reason is per-cell

A blanket policy would have been wrong. Each of the three has a different measured reason:

- **E. coli ciprofloxacin** — the source-diverse measurement is **better** than the published one
  (sens 0.958 / spec 0.988 vs published spec 0.700). The single-source number is *pessimistic*;
  demoting a cell that outperforms its own published figure would be backwards.
- **E. coli gentamicin** — source-diverse is **worse** (0.523 vs 0.893), and that gap *is* the `rmt`
  blind spot, which was diagnosed and **fixed** in the v2 rule (0.523 → 0.892 on N=131 leakage-gated).
  The cause is closed by a rule change, not by demoting the cell.
- **Campylobacter ciprofloxacin** — refused its own diversity bar, but is **corroborated by a second,
  mutually independent source** (Melbourne N=40 and PulseNet Canada N=426, different institution and
  country, both near-perfect).

So: keep all three `SCORED`, disclosure unchanged. "Non-directional therefore disclose" was **not** a
sound argument and is withdrawn — the directions differ per cell and that is exactly why the per-cell
evidence had to be read.

## 6. Re-point `MATCHED_NULL["in_distribution"]`? — NO; already closed

The per-lineage comparison is already published as an `augment_only` key
(`check_3_own_lineage_nulls_2026-12-05`) inside `wiki/glm_diffusion_learned_anything_2026-12-02.json`,
with its numbers, scope and a reading rule, beside the artifact it corrects. Re-pointing the constant
would move a published headline; building a literal fourth null would make one fact have two producers
— the drift hazard already named for the mirrored-bar case. No code change.

## 7–8. The two frame-conditioning calls — ALREADY CLOSED 2026-11-23

`wiki/promoteratlas_frame_successor_bar_2026-11-23.json` is frozen, records the user delegating both
calls, and touches no frozen artifact. The unstable point median is answered with a 24-seed floor at the
measured sd 0.0465. The eighth outcome is **ratified on prospective grounds** and honestly recorded as
inert here. The "missing ninth" gate is **already built** —
`INDETERMINATE_CONTROL_PREMISE_UNMET` exists in `CHECK_ORDER` and is implemented, placed after
`INDETERMINATE_FRAME_UNINFORMATIVE` and before the attributability check — and the bar records that it
**fires** on the completed run (frame_alone 0.3170 vs best_matched_alone 0.2895, shortfall 8.7%), so the
committed `FRAME_PARTIAL` is superseded by the nine-outcome order. `NEXT.md`'s "the gate that would have
caught it does not exist" is 6 weeks stale.

## 9. The `.wslconfig` cap — externally blocked, and not the lever

Not a decision: server2 is **not on this L2 network** (no ARP entry, four independent routes), and the
`.wslconfig` would live on that host. It is also not the binding lever — the lineage-metrics chain ends
at AMRFinderPlus → Docker, which `NEXT.md` already records as blocked regardless of Mash. This laptop
reads 9.9 GB free of 15.9 GB with BlueStacks not running, so the laptop-side memory premise has
expired, but that was never the constrained host.

## 10–11. The two skills-repo items — recorded, not applied

`mvp_criteria.py`'s table blindness and `ask_gate`'s inability to see frozen-surface hazards both live in
`C:/my_skills/skills/soraya/scripts/` — a different sync surface, and the skill this session executes
under. This is the **third independent decision** not to touch it (2026-10-30, 2026-12-02, today).
`arms_ledger.py` (§2) now joins them.

## A hazard I hit and restored

`scripts/glm_beyond_kmer.py` writes to a **fixed** `OUT` path (`wiki/glm_beyond_kmer_2026-11-22.json`)
that is keyed by neither eval set nor checkpoint, so a verification re-run silently overwrites the
committed record of a *different* run. My re-run clobbered it (3,583 insertions) and it was restored
from HEAD, net zero. The mitigation already exists and is already known — `--out`; the 11-28 memo notes
those six runs were done "always with explicit `--out`". Pass it on any re-run.

## Honest limits

- The ceiling's negative is scoped to the criterion as written. The eval set is accessory-biased, so it
  is confounded with out-of-distribution failure; it is not a claim that no beyond-4-mer structure exists.
- The lone-porin decision rests on n=5 susceptibles and a single counter-example. It is a decision under
  acknowledged low power, made conservative deliberately because the alternative spends a global asset.
- The species composition is the submitter's GenBank assertion, not a wet-lab identification.
- Four of these were closed by *reading*, not measuring. That is the finding, not a shortcut: `NEXT.md`
  is a stale index and every entry needs its live state re-derived before it is treated as open.
