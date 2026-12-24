# The duration contrast has TWO designs with DIFFERENT variance components

**Status: AN OPTION, NOT ADOPTED.** It sits under the open user decision on the sizing rule.
It changes no bar: `EQUIV_POINTS = 3.00` and `EQUIV_GAP = 0.0135` are untouched, and nothing here
re-sizes a frozen threshold. It is a DESIGN choice plus a quota buy, so it is the user's call.

**Provenance, stated because it bounds the claim.** This option was conceived AFTER the l1-vs-l3
contrast had been seen and reported as *"indicative, not settled"*. Any design that cites that
contrast is therefore POST-HOC, and it must be labelled the disclosed pilot, never evidence for the
design. The note is written BEFORE Stage B's between-replicate sd is read, so it is blind to that
number and cannot have been chosen to suit it.

## The finding

The duration estimand is a PAIRED DEPTH DIFFERENCE, not a level. Sourced, not remembered --
`scripts/grade_cds_cond_arm_b.py:142`:

    duration = contrast(g3, "finetuned", g1, "finetuned")

`contrast` runs `paired(pts)` on per-seed differences. So the shipped grader ALREADY pairs; it pairs
on the SCORING SEED, which is precisely the unit this arm exists to correct (a scoring seed is a draw
from ONE trajectory, so it buys no trajectory degrees of freedom).

That yields two admissible designs, and they do not consume the same variance:

| design | contrast variance | the sd it needs | measured? |
|---|---|---|---|
| UNPAIRED -- independent chains at each depth | `2 sigma_level^2 / N` | between-chain LEVEL sd | YES -- this is what Stage B measures |
| PAIRED -- resume each chain to the deeper target | `sigma_change^2 / N` | sd of the within-chain CHANGE | **NO -- never measured** |

**Consequence, and it is the whole point: an UNREACHABLE verdict out of Stage C is SCOPED TO THE
UNPAIRED DESIGN.** It is not a finding that the duration question is unaffordable, and it is not a
reason to widen the bound, drop the cushion, or switch the unit to the scoring seed -- all three of
which the frozen spec already forbids. It is a statement that one of two designs does not fit the
budget, while the other design's variance component has not been measured at all.

This is the user's own recorded lesson applied one level up: *name which variance component the power
estimate uses, and confirm it is the same one the contrast varies.* Stage B measures the LEVEL
variance; the duration contrast varies a DEPTH DIFFERENCE.

## Is the paired design reachable?

Structurally yes, by construction rather than by demonstration. Each replicate wrote

    chain_checkpoint_written  at_step 6792  arm "cond"  contract "cds-chain-resume-v1"

-- the SAME arm and the SAME contract that `glm-cds-chain-l3` successfully resumed from (l3 resumed
at step 61198, trained to 88287, and its adapter round-trip verified the module held the previous
link's trained weights). Each replicate's own `link_target_steps` records
`from_steps 88287, to_steps 6792`: it is already shaped as LINK 1 of an 88287-step chain, so
continuing it is the designed path, not a new mechanism.

**Not demonstrated.** No replicate checkpoint has been resumed, so the arm-identity and
corpus-digest refusals inside `load_chain_checkpoint` are satisfied only on paper. The corpus-digest
refusal holds only if the continuation runs on the REPLICATE'S OWN corpus; it is not evidence that a
replicate could resume from some other lineage's checkpoint.

## Cost -- computed from l3's own log window, not hand-derived

l3 trained 27,089 steps in 188.30 min (`chain_resumed at_min 2.34` -> `trained at_min 190.64`),
implying 0.4171 s/step. Continuing one replicate 6,792 -> 88,287 is 81,495 steps:

- **9.44 h per chain**
- **28.32 h for three chains -- 94% of the 30.0 h weekly quota**

That exceeds a single session and needs link-splitting, which the chain mechanism already does. At
94% of the weekly quota it is unambiguously a USER BUY DECISION, not an executor call.

## What this note does NOT claim

- It does not claim the paired variance is smaller. `sigma_change` is unmeasured; tens of thousands
  of further SGD steps could leave the two depths near-uncorrelated, in which case pairing buys
  nothing. ONE chain cannot estimate that correlation.
- It does not use l1 -> l3 as a depth series. That is one trajectory: one paired difference, zero
  degrees of freedom. Treating it as a series would lean on scoring seeds as the unit -- the exact
  switch the frozen spec forbids.
- It does not propose relaxing anything. The bar, the cushion and the unit are unchanged.

## One observation worth recording separately

l3's loss did not settle: `loss_first 3.8269`, `loss_last 6.0723`, trace `[7.4559, 3.3527, 6.4543,
5.3648, 6.6...]`. That is one chain, and loss is not the graded quantity, so it is NOT evidence about
the duration contrast. It is recorded because a non-settling loss at 88,287 steps is a cheap prior
worth holding before anyone buys 28 h of further training.
