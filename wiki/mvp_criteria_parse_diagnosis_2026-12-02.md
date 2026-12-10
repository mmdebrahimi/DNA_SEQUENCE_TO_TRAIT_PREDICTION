# Why `parse_mvp_criteria` returns zero on the GLM ledgers — and why the standing warning names the wrong one

Measured 2026-12-02. Closes the last open item of the 2026-10-30 four-authority-call set
(`mvp_criteria` "table blindness", recorded `STILL OPEN`). **It was never an authority call** —
`ask_gate.classify_ask` returns `mine:reversible-local` for "inspect the rows and diagnose".

## The measurement

`mvp_criteria.parse_mvp_criteria` + `parse_diagnosis`, run over all four GLM ledgers:

| ledger | parsed | diagnosis |
|---|---|---|
| `glm-condition-conditioning-2026-10-07` | 0 | `empty-section` — an honest empty bar |
| `glm-generator-finetune-2026-10-07` | 0 | `empty-section` — an honest empty bar |
| `glm-learned-representation-2026-10-07` | 0 | **`unparseable-items:4`** — the genuine parse failure |
| `glm-umbrella-2026-10-07` | 0 | `no-section` — genuinely no bar |

**The standing instruction was attached to the wrong ledger.** `NEXT.md` said *"do NOT run
`/soraya --until-mvp glm-condition-conditioning`"*, but that ledger is `empty-section`. The one
ledger where the dangerous state actually holds is `glm-learned-representation`.

## The cause, and it is not a malformed bar

`glm-learned-representation-2026-10-07`'s `## MVP Criteria` section carries **six markdown table
rows** which ARE the criteria, each already tagged with one of the three valid predicate kinds:

| # | Criterion | Kind |
|---|---|---|
| 1 | the encoder module exists | `file-exists` |
| 2 | its tests pass | `test-exit-0` |
| 3 | the gate ran and produced a verdict artifact | `file-exists` |
| 4 | the verdict is recorded in this ledger | `project-state-row` |
| 5 | the pre-registered control arm came out FLAT (validity) | `project-state-row` |
| 6 | the frozen seed list + training protocol were used (validity) | `project-state-row` |

It also carries the **D1 amendment**, which is load-bearing rather than ceremony: criteria 1–4 are
all satisfiable by a BROKEN run that writes a null-result artifact, so the bar as first written made
a *fake* negative reachable. The adopted rule is to require the experiment to be provably VALID and
then accept either outcome — which is why 5 and 6 exist.

**`parse_mvp_criteria` reads LIST ITEMS, so it never sees the table at all.** The four items it does
find in that section are the hypothesis verdicts — GA-H1 falsified, GA-H2 under-investigation,
GA-H3 confirmed, GA-H4 open — which are narrative and *correctly* fail to classify as predicates.

So `unparseable-items:4` is accurate about what the parser saw and actively misleading about what is
there: the bar is well-formed, carefully amended, and sitting in a shape the parser does not read.

## The consequence — this is the hazard the skill names

`--until-mvp` step 2 says that on `unparseable-items` a session must STOP and inspect the rows,
because proposing a bar would *silently redefine the frozen acceptance criteria*. Follow that
instruction literally here and a session inspects four hypothesis notes, finds no predicates, and —
under the execute-mode exception, which satisfies the confirmation requirement by draft-then-ratify —
may propose a replacement bar while a six-criterion bar it never saw remains in force.

**So: do NOT propose an MVP bar on any of these four ledgers.** Two have an honest empty bar, one has
no section, and the fourth already has a bar.

## What was deliberately NOT done

The fix belongs in `mvp_criteria.py`, which lives in the skills repo and not in this project.
Editing another repo's skill from inside this session mixes two sync surfaces, so it is left alone
and recorded here instead. Two candidate fixes, neither applied:

1. **Teach the parser the table shape.** The right fix — the `Kind` column already contains exactly
   the three valid kinds, so the data is machine-readable today and only the reader is missing.
2. **Mirror the table as list items in the ledger.** Rejected: it would make one bar exist in two
   places, which is a drift hazard (two producers of one fact).

## Honest limits

- Four ledgers in one project. Whether other projects' ledgers use the table shape is unmeasured,
  though the shape is common enough in this repo that it is worth checking before trusting any
  `empty-section` or `unparseable-items` verdict elsewhere.
- This diagnoses the parse; it does not evaluate the six criteria. Whether that bar is currently MET
  is a separate question and was not asked here.
- `empty-section` on the other two ledgers is reported as the parser sees it. It means those sections
  carry no list items; it is not a claim that those families have no acceptance criteria recorded
  somewhere else in their ledgers.
