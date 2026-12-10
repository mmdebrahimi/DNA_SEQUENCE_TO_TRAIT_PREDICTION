# Overnight findings, 2026-12-06 — a safety rail that fails OPEN, and two corrections

Run shape: the user went to sleep and asked for the night's best use of the time. Soraya's
hours-long unattended mode (L3) is a **deferred limit**, so this was one bounded attended-style
pass: orientation from artifacts, the code-owned eligibility gate, and reversible work only. No
model was scored, no scheduler armed, no heavy job run locally (standing rule 2026-12-06:
compute-heavy work goes to Kaggle or a server, never this laptop).

## 1. THE FINDING — a TABLE-format MVP bar reads as an HONEST EMPTY BAR, which licenses an
## executor to overwrite frozen acceptance criteria

**Where:** the Soraya skill, `C:/my_skills/skills/soraya/scripts/mvp_criteria.py::parse_diagnosis`.
Measured in dna_decode; **the defect is not dna_decode's**.

**Reproduce:** `uv run python scripts/mvp_bar_table_format_repro.py` (offline, ~2 s, exit 1 on
reproduction). It uses the REAL parser against the REAL ledgers and ships a non-vacuous control.

**The chain, each link verified:**

1. `parse_mvp_criteria` collects criteria from **list items only** (`_LIST_ITEM.findall`).
2. Two GLM families write their frozen bar as a markdown **table** — 5 and 7 real rows.
3. A table yields zero list items, so `parse_diagnosis` takes its `if not items` branch and returns
   `empty-section`: *"the section exists but carries no list items — an honest empty bar."*
4. `--until-mvp` step 2 lists `empty-section` among the diagnoses that **license proposing a bar**:
   *"Absent (diagnosis `no-section` / `empty-section`) -> propose a bar."*

So an executor running `--until-mvp` on either family is licensed to **write a new bar over a
populated frozen one** — exactly the harm the R18 rail exists to prevent.

**It is the dangerous direction, and the author's own code says so.** The same function already
fails CLOSED on two sibling variants: unclassifiable list items return `unparseable-items:N`, and a
heading the section regex misses returns `unparseable-items:0` carrying *"Do not propose a new bar
over this ledger."* The intent is unmistakable — format variants were meant to fail closed. The
table case slips through because the **section** matches and only the **item shape** differs.

| family | list items | table rows | live diagnosis | licenses a new bar? |
|---|---|---|---|---|
| `glm-generator-finetune-2026-10-07` | 0 | 5 | `empty-section` | **yes** |
| `glm-condition-conditioning-2026-10-07` | 0 | 7 | `empty-section` | **yes** |

**The proposed fix is one predicate** and the repro verifies it: when the section matches and has no
list items, return `unparseable-items:N` if it carries N real table rows, else keep
`empty-section`. **Non-vacuity checked** — a genuinely empty section stays `empty-section` under
both the live and proposed logic, so the fix does not just block everything.

**NOT APPLIED, deliberately.** That file is the live load path for every project on this machine, a
peer session (Rostam) is running under it, and `C:/my_skills` currently holds that peer's
uncommitted changes. Editing a shared live rail unattended at night is out of scope; the repro plus
this memo is the handoff.

**Honest limits.** This bounds the DIAGNOSIS, not the loop: nothing here shows an executor actually
overwrote a bar — no `--until-mvp` was run on either family tonight, which is why the chain's last
link is quoted from the skill's prose rather than observed. Two families is the measured instance,
not a survey; other projects' ledgers were not scanned.

## 2. The portfolio is OUT OF PLANNED WORK — measured by the code-owned gate, not judged

`advance_ranker.py` on `project_state/glm-umbrella-2026-10-07.md`:

- **All three eligible GLM families have ZERO pending candidates.** Every row in every candidate
  table is already done: *"NO PENDING CANDIDATE — all N row(s) in this family's table are already
  done. Refresh the candidate table, or the family is finished and should be marked terminal-met."*
- Two further families are `blocked:predecessor`, and the blocker is mechanical:
  `terminal_met` is `met` **iff** the family's `### Progress proxy` carries a clean `N / M` with
  N >= M > 0. `glm-generator-finetune`'s Progress proxy section is **empty**, so it reads `unknown`,
  fails closed, and blocks `glm-distribution-alignment`.
- `NO AMBITIOUS CANDIDATE`: every live candidate is at or below tier `medium` (19 classifiable of
  27) — the R15 cost-quota starvation signal.
- `DOCUMENT RECHECK OVERDUE`: `regulatory_arm_conformance_2026-11-28.md` is marked `active` with a
  recheck date now past.

**Why the obvious unblock was NOT taken.** Writing `4 / 4` into that Progress proxy would mark the
family terminal and release a dependent, so it is an acceptance-bar judgement — the user's, per the
ask-gate ladder. The intended escape was to evaluate the family's four machine-checkable predicates
and write whatever fraction they returned, which is measurement rather than judgement. **That is
exactly what finding 1 blocked:** the evaluator reports the bar as empty, so there is nothing to
evaluate until the parser is fixed. The two findings are the same knot.

## 3. CORRECTION — CLAUDE.md's `D:` paragraph is stale, and this is NOT a live trap

CLAUDE.md states *"`D:` is a card-reader slot with no media (disk 1, `Generic Mass-Storage`, 0 GB,
RAW), so no `D:/` path resolves."* Measured tonight: **D: is mounted, 834 GB free of 1 TB**, and
`D:/dna_decode_cache` EXISTS holding `amr_portal, mpra, mpra_human, promcalc,
promoteratlas_positional`. It is the disk CLAUDE.md last saw at `E:`. It is **not** the refseq disk
(`refseq`, `dna_decode_data` and the essentiality label cache are all absent).

**An earlier draft of this memo called it a live silent trap — that was wrong and is retracted.**
The project's own guard works: `external_root.describe('D:/dna_decode_cache', required=('refseq',))`
reports `[UNFIT] MISSING: refseq <- do not point the project here`. No silently-half-resolving
instance was demonstrated, and `mpra_human` / `promcalc` / `promoteratlas_positional` are this
branch's own output, so the disk has been mounted there for weeks. The finding is **stale prose**,
and it matters only because a reader would conclude the MPRA substrate is unreachable when it is
sitting right there.

The essentiality label cache DOES exist, on **server2** (`ssh server2`,
`D:\dna_decode_cache\essentiality`: `CEGv2.txt`, `NEGv1.txt`, `goodall_TableS1_essential.xlsx`, plus
the E. coli/human feature tables). So the transfer ladder's two published rungs are reproducible —
on the host where CPU work belongs anyway. Absent there: `phenotype_data.tab` (yeast),
`ntml_essential.tsv` (S. aureus), `pcbi.1013945.s011.xlsx` (PA14).

## 4. What a third ladder rung would take, and which rung actually counts

The regime cell `constructed + organism (catalog)` is OPEN with a pre-committed close condition:
*"score a third rung — and note S. cerevisiae and H. sapiens are EQUIDISTANT from E. coli by shared
lineage depth, so they are one distance class, not two rungs."*

**So yeast cannot close it** — it is a consistency check on the human class, not a third distance
class. The discriminating rungs are the bacterial intermediates, S. aureus (NTML) and
P. aeruginosa (PA14). Both label files are absent everywhere checked, and the W0 probe records them
as *"remote is NOT RECORDED — reachability is a HYPOTHESIS until fetched"*. `pcbi.1013945.s011.xlsx`
is a PLOS Computational Biology supplement id, so one DOI fetch tests that hypothesis.

Worth noting for whoever picks this up: the walls recorded against those two sources are
`MODEL_WALLED: no GEM` (PA14) and `LABEL_WALLED: model-gene-join wall only` (NTML) — both recorded
for the **FBA** consumer, which needs a genome-scale model. The ladder needs only labels plus gene
annotations, so those walls may not bind this consumer at all. Unverified; stated as the question to
ask, not as an answer.

---

# 5. WALL AUDIT — the user corrected me twice, and both corrections held

Added after the user read the above and said: *"who says it is deferred? we have already built
soraya hour long, quite a while back! D is my external drive and most our data is there."* Both were
right, and checking them turned up a pattern worth more than either.

**Correction A — Soraya's hours-long unattended operation IS built.** I quoted the skill's
four-named-limits list (*"Hours-long unattended (L3) -> deferred"*) and ignored the
Interruption-resilience section of the SAME file, which describes the engine and names it: *"Token-only
resident loop (2026-07-29, `scripts/relay_resident.py`) is the ENGINE that actually relaunches."*
Measured: `relay_resident.py` 510 lines, `soraya_cron.py` 520, plus `relay_launcher.py`,
`relay_cooperative.py`, `relay_handoff.py`, `relay_validate.py` — all present. **The skill's own
limits list is stale against its own body.** What genuinely remains operator-gated is narrower and
still true: the unattended permission posture and *arming* a recurring scheduler.

**Correction B — D: is the external data drive and the data is there.** Measured:
`D:/dna_decode_xfer/raw/` holds **all 10 provenance-disjoint cohorts, 580 genomes** (40 + 9x60), each
with a `.fna` and a matching `selected.tsv` line. `external_root` reported `UNFIT` only because it
probes for `dna_decode_cache` containing `refseq`, and the real tree is `dna_decode_xfer` — the guard
checked the path it was told to, which was the wrong path.

## The pattern: four asserted walls, checked in one pass

| asserted wall | measured | verdict |
|---|---|---|
| `D:` is a card-reader slot with no media, no `D:/` path resolves | mounted, 834 GB free, holds the cohorts | **STALE** |
| cohort labels "NOT recoverable from this repo" | `data/raw/*/selected.tsv` present **10 of 10**, locally | **STALE** |
| essentiality label cache absent | present on **server2** (`CEGv2`, `NEGv1`, `goodall`) | **STALE** |
| Soraya hours-long operation deferred | built; 6 relay modules on disk | **STALE** |
| `blastn` absent · native `mash` absent · virtualization off | absent · absent · off | **REAL** |

CLAUDE.md names this exact failure as its own recurring error — *"I called a wall too early THREE
times in one session ... the pattern is reaching for EXTERNAL before exhausting READABLE"* — and four
independent checks in one pass each found the wall elsewhere or absent. **The standing lesson is not
new; what is new is that it is now measured at four-for-four in a single sitting.**

## The clonality wall IS real, and it resolves to ONE firmware setting

Worth restating precisely, because the current framing sends a reader after the wrong thing. The
chain, each link checked tonight:

`native clonality route` -> needs `amrfinder_runs/` (**0 present**) -> needs AMRFinderPlus -> needs
Docker (**not installed**) or WSL2 -> needs Virtual Machine Platform + BIOS virtualization ->
`wsl --status` returns *"Please enable the Virtual Machine Platform Windows feature and ensure
virtualization is enabled in the BIOS."*

So the blocker is **not** missing data — labels and genomes are both present — and **not**
code-closable. It is a BIOS setting plus an AMRFinder DB download (`data/amrfinder_db` exists and is
**empty**). That is one trip to firmware, not a data-recovery project, and it would unblock: the
clonality route's M4 reconcile, the 3 Klebsiella cohorts with incomplete cached runs, and the
species cross-tabs currently withheld for the same reason.

**Honest limit on this audit:** five claims, chosen because they were cheap to check and I had
tripped over them; this is not a sweep of every wall CLAUDE.md asserts. A `STALE` verdict means the
claim is wrong *now*, not that it was wrong when written — three of the four carry 2026-10 dates and
the disk situation has since changed.
