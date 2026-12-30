# Host disk-state arc (2026-10-19 -> 2026-12-27), extracted verbatim

EXTRACTED FROM `CLAUDE.md` 2026-12-29 to bring that file back under its own growth
ceiling (`tests/test_claude_md_growth_ceiling.py`). Nothing here is rewritten or
summarised -- the paragraph below is byte-verbatim as it stood in CLAUDE.md, so
compressing the orientation file cost no recorded knowledge.

WHY THIS PARAGRAPH AND NOT ANOTHER: it was the single largest paragraph in the file
(1,066 words) and most of its length is a CHRONOLOGY of which drive letter was attached
on which date -- the exact thing the paragraph immediately above it forbids recording,
because the state flipped twice inside one hour on 2026-12-27. Its own conclusion is to
run `external_root.describe(..., required=('refseq',))` and believe its answer, never a
recorded one. The live facts it carried are kept in the CLAUDE.md stub; the dated
attachment history is here.

---

**STATE HERE — THE DRIVE LETTER IS NOT RELIABLE, and the junction is GONE. RE-MEASURED 2026-12-06:
`D:` IS MOUNTED (834 GB free of 1 TB) and `D:/dna_decode_cache` EXISTS, holding `amr_portal`, `mpra`,
`mpra_human`, `promcalc`, `promoteratlas_positional` — it is the disk this file last saw at `E:`, and it
carries the regulatory/MPRA substrate. It is NOT the refseq disk (`refseq`, `dna_decode_data` and the
essentiality label cache are absent). This is NOT a silent trap: `external_root.describe(...,
required=('refseq',))` reports `[UNFIT] MISSING: refseq <- do not point the project here`, so the guard
works. The essentiality label cache lives on SERVER2 (`ssh server2`, `D:\dna_decode_cache\essentiality`). **AND SO DOES `refseq` -- MEASURED 2026-12-27, so stop reading `[ABSENT]` as "the genomes are gone".** `ssh server2` -> `D:\dna_decode_cache\refseq` holds **1,204 dirs, 1,195 with a REAL `genome.fna`, 9 empty shells, 5.66 GB**, counted per-file rather than from a directory count -- against this laptop's local 680/**465**. The whole project cache is there (~80 dataset dirs: `essentiality`, `embeddings`, `esm`, `alphafold`, `arapheno`, `proteingym`, `nt-gate-b`, `promcalc`, `mpra`, `precise1k`). **`external_root.describe` probes LOCAL volumes only, so its `[ABSENT]` / `none on any resolving drive` is a true claim about THIS HOST'S DISKS and NOT a claim about availability** -- the search space excluded the host the data is on. So refseq is a HOST-PLACEMENT question (run it on server2, whose own D: has 3,231 GB free and is always attached), never a missing-data one. Two traps when you go there: the remote shell is **cmd.exe, not bash** (use `ssh server2 'powershell -NoProfile -Command "..."'`), and server2 has **15.9 GB RAM, the same as the laptop** -- it is a CORE workhorse, not a MEMORY one.
Do not read the 2026-10-19 text below as current — it said D: was an empty card reader, which would make a
reader conclude the MPRA substrate is unreachable when it is attached. Historical, 2026-10-19 (pm):**
`D:` was then a card-reader slot with **no media**, so no `D:/` path resolved — and an earlier version of
that line said *"no `E:` either"*, which was already FALSE: **`E:` is a
931.5 GB ST1000LM024 with 925.4 GB free** — **and `E:` detached too (2026-10-20): attachment is
per-session, never inherited**. It is **NOT the dna_decode data drive** — it holds
`PythonProjects/` + `Recovery/` + `Videos-kept/`, and its one `dna_decode_cache` (nested at
`E:/PythonProjects/dna_decode_cache`, NOT the drive root) holds only `amr_portal` + `mpra` with **no
`refseq`**. The disk carrying `refseq`/embeddings/ProteinGym is a DIFFERENT physical disk, still absent, so
the "~4.1 TB free" figure above describes neither attached drive. **429 occurrences across 197 files name a
literal `D:/` path (389 of them `D:/dna_decode_cache`)**, so a letter change silently points all of them at
nothing and the only symptom is datasets reporting absent. `dna_decode/data/external_root.py` probes every
drive for the signature dirs and **REFUSES to auto-substitute** (a right NAME is not evidence of the right
CONTENTS — adopting `E:` would convert a loud missing-ROOT into a quiet missing-DATASET); its report is
attached to every `data_inventory` run. Locally: `data/` is a REAL C: directory (`dir /AL data` finds no
reparse point) with ~4.0 GB `refseq_cache` (680 entries but only **465 hold a `genome.fna`** -- 214 are EMPTY shells, measured 2026-10-19: a DIRECTORY count is not a genome count), `raw/`+`processed/`
**EMPTY**. **The cohort labels `data/raw/*_provdisjoint_*/selected.tsv` are gitignored (`/data/*`,
`.gitignore:4`) — 0 tracked, absent from `E:`, and the committed validation artifacts hold only aggregate
counts (0 accessions in all 10 provdisjoint artifacts) — NOT recoverable from this repo.
**RECOVERED 2026-10-19 from server2** (`DESKTOP-SJG795O`, Seagate Portable USB as its `D:`), md5-
verified per file, 10 cohorts / **580 lines / 490 UNIQUE accessions** / 290 R / 290 S, CRLF, headerless
`<acc>\t<label>`; 62 accessions recur across cohorts (max 4x) because the same isolate is scored against
different drugs — **so accession is NOT a key for the label and these must stay per-cohort; any merge keyed
on accession silently collapses contradictory labels.** Still gitignored, so still not in git. Backed up to `E:/dna_decode_recovered_labels_2026-10-19/`.
**The clonality route is blocked by a TOOLCHAIN, not by data — re-measured 2026-12-06.** All 10 cohorts stop at the M4 reconcile gate because `amrfinder_runs/` is absent 10 of 10, and the chain below it is: AMRFinderPlus -> Docker (NOT installed here) or WSL2 -> Virtual Machine Platform + BIOS virtualization, which `wsl --status` still refuses. `data/amrfinder_db` exists and is EMPTY. Labels ARE present (`data/raw/*/selected.tsv`, 10 of 10) and genomes ARE present (`D:/dna_decode_xfer/raw/*/refseq`, 580), so do NOT go looking for data. **SCOPED 2026-12-28 -- that chain describes THIS LAPTOP, and reads as a project-wide wall. MEASURED on server2: Docker CLI **29.5.2 IS installed**, and `D:\dna_decode_stage2` already holds BOTH databases, real and populated -- `amrfinder_db` **162 files / 239 MB** and `bakta_db` **208 files / 4,046 MB** (the v6.0 light DB). So neither a BIOS setting nor a DB download is the live gap. What IS missing there: the Docker **DAEMON is not running** (`npipe:////./pipe/dockerDesktopLinuxEngine` absent -- Docker Desktop is not started, and a `docker --version` string comes from the CLIENT, so never read it as a working daemon), and `docker images` is EMPTY so `ncbi/amr:4.2.7-2026-03-24.1` still needs a pull. Two cautions before sending work there: server2 had **3.6 GB free of 15.9 GB** at probe time and Docker Desktop's Linux VM wants several GB, and at ~95 s/strain the 580-genome run is ~15 h, so it must be chunked and resumable. Starting Docker Desktop needs an interactive session on that machine, so it is the OWNER'S action, not an ssh one. `wiki/native_clonality_route_blocker_2026-10-19.md` + `wiki/overnight_findings_2026-12-06.md` §5.**
**CORRECTION: clause 2 does NOT compare an accession set.** It compares the **minority effective-lineage
COUNT** for exact equality on near-bar pairs; the bar says `accession` zero times. The accession set still
matters, but indirectly — it is the clustering input, so a rebuilt cohort would silently move those counts.** **RESOLVED the same day: the 61
tracked files that were missing locally are RESTORED from HEAD** (`git restore --source=HEAD`, 4.45 MB —
they were in git all along, absent only because the vanished junction took the worktree copies with it),
which took the suite from 101 failures to 22. `git commit -a` no longer records deletions. The D: rule STANDS wherever the right disk is attached. **The project is also NOW its own git repo
(init'd in place 2026-10-19; `origin` = `DNA_SEQUENCE_TO_TRAIT_PREDICTION.git`, HEAD == `origin/main`
fc8b1f2)** — `git rev-parse --show-toplevel` used to return HOME, remote `Guided-Capstone.git`: the
anchoring hazard that made ad-hoc `git diff --quiet` frozen-checks vacuous.
Repo-gated tests now RUN.
