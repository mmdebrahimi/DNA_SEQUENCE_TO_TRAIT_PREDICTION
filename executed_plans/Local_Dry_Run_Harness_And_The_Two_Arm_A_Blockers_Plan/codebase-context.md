**The three templates and their emitted kernels.** `scripts/kaggle/cds_capacity_kernel_template.py`
(553 lines, the bare-CDS comparator), `cds_cond_kernel_template.py` (684, the conditioned arm),
`cds_sizing_probe_template.py` (543, the speed probe). `scripts/kaggle/build_glm_cds_capacity_kernel.py`
takes `--template` / `--out` / `--extra-file` and embeds a deterministic base64 gzip tar of 13 repo
files, emitting `glm_cds_capacity_kernel.py` and `glm_cds_sizing_probe_kernel.py`.

**Paths are hardcoded.** `OUT = "/kaggle/working"` at `cds_sizing_probe_template.py:84`, with `REPO`,
`HF`, `ADAPTER`, `RESULTS`, `MANIFEST`, `CORPUS_TXT` all derived from it. There is no `os.environ` read
in any of the three CDS templates, so none can be driven anywhere but Kaggle.

**The manifest and frame check are duplicated per template.** `cds_sizing_probe_template.py:312`
computes `in_frame_atg` and lines 318–350 write the manifest; `cds_cond_kernel_template.py:302` and
304–343 are the same code with different values. The probe still carries the comparator's record name,
builder credit, `"index 0 IS codon position 0"` geometry string, and `corpus_bp = len(seqs) * LENGTH`
— which is why a committed artifact reports 17,657,400 bp for a corpus whose file is 35,373,658 bytes
(58,858 × 601).

**The tokenizer is resolved.** `D:/hf_cache/hub/models--GenerTeam--GENERator-v2-prokaryote-1.2b-base/
snapshots/8b2f768b0d293953518ff91d34600f9322ef1f94/tokenizer_config.json` gives
`tokenizer_class: DNAKmerTokenizer`, `add_bos_token: true`, `add_eos_token: false`, and no
`padding_side` key (so it defaults to right). 600 bp ÷ 6 = 100 content tokens + 1 BOS = the 101 the
probe measured with zero spread.

**The BOS mismatch, located.** `cds_cond_kernel_template.py:412-413` passes
`add_special_tokens=False` to both halves. `dna_decode/glm/generate.py:229` tokenizes the inference
prompt as `self._tok(pr, return_tensors="pt")` with defaults, so inference DOES prepend BOS.

**The session cap, verified.** `scripts/kaggle/build_promoteratlas_finetune_kernel.py:283` states
"Kaggle's batch GPU session cap is 12.0 h" and derives a 10.5 h ceiling from it;
`wiki/kaggle_session_limits_2026-11-15.json` records a 30.0 h weekly quota read from `kaggle quota`
and two independent sessions that each consumed 8.57 h successfully. The 9 h figure I asserted in
`wiki/glm_cds_sizing_probe_2026-12-10.json` was my own constant and is wrong.

### Reusable-Code Survey

- **`scripts/kaggle/build_promoteratlas_finetune_kernel.py:258-290` — PRIMARY reuse.** It already
  implements exactly the override shape this plan needs: `BAKED_*` literals win, and an
  `os.environ.get(..., "<kaggle default>")` read survives beneath each one "so a LOCAL dry-run can
  still override". Its own comment at line 258 records the load-bearing property — the Kaggle
  kernel-push API has no env field at all, so on Kaggle an env read can only ever return its default,
  which makes these overrides INERT remotely and ACTIVE locally by construction rather than by
  discipline. Mirror this pattern; do not invent a second one.
- **`tests/test_finetune_kernel_builder.py`** — existing tests for that override pattern; the shape to
  follow for Step 2's tests.
- **`dna_decode/glm/corpus.py::build_conditioned_cds_pairs`** — already returns a stats dict carrying
  `context_bp` / `length_bp` / `pair_bp` / `context_divisible_by_3`. The geometry helpers in Step 1
  attach here rather than becoming a new module.
- **`dna_decode/glm/corpus.py::window_context`** and the existing `ConditioningFrameError` — reuse for
  the bare-CDS arm's offset-0 path rather than adding a parallel code path.
- **`tests/test_kaggle_limits_artifact.py` + `wiki/kaggle_session_limits_2026-11-15.json`** — the
  provenance pattern for a recorded platform figure (source + read_date + verbatim command output
  rather than a doc URL). Step 6's cap correction follows it.
- Searched and found nothing reusable: `graphify-out/GRAPH_REPORT.md` (absent), `.repo-index/`
  (absent), `scripts/kaggle/dryrun*` (absent — no local driver exists for any kernel).
