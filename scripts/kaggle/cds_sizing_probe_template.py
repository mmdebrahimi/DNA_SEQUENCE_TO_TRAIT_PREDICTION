"""Kaggle T4 kernel: the SIZING PROBE for the conditioning-matched CDS ladder.

MEASURES THE TWO LEVERS NOBODY HAS MEASURED, and refuses to guess either. The comparator run
recorded sec_per_step 1.709 over total_steps 88317 = 2515.9 min = 41.9 h, so a full-duration arm
cannot be one session at that geometry. That conclusion does NOT rest on the "~9 h GPU cap" this line
used to cite -- the GPU session cap is UNRESOLVED (wiki/kaggle_session_limits_2026-11-15.json; six
probe routes failed and community figures disagree at 9 h / 12 h / 24 h). It rests on something
verified and stronger: 41.9 h exceeds the measured 30.0 h WEEKLY quota outright, so it is not one
session under ANY candidate cap, and it is not even one week. Two things might move it and neither is
verified: MAX_SEQ is 512 with padding="max_length" while a CONDITIONED pair is 600 bp, and batch size
is 2 on a 16 GB T4. How many TOKENS 600 bp is depends on the GENERator tokenizer's bases-per-token
ratio, which no artifact in this repo records.

THIS KERNEL TRAINS NOTHING AND SAVES NO ADAPTER. It builds the conditioned corpus, measures the token
length distribution, then times a small (batch_size x padding) grid and projects wall-clock from it.
An OOM cell is REPORTED AS AN OOM, never silently retried at a smaller batch: an OOM at bs=8 is a
finding about the T4, and a quiet fallback would make the sizing table a fiction.

Original header follows.

Kaggle T4 kernel: the CONDITIONING-MATCHED CDS arm (Arm A / Arm B of the ladder).

FORKED FROM `cds_capacity_kernel_template.py` AND DIFFERENT IN EXACTLY THREE PLACES, deliberately:
the corpus is built as CONDITIONED PAIRS (`context` upstream bases + in-frame CDS) instead of bare
CDS, `MAX_SEQ` must cover a 600 bp pair and is set from the sizing probe rather than guessed, and
training honours an explicit `STEP_CAP`. Every other knob is frozen identical, because the arm's
whole claim is that ONLY conditioning moved.

WHY. The `glm-cds-capacity-v1` run trained UNCONDITIONALLY on bare CDS and scored CONDITIONALLY
against a 300 bp upstream prompt. That mismatch is one of its two confounds, and it can only be
closed from the TRAINING side: `knob_contract.validate_comparison_mode` REFUSES an unconditional
score against the CDS reference, because an unanchored sample's codon phase is arbitrary and smears
frame-periodic structure across all three phases -- reading as "no frame capacity" whatever the
truth. The arm that proposed re-scoring unconditionally is killed; see
wiki/glm_cds_unconditional_arm_killed_2026-12-09.json.

Original header follows.

Kaggle T4 kernel: the frame-aligned CDS capacity arm of family G-D.

THE QUESTION. Trained IN-DISTRIBUTION on frame-aligned protein-coding sequence, does
GENERator-v2-prokaryote-1.2b-base produce free-running samples that beat a SEED-MATCHED order-3
Markov chain -- and is any win FRAME PHASE rather than composition? The bar is frozen at
wiki/glm_generator_cds_capacity_bar_2026-12-07.json, written while the corpus manifest was still
absent.

WHY CDS AND NOT PROMOTERS. The frame-headroom probe (wiki/glm_frame_headroom_probe_2026-11-25.json)
measured what a homogeneous order-3 chain CANNOT represent: CDS frame gap 0.050255 nats against a
promoter position gap of 0.004152. The CDS gap exceeds the entire margin the chain itself extracts
(0.045839), so a frame-aware model has more structure available than the chain captures at all. The
probe named its own kill condition -- a near-zero gap makes this control dead on its own terms -- and
CDS does not meet it.

WHY IN-DISTRIBUTION RETRAINING IS THE POINT. The model has only ever seen 150bp PROMOTER windows, so
scoring it on CDS without retraining measures out-of-distribution failure and ADVANTAGES the chain,
biasing toward a false negative.

WHY THE READOUT IS SAMPLED OUTPUT. Teacher-forced loss already fell (7.4361 -> 6.9148) while
free-running lost 10 of 10 seeds. The failure mode is exposure bias, so a TF loss drop cannot answer
this and is recorded only as a sanity trace.

GUARDS BEFORE COST, each earned by a run that died without one:
  * print what /kaggle/input ACTUALLY holds -- an unready dataset mounts as NOTHING, silently, and
    "nothing mounted" and "mounted under another name" have different fixes
  * build a LoRA adapter on a dummy module BEFORE the 4.8 GB download (peft's dispatcher raises
    inside get_peft_model, which no import check can reach)
  * write the corpus manifest EARLY, so a time-cut run still yields the artifact that lifts the
    constraint
  * measure the training step rate from a two-point slope and REFUSE rather than start a run that
    cannot finish inside the cap
  * score incrementally and flush after every arm, so a cut run leaves partial data rather than none
"""
from __future__ import annotations

import base64
import hashlib
import io
import json
import os
import subprocess
import sys
import tarfile
import time
import traceback

PAYLOAD = "__PAYLOAD__"

# ---- LOCAL DRY-RUN OVERRIDES ----------------------------------------------------------------
# INERT ON KAGGLE BY CONSTRUCTION, not by discipline. Kaggle's kernel-push API has no env field at
# all, so remotely `os.environ.get(X, <kaggle default>)` can only ever return its default. Locally
# `scripts/kaggle/dryrun_kernel.py` sets them and drives this kernel in seconds with no GPU. The
# pattern is lifted verbatim from build_promoteratlas_finetune_kernel.py:258-290, which records that
# argument in full; a second shape for the same job is the duplication this whole change reduces.
#
# Why a local path at all: three of the four Kaggle submissions for this arm failed on defects that
# were detectable locally in seconds, and the amplifier was that no local execution path existed.
OUT = os.environ.get("CDS_OUT", "/kaggle/working")
INPUT_ROOT = os.environ.get("CDS_INPUT_ROOT", "/kaggle/input")
MAX_GENOMES = int(os.environ.get("CDS_MAX_GENOMES", "0")) or None
STUB_MODEL = os.environ.get("CDS_STUB_MODEL", "") == "1"
#: NO dry-run step cap here, deliberately. The capacity and cond templates define one because
#: they run a training loop that would otherwise execute the full remote step count locally;
#: this file times individual grid cells and trains nothing, so there is no loop to cap. A
#: constant defined and never read invites a future reader to set CDS_MAX_STEPS against this
#: kernel and conclude it had an effect.

#: Credited in the corpus manifest. The probe inherited the COMPARATOR's
#: credit line by fork and reported a bare-CDS builder for a conditioned corpus.
TEMPLATE_NAME = "scripts/kaggle/cds_sizing_probe_template.py"
REPO = OUT + "/repo"
HF = OUT + "/hf_cache"
ADAPTER = OUT + "/lora_adapter"
MERGED = "/tmp/glm_cds_merged"
MODEL_ID = "GenerTeam/GENERator-v2-prokaryote-1.2b-base"

DATASET_HINT = "glm-cds-corpus-genomes"
EVAL_PREFIX = "MG1655_GCF_000005845.2"
EVAL_ACC = "GCF_000005845.2"

# ---- geometry, frozen; mirrors the bar artifact ----
LENGTH = 300          # generated length AND the fixed codon-aligned natural length
CONTEXT = 300         # prompt length; the guard REFUSES anything not divisible by 3
MIN_CDS_LEN = 300
N_GEN = 120
LIMIT_NATURAL = 1200
BINS = 6
SEEDS = [7, 11, 13, 17, 19]
MODES = "kmer,both,codon"
# codon is the only mode that responds to frame AND ONLY frame. kmer and both are NOT frame-blind
# -- that claim was measured and refuted. They score HIGHER on a frame-PRESERVING rotate-by-3 than
# on a frame-breaking rotate-by-1 (kmer 0.9715 vs 0.8561, both 0.9042 vs 0.8294, 3 of 3 genomes),
# so their separation is the rotation ARTIFACT, not frame: frame-INSENSITIVE and artifact-SENSITIVE.
# wiki/glm_cds_capacity_mode_audit_2026-12-08.json.
PRIMARY_MODE = "codon"

# ---- the incumbent this is measured against ----
PROMOTER_ARM_GAP = 0.11855   # generator minus its own seed-matched null, lost 10/10 seeds

# ---- the frozen LoRA method, unchanged from the committed promoter arm ----
LORA = {"r": 16, "lora_alpha": 32, "lora_dropout": 0.05,
        "target_modules": ["q_proj", "k_proj", "v_proj", "o_proj"]}
EPOCHS = 3
LR = 1e-4
# MAX_SEQ is NOT guessed here. A conditioned pair is CONTEXT+LENGTH = 600 bp, and how many TOKENS
# that is depends on the GENERator tokenizer's bases-per-token ratio, which no artifact in this repo
# records. The sizing probe measures it; this kernel REFUSES to train until it is set, because a
# MAX_SEQ below the real pair length would silently TRUNCATE the CDS half of every training example
# -- the model would be trained on prompts with the target cut off, and nothing downstream could see it.
MAX_SEQ = 512        # the COMPARATOR value; this probe measures whether it fits a 600 bp pair
STEP_CAP = None      # explicit optimizer-step cap; Arm A sets 6792 to match the comparator

TIME_BUDGET_MIN = 430.0      # hard self-budget. The "well under the ~9 h GPU cap" rationale that
                             # used to sit here was removed 2026-12-12: the cap is UNRESOLVED per
                             # wiki/kaggle_session_limits_2026-11-15.json (six probe routes failed;
                             # community figures disagree at 9 h / 12 h / 24 h). Verified instead:
                             # a 30.0 h WEEKLY quota, and a longest-completed session of 8.57 h
                             # that self-terminated at its own 8.0 h design ceiling -- a LOWER
                             # bound. 430 min still stands on its own as a self-budget.
RESULTS = OUT + "/cds_sizing_probe_results.json"
MANIFEST = OUT + "/glm_cds_sizing_manifest.json"
CORPUS_TXT = OUT + "/glm_cds_sizing_corpus.txt"

COND_SKIPS = {}

T0 = time.time()
STATE = {"record": "glm-cds-sizing-probe", "steps": [], "arms": [], "status": "STARTED"}


def mins():
    return (time.time() - T0) / 60.0


def note(step, **kw):
    row = {"step": step, "at_min": round(mins(), 2)}
    row.update(kw)
    STATE["steps"].append(row)
    print("[%6.2f min] %s %s" % (mins(), step, json.dumps(kw, default=str)[:400]), flush=True)
    flush()


def flush():
    try:
        with io.open(RESULTS, "w", encoding="utf-8") as fh:
            json.dump(STATE, fh, indent=1, default=str)
    except Exception as exc:
        print("WARN: could not flush state: %r" % (exc,), flush=True)


def sh(cmd):
    print("$ " + cmd, flush=True)
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.stdout:
        print(r.stdout[-3000:], flush=True)
    if r.returncode and r.stderr:
        print("STDERR:", r.stderr[-2500:], flush=True)
    return r.returncode


def step0_find_input():
    """Diagnose the mount rather than assume it. An unready dataset mounts as NOTHING, silently."""
    print("=== STEP 0: what /kaggle/input actually holds ===", flush=True)
    root = INPUT_ROOT
    if not os.path.isdir(root):
        raise SystemExit("REFUSE: %s does not exist at all" % root)
    seen = []
    for cur, dirs, files in os.walk(root):
        depth = cur[len(root):].count(os.sep)
        if depth > 3:
            dirs[:] = []
            continue
        print("  DIR " + cur + "  (%d files)" % len(files), flush=True)
        for f in sorted(files)[:6]:
            print("        " + f, flush=True)
        seen.append(cur)
    cand = None
    for cur in seen:
        names = os.listdir(cur) if os.path.isdir(cur) else []
        if any(n.endswith(".gff3") for n in names) and any(n.endswith(".fna") for n in names):
            cand = cur
            break
    if cand is None:
        raise SystemExit(
            "REFUSE: no directory under /kaggle/input holds both .fna and .gff3 files. The dataset "
            "either did not mount (an unready dataset mounts as nothing, with no error anywhere) or "
            "mounted under a name this kernel did not look for. The listing above distinguishes the "
            "two cases; do not retry blindly."
        )
    note("input_found", dir=cand, n_files=len(os.listdir(cand)))
    return cand


def unpack():
    os.makedirs(REPO, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(base64.b64decode(PAYLOAD.encode())), mode="r:gz") as tf:
        tf.extractall(REPO)
    sys.path.insert(0, REPO)
    sys.path.insert(0, REPO + "/scripts")
    n = sum(len(fs) for _r, _d, fs in os.walk(REPO))
    # WHERE `dna_decode` ACTUALLY RESOLVES FROM, recorded rather than assumed. On a dev box the
    # package is installed EDITABLE, so `import dna_decode` resolves to the WORKING TREE from any
    # cwd (measured 2026-12-12). A local dry-run that imported the working tree could not reproduce
    # the dropped-unpack() defect -- the import would succeed either way -- and would exercise the
    # developer's corpus.py instead of the payload the builder embedded, so a stale emit would pass
    # locally and fail here. dryrun_kernel.py REFUSES a run whose provenance is not the payload.
    try:
        import importlib
        _dd = importlib.import_module("dna_decode")
        STATE["dna_decode_resolved_from"] = getattr(_dd, "__file__", "unknown")
    except Exception as _exc:                                      # pragma: no cover - diagnostic
        STATE["dna_decode_resolved_from"] = "IMPORT FAILED: %r" % (_exc,)
    note("unpacked", n_files=n, dna_decode_from=STATE["dna_decode_resolved_from"])


def step1_imports():
    """Every import plus a LIVE LoRA dispatch check, BEFORE the 4.8 GB download."""
    print("=== STEP 1: imports + LoRA dispatch (cheapest guard, runs first) ===", flush=True)
    # torchao is REMOVED, not upgraded: Kaggle ships 0.10.0, current peft requires > 0.16.0 and its
    # LoRA dispatcher RAISES on a too-old version rather than skipping an optional backend. That
    # killed a run in 2026-10 AFTER the model download and a whole zero-shot arm. This run is fp32,
    # so nothing here needs a quantization library, and upgrading it could drag torch along -- and
    # the one thing that must not change between arms is the numerics.
    # SKIPPED UNDER THE LOCAL DRY-RUN, and this is a SAFETY property rather than a speed one. On
    # Kaggle `sys.executable` is a disposable container; locally it is this project's venv, so an
    # unstubbed dry-run would uninstall torchao from the developer's environment as a side effect
    # of running a test. The remote path is unchanged.
    if STUB_MODEL:
        note("pip_skipped_dryrun", reason="sys.executable is the local venv, not a Kaggle container")
    else:
        sh(sys.executable + " -m pip uninstall -y -q torchao")
        sh(sys.executable + " -m pip install -q peft")
    import torch
    import transformers
    try:
        import peft
        _peft_ver = peft.__version__
    except ImportError:
        if not STUB_MODEL:
            raise
        # peft is NOT a declared dependency of this project (the heavy stack lives in the `ml`
        # extra), so a local dry-run box may not have it. Installing it undeclared would be
        # removed by the next `uv sync`, so the dry-run proceeds WITHOUT it and says so.
        # HONEST COST, recorded rather than hidden: with peft absent the LoRA dispatch guard below
        # does NOT run, so a dry-run on such a box cannot cover the peft dispatcher failure that
        # killed a run in 2026-10. Everything else -- corpus, geometry, frame rail, tokenization,
        # BOS, masking, manifest -- is covered. On a box WITH peft the guard runs as on Kaggle.
        peft = None
        _peft_ver = None
    note("versions", peft=_peft_ver, transformers=transformers.__version__,
         torch=torch.__version__, cuda=torch.cuda.is_available())
    if peft is None:
        STATE["dryrun_coverage_gap"] = (
            "peft absent locally: the LoRA dispatch guard and the real PEFT wrap were NOT exercised "
            "by this dry-run. Corpus, geometry, frame rail, tokenization, BOS and manifest were."
        )
        note("peft_absent_dispatch_check_SKIPPED", covered=False,
             reason="peft is not a declared dependency; see dryrun_coverage_gap in the result")
    import glm_generator_falsifier as cli  # noqa: F401
    from dna_decode.glm import corpus, falsifier, generate, knob_contract  # noqa: F401

    # the guard an import check cannot reach: the dispatcher only runs when an adapter is BUILT
    import torch.nn as nn
    if peft is not None:
        from peft import LoraConfig, get_peft_model

        class _Tiny(nn.Module):
            def __init__(self):
                super().__init__()
                self.q_proj = nn.Linear(8, 8)

            def forward(self, x):
                return self.q_proj(x)

        tiny = get_peft_model(_Tiny(), LoraConfig(target_modules=["q_proj"], r=2))
        n_train = sum(1 for q in tiny.parameters() if q.requires_grad)
        if not n_train:
            raise SystemExit("LORA DISPATCH DEAD: adapter built but nothing is trainable")
        tiny(torch.zeros(1, 8)).sum().backward()
        note("lora_dispatch_ok", trainable_tensors=n_train)

    # the geometry guard, run EXPLICITLY so a bad constant costs milliseconds not hours
    knob_contract.validate_comparison_mode("cds", True, context=CONTEXT)
    knob_contract.validate_comparison_mode("cds_frameshift1", True, context=CONTEXT)
    note("codon_phase_guard_passed", context=CONTEXT, divisible_by_3=(CONTEXT % 3 == 0))
    return cli, corpus


def step2_eval_reference(src_dir):
    """Place MG1655 where the falsifier's hardcoded REFSEQ expects it."""
    dst = os.path.join(REPO, "data", "cache", "refseq", EVAL_ACC)
    os.makedirs(dst, exist_ok=True)
    pairs = [(EVAL_PREFIX + ".fna", "genome.fna"), (EVAL_PREFIX + ".gff3", "annotations.gff3")]
    for src_name, dst_name in pairs:
        s = os.path.join(src_dir, src_name)
        if not os.path.isfile(s):
            raise SystemExit("REFUSE: eval reference file missing from the dataset: " + src_name)
        with io.open(s, "rb") as a, io.open(os.path.join(dst, dst_name), "wb") as b:
            b.write(a.read())
    note("eval_reference_placed", at=dst)
    return dst


def step3_corpus(src_dir, corpus_mod):
    """Build the frame-aligned CDS training corpus. The manifest is written HERE, before any cost."""
    print("=== STEP 3: frame-aligned CDS corpus ===", flush=True)
    species = {}
    smap = os.path.join(src_dir, "species_map.json")
    if os.path.isfile(smap):
        species = json.load(io.open(smap, encoding="utf-8"))
    accs = sorted({n[:-4] for n in os.listdir(src_dir) if n.endswith(".fna")}
                  - {EVAL_PREFIX})
    if MAX_GENOMES:
        # Local dry-run only; unset on Kaggle, so the remote corpus is unchanged. The corpus floor
        # below stays INTACT rather than being relaxed for the dry-run: three cached genomes yield
        # 12,617 conditioned pairs (measured 2026-12-12), comfortably clear of the 5,000 bar, so
        # the harness exercises every rail at full strength.
        accs = accs[:MAX_GENOMES]
    if not accs:
        raise SystemExit("REFUSE: no training genomes in the dataset (eval genome excluded)")
    seqs = []
    per_genome = {}
    for acc in accs:
        fna = os.path.join(src_dir, acc + ".fna")
        gff = os.path.join(src_dir, acc + ".gff3")
        if not os.path.isfile(gff):
            per_genome[acc] = {"error": "no gff3"}
            continue
        try:
            genome = corpus_mod.load_fasta(fna)
            wins, st = corpus_mod.extract_cds_windows(genome, gff, min_len=MIN_CDS_LEN)
        except Exception as exc:
            per_genome[acc] = {"error": repr(exc)[:200]}
            continue
        kept, cond_st = corpus_mod.build_conditioned_cds_pairs(
            genome, wins, context=CONTEXT, length=LENGTH)
        for k, v in cond_st.items():
            if k.startswith("n_skipped"):
                COND_SKIPS[k] = COND_SKIPS.get(k, 0) + v
        seqs.extend(kept)
        per_genome[acc] = {
            "species": species.get(acc, {}).get("species", "unknown"),
            "n_cds_total": st.n_cds_total, "n_frame_ok": st.n_windows, "n_kept": len(kept),
            "n_skipped_no_context": cond_st["n_skipped_no_context"],
            "n_skipped_short_cds": cond_st["n_skipped_short_cds"],
            "n_skipped_joined": st.n_skipped_joined, "n_skipped_frame": st.n_skipped_frame,
            "n_skipped_ambiguous": st.n_skipped_ambiguous,
            "strand_counts": dict(st.strand_counts),
        }
        print("  %s  %-32s kept %5d" % (acc, per_genome[acc]["species"][:32], len(kept)), flush=True)
    before = len(seqs)
    seqs = sorted(set(seqs))
    with io.open(CORPUS_TXT, "w", encoding="utf-8", newline="\n") as fh:
        for s in seqs:
            fh.write(s + "\n")
    sha = hashlib.sha256(io.open(CORPUS_TXT, "rb").read()).hexdigest()
    # GEOMETRY AND THE FRAME RAIL COME FROM THE CORPUS PACKAGE. The offset is DERIVED from
    # context_bp, so this template can no longer disagree with its siblings about where the CDS
    # starts -- which is exactly what happened: a conditioned corpus read at index 0 reported 1.4%
    # (almost exactly 1/64, the chance rate) against the comparator's 80.7% and correctly REFUSED
    # two consecutive Kaggle runs. The guard was right; its offset was wrong for this corpus.
    geom = corpus_mod.corpus_geometry(context_bp=CONTEXT, length_bp=LENGTH, min_cds_len=MIN_CDS_LEN)
    man = {
        "record": "glm-cds-cond-corpus-manifest-v1",
        "built_by": "%s on a Kaggle T4" % TEMPLATE_NAME,
        "bar": "wiki/glm_generator_cds_capacity_bar_2026-12-07.json",
        "selection": "wiki/glm_cds_corpus_selection_2026-12-07.json",
        "geometry": geom,
        "conditioning_skips": dict(COND_SKIPS),
        "n_genomes": len(accs), "n_sequences_raw": before, "n_sequences": len(seqs),
        "n_duplicates_dropped": before - len(seqs),
        "corpus_bp": len(seqs) * geom["pair_bp"], "corpus_sha256": sha,
        "frame_sanity": corpus_mod.frame_sanity(seqs, cds_offset=geom["cds_offset"]),
        "per_genome": per_genome,
        "eval_reference": {"accession": EVAL_ACC, "role": "held-out CDS scoring reference",
                           "honest_limit": "strain-level holdout only; a different E. coli is in "
                                           "the training selection"},
        "honest_limits": [
            "One representative per species; the local cache is 63x redundant so a first-N "
            "selection would have trained on one species.",
            "18 species is a SMALL corpus for a 1.2B model. This arm does not separate 'frame is "
            "not learnable here' from 'not enough data'.",
            "The eval genome is held out at the strain level, not the species level.",
        ],
    }
    with io.open(MANIFEST, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(man, fh, indent=2)
    json.load(io.open(MANIFEST, encoding="utf-8"))   # re-parse before it is ever cited
    # THE ONE ASSERTION THAT WOULD HAVE CAUGHT THE THIRD DEFECT. A committed artifact reports
    # corpus_bp 17,657,400 for a corpus file of 35,373,658 bytes, because the probe inherited the
    # comparator's `len(seqs) * LENGTH` while its rows are CONTEXT+LENGTH long. Checked against the
    # file on disk rather than recomputed from the same constants, so the check is independent of
    # the arithmetic it is checking.
    corpus_mod.assert_manifest_matches_corpus(man, CORPUS_TXT)
    note("corpus_built", n_sequences=len(seqs), corpus_mb=round(len(seqs) * LENGTH / 1e6, 2),
         sha256_12=sha[:12], atg_fraction=man["frame_sanity"]["fraction_starting_with_ATG"])
    STATE["manifest"] = man

    if len(seqs) < 5000:
        raise SystemExit("REFUSE: only %d CDS sequences; the corpus is degraded, not small" % len(seqs))
    if man["frame_sanity"]["fraction_starting_with_ATG"] < 0.5:
        raise SystemExit(
            "REFUSE: only %.1f%% of sequences start with ATG. A frame-aligned CDS set should be "
            "heavily ATG-initiated, so this signals a phase or strand fault in extraction. "
            "Refusing rather than training on a corpus whose frame is wrong -- the one variable "
            "this arm measures." % (100.0 * man["frame_sanity"]["fraction_starting_with_ATG"])
        )
    return seqs


def _stub_model(tok):
    """A stand-in for the 1.2B base model. LOCAL DRY-RUN ONLY.

    NARROW ON PURPOSE -- a stub that accepts anything proves nothing, and this stub's narrowness is
    the whole basis for trusting the dry-run. It replaces the FORWARD and the parameter tensors and
    NOTHING else. In particular the TOKENIZER stays real: a stub tokenizer would be the same defect
    shape as everything the harness exists to catch (this repo's FakeTok emits one token per 3 bases
    and carries no special tokens at all, so every test written against it is blind to BOS by
    construction -- which is why the BOS mismatch survived into a pushed kernel).

    `labels=-100` is honoured, so a masking defect still shows up as a changed scored-token count.
    """
    import torch.nn as nn
    import torch.nn.functional as F

    class _StubBlock(nn.Module):
        def __init__(self, hidden):
            super().__init__()
            self.q_proj = nn.Linear(hidden, hidden)
            self.k_proj = nn.Linear(hidden, hidden)
            self.v_proj = nn.Linear(hidden, hidden)
            self.o_proj = nn.Linear(hidden, hidden)

    class _StubModel(nn.Module):
        def __init__(self, vocab, hidden=32):
            super().__init__()
            self.config = type("C", (), {"vocab_size": vocab, "hidden_size": hidden,
                                         "model_type": "stub", "is_encoder_decoder": False,
                                         "use_cache": False})()
            self.embed = nn.Embedding(vocab, hidden)
            self.layers = nn.ModuleList([_StubBlock(hidden)])
            self.lm_head = nn.Linear(hidden, vocab)

        def forward(self, input_ids=None, attention_mask=None, labels=None, **kw):
            h = self.embed(input_ids)
            for blk in self.layers:
                h = h + blk.o_proj(blk.v_proj(h))
            logits = self.lm_head(h)
            loss = None
            if labels is not None:
                loss = F.cross_entropy(logits[:, :-1].reshape(-1, logits.size(-1)),
                                       labels[:, 1:].reshape(-1), ignore_index=-100)
            return type("O", (), {"loss": loss, "logits": logits})()

        def gradient_checkpointing_enable(self, **kw):
            return None

        def enable_input_require_grads(self):
            return None

        # NO save_pretrained and NO merge_and_unload here, deliberately. The capacity and cond
        # stubs define both because those kernels train and their training path calls them; this
        # file is a sizing probe that trains nothing and saves no adapter, so there is no call site
        # and they would be dead code pretending to be a capability.
        #
        # This comment can NAME them now, and that is the point. The pin in
        # tests/test_glm_cds_sizing_probe.py used to be a substring search over this source, so the
        # first attempt to explain the absence re-broke the test by mentioning the identifiers --
        # and the tempting next move is to keep rephrasing until the grep goes quiet, which is
        # editing the explanation to satisfy a check that was asking the wrong question. The pin
        # now reads the AST and asserts that nothing DEFINES or CALLS either method, which is the
        # behavioural fact, and honest prose about it costs nothing.

    vocab = int(getattr(tok, "vocab_size", 0) or 4128)
    return _StubModel(vocab)


def step4_model():
    print("=== STEP 4: load the base model (fp32) ===", flush=True)
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer
    if STUB_MODEL:
        # cache_dir is deliberately NOT passed here: OUT/hf_cache is a fresh scratch directory, so
        # an offline load against it would fail. Unset, HF_HOME governs and the real cached
        # snapshot resolves. Verified locally under transformers 5.14.1, HF_HUB_OFFLINE=1.
        tok = AutoTokenizer.from_pretrained(MODEL_ID, trust_remote_code=True)
        model = _stub_model(tok)
        dev = "cpu"
        model.to(dev)
        note("model_STUBBED_dryrun", device=dev, tokenizer=type(tok).__name__,
             tokenizer_is_real=True,
             n_params_m=round(sum(p.numel() for p in model.parameters()) / 1e6, 3),
             scope="forward + parameters only; the tokenizer is the real cached DNAKmerTokenizer")
        return tok, model, dev
    os.makedirs(HF, exist_ok=True)
    tok = AutoTokenizer.from_pretrained(MODEL_ID, cache_dir=HF, trust_remote_code=True)
    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID, cache_dir=HF, trust_remote_code=True, torch_dtype=torch.float32)
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    model.to(dev)
    note("model_loaded", device=dev,
         n_params_m=round(sum(p.numel() for p in model.parameters()) / 1e6, 1))
    return tok, model, dev


# --------------------------------------------------------------------------------------------- #
# the sizing grid
# --------------------------------------------------------------------------------------------- #

#: Measured in the comparator run. The projection helper is calibrated against this known point
#: before any unknown point is trusted -- a projection that cannot reproduce a measured number is
#: not a projection.
ANCHOR_SEC_PER_STEP = 1.709
ANCHOR_TOTAL_STEPS = 88317
ANCHOR_PROJECTED_MIN = 2515.9

GRID_BATCH = [2, 4, 8]
GRID_PADDING = ["max_length", "longest"]
PROBE_STEPS = 8
SAMPLE_PAIRS = 512          # enough to characterise the token distribution without a long tokenize


def project_min(sec_per_step, total_steps):
    """Pure. Wall-clock minutes for `total_steps` at `sec_per_step`."""
    return total_steps * sec_per_step / 60.0


def calibrate():
    got = project_min(ANCHOR_SEC_PER_STEP, ANCHOR_TOTAL_STEPS)
    ok = abs(got - ANCHOR_PROJECTED_MIN) < 0.5
    note("projection_calibrated", anchor_min=ANCHOR_PROJECTED_MIN, recomputed_min=round(got, 1), ok=ok)
    if not ok:
        raise SystemExit("REFUSE: the projection helper cannot reproduce the comparator's own "
                         "measured %.1f min from %.3f s/step x %d steps (got %.1f). Every number "
                         "this probe emits would be unanchored."
                         % (ANCHOR_PROJECTED_MIN, ANCHOR_SEC_PER_STEP, ANCHOR_TOTAL_STEPS, got))


def token_geometry(tok, pairs):
    """How many TOKENS a 600 bp conditioned pair actually is. The unmeasured premise."""
    sample = pairs[:SAMPLE_PAIRS]
    lens = [len(tok(s)["input_ids"]) for s in sample]
    lens.sort()
    n = len(lens)
    g = {"n_sampled": n, "pair_bp": CONTEXT + LENGTH,
         "tokens_min": lens[0], "tokens_median": lens[n // 2],
         "tokens_p95": lens[min(n - 1, int(0.95 * n))], "tokens_max": lens[-1],
         "bases_per_token_median": round((CONTEXT + LENGTH) / float(lens[n // 2]), 3),
         "comparator_max_seq": 512,
         "fits_in_512": lens[-1] <= 512,
         "padding_waste_at_512_median": round(1.0 - lens[n // 2] / 512.0, 3),
         "COMPARATOR_PAD_LOSS_FRACTION": round(1.0 - lens[n // 2] / 512.0, 3),
         "why_that_matters": ("the comparator padded to max_length=512 and passed "
             "labels=input_ids with NO attention_mask, so this fraction of its gradient "
             "went into predicting PAD tokens")}
    note("token_geometry", **g)
    return g


def time_cell(peft_model, tok, pairs, dev, bs, padding):
    """One grid cell. Returns a row; an OOM is a RESULT, not a reason to retry smaller."""
    import torch
    row = {"batch_size": bs, "padding": padding}
    try:
        enc = tok(pairs[: bs * (PROBE_STEPS + 1)], truncation=True, max_length=MAX_SEQ,
                  padding=padding, return_tensors="pt")
        ids = enc["input_ids"]
        row["seq_len"] = int(ids.shape[1])
        opt = torch.optim.AdamW([p for p in peft_model.parameters() if p.requires_grad], lr=LR)
        peft_model.train()
        t0 = time.time()
        for i in range(PROBE_STEPS):
            b = ids[i * bs:(i + 1) * bs].to(dev)
            loss = peft_model(input_ids=b, labels=b).loss
            loss.backward()
            opt.step()
            opt.zero_grad()
        torch.cuda.synchronize() if dev == "cuda" else None
        row["sec_per_step"] = round((time.time() - t0) / PROBE_STEPS, 4)
        row["status"] = "ok"
    except RuntimeError as exc:
        msg = repr(exc)
        row["status"] = "OOM" if "out of memory" in msg.lower() else "ERROR"
        row["error"] = msg[:300]
        try:
            import torch as _t
            _t.cuda.empty_cache()
        except Exception:
            pass
    return row


def step5_sizing(tok, model, dev, pairs, n_pairs):
    print("=== STEP 5: sizing grid (NO training, NO adapter saved) ===", flush=True)
    try:
        from peft import LoraConfig, get_peft_model
    except ImportError:
        if not STUB_MODEL:
            raise
        # The stub already exposes trainable parameters, so "wrap with LoRA" degenerates to
        # identity. This is the PEFT-wrap half of the stub the dry-run is allowed to replace;
        # the coverage it costs is recorded in STATE["dryrun_coverage_gap"].
        LoraConfig = lambda **kw: None                                   # noqa: E731
        def get_peft_model(m, _cfg):                                     # noqa: E306
            return m
    peft_model = get_peft_model(model, LoraConfig(task_type="CAUSAL_LM", **LORA))
    trainable = sum(p.numel() for p in peft_model.parameters() if p.requires_grad)
    if not trainable:
        raise SystemExit("REFUSE: LoRA attached but nothing is trainable")
    note("lora_attached", trainable_params=trainable)

    geom = token_geometry(tok, pairs)
    rows = []
    for padding in GRID_PADDING:
        for bs in GRID_BATCH:
            r = time_cell(peft_model, tok, pairs, dev, bs, padding)
            if r.get("status") == "ok":
                steps_per_epoch = max(1, n_pairs // bs)
                r["steps_per_epoch"] = steps_per_epoch
                r["total_steps_3_epochs"] = steps_per_epoch * EPOCHS
                r["projected_min_3_epochs"] = round(project_min(r["sec_per_step"], r["total_steps_3_epochs"]), 1)
                r["projected_h_3_epochs"] = round(r["projected_min_3_epochs"] / 60.0, 2)
                r["projected_min_6792_steps"] = round(project_min(r["sec_per_step"], 6792), 1)
                r["sessions_at_9h_cap"] = int(-(-r["projected_min_3_epochs"] // (9 * 60)))
            rows.append(r)
            note("grid_cell", **r)
    STATE["grid"] = rows
    STATE["token_geometry"] = geom
    ok = [r for r in rows if r.get("status") == "ok"]
    STATE["summary"] = {
        "n_cells": len(rows), "n_ok": len(ok),
        "n_oom": sum(1 for r in rows if r.get("status") == "OOM"),
        "fastest_cell": min(ok, key=lambda r: r["sec_per_step"]) if ok else None,
        "arm_a_6792_steps_min": (min(r["projected_min_6792_steps"] for r in ok) if ok else None),
        "arm_b_min_sessions_at_9h": (min(r["sessions_at_9h_cap"] for r in ok) if ok else None),
        "comparator_anchor": {"sec_per_step": ANCHOR_SEC_PER_STEP,
                              "total_steps": ANCHOR_TOTAL_STEPS,
                              "projected_min": ANCHOR_PROJECTED_MIN},
    }
    note("sizing_summary", **{k: v for k, v in STATE["summary"].items() if k != "fastest_cell"})
    return rows


def main():
    try:
        calibrate()
        src_dir = step0_find_input()
        unpack()          # MUST precede step1_imports: it extracts the payload and puts
                          # REPO + REPO/scripts on sys.path. Omitting it was a real defect
                          # (2026-12-09): the probe died at 33 s on ModuleNotFoundError for
                          # glm_generator_falsifier, because a new main() was written without
                          # auditing the order of the one it replaced.
        cli, corpus_mod = step1_imports()
        step2_eval_reference(src_dir)
        pairs = step3_corpus(src_dir, corpus_mod)
        STATE["cond_skips"] = dict(COND_SKIPS)
        if not COND_SKIPS.get("n_skipped_no_context"):
            note("WARN_zero_context_skips",
                 reason="a zero contig-edge skip count means the conditioned path may not have engaged")
        tok, model, dev = step4_model()
        step5_sizing(tok, model, dev, pairs, len(pairs))
        STATE["status"] = "COMPLETE"
    except SystemExit as exc:
        STATE["status"] = "REFUSED"
        STATE["refusal"] = str(exc)
        raise
    except Exception as exc:
        STATE["status"] = "ERROR"
        STATE["error"] = repr(exc)[:600]
        raise
    finally:
        flush()
    print("=== SIZING PROBE COMPLETE ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
