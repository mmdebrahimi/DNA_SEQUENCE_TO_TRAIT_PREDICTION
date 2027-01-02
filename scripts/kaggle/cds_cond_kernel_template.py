"""Kaggle T4 kernel: the CONDITIONING-MATCHED CDS arm (Arm A / Arm B of the ladder).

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
import shutil
import io
import json
import os
import random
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
#: Local dry-run only. Unset on Kaggle, so the remote step count is untouched. Without it a stubbed
#: run still executes the full STEP_CAP (verified once at 6792 steps, 108 s) which puts the harness
#: into MINUTES -- and a dry-run that reaches minutes has become heavy work that belongs off this
#: laptop under the standing compute-placement rule.
MAX_STEPS_DRYRUN = int(os.environ.get("CDS_MAX_STEPS", "0")) or None

# ---- THE CHAIN PARAMETERS (Arm B) -----------------------------------------------------------
# ADDITIVE AND DEFAULTED TO ARM A. This is the whole safety argument for the chain: amendment 7
# replaced the numeric replication gate with a CODE-IDENTITY gate, because training is unseeded
# (there is no manual_seed anywhere here) so a retrain is a fresh draw and could fail a numeric
# gate while being perfectly correct. Code identity is only a real guarantee if the defaults
# genuinely take no new branch -- `tests/test_cds_chain_resume.py` asserts exactly that, and every
# one of these four reads resolves to Arm A's value when its variable is unset.
#
# Kaggle's push API carries no env field, so on Kaggle these can ONLY return their defaults; a link
# past the first is launched by writing the value into the emitted kernel, not by an env var.
#: Checkpoint directory written by the PREVIOUS link. "" = fresh start = Arm A.
RESUME_FROM = os.environ.get("CDS_RESUME_FROM", "")
#: CUMULATIVE optimizer-step target for THIS link, counted across the whole chain rather than per
#: link. That is deliberate: a link cut short by the wall clock then shows up as a SHORTFALL against
#: its own target instead of reporting a truncated run as if it were complete. 0 = use STEP_CAP.
LINK_TARGET_STEPS = int(os.environ.get("CDS_LINK_TARGET_STEPS", "0")) or None
#: Where THIS link writes its checkpoint for the next one. "" = write none = Arm A.
CHECKPOINT_OUT = os.environ.get("CDS_CHECKPOINT_OUT", "")
#: Minutes of wall clock this link may spend TRAINING. The hard-coded `TIME_BUDGET_MIN * 0.45`
#: this replaces fired at 193.5 min REGARDLESS of the step cap, so links 2 and 3 of the planned
#: chain (288 and 288 training minutes) would both have been silently truncated and would have
#: reported their short step counts as finished work. Default reproduces 193.5 exactly.
TRAIN_BUDGET_MIN = float(os.environ.get("CDS_TRAIN_BUDGET_MIN", "0")) or None
#: Bumped whenever the checkpoint's contents change meaning. A link refuses a checkpoint written
#: under a different contract rather than silently resuming from a shape it cannot interpret.
CHAIN_CONTRACT = "cds-chain-resume-v1"
#: WHICH ARMS THIS LINK TRAINS, comma-separated names from ARM_CATALOGUE. "" = Arm A's own two-arm
#: selection, so the default is byte-unchanged. A chain link bakes its own selection: link 1 trains
#: the conditioned arm beside the shuffled-slice control, links 2 and 3 train the conditioned arm
#: alone (the bare arm is a second variable and Arm B does not retrain it).
LINK_ARMS = os.environ.get("CDS_LINK_ARMS", "")
#: "none" skips the scoring grid entirely, for a training-only middle link. "" = score as Arm A
#: does. A link that trains for five hours and then scores nothing must say so in its own artifact
#: rather than looking like a scoring failure.
LINK_SCORE = os.environ.get("CDS_LINK_SCORE", "")
#: SCORE-ONLY MODE (bar AMENDMENT_12, 2026-12-15). "1" scores SAVED adapters and trains NOTHING.
#:
#: WHY IT CANNOT BE FAKED WITH A ONE-STEP LINK. `link_visit_plan` REFUSES a target that does not
#: advance past the resume step, and rightly: a link that "does no work" while reporting a completed
#: link is the failure that refusal exists for. Advancing the target by one step to get past it
#: would CHANGE THE ADAPTER, which destroys the one thing this mode is for -- re-scoring the exact
#: weights an earlier link already scored, so the fresh cells pool with the published ones.
#:
#: WHAT IT IS FOR. The Arm B duration contrast came back INDETERMINATE_UNDERPOWERED at 5 scoring
#: seeds (CI half-width 8.4 points against a 3.00 bound). The variance is in the SCORING, not the
#: training: the untrained base arm reproduces BIT-IDENTICALLY across three independent sessions at
#: every seed, so a per-seed value is a draw from a fixed distribution and its mean's error falls as
#: 1/sqrt(n). More seeds on the SAME two adapters is therefore the whole repair, and it needs no GPU
#: training at all -- which is why this mode exists rather than a fourth link.
SCORE_ONLY = os.environ.get("CDS_SCORE_ONLY", "") == "1"
#: WHICH SAVED ADAPTERS TO SCORE, as `label:expected_step:trainable_digest` entries, comma-separated.
#: Both the step and the digest are REQUIRED and both are checked, because neither alone is enough:
#: two mounted checkpoints can record the same arm (l1 and l3 are both arm `cond`), so the step is
#: what tells them apart, and a step is just a recorded integer, so the digest is what proves the
#: WEIGHTS are the ones that step belongs to. Selecting by mount PATH was rejected -- Kaggle's mount
#: layout is not a contract this project is owed, which is the whole reason resolve_resume_root
#: searches by filename.
SCORE_ADAPTERS = os.environ.get("CDS_SCORE_ADAPTERS", "")
#: Keep the UNTRAINED base arm in a score-only run. Default off, because the original score-only job
#: deliberately dropped base: its cells reproduce bit-identically across sessions (measured sd 0.0000
#: at all five published seeds, three independent runs, and `base|cds|11` is byte-equal in the link-1
#: and l3 committed grids), so re-deriving them spends a third of a budget on numbers already exact.
#: Set it when base at the FRESH seeds is the thing being bought -- which it is once the duration
#: contrast clears, because that contrast compares two checkpoints and is SILENT on whether either
#: beats no training at all.
SCORE_BASE = os.environ.get("CDS_SCORE_BASE", "0") == "1"
#: THE SCORING SEED LIST. Default is Arm A's five, so the default path is byte-unchanged.
SEED_LIST = os.environ.get("CDS_SEEDS", "7,11,13,17,19")
#: WHICH NATURAL SETS THE GRID COVERS. Default is Arm A's pair, so the default path is unchanged.
#: A score-only repair of the duration contrast bakes "cds" alone: AMENDMENT_3 scores the frameshift
#: band and does NOT grade it, so carrying it would double the cell count and change no verdict.
SET_LIST = os.environ.get("CDS_SCORE_SETS", "cds,cds_frameshift1")
#: THE RECONCILE GATE, as `label:seed:model:null:ceiling` entries in the PRIMARY mode, comma-
#: separated. These cells are scored FIRST and the run REFUSES unless they reproduce. This is the
#: only cover for the real adapter reload: the local stub dry-run is STRUCTURALLY blind to it,
#: because a stub has no trained adapter to load. "" = no gate (Arm A's path).
RECONCILE = os.environ.get("CDS_RECONCILE", "")
#: AMENDMENT_8D: the coverage control's permutation seed. Fixed so the control is reproducible, and
#: consumed ONLY by a private random.Random -- never by torch.manual_seed, which would seed the
#: LoRA init as a side effect and silently convert this unseeded arm into a seeded one.
SHUFFLE_SEED = 4242
# Dry-run-only base-weight pin; see step4_model. None on any real run (env unset).
_ds = os.environ.get("CDS_DRYRUN_SEED", "")
DRYRUN_SEED = int(_ds) if _ds else None

#: Credited in the corpus manifest. The probe inherited the COMPARATOR's
#: credit line by fork and reported a bare-CDS builder for a conditioned corpus.
TEMPLATE_NAME = "scripts/kaggle/cds_cond_kernel_template.py"
REPO = OUT + "/repo"
HF = OUT + "/hf_cache"
ADAPTER = OUT + "/lora_adapter"
MERGED = "/tmp/glm_cds_merged"

#: THE TRAINING ARMS. Two, and the second one exists to make the first ATTRIBUTABLE.
#:
#: Arm A moves TWO things at once relative to the committed comparator: it conditions on 300 bp of
#: upstream context, AND it fixes the comparator's pad-loss defect (which padded to max_length=512
#: and called the model with labels covering every PAD position, no attention_mask -- so ~90% of its
#: label positions were PAD). A difference against -0.28% therefore cannot be attributed to either.
#:
#: `bare_padmasked` holds conditioning OUT and the pad-masking IN: bare 300 bp CDS, one BOS, BOS
#: masked, every CDS token scored, the SAME step count. Against the comparator it isolates the
#: pad-loss fix; against Arm A it isolates conditioning. It is the only direct test of the pad-loss
#: hypothesis, and at the probe-measured 0.3618 s/step it costs about 41 min.
#:
#: The CDS CONTENT is identical across the two arms -- the bare arm trains on `s[CONTEXT:]` of the
#: very same pairs -- so corpus composition is held fixed by construction rather than by matching.
#: EVERY ARM THIS TEMPLATE KNOWS HOW TO TRAIN, keyed by name. `TRAIN_ARMS` below is Arm A's
#: selection and resolves to exactly the previous two-element list at defaults -- the code-identity
#: gate (AMENDMENT_7) is about the DEFAULT path, and a catalogue entry nothing selects is not on it.
ARM_CATALOGUE = {
    "cond": {"name": "cond", "context_bp": None, "score_label": "finetuned",
             "shuffle_seed": None},
    "bare_padmasked": {"name": "bare_padmasked", "context_bp": 0,
                       "score_label": "finetuned_bare_padmasked", "shuffle_seed": None},
    #: THE COVERAGE CONTROL (bar AMENDMENT_6, re-specified by AMENDMENT_8D). Conditioned exactly as
    #: `cond` is -- same context, same encoding, same step target -- and differing ONLY in the order
    #: the corpus is walked. It exists because the kernel SORTS its corpus and trains sequentially
    #: with no shuffle, so a step cap TRUNCATES a sorted list rather than sampling it: Arm A's slice
    #: is 100.0 pct A-initial at GC 47.20 against the corpus mean 53.22. Without this control,
    #: "duration helps" and "the GC-rich genomes help" are the same observation.
    #:
    #: MATCHED BY CONSTRUCTION, NOT BY A COUNT. It permutes the full corpus and lets the same step
    #: cap truncate it, so n_batches, total_steps and the visit window are identical and both arms
    #: consume the same number of distinct sequences (13,572 -- NOT the 13,584 AMENDMENT_6 asserted;
    #: the probe trains batches 0-5 and the main loop restarts at batch 0). Drawing a subset instead
    #: would change n_batches and therefore the schedule, answering a different question.
    "cond_shuffled": {"name": "cond_shuffled", "context_bp": None,
                      "score_label": "finetuned_shuffled_slice", "shuffle_seed": SHUFFLE_SEED},
}
TRAIN_ARMS = [ARM_CATALOGUE["cond"], ARM_CATALOGUE["bare_padmasked"]]
if LINK_ARMS:
    _unknown = [n for n in LINK_ARMS.split(",") if n.strip() not in ARM_CATALOGUE]
    if _unknown:
        raise SystemExit(
            "REFUSE: LINK_ARMS names %r, which is not in ARM_CATALOGUE (%s). A link that silently "
            "dropped an unknown arm name would train fewer arms than its own plan says and report "
            "the shortfall nowhere." % (_unknown, ", ".join(sorted(ARM_CATALOGUE))))
    TRAIN_ARMS = [ARM_CATALOGUE[n.strip()] for n in LINK_ARMS.split(",")]
if SCORE_ONLY:
    # TRAINS NOTHING, and the empty list is how that is expressed rather than a branch around the
    # training loop: the loop then iterates over zero arms and every guard inside it stays exactly
    # as written for the chain links. `STATE["train_arms"]` is legitimately empty in this mode and
    # main() says so in the artifact, because "trained no arms by design" and "the training loop
    # died" otherwise produce the same absence.
    TRAIN_ARMS = []

#: WHICH ARMS MAY BE COMPARED WITH WHICH, stamped into the output so a later reader cannot rebuild
#: the confound by differencing two arms that move more than one thing. Every entry names the ONE
#: variable that differs; a pair not listed here differs in more than one.
ARM_COMPARABILITY = {
    "finetuned vs base": {
        "one_variable": "training (same run, same nulls, same seeds; base is untouched)",
        "status": "PRIMARY and most robust -- in-run, so none of the encoding fixes touch it",
    },
    "finetuned vs finetuned_bare_padmasked": {
        "one_variable": "conditioning (300 bp upstream context) -- pad-masking, BOS handling, CDS "
                        "content, step count, LoRA config and seeds are identical",
        "status": "the contrast Arm A exists to make, and it is only valid because the bare arm "
                  "was added",
    },
    "finetuned_bare_padmasked vs the committed glm-cds-capacity-v1 (-0.28%)": {
        "one_variable": "the pad-loss fix (attention_mask + labels that exclude PAD)",
        "status": "the only direct test of the pad-loss hypothesis",
        "caveat": "CROSS-RUN, so it also carries any run-to-run variance; read it beside the "
                  "in-run base arm, never alone",
    },
    "finetuned vs the committed glm-cds-capacity-v1 (-0.28%)": {
        "one_variable": "NONE -- this pair moves conditioning AND pad-masking AND BOS together",
        "status": "DO NOT ATTRIBUTE. This is the comparison the control arm exists to replace; "
                  "any difference here is unattributable among three changes.",
    },
}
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
SEEDS = [int(x) for x in SEED_LIST.split(",") if x.strip()]
#: The natural sets the grid walks. Resolves to Arm A's exact pair at the default.
SCORE_SETS = tuple(x.strip() for x in SET_LIST.split(",") if x.strip())
if not SEEDS or len(set(SEEDS)) != len(SEEDS):
    raise SystemExit("REFUSE: CDS_SEEDS is empty or holds a duplicate (%r). A duplicated seed "
                     "scores the SAME deterministic cell twice and would be counted as two "
                     "independent draws, inflating n against the bar's own t-test." % SEED_LIST)
if not SCORE_SETS:
    raise SystemExit("REFUSE: CDS_SCORE_SETS is empty; a grid with no natural set scores nothing "
                     "while still reporting a completed run.")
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
# MEASURED, not guessed. The sizing probe tokenized 512 conditioned pairs with the real GENERator
# tokenizer and found tokens_min == tokens_median == tokens_p95 == tokens_max == 101, i.e. ZERO
# spread -- structural, because every pair is exactly CONTEXT+LENGTH = 600 bp by construction and
# the tokenizer is k=6 (100 content tokens) plus one BOS. Reproduced locally under transformers
# 5.14.1 and again in the 2026-12-12 dry-run on an 11,884-pair corpus.
# EXACTLY 101, with no headroom, and the first version of this line got it backwards. MAX_SEQ is
# used in ONE place -- as the threshold of the truncation refusal -- and never to set the padded
# width (padding is "longest", measured width 101). So headroom does not "cost nothing": it costs
# the SIGNAL. At 128 a corpus whose pairs tokenized to 120 would train silently at width 120 with
# the geometry assumption broken and nothing said; at 101 the same corpus REFUSES. Binding the
# constant to the measurement is what makes the measurement load-bearing.
MAX_SEQ = 101


def max_seq_for_arm(context_bp):
    """The truncation threshold for ONE arm, derived rather than shared.

    Applying the no-headroom argument consistently. MAX_SEQ=101 is exactly right for the conditioned
    arm, but the bare arm's rows are 51 tokens wide -- so a single shared 101 hands that arm 50
    tokens of slack, which is the very headroom the comment above rejects, just hidden behind a
    constant that happens to be correct for the other arm.

    The formula is the same structural fact the measurement confirmed: the tokenizer is k=6 and
    non-overlapping, so N bases become N/6 tokens, plus exactly one BOS for the whole row.
      conditioned: 300/6 + 300/6 + 1 = 101   (measured width_tokens 101)
      bare:          0/6 + 300/6 + 1 =  51   (measured width_tokens 51)
    Both match the real tokenizer, which is what makes the derivation trustworthy instead of tidy.
    """
    derived = context_bp // 6 + LENGTH // 6 + 1
    if context_bp == CONTEXT and derived != MAX_SEQ:
        raise SystemExit(
            "REFUSE: the derived conditioned width (%d) disagrees with the probe-measured MAX_SEQ "
            "(%d). One of them is wrong and training on either would be a guess." % (derived, MAX_SEQ))
    return derived
#: The matched-duration contract. 6792 is the comparator's optimizer-step count; holding it fixed is
#: what makes conditioning the only variable between Arm A and glm-cds-capacity-v1. Both training
#: arms run this many steps, so the bare-CDS control is duration-matched to Arm A as well.
STEP_CAP = 6792

TIME_BUDGET_MIN = 430.0      # hard self-budget. NOT "well under the ~9 h GPU cap" -- that claim
                             # was removed 2026-12-12: wiki/kaggle_session_limits_2026-11-15.json
                             # records gpu_session_cap.status == UNRESOLVED (six probe routes
                             # failed; community figures disagree at 9 h / 12 h / 24 h). What IS
                             # verified is a 30.0 h WEEKLY quota and a longest-completed session of
                             # 8.57 h -- and that session self-terminated at its own 8.0 h design
                             # ceiling, so it is a LOWER bound, not a cap measurement.
#: UPPER bound on what the scoring grid needs, NOT a measurement. Bounded from glm-cds-capacity-v1's
#: own log: its rate gate capped training at 193.5 min, leaving 236.5 min of 430, and it completed a
#: 20-cell grid inside that -- so <= 11.8 min/cell, hence <= 355 min for this kernel's 30 cells. Used
#: only to RECORD a projection; it never refuses, because refusing on a worst case would block work
#: that likely fits. step6_score now measures the real per-cell cost (scoring_cell_minutes).
SCORING_RESERVE_UPPER_MIN = 355.0
RESULTS = OUT + "/cds_cond_results.json"
MANIFEST = OUT + "/glm_cds_cond_manifest.json"
CORPUS_TXT = OUT + "/glm_cds_cond_corpus.txt"

COND_SKIPS = {}

T0 = time.time()
STATE = {"record": "glm-cds-cond-matched-run", "steps": [], "arms": [], "status": "STARTED"}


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

        # CHAIN PREFLIGHT -- the whole save/restore round trip, on the REAL DEVICE, before any
        # training. It runs only when this is a chain link, so a plain Arm A run is untouched.
        #
        # WHY IT IS HERE AND NOT AT SAVE TIME. `save_chain_checkpoint` runs when an ARM FINISHES, so
        # the self-verification inside it first executes after link 1's first arm has already
        # trained -- the slug is burned by then. Worse, the CUDA half of that check is itself code
        # that has never run (this host has no CUDA: available False, device_count 0), so a false
        # positive there would kill a GOOD link at the same late point. Exercising the identical
        # path on a 2-parameter adapter costs seconds and moves both risks before the cost.
        if RESUME_FROM or CHECKPOINT_OUT or LINK_TARGET_STEPS:
            _dev = "cuda" if torch.cuda.is_available() else "cpu"
            _pf = os.path.join(OUT, "_chain_preflight")
            _t2 = get_peft_model(_Tiny(), LoraConfig(target_modules=["q_proj"], r=2)).to(_dev)
            _opt = torch.optim.AdamW([q for q in _t2.parameters() if q.requires_grad], lr=1e-3)
            _t2(torch.zeros(1, 8, device=_dev)).sum().backward()
            _opt.step()                     # so the optimizer carries real moments to restore
            _before = _trainable_digest(_t2)
            save_chain_checkpoint(_pf, _t2, _opt, 1, "preflight", CONTEXT, "preflight", 0)
            _st = load_chain_checkpoint(_pf, "preflight", "preflight", CONTEXT)
            _t3 = get_peft_model(_Tiny(), LoraConfig(target_modules=["q_proj"], r=2)).to(_dev)
            _o3 = torch.optim.AdamW([q for q in _t3.parameters() if q.requires_grad], lr=1e-3)
            _o3.load_state_dict(_st["optimizer"])
            torch.set_rng_state(_st["rng_cpu"])
            if _st.get("rng_cuda") is not None and torch.cuda.is_available():
                torch.cuda.set_rng_state_all(_st["rng_cuda"])
            if _st["trainable_digest"] != _before:
                raise SystemExit("CHAIN PREFLIGHT FAILED: saved trainable_digest does not match")
            if not _o3.state_dict()["state"]:
                raise SystemExit("CHAIN PREFLIGHT FAILED: optimizer restored with EMPTY state -- a "
                                 "resumed link would silently restart AdamW from zero moments")
            note("chain_preflight_ok", device=_dev, at=_pf,
                 optimizer_state_entries=len(_o3.state_dict()["state"]),
                 rng_cuda_exercised=bool(_st.get("rng_cuda") is not None
                                         and torch.cuda.is_available()))
            shutil.rmtree(_pf, ignore_errors=True)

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
    note("corpus_built", n_sequences=len(seqs),
         corpus_mb=round(len(seqs) * (CONTEXT + LENGTH) / 1e6, 2),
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
            # A config that is BOTH attribute-readable and dict-convertible. peft's
            # `BaseTuner.get_model_config` calls `to_dict()` and then tests `"_name_or_path" in
            # model_config`, so a bare attribute-only object raises TypeError at adapter-save time.
            # `_name_or_path` is deliberately ABSENT rather than faked: peft only uses it to stamp a
            # base-model name into the adapter's model card, and stamping a real model id onto a
            # stub's adapter is exactly the kind of label that later reads as provenance.
            _cfg = {"vocab_size": vocab, "hidden_size": hidden, "model_type": "stub",
                    "is_encoder_decoder": False, "use_cache": False}

            class _StubConfig(dict):
                __getattr__ = dict.get

                def to_dict(self):
                    return dict(self)

            self.config = _StubConfig(_cfg)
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

        def prepare_inputs_for_generation(self, input_ids, **kw):
            # peft's PeftModelForCausalLM reads this attribute at wrap time. Present so the
            # dry-run can exercise the REAL `get_peft_model` against the stub instead of falling
            # back to an identity wrapper -- which is a strict COVERAGE GAIN: real LoRA layers now
            # attach to the stub's q/k/v/o_proj, so the adapter plumbing the chain depends on is
            # executed locally. The method is never CALLED here (nothing in this kernel generates
            # through the training model); it exists so the wrap succeeds.
            return {"input_ids": input_ids}

        def gradient_checkpointing_enable(self, **kw):
            return None

        def enable_input_require_grads(self):
            return None

        # The save/merge surface the training path calls. Writing a MARKER rather than weights:
        # the dry-run tests that the calls are reachable and in the right order, and a stub's
        # weights are meaningless, so persisting them would invite someone to score them.
        def save_pretrained(self, path, **kw):
            os.makedirs(path, exist_ok=True)
            with io.open(os.path.join(path, "STUB_NOT_A_REAL_MODEL.txt"), "w",
                         encoding="utf-8") as fh:
                fh.write("Written by the local dry-run stub. Contains NO trained weights.\n")

        def merge_and_unload(self):
            return self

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
        # DRY-RUN ONLY, and unreachable on Kaggle: this whole branch is behind STUB_MODEL, which a
        # real run never sets. `_stub_model` builds nn.Linear/nn.Embedding from the GLOBAL RNG with
        # no seed, so every process gets a DIFFERENT base -- which makes a cross-process comparison
        # of trained weights impossible, because the LoRA updates flow through those base weights.
        # That blocks the one check the chain most needs: driving the REAL `step5_train` twice
        # (12->24 against 12->18->24) and comparing the resulting adapters. Pinning the base is what
        # makes the difference between those two runs attributable to the RESUME rather than to the
        # scaffolding -- the same mistake the equivalence harness already made once, where an
        # unseeded base reported a resume defect that did not exist.
        # It does NOT weaken the unseeded-training property amendment 7 depends on: that is about
        # the real run's LoRA draw, and this seeds a stub the real run never constructs.
        if DRYRUN_SEED is not None:
            torch.manual_seed(DRYRUN_SEED)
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



def encode_conditioned(tok, pairs, context_bp, max_seq):
    """Tokenize the context and the CDS SEPARATELY, mask context AND BOS, pad to LONGEST.

    THREE DECISIONS, each measured or structural rather than stylistic.

    1. THE CONTEXT IS MASKED OUT OF THE LOSS (labels = -100). The plan's default was the opposite,
       on a "parity with the comparator" argument that is BACKWARDS. The comparator trained on bare
       CDS, so every token it scored was a CDS token. Leaving the context in the loss would make
       HALF the scored tokens upstream non-coding -- a training signal the comparator never had, and
       one that actively teaches the generator to emit non-coding sequence when the scorer only ever
       asks it to continue INTO coding sequence. Masking is what preserves parity; not masking
       breaks it. It also keeps the gradient budget per step equal to the comparator's (~2 x 300 bp
       of scored tokens at bs=2), which is the only reading under which "matched at 6792 steps"
       means a matched amount of learning.

    2. SEPARATE TOKENIZATION, so the mask boundary is EXACT. Tokenizing the joined 600 bp string
       would let one token straddle the context/CDS split, putting the boundary inside a token and
       the mask off by part of a codon -- silent, and in the one knob whose silent failure inverts
       the verdict. Separate tokenization also matches INFERENCE, where generate_conditional
       tokenizes the prompt on its own.

    3. PAD TO LONGEST, WITH AN ATTENTION MASK. The comparator padded to max_length=512 and called
       the model as `peft_model(input_ids=b, labels=b)` -- no attention_mask, and labels covering
       every PAD position. So it attended to padding AND computed loss on predicting padding. Every
       conditioned pair here is exactly `context_bp + 300` bp, so token counts are near-uniform and
       longest-padding is structurally near-zero; the fix needs no masking knob of its own. How much
       of the comparator's gradient went into padding is measured by the sizing probe's
       token_geometry (COMPARATOR_PAD_LOSS_FRACTION).

    4. EXACTLY ONE BOS LEADS THE PAIR, AND IT IS MASKED. This was a real train/inference mismatch.
       The first version passed `add_special_tokens=False` to BOTH halves, so a training example
       began with a bare context token -- while inference does NOT: generate.py:229 tokenizes the
       prompt as `self._tok(pr, return_tensors="pt")` with defaults, and this tokenizer has
       `add_bos_token=True`, so every prompt the model is ever asked to continue STARTS with BOS.
       Trained without it, the model never sees the token that will lead every real prompt.

       The fix tokenizes the CONTEXT with the tokenizer's default convention (which prepends BOS)
       and the CDS half with `add_special_tokens=False`, so the row carries one BOS at position 0
       and the context/CDS boundary stays exact. MEASURED locally under transformers 5.14.1 with the
       real cached DNAKmerTokenizer: tok(ctx) is 51 tokens incl. BOS, tok(cds, no specials) is 50,
       and their concatenation is TOKEN-IDENTICAL to tok(ctx + cds) with defaults at 101 -- the
       figure the Kaggle sizing probe measured with zero spread. So the fix adds the missing BOS
       without disturbing the boundary, which is the only way both properties can hold at once.

       BOS is MASKED along with the context (-100). Inference SUPPLIES it rather than predicting it,
       so scoring it would train the model to emit a token it is always given. The scored-token
       count is therefore unchanged by this fix, which is what keeps the matched-duration contract
       intact: the same gradient budget per step, now with the right leading token.

       `context_bp=0` DEGENERATES CLEANLY and that is what makes the bare-CDS control arm free:
       `tok("")` returns exactly `[BOS]`, so a bare row is BOS + CDS with BOS masked and every CDS
       token scored -- token-identical to `tok(cds)` with defaults. No special case, no second code
       path, and therefore no second thing to keep in sync.

    HONEST SCOPE. (2) and (3) are bug fixes that restore the comparator's own INTENT, but they do
    mean Arm A is not a pure one-variable contrast against the committed -0.28%. The robust
    comparator is Arm A's OWN in-run base arm -- same run, same nulls, and untrained, so none of
    this touches it. Read the committed figure as secondary and caveated.
    """
    import torch
    ids_rows, lab_rows, n_ctx = [], [], []
    n_truncated = 0
    n_bos_wrong = 0
    bos_id = getattr(tok, "bos_token_id", None)
    for s in pairs:
        # DEFAULTS on the context half, so the tokenizer prepends BOS exactly as inference does.
        # `tok("")` is `[BOS]`, so context_bp=0 gives a bare-CDS row with no special-casing.
        c = tok(s[:context_bp])["input_ids"]
        d = tok(s[context_bp:], add_special_tokens=False)["input_ids"]
        row = c + d
        # BOS is masked with the context: inference SUPPLIES it rather than predicting it.
        lab = [-100] * len(c) + list(d)
        if bos_id is not None and (not row or row[0] != bos_id or row.count(bos_id) != 1):
            n_bos_wrong += 1
        if len(row) > max_seq:
            n_truncated += 1
            row, lab = row[:max_seq], lab[:max_seq]
        ids_rows.append(row)
        lab_rows.append(lab)
        n_ctx.append(len(c))
    width = max(len(r) for r in ids_rows)
    pad_id = tok.pad_token_id if getattr(tok, "pad_token_id", None) is not None else 0
    ids = torch.full((len(ids_rows), width), pad_id, dtype=torch.long)
    lab = torch.full((len(lab_rows), width), -100, dtype=torch.long)
    att = torch.zeros((len(ids_rows), width), dtype=torch.long)
    for i, (r, l) in enumerate(zip(ids_rows, lab_rows)):
        ids[i, : len(r)] = torch.tensor(r, dtype=torch.long)
        lab[i, : len(l)] = torch.tensor(l, dtype=torch.long)
        att[i, : len(r)] = 1
    scored = int((lab != -100).sum())
    st = {"n_examples": len(ids_rows), "width_tokens": width,
          "ctx_tokens_median": sorted(n_ctx)[len(n_ctx) // 2],
          "scored_tokens_total": scored,
          "scored_fraction_of_grid": round(scored / float(len(ids_rows) * width), 4),
          "pad_fraction": round(1.0 - float(att.sum()) / (len(ids_rows) * width), 4),
          "n_truncated": n_truncated,
          "bos_id": bos_id, "n_rows_with_wrong_bos": n_bos_wrong,
          "bos_is_masked": True,
          "context_bp": context_bp,
          "geometry": "bare CDS (BOS only is masked)" if context_bp == 0
                      else "conditioned pair (BOS + context masked)"}
    note("encoded_conditioned", **st)
    if n_bos_wrong:
        raise SystemExit(
            "REFUSE: %d of %d rows do not carry exactly one BOS at position 0. Training and "
            "inference would disagree on the leading token: generate.py tokenizes every prompt with "
            "the tokenizer's defaults, and this tokenizer sets add_bos_token=True, so a model "
            "trained without BOS never sees the token that leads every prompt it is asked to "
            "continue." % (n_bos_wrong, len(ids_rows)))
    if n_truncated:
        raise SystemExit("REFUSE: %d conditioned pairs exceed max_seq=%d, so the CDS half of each "
                         "was TRUNCATED -- the model would be trained with its target cut off. Raise "
                         "MAX_SEQ from the sizing probe's tokens_max." % (n_truncated, max_seq))
    return ids, lab, att, st


# ---- CHECKPOINT I/O -----------------------------------------------------------------------
# What a link must carry forward, and WHY each item is here rather than merely nice to have. Every
# one of these, dropped, still produces a link that "added steps" -- which is precisely why
# "it added steps" is not the acceptance check.
#
#   adapter weights   -- peft's own save_pretrained/from_pretrained. Dropped: the link restarts
#                        from a FRESH LoRA draw and throws away all prior training.
#   optimizer state   -- AdamW's two moment tensors and its step counter. Dropped: Adam restarts
#                        with zero moments and full bias correction, so the first steps after every
#                        link boundary take wrongly-scaled updates. This is the quietest of the
#                        four and the easiest to omit.
#   RNG state         -- LORA sets lora_dropout 0.05, so a dropout mask is drawn EVERY step.
#                        Dropped: the resumed link re-draws the same mask stream from scratch.
#   corpus digest     -- not continuity but a REFUSAL: a checkpoint resumed against a different
#                        corpus would train a coherent-looking chain on two different datasets.
#
# NOTE ON SEEDING, because the two questions get conflated: the INITIAL LoRA draw is deliberately
# left unseeded, which keeps Arm B's starting distribution identical to Arm A's (amendment 7).
# Saving the RNG state is about continuity WITHIN the chain, not about reproducing Arm A -- those
# are different claims and only the second one is refused.

def _trainable_digest(module):
    """A content hash of the trainable tensors, so an adapter round-trip can be VERIFIED.

    This is not a second load path. It is what distinguishes "peft loaded the adapter" from "peft
    returned a module that merely has the right shape" -- e.g. an adapter loaded without
    `is_trainable=True`, or loaded into the wrong submodule.
    """
    import torch
    h = hashlib.sha256()
    for name, prm in sorted((n, p) for n, p in module.named_parameters() if p.requires_grad):
        h.update(name.encode())
        h.update(prm.detach().to(torch.float32).cpu().numpy().tobytes())
    return h.hexdigest()


def save_chain_checkpoint(path, peft_model, opt, step, arm_name, ctx_bp, corpus_digest, n_seqs):
    """Write everything the next link needs. Returns the recorded digest for the audit trail."""
    import torch
    os.makedirs(path, exist_ok=True)
    peft_model.save_pretrained(path + "/adapter")
    tdigest = _trainable_digest(peft_model)
    blob = {
        "contract": CHAIN_CONTRACT,
        "step": int(step),
        "arm": arm_name,
        "context_bp": int(ctx_bp),
        "corpus_digest": corpus_digest,
        "n_seqs": int(n_seqs),
        "trainable_digest": tdigest,
        "optimizer": opt.state_dict(),
        "rng_cpu": torch.get_rng_state(),
        "rng_cuda": (torch.cuda.get_rng_state_all()
                     if torch.cuda.is_available() else None),
    }
    torch.save(blob, path + "/chain_state.pt")

    # SELF-VERIFY THE CHECKPOINT WE JUST WROTE, HERE, AT LINK 1.
    # The whole point is WHERE this runs. A resume fault otherwise surfaces in link 2 -- after a
    # burned slug and roughly 3 h of a 30.0 h weekly quota shared with a peer session. These checks
    # cost milliseconds and run before any of that is spent.
    # The CUDA RNG arm is the specific reason this exists: `rng_cuda` is written and restored only
    # when `torch.cuda.is_available()`, and this project's host has NO CUDA (measured: available
    # False, device_count 0), so that branch has NEVER EXECUTED ANYWHERE -- while LoRA dropout on a
    # T4 draws from exactly that generator. A local dry run cannot cover it, so the kernel checks it
    # on the machine that has it.
    _rt = {}
    try:
        _back = torch.load(path + "/chain_state.pt", map_location="cpu", weights_only=False)
        if _back["trainable_digest"] != tdigest:
            raise RuntimeError("chain_state.pt reloads with a different trainable_digest")
        if _back["step"] != int(step) or _back["arm"] != arm_name:
            raise RuntimeError("chain_state.pt reloads with a different step/arm")
        _rt["reload_ok"] = True

        # Setting the state we just read back is semantically a no-op (it IS the current state), so
        # this probes the save/restore API without perturbing the training stream.
        torch.set_rng_state(_back["rng_cpu"])
        if not torch.equal(torch.get_rng_state(), _back["rng_cpu"]):
            raise RuntimeError("cpu RNG state does not round-trip")
        _rt["rng_cpu_roundtrip"] = True

        if torch.cuda.is_available():
            if _back["rng_cuda"] is None:
                raise RuntimeError("CUDA is available but rng_cuda was saved as None")
            torch.cuda.set_rng_state_all(_back["rng_cuda"])
            _now = torch.cuda.get_rng_state_all()
            if len(_now) != len(_back["rng_cuda"]) or not all(
                    torch.equal(a, b) for a, b in zip(_now, _back["rng_cuda"])):
                raise RuntimeError("cuda RNG state does not round-trip")
            _rt["rng_cuda_roundtrip"] = True
        else:
            # NOT "passed" -- NOT RUN. Stated so a green CPU dry run can never read as evidence
            # that the CUDA path works.
            _rt["rng_cuda_roundtrip"] = "NOT_EXERCISED_NO_CUDA_ON_THIS_HOST"
    except Exception as exc:
        note("chain_checkpoint_selfverify_FAILED", at=path, arm=arm_name,
             error=f"{type(exc).__name__}: {exc}", checks=_rt)
        raise

    # NB: note()'s first positional parameter is itself named `step` (the pipeline step label), so
    # a `step=` kwarg collides with it. Recorded as `at_step`.
    note("chain_checkpoint_written", at=path, at_step=int(step), arm=arm_name,
         trainable_digest=tdigest[:16], contract=CHAIN_CONTRACT, selfverify=_rt)
    return tdigest


def parse_score_adapters(spec, allow_empty=False):
    """`label:step:digest,...` -> list of dicts. PURE, so a test checks it without a GPU.

    REFUSES a malformed entry rather than skipping it. A silently dropped adapter would score fewer
    arms than the run's own plan names and report the shortfall nowhere -- the same failure shape
    LINK_ARMS already refuses for arm names.
    """
    out = []
    for raw in [x.strip() for x in spec.split(",") if x.strip()]:
        parts = raw.split(":")
        if len(parts) != 3:
            raise SystemExit(
                "REFUSE: score-adapter entry %r is not label:expected_step:trainable_digest. Both "
                "the step and the digest are required -- the step tells two same-arm checkpoints "
                "apart and the digest proves the weights belong to that step." % raw)
        label, step, digest = parts[0].strip(), parts[1].strip(), parts[2].strip().lower()
        if not label or not step.isdigit() or int(step) < 1:
            raise SystemExit("REFUSE: score-adapter entry %r has an empty label or a non-positive "
                             "step." % raw)
        if len(digest) < 8 or any(c not in "0123456789abcdef" for c in digest):
            raise SystemExit("REFUSE: score-adapter entry %r carries %r as a digest; it must be at "
                             "least 8 hex characters of the sha256 that _trainable_digest records."
                             % (raw, digest))
        out.append({"label": label, "expected_step": int(step), "digest": digest})
    if not out and not allow_empty:
        # Still the right refusal in the DEFAULT shape, where base is dropped: no adapters would then
        # mean no arms at all. `allow_empty` is passed only when CDS_SCORE_BASE keeps base in the
        # arms list, so the run has exactly one arm and the premise of this message is false.
        raise SystemExit("REFUSE: CDS_SCORE_ONLY is set but CDS_SCORE_ADAPTERS is empty, so there "
                         "is nothing to score. A score-only run with no adapters would load the "
                         "base model, score nothing, and report COMPLETE. (Set CDS_SCORE_BASE=1 if "
                         "scoring the untrained base arm is the intent.)")
    labels = [d["label"] for d in out]
    if len(set(labels)) != len(labels):
        raise SystemExit("REFUSE: duplicate score-adapter label in %r. Two arms under one label "
                         "overwrite each other in the scoring grid." % spec)
    steps = [d["expected_step"] for d in out]
    if len(set(steps)) != len(steps):
        raise SystemExit("REFUSE: two score-adapters name the SAME expected_step in %r. The step is "
                         "what distinguishes same-arm checkpoints, so duplicates make the selection "
                         "ambiguous and it must refuse rather than pick." % spec)
    digests = [d["digest"] for d in out]
    if len(set(digests)) != len(digests):
        # Labels and steps were already guarded; the DIGEST was not, and it is the one that
        # cannot be caught downstream: identical digests mean the SAME weights under two
        # labels -- a chain link that advanced zero steps, or one checkpoint mounted twice --
        # and the per-arm digest PIN verifies both, because both pins carry that same value.
        # The result would be a dead-flat leg of the duration curve published as a
        # measurement. Found 2026-12-24 by running the parsers on the planned chunk-1 config.
        raise SystemExit(
            "REFUSE: two score-adapters share a trainable_digest in %r. Identical digests "
            "mean the SAME weights under two labels, so one of the duration points would be "
            "a copy of another and the curve would carry a flat leg that is an artifact, not "
            "a result. The per-arm digest pin cannot catch this: both pins verify." % spec)
    return out


def parse_reconcile(spec):
    """`label:seed:model:null:ceiling,...` -> list of dicts. PURE.

    The expected numbers come from the COMMITTED grid of the run that produced the adapter, so this
    gate compares a fresh reload against the published record rather than against itself.
    """
    out = []
    for raw in [x.strip() for x in spec.split(",") if x.strip()]:
        parts = raw.split(":")
        if len(parts) != 5:
            raise SystemExit("REFUSE: reconcile entry %r is not "
                             "label:seed:model:null:ceiling." % raw)
        try:
            out.append({"label": parts[0].strip(), "seed": int(parts[1]),
                        "model": float(parts[2]), "null": float(parts[3]),
                        "ceiling": float(parts[4])})
        except ValueError:
            raise SystemExit("REFUSE: reconcile entry %r has a non-numeric seed or value." % raw)
    return out


def resolve_resume_root(spec, arm_name=None, input_root=None, expected_step=None):
    """Turn a resume SPEC into a real directory, or REFUSE. 'AUTO' searches the input mount.

    WHY THIS EXISTS AND WHY IT REFUSES RATHER THAN GUESSES. A link past the first reads the previous
    link's checkpoint off whatever Kaggle mounts, and the mount path is NOT predictable: the prior
    chain measured that a dataset attached via `dataset_sources`, with status `ready`, did NOT appear
    at /kaggle/input/<slug> at all, and that `kaggle datasets create` SKIPS subdirectories by default
    while `--dir-mode zip` FLATTENS them. This checkpoint is a directory -- chain_state.pt beside an
    `adapter/` subdirectory -- so a flattening transport yields a mount that looks present and breaks
    `PeftModel.from_pretrained` only once the model is loaded, deep into a paid session.

    So: find chain_state.pt BY NAME, require EXACTLY ONE, and require the adapter beside it. Zero
    matches and many matches have different fixes and must not share a message; a flattened adapter
    is reported as a TRANSPORT fault rather than as a missing checkpoint.
    """
    if spec != "AUTO":
        return spec
    root = input_root or INPUT_ROOT
    hits = []
    for dirpath, _dirnames, filenames in os.walk(root):
        if "chain_state.pt" in filenames:
            hits.append(dirpath.replace("\\", "/"))
    hits.sort()
    if not hits:
        raise SystemExit(
            "REFUSE: resume is AUTO but no chain_state.pt exists anywhere under %s. The previous "
            "link's checkpoint did not reach this session -- check that it was attached and that "
            "its source finished writing. Training a fresh adapter here would report a RESUMED run "
            "that silently restarted from step zero." % root)
    if len(hits) > 1 and arm_name:
        # MORE THAN ONE IS NORMAL, not an error: link 1 trains the conditioned arm BESIDE the
        # coverage control and writes a checkpoint for each, so its output carries two. Disambiguate
        # by the checkpoint's OWN RECORDED ARM rather than by a path convention -- the directory
        # suffix is a naming choice this file could change, while `blob["arm"]` is the identity the
        # cross-arm refusal in load_chain_checkpoint already trusts.
        import torch
        matched = []
        for h in hits:
            try:
                blob = torch.load(h + "/chain_state.pt", map_location="cpu", weights_only=False)
            except Exception as exc:                     # recorded, never silently skipped
                note("resume_candidate_unreadable", at=h, error=repr(exc)[:200],
                     impact="this candidate cannot be identified, so it is neither chosen nor "
                            "used to rule another one out")
                continue
            if blob.get("arm") == arm_name:
                matched.append(h)
        note("resume_candidates_filtered_by_arm", arm=arm_name, found=len(hits),
             matching=len(matched), candidates=hits)
        if len(matched) == 1:
            hits = matched
    # AND BY THE RECORDED STEP, when the caller named one. This is what makes a score-only run
    # possible at all: l1's and l3's checkpoints are BOTH arm `cond`, so the arm filter above leaves
    # two and the refusal below fires. The step is the identity the duration contrast is actually
    # about, it is recorded in the checkpoint's own contents, and it differs (6792 vs 88287) -- so it
    # separates them without inventing a path convention. `expected_step=None` leaves every chain
    # link's behaviour byte-unchanged.
    #
    # IT SITS OUTSIDE THE len(hits) > 1 BLOCK, AND THAT PLACEMENT IS THE WHOLE GUARD. Nested inside
    # it, a run with only ONE checkpoint mounted skipped the check and returned that one whatever
    # step it recorded -- so a MISSING l3 attachment would have quietly handed back l1's adapter and
    # produced a duration contrast of exactly zero with complete confidence. Caught by
    # tests/test_cds_score_only.py before this ever reached Kaggle; the test is kept pointing at
    # exactly that case.
    if expected_step is not None:
        import torch
        by_step = []
        for h in hits:
            try:
                blob = torch.load(h + "/chain_state.pt", map_location="cpu", weights_only=False)
            except Exception as exc:
                note("resume_candidate_unreadable_at_step_filter", at=h, error=repr(exc)[:200],
                     impact="this candidate cannot be identified, so it is neither chosen nor used "
                            "to rule another one out")
                continue
            if int(blob.get("step", -1)) == int(expected_step) \
                    and (arm_name is None or blob.get("arm") == arm_name):
                by_step.append(h)
        note("resume_candidates_filtered_by_step", arm=arm_name,
             expected_step=int(expected_step), found=len(hits), matching=len(by_step),
             candidates=by_step)
        if not by_step:
            raise SystemExit(
                "REFUSE: no mounted checkpoint records arm %r at step %d. The adapters this run "
                "scores are named by STEP precisely so a wrong or missing attachment cannot be "
                "silently substituted -- without this the run would score the OTHER duration point "
                "and report a contrast of zero. Found %d candidate(s) under %s."
                % (arm_name, int(expected_step), len(hits), root))
        if len(by_step) > 1:
            raise SystemExit(
                "REFUSE: %d mounted checkpoints record arm %r at step %d (%s). Picking one would be "
                "a guess about which copy is authoritative."
                % (len(by_step), arm_name, int(expected_step), ", ".join(by_step)))
        hits = by_step
    if len(hits) > 1:
        raise SystemExit(
            "REFUSE: resume is AUTO and %d checkpoints under %s match arm %r (%s). Picking one "
            "would be a guess about WHICH link this resumes, and the wrong guess re-trains an "
            "earlier segment while reporting the later step count. Attach exactly one."
            % (len(hits), root, arm_name, ", ".join(hits)))
    if not os.path.isdir(hits[0] + "/adapter"):
        raise SystemExit(
            "REFUSE: found chain_state.pt at %s but no adapter/ directory beside it. This is the "
            "FLATTENING failure mode, not a missing checkpoint: the transport delivered the file "
            "and dropped the directory, so the optimizer state is present and the WEIGHTS are not."
            % hits[0])
    note("resume_root_resolved", at=hits[0], searched=root,
         why="located by filename under the input mount, because the mount path for an attached "
             "source is not predictable on Kaggle")
    return hits[0]


def load_chain_checkpoint(path, corpus_digest, arm_name, ctx_bp):
    """Read a checkpoint and REFUSE anything that would make the chain incoherent."""
    import torch
    sp = path + "/chain_state.pt"
    if not os.path.exists(sp):
        raise SystemExit("REFUSE: resume requested but no chain_state.pt at %s. A missing "
                         "optimizer state must NOT fall back to a fresh optimizer -- that silently "
                         "zeroes AdamW's moments mid-chain." % sp)
    blob = torch.load(sp, map_location="cpu", weights_only=False)
    if blob.get("contract") != CHAIN_CONTRACT:
        raise SystemExit("REFUSE: checkpoint contract %r != %r; its fields may not mean what this "
                         "link thinks they mean." % (blob.get("contract"), CHAIN_CONTRACT))
    if blob.get("corpus_digest") != corpus_digest:
        raise SystemExit("REFUSE: checkpoint corpus digest %r != this link's %r. Resuming would "
                         "continue one training run across two different corpora."
                         % (blob.get("corpus_digest"), corpus_digest))
    if blob.get("arm") != arm_name or int(blob.get("context_bp", -1)) != int(ctx_bp):
        raise SystemExit("REFUSE: checkpoint is arm %r at context_bp %r; this link is arm %r at "
                         "%r. Arms must not be crossed mid-chain."
                         % (blob.get("arm"), blob.get("context_bp"), arm_name, ctx_bp))
    return blob


# ---- THE CHAIN SCHEDULE -------------------------------------------------------------------
# Arm B needs 88,287 optimizer steps and no single Kaggle session can hold them, so the run is a
# CHAIN of links. What follows is the only arithmetic that decides whether a chain is equivalent to
# one uninterrupted run, and it is a PURE function so a test can check it without a GPU.
#
# The step/visit correspondence is NOT the identity, and the off-by-six it hides was a real defect:
# the 6-step rate probe trains batches 0..5 and leaves `step = probe_steps`, then the main loop
# RESTARTS its batch index at 0. So main-loop visit k is the (k+1)-th optimizer step after the
# probe, and a link resuming at cumulative step S must begin at VISIT INDEX S - probe_steps -- not
# at batch S. Resuming at batch S would skip six batches per link; re-running the probe would
# retrain batches 0..5 at every link and inflate the step count.

def link_visit_plan(resume_step, target_step, n_batches, epochs, probe_steps=6):
    """The exact main-loop visit window one link must cover, as bounds rather than a list.

    `resume_step` / `target_step` are CUMULATIVE optimizer-step counts across the whole chain, so a
    link that is cut short is visible as a shortfall against its target instead of silently
    reporting a smaller run as complete.
    """
    if n_batches < 1 or epochs < 1:
        raise ValueError("REFUSE: n_batches and epochs must both be >= 1")
    if resume_step < probe_steps:
        raise ValueError(
            "REFUSE: resume_step %d is below probe_steps %d. A link cannot begin before the rate "
            "probe has run; link 1 starts at exactly probe_steps." % (resume_step, probe_steps))
    if target_step <= resume_step:
        raise ValueError(
            "REFUSE: target_step %d does not advance past resume_step %d, so this link would do no "
            "work while still looking like a completed link." % (target_step, resume_step))
    # The kernel defines total_steps as n_batches * EPOCHS and breaks when `step >= total_steps`,
    # so that product -- NOT the visit count -- is the ceiling on a cumulative target. (An
    # uninterrupted full run therefore ends at exactly n_batches*epochs steps having made
    # n_batches*epochs - probe_steps visits: the probe's six steps come out of the same budget, so
    # the last six batches of the final epoch are never visited. That is Arm A's behaviour and the
    # chain reproduces it rather than correcting it.)
    total_visits = n_batches * epochs
    if target_step > total_visits:
        raise ValueError(
            "REFUSE: target_step %d exceeds the schedule's %d total steps (%d batches x %d "
            "epochs). The chain cannot be extended past its own corpus."
            % (target_step, total_visits, n_batches, epochs))
    first_visit = resume_step - probe_steps
    last_visit_exclusive = target_step - probe_steps
    first_ep, first_i = divmod(first_visit, n_batches)
    last_ep, last_i = divmod(last_visit_exclusive - 1, n_batches)
    return {
        "resume_step": resume_step,
        "target_step": target_step,
        "n_steps_this_link": target_step - resume_step,
        "first_visit": first_visit,
        "last_visit_exclusive": last_visit_exclusive,
        "first_ep": first_ep,
        "first_i": first_i,
        "last_ep": last_ep,
        "last_i": last_i,
        "runs_probe": first_visit == 0,
        "total_visits_in_schedule": total_visits,
    }


def step5_train(tok, model, dev, seqs, arm=None):
    """LoRA fine-tune one arm, with an explicit step cap over the rate gate.

    `arm=None` is the conditioned arm and is byte-equivalent to this function's single-arm form.
    An arm with `context_bp=0` trains on BARE CDS carved from the same pairs, so the two arms differ
    in conditioning and in nothing else.
    """
    arm = arm or TRAIN_ARMS[0]
    arm_name = arm["name"]
    ctx_bp = CONTEXT if arm["context_bp"] is None else arm["context_bp"]
    adapter_dir = ADAPTER if arm_name == "cond" else ADAPTER + "_" + arm_name
    merged_dir = MERGED if arm_name == "cond" else MERGED + "_" + arm_name
    # PER-ARM checkpoints, on the same naming convention as the adapter above. Without this both
    # training arms would read and write ONE checkpoint: the cross-arm refusal in
    # load_chain_checkpoint would catch the read, but only by making a two-arm chain impossible
    # rather than correct. The refusal stays as a guard against a genuinely crossed resume.
    ck_out = (CHECKPOINT_OUT if arm_name == "cond" else CHECKPOINT_OUT + "_" + arm_name) \
        if CHECKPOINT_OUT else ""
    # AUTO resolves to ONE discovered directory and is NOT per-arm suffixed -- there is a single
    # mounted checkpoint and the arm-identity refusal inside load_chain_checkpoint is what catches a
    # crossed resume. Suffixing a discovered path would instead fabricate a directory that does not
    # exist and report it as a missing checkpoint, sending the diagnosis to the transport.
    if not RESUME_FROM:
        ck_in = ""
    elif RESUME_FROM == "AUTO":
        ck_in = resolve_resume_root(RESUME_FROM, arm_name)
    else:
        ck_in = RESUME_FROM if arm_name == "cond" else RESUME_FROM + "_" + arm_name
    if ctx_bp == 0:
        # Carve the CDS half out of the SAME pairs, so CDS content is held identical across arms.
        seqs = [x[CONTEXT:] for x in seqs]
    _shuffle_seed = arm.get("shuffle_seed")
    if _shuffle_seed is not None:
        # A PRIVATE Mersenne state. `random.Random(seed)` leaves BOTH the `random` module's global
        # state and torch's generators untouched; `torch.manual_seed` here would seed the LoRA init
        # as a side effect, which is precisely what the code-identity gate (AMENDMENT_7) rests on
        # NOT happening -- it would convert an unseeded arm into a seeded one and make its draw
        # non-comparable to Arm A's while every log line still looked right.
        # The COPY is correctness, not hygiene: shuffling in place would hand every later arm a
        # permuted corpus, so the arms would differ in order AND in whatever else they vary.
        seqs = list(seqs)
        random.Random(_shuffle_seed).shuffle(seqs)
        note("corpus_permuted", arm=arm_name, shuffle_seed=int(_shuffle_seed), n=len(seqs),
             head_sha256=hashlib.sha256("".join(seqs[:8]).encode()).hexdigest()[:16],
             why="coverage control: same corpus, same step cap, same visit window -- the ONLY "
                 "difference is which sequences the truncation reaches")
    if MAX_SEQ is None:
        raise SystemExit("REFUSE: MAX_SEQ is unset. It must come from the sizing probe "
                         "(wiki/glm_cds_sizing_probe_2026-12-09.json), not a guess -- a value "
                         "below the real pair token length silently truncates the CDS half of "
                         "every training example.")
    print("=== STEP 5 [%s]: LoRA fine-tune on frame-aligned CDS (context_bp=%d) ==="
          % (arm_name, ctx_bp), flush=True)
    import torch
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

    # --- CHAIN: resume this arm's adapter, or draw a fresh one (Arm A's path) --------------
    _corpus_digest = (STATE.get("manifest") or {}).get("corpus_sha256", "")
    _resume = None
    if ck_in:
        _resume = load_chain_checkpoint(ck_in, _corpus_digest, arm_name, ctx_bp)

    if _resume is None:
        peft_model = get_peft_model(model, LoraConfig(task_type="CAUSAL_LM", **LORA))
    else:
        try:
            from peft import PeftModel
        except ImportError:
            raise SystemExit(
                "REFUSE: resume needs peft to load the adapter. The stub's identity wrapper CAN "
                "stand in for attaching a fresh LoRA, but it cannot stand in for loading a trained "
                "one -- that would resume from an untrained module while reporting a resumed run.")
        # `is_trainable=True` is load-bearing: the default loads the adapter for INFERENCE with
        # requires_grad False, which would leave a resumed link optimizing nothing. The
        # not-trainable refusal below is what catches it, and the digest check catches an adapter
        # that loaded into the wrong place.
        peft_model = PeftModel.from_pretrained(model, ck_in + "/adapter", is_trainable=True)

    trainable = sum(p.numel() for p in peft_model.parameters() if p.requires_grad)
    note("lora_attached", arm=arm_name, trainable_params=trainable, resumed=bool(_resume))
    if not trainable:
        raise SystemExit("REFUSE: LoRA attached but nothing is trainable")
    if _resume is not None:
        _got = _trainable_digest(peft_model)
        if _got != _resume.get("trainable_digest"):
            raise SystemExit(
                "REFUSE: adapter round-trip digest mismatch -- saved %r, loaded %r. The weights "
                "this link is about to train are NOT the weights the previous link ended with."
                % (str(_resume.get("trainable_digest"))[:16], _got[:16]))
        note("adapter_roundtrip_verified", arm=arm_name, digest=_got[:16],
             why="proves the resumed module holds the PREVIOUS link's trained weights, not a "
                 "fresh draw and not a correctly-shaped but wrong module")

    ids, labels, attn, _enc_st = encode_conditioned(tok, seqs, ctx_bp, max_seq_for_arm(ctx_bp))
    note("tokenized", arm=arm_name, n=int(ids.shape[0]), seq_len=int(ids.shape[1]))
    STATE.setdefault("train_arms", []).append({
        "arm": arm_name, "context_bp": ctx_bp, "score_label": arm["score_label"],
        "adapter": adapter_dir, "merged": merged_dir, "encoding": _enc_st,
    })

    opt = torch.optim.AdamW([p for p in peft_model.parameters() if p.requires_grad], lr=LR)
    bs = 2
    n_batches = max(1, ids.shape[0] // bs)
    total_steps = n_batches * EPOCHS
    peft_model.train()
    probe_steps = 6
    #: Minutes this link may spend TRAINING. Default reproduces the old hard-coded
    #: TIME_BUDGET_MIN * 0.45 = 193.5 exactly, so Arm A's cut is unchanged.
    train_cut_min = TRAIN_BUDGET_MIN if TRAIN_BUDGET_MIN else TIME_BUDGET_MIN * 0.45

    if _resume is not None:
        # Continuity, not convenience: a fresh AdamW restarts with zero moments and full bias
        # correction, so the first steps after every link boundary take wrongly-scaled updates --
        # and the run still "adds steps" while doing it.
        opt.load_state_dict(_resume["optimizer"])
        torch.set_rng_state(_resume["rng_cpu"])
        if _resume.get("rng_cuda") is not None and torch.cuda.is_available():
            try:
                torch.cuda.set_rng_state_all(_resume["rng_cuda"])
            except Exception as _exc:          # recorded, never silently passed
                note("cuda_rng_restore_failed", error=repr(_exc),
                     impact="dropout masks diverge from the uninterrupted stream; training "
                            "continues but this link is not bit-equivalent to one")
        losses = []
        per_step = None
        note("chain_resumed", arm=arm_name, from_step=int(_resume["step"]),
             optimizer_state_entries=len(opt.state_dict().get("state", {})),
             probe_skipped=True,
             why="re-running the 6-step rate probe would retrain batches 0-5 at EVERY link and "
                 "inflate the cumulative step count against the chain's own target")
    else:
        # --- rate gate: a two-point slope cancels fixed overhead; refuse what cannot finish ---
        t_probe = time.time()
        losses = []
        for i in range(probe_steps):
            sl = slice(i * bs, (i + 1) * bs)
            b, lb, at = ids[sl].to(dev), labels[sl].to(dev), attn[sl].to(dev)
            loss = peft_model(input_ids=b, attention_mask=at, labels=lb).loss
            loss.backward()
            opt.step()
            opt.zero_grad()
            losses.append(float(loss.item()))
        per_step = (time.time() - t_probe) / probe_steps
        projected = total_steps * per_step / 60.0
        note("rate_measured", sec_per_step=round(per_step, 3), total_steps=total_steps,
             projected_min=round(projected, 1), budget_min=TIME_BUDGET_MIN,
             train_cut_min=round(train_cut_min, 1),
             probe_losses=[round(x, 4) for x in losses])

    if LINK_TARGET_STEPS:
        # The chain's target wins over every heuristic below. It is CUMULATIVE, so a short link is
        # a visible shortfall rather than a quietly smaller run.
        note("link_target_steps", from_steps=total_steps, to_steps=LINK_TARGET_STEPS,
             reason="chain link target, cumulative across the whole run")
        total_steps = LINK_TARGET_STEPS
    elif MAX_STEPS_DRYRUN:
        note("dryrun_step_cap", from_steps=total_steps, to_steps=MAX_STEPS_DRYRUN,
             reason="LOCAL dry-run only; this is NOT the remote step count and no timing figure "
                    "from a capped stubbed run means anything")
        total_steps = MAX_STEPS_DRYRUN
    elif STEP_CAP is not None and STEP_CAP < total_steps:
        # EXPLICIT cap wins over the wall-clock gate. Arm A holds duration at the
        # comparator's 6792 steps; letting the rate gate choose would move duration too
        # whenever the measured per-step time improved, and the arm would answer neither
        # its own question nor the comparator's.
        note("explicit_step_cap", from_steps=total_steps, to_steps=STEP_CAP,
             reason="matched-duration contract: conditioning is the only variable")
        total_steps = STEP_CAP
    elif per_step is not None and projected > train_cut_min:
        capped = int((train_cut_min * 60.0) / per_step)
        note("rate_gate_capping", from_steps=total_steps, to_steps=capped,
             reason="projected training alone would leave no room for the scoring grid")
        total_steps = max(probe_steps + 1, capped)

    # --- THE TRAINING LOOP, driven by the chain schedule ----------------------------------
    # One flat loop over MAIN-LOOP VISIT INDEX replaces the old nested epoch/batch pair. At Arm A's
    # defaults the two are behaviourally identical -- visits 0..6785 as (ep 0, batch 0..6785),
    # step 6 -> 6792 -- and `tests/test_cds_chain_resume.py` pins that. What the flat form adds is
    # that a resumed link starts at visit (cumulative_step - probe_steps) BY CONSTRUCTION rather
    # than by a hand-written offset, which is where the off-by-six lived.
    resume_step = int(_resume["step"]) if _resume is not None else probe_steps
    plan = link_visit_plan(resume_step, total_steps, n_batches, EPOCHS, probe_steps)
    note("link_visit_plan", arm=arm_name, **plan)
    step = resume_step
    loss_trace = list(losses)
    stop = False
    for k in range(plan["first_visit"], plan["last_visit_exclusive"]):
        if mins() > train_cut_min:
            stop = True
            break
        ep, i = divmod(k, n_batches)
        sl = slice(i * bs, (i + 1) * bs)
        b, lb, at = ids[sl].to(dev), labels[sl].to(dev), attn[sl].to(dev)
        loss = peft_model(input_ids=b, attention_mask=at, labels=lb).loss
        loss.backward()
        opt.step()
        opt.zero_grad()
        step += 1
        if step % 50 == 0:
            loss_trace.append(round(float(loss.item()), 4))
            print("    step %d/%d  loss %.4f  (ep %d, batch %d, %.1f min)"
                  % (step, total_steps, float(loss.item()), ep, i, mins()), flush=True)

    # A SHORTFALL IS A FIRST-CLASS OUTCOME, not an absence. The whole reason the link target is a
    # cumulative step count is so a wall-clock cut is visible here instead of being reported as a
    # completed link with a smaller number.
    if step < total_steps:
        note("link_shortfall", arm=arm_name, reached_step=int(step), target_step=int(total_steps),
             short_by=int(total_steps - step), train_cut_min=round(train_cut_min, 1),
             spent_min=round(mins(), 1),
             consequence="the NEXT link must resume from reached_step, and the chain's final "
                         "cumulative total will fall short of the full schedule unless a link is "
                         "added -- do NOT read this link as complete")
        STATE.setdefault("link_shortfalls", []).append(
            {"arm": arm_name, "reached_step": int(step), "target_step": int(total_steps)})
    note("trained", arm=arm_name, steps_done=step, epochs_requested=EPOCHS,
         loss_first=loss_trace[0] if loss_trace else None,
         loss_last=loss_trace[-1] if loss_trace else None,
         loss_trace=loss_trace[-12:],
         teacher_forced_caveat="a TF loss drop is NOT evidence of frame capacity; the readout is "
                               "sampled output, because the failure mode is exposure bias")
    for rec in STATE.get("train_arms", []):
        if rec["arm"] == arm_name:
            rec["steps_done"] = step
    # CHECKPOINT BEFORE THE MERGE, and the order is correctness rather than taste:
    # `merge_and_unload()` folds the adapter INTO the base weights and returns that same object, so
    # after it there is no separable adapter left to checkpoint.
    if ck_out:
        save_chain_checkpoint(ck_out, peft_model, opt, step, arm_name, ctx_bp,
                              _corpus_digest, int(ids.shape[0]))
    peft_model.save_pretrained(adapter_dir)
    merged = peft_model.merge_and_unload()
    merged.save_pretrained(merged_dir)
    tok.save_pretrained(merged_dir)
    note("merged_saved", arm=arm_name, at=merged_dir, steps_done=step)
    return merged_dir


def _note_adapter_verified(label, at, at_step, digest, pinned, trainable, synthetic):
    """ONE call site for the adapter-verified note, shared by the real and the stub path.

    It exists because the stub path used to return BEFORE this note, so a dry-run could not reach
    it -- and the first version passed `step=`, which collides with `note(step, **kw)`'s own
    positional parameter. That TypeError killed glm-cds-scoreonly-a 1.5 minutes into a paid session
    after a green local run. Sharing the call means the dry-run executes the real argument list.
    """
    note("score_only_adapter_verified", label=label, at=at, at_step=int(at_step),
         digest=digest, pinned=pinned, trainable_params=int(trainable),
         SYNTHETIC_STUB_VALUES=bool(synthetic),
         why="the recorded step matches the declared duration point AND the weights hash to the "
             "digest pinned from the committed record, so this is the adapter that produced the "
             "published cells")


def step5_load_only(tok, model, dev, spec):
    """Load ONE saved adapter, verify it, merge it. No optimizer, no step, no training.

    This is deliberately the adapter-loading HALF of step5_train with nothing added: the same
    resolver, the same load_chain_checkpoint refusals (contract, corpus digest, arm, context), the
    same `is_trainable=True` load and the same _trainable_digest round-trip check. What it adds is
    one gate the chain links do not need -- the digest must also equal the digest PINNED from the
    record, which is what turns "an adapter loaded" into "THE adapter that produced the published
    numbers loaded".

    Nothing here advances a step, so nothing here can change the weights. That is the point: the
    cells this run scores must be drawn from the same fixed distribution as the published ones, or
    they cannot be pooled with them.
    """
    arm_name, ctx_bp = "cond", CONTEXT
    label = spec["label"]
    merged_dir = MERGED + "_score_" + label
    print("=== STEP 5 [score-only: %s]: load + verify + merge a SAVED adapter (step %d) ==="
          % (label, spec["expected_step"]), flush=True)
    if MAX_SEQ is None:
        raise SystemExit("REFUSE: MAX_SEQ is unset; see step5_train.")
    if STUB_MODEL:
        # THE DRY-RUN'S BOUNDARY HERE, and it is a boundary rather than a refusal on purpose. A stub
        # has no trained adapter on disk, so the real reload CANNOT be exercised locally -- but
        # refusing would also leave the scoring grid, the reconcile gate's plumbing, the verdict
        # keying and the per-seed arithmetic unrun, and those are the costliest paths to get wrong.
        # So the load is SKIPPED and loudly stamped; what covers the real reload is the digest gate
        # and the reconcile cells ON KAGGLE, which is recorded in dryrun_scope below.
        STATE["scoring_is_SYNTHETIC_DRYRUN"] = True
        STATE.setdefault("dryrun_coverage_gap", []).append(
            "score-only adapter reload for %r: a stub has no trained adapter, so neither the "
            "PeftModel load, the pinned-digest gate nor merge_and_unload ran. On Kaggle these are "
            "covered by the digest gate (seconds) and the reconcile cells (about 9 minutes), and a "
            "GREEN DRY-RUN IS NOT EVIDENCE THAT THE RELOAD WORKS." % label)
        note("score_only_adapter_SKIPPED_under_stub", label=label,
             expected_step=int(spec["expected_step"]), pinned=spec["digest"],
             VERDICT_IS_NOT_A_RESULT=True)
        # RUN THE REAL NOTE CALL WITH PLACEHOLDER VALUES. Returning before it is what made the
        # dry-run blind to a TypeError in its argument list -- `note(step, **kw)` takes `step`
        # positionally, so a `step=` keyword collided, and glm-cds-scoreonly-a died on that line
        # 1.5 minutes into a paid session after a GREEN local run. The values here are synthetic and
        # stamped so; the CALL SHAPE is the thing being exercised.
        _note_adapter_verified(label, "(stub)", int(spec["expected_step"]), "(stub)",
                               spec["digest"], 0, synthetic=True)
        return MERGED
    try:
        from peft import PeftModel
    except ImportError:
        raise SystemExit(
            "REFUSE: score-only needs peft to load a trained adapter. There is no fallback: an "
            "identity wrapper can stand in for ATTACHING a fresh LoRA but never for LOADING a "
            "trained one -- it would score an untrained module while reporting a scored checkpoint.")
    ck_in = resolve_resume_root(RESUME_FROM or "AUTO", arm_name,
                                expected_step=spec["expected_step"])
    _corpus_digest = (STATE.get("manifest") or {}).get("corpus_sha256", "")
    blob = load_chain_checkpoint(ck_in, _corpus_digest, arm_name, ctx_bp)
    if int(blob.get("step", -1)) != int(spec["expected_step"]):
        raise SystemExit(
            "REFUSE: checkpoint at %s records step %r, not the %d this arm is declared as. Scoring "
            "it would file one duration point's numbers under the other's label -- which is exactly "
            "the contrast this run exists to measure."
            % (ck_in, blob.get("step"), int(spec["expected_step"])))
    peft_model = PeftModel.from_pretrained(model, ck_in + "/adapter", is_trainable=True)
    trainable = sum(p.numel() for p in peft_model.parameters() if p.requires_grad)
    if not trainable:
        raise SystemExit("REFUSE: adapter loaded but nothing is trainable, so the LoRA weights are "
                         "not where _trainable_digest can see them and the gate below would hash an "
                         "empty set and pass vacuously.")
    got = _trainable_digest(peft_model)
    if got != blob.get("trainable_digest"):
        raise SystemExit(
            "REFUSE: adapter round-trip digest mismatch -- checkpoint says %r, reload gives %r."
            % (str(blob.get("trainable_digest"))[:16], got[:16]))
    if not got.startswith(spec["digest"]):
        raise SystemExit(
            "REFUSE: the reloaded adapter hashes to %s but this arm is PINNED to %s from the "
            "record. The weights are not the ones that produced the published numbers, so the "
            "fresh cells could not be pooled with them -- and a run that scored them anyway would "
            "report a larger n over two different instruments."
            % (got[:16], spec["digest"]))
    _note_adapter_verified(label, ck_in, int(blob["step"]), got[:16], spec["digest"],
                           int(trainable), synthetic=False)
    STATE.setdefault("score_only_arms", []).append(
        {"label": label, "resolved_from": ck_in, "step": int(blob["step"]),
         "trainable_digest": got[:16], "pinned_digest": spec["digest"],
         "merged": merged_dir, "trainable_params": int(trainable)})
    merged = peft_model.merge_and_unload()
    merged.save_pretrained(merged_dir)
    tok.save_pretrained(merged_dir)
    note("merged_saved", arm=label, at=merged_dir, steps_done=int(blob["step"]),
         trained_this_run=False)
    return merged_dir


def _stub_arm_result(label, natural_set, seed):
    """A CANNED result shaped like run_arm's, so steps 6 and 7 can be EXERCISED locally.

    This exists because the scoring half is the costliest place for a defect -- a failure there
    burns hours of remote quota instead of seconds -- and Step 4 edited BOTH step6_score (multi-arm
    merged_paths) and step7_verdict's inputs without either ever running. "A stub's samples are
    noise" is a reason not to trust the VERDICT; it is not a reason to leave the PLUMBING untested.

    The numbers are deterministic functions of (label, natural_set, seed) and are SYNTHETIC. They
    are chosen to drive step7 down its real branches -- five seeds, a model/null gap, and a control
    set that separates -- so the arithmetic, the keying and the frozen-bar comparison all execute.
    Any verdict computed from them is stamped SYNTHETIC and must never be read as a result.
    """
    base = {"base": 0.74, "finetuned": 0.52, "finetuned_bare_padmasked": 0.61}.get(label, 0.70)
    if natural_set == "cds_frameshift1":
        base += 0.18                      # the control must separate, or step7's branch never runs
    jitter = ((seed * 37) % 11) / 1000.0
    model = round(base + jitter, 4)
    return {"rc": 0, "SYNTHETIC_DRYRUN": True,
            "model": {m: model for m in ("codon", "kmer", "both")},
            "null": {m: round(0.60 + jitter, 4) for m in ("codon", "kmer", "both")},
            "uniform": {m: 0.99 for m in ("codon", "kmer", "both")}}


def run_arm(cli, label, model_path, device, natural_set, seed):
    """One falsifier invocation. Only model_path / natural_set / seed differ between arms."""
    if STUB_MODEL:
        print("  arm %s / %s / seed %d  [SYNTHETIC -- dry-run plumbing only]"
              % (label, natural_set, seed), flush=True)
        STATE["scoring_is_SYNTHETIC_DRYRUN"] = True
        return _stub_arm_result(label, natural_set, seed)
    outfile = OUT + "/arm_%s_%s_s%d.json" % (label, natural_set, seed)
    # A non-string device is REFUSED, never passed. argparse accepts a None in argv silently, and
    # downstream `.to(None)` is a no-op that leaves the model on CPU while device_report() still
    # prints the host GPU -- so the failure is invisible in the log and shows up only as an 8x
    # slowdown and a wrong number. Fail loudly at the one place every arm goes through.
    if not isinstance(device, str) or not device:
        raise SystemExit(
            "REFUSE: run_arm got device=%r for arm %s/%s/seed %d. argparse would accept it in argv "
            "and the model would silently stay on CPU (.to(None) is a no-op) while device_report() "
            "still printed the host GPU. Pass 'auto', 'cuda' or 'cpu'." % (device, label, natural_set, seed)
        )
    argv = ["--model", model_path, "--device", device, "--conditional",
            "--context", str(CONTEXT), "--natural-set", natural_set,
            "--n", str(N_GEN), "--length", str(LENGTH),
            "--limit-natural", str(LIMIT_NATURAL), "--modes", MODES,
            "--markov-order", "3", "--bins", str(BINS), "--seed", str(seed),
            "--cache-dir", HF, "--out", outfile]
    print("  arm %s / %s / seed %d" % (label, natural_set, seed), flush=True)
    rc = cli.main(argv)
    got = {"rc": rc}
    try:
        d = json.load(io.open(outfile, encoding="utf-8"))
    except Exception as exc:
        got["error"] = repr(exc)[:200]
        return got
    for r in d.get("results", []):
        cand = r.get("candidate", "")
        key = None
        if cand.startswith("hf:") or "GENER" in cand or "merged" in cand:
            key = "model"
        elif cand == "markov-k3":
            key = "null"
        elif "uniform" in cand:
            key = "uniform"
        if key:
            got.setdefault(key, {})[r["feature_mode"]] = \
                r.get("distinguishability_auroc_LOWER_IS_BETTER")
    return got


def cell_from_arm_file(d, mode):
    """-> {"model","null","ceiling"} for ONE feature mode of a raw arm file's parsed JSON. PURE.

    The model candidate is identified BY EXCLUSION, exactly as scripts/build_cds_grid_from_arms.py
    does, because its name carries the checkpoint path and cannot be matched by name. Anything but
    exactly one such candidate is refused rather than guessed at -- a mis-identified candidate would
    compare the Markov null against a pinned model number and report a reconcile failure whose
    diagnosis points at the adapter instead of at the parse.
    """
    cands, out = [], {}
    for e in d.get("results", []):
        if e.get("feature_mode") != mode:
            continue
        cand = e.get("candidate")
        auroc = e.get("distinguishability_auroc_LOWER_IS_BETTER")
        if cand == "markov-k3":
            out["null"] = auroc
        elif cand == "uniform":
            pass
        else:
            cands.append((cand, auroc))
        out["ceiling"] = e.get("control_self_natural_vs_natural_max")
    if len(cands) != 1:
        raise SystemExit("REFUSE: mode %r has %d model candidates (%r); exactly one is required."
                         % (mode, len(cands), [c for c, _ in cands]))
    out["model"] = cands[0][1]
    for f in ("model", "null", "ceiling"):
        if out.get(f) is None:
            raise SystemExit("REFUSE: mode %r is missing %r in the raw arm file." % (mode, f))
    return out


def _reconcile_gate(cli, arm_paths, device):
    """Score the pinned cells FIRST and REFUSE unless they reproduce the committed record.

    WHY BEFORE ANYTHING ELSE. This run reloads a SAVED adapter and re-merges it, where the runs that
    produced the published numbers merged in-session. The local stub dry-run is STRUCTURALLY blind
    to that difference -- a stub has no trained adapter to load -- so this is the only cover the
    real reload gets, and a reload that silently loaded the wrong weights would otherwise surface as
    45 seeds of confidently wrong numbers.

    WHY IT IS AN EXACT CHECK AND NOT A TOLERANT ONE. Scoring is bit-deterministic given the seed:
    the untrained base arm returned identical percent-closed at every seed across three independent
    sessions. So the expected answer is the published number itself, and a tolerance exists only to
    absorb float serialisation, not disagreement.

    A MISS IS NOT A LICENCE TO WIDEN THE TOLERANCE (bar AMENDMENT_12). It means the reload is not
    the same instrument as the record, so the published seeds may not be pooled with the fresh ones.
    The run refuses and prints every delta rather than spending the budget.
    """
    specs = parse_reconcile(RECONCILE)
    if not specs:
        return True
    print("=== RECONCILE GATE: %d pinned cell(s) before any fresh seed ===" % len(specs), flush=True)
    tol, rows, bad = 1e-6, [], []
    for sp in specs:
        path = arm_paths.get(sp["label"])
        if path is None:
            raise SystemExit("REFUSE: reconcile names arm %r, which this run does not score (%s). "
                             "A gate that silently skips its own cell verifies nothing."
                             % (sp["label"], ", ".join(sorted(arm_paths))))
        outfile = OUT + "/arm_%s_%s_s%d.json" % (sp["label"], "cds", sp["seed"])
        run_arm(cli, sp["label"], path, device, "cds", sp["seed"])
        if STUB_MODEL:
            note("reconcile_SKIPPED_under_stub", label=sp["label"], seed=sp["seed"],
                 why="run_arm returns a canned result under the stub, so comparing it to the "
                     "committed record would compare the record against _stub_arm_result",
                 VERDICT_IS_NOT_A_RESULT=True)
            continue
        try:
            got = cell_from_arm_file(json.load(io.open(outfile, encoding="utf-8")), PRIMARY_MODE)
        except SystemExit:
            raise
        except Exception as exc:
            raise SystemExit("REFUSE: reconcile cell %s/s%d produced no readable output (%r)."
                             % (sp["label"], sp["seed"], exc))
        deltas = {f: round(float(got[f]) - float(sp[f]), 9) for f in ("model", "null", "ceiling")}
        ok = all(abs(v) <= tol for v in deltas.values())
        rows.append({"label": sp["label"], "seed": sp["seed"], "mode": PRIMARY_MODE,
                     "expected": {f: sp[f] for f in ("model", "null", "ceiling")},
                     "observed": {f: got[f] for f in ("model", "null", "ceiling")},
                     "delta": deltas, "within_tolerance": ok})
        note("reconcile_cell", label=sp["label"], seed=sp["seed"], within_tolerance=ok,
             expected={f: sp[f] for f in ("model", "null", "ceiling")},
             observed={f: got[f] for f in ("model", "null", "ceiling")}, delta=deltas)
        if not ok:
            bad.append("%s/s%d %s" % (sp["label"], sp["seed"], deltas))
    STATE["reconcile"] = {"tolerance": tol, "cells": rows, "all_reproduced": not bad,
                          "what_a_miss_means": "the reload is NOT the same instrument as the "
                                               "committed record; the published seeds may not be "
                                               "pooled with the fresh ones (bar AMENDMENT_12)"}
    if bad:
        note("reconcile_FAILED", cells=bad,
             consequence="refusing BEFORE the fresh seeds; widening the tolerance is not the fix")
        # RAISE, DO NOT RETURN FALSE. Returning merely made step6_score return, after which main()
        # went on to step7_verdict() and set STATE["status"] = "COMPLETE" -- overwriting the REFUSED
        # this gate had just written, and filing a run whose reconcile FAILED as a completed one.
        # SystemExit is what main()'s own handler turns into a recorded refusal, so the refusal
        # survives to the artifact instead of being the last thing overwritten.
        raise SystemExit("reconcile gate failed on %d cell(s): %s. The reloaded adapter does not "
                         "reproduce the committed record, so the fresh seeds would be a different "
                         "instrument. Widening the tolerance is NOT the fix -- diagnose which of "
                         "model / null / ceiling moved." % (len(bad), "; ".join(bad)))
    if not rows:
        # A CHECK THAT PASSED WHILE EXAMINING NOTHING IS VACUOUS, and saying "passed" here is the
        # exact costume this repo's own rule gate exists to strip off. It happens only under the
        # stub (every cell is skipped because run_arm returns a canned result), and on Kaggle rows
        # is never empty when specs is not -- but the NOTE would be read by someone holding a stub
        # artifact, so it must say what actually happened.
        # STATE IS DOWNGRADED BEFORE THE BRANCH, NOT AFTER IT. `STATE["reconcile"]` is built
        # above with `"all_reproduced": not bad`, which is True whenever nothing FAILED -- and
        # with no cell compared, nothing can fail. Setting None only on the stub path left the
        # refusal shipping all_reproduced=True beside an empty `cells` list: a refused artifact
        # wearing the pass costume this whole branch exists to strip off. The committed gate
        # records key off this note's ABSENCE as evidence the gate examined something, so both
        # arms must emit it.
        STATE["reconcile"]["all_reproduced"] = None
        STATE["reconcile"]["VACUOUS"] = (
            "%d cell(s) were declared and NONE was compared, so this gate verified nothing. Under "
            "the stub that is expected; anywhere else it now REFUSES." % len(specs))
        if not STUB_MODEL:
            # THE COMMENT ABOVE SAID "anywhere else it is a defect" WHILE RETURNING True, so the
            # one shape it named as a defect was the one shape it did not refuse. Off-stub this is
            # unreachable BY CONSTRUCTION -- the only `continue` that leaves a cell out of `rows`
            # is gated on STUB_MODEL, and every other path either appends a row or raises -- so
            # this arm is a defensive assertion, not a live branch. It is a RAISE for the reason
            # reconcile_FAILED is: returning lets main() reach step7_verdict() and stamp COMPLETE
            # over the refusal. Unreachable is why it is cheap, not why it can be skipped.
            note("reconcile_VACUOUS", declared=len(specs), compared=0, under_stub=False,
                 why="no cell was compared, so nothing was verified -- this is NOT a pass")
            raise SystemExit("REFUSE: reconcile declared %d cell(s) and compared NONE outside the "
                             "stub, so the gate verified nothing while reporting a pass. Every "
                             "skip path is stub-gated, so reaching this means a cell was dropped "
                             "silently -- diagnose that, do not relax this." % len(specs))
        # `under_stub` is a LITERAL in each arm, not a read of the flag: inside the branch the
        # value is already decided, and a `bool(STUB_MODEL)` folded into a call argument is the
        # third shape test_every_read_of_the_stub_flag_is_an_if_test forbids -- a read that looks
        # like a gate without being one. That test's own non-vacuity fixture smuggles this exact
        # shape into a note() call to prove the check catches it, and this line was that shape.
        note("reconcile_VACUOUS", declared=len(specs), compared=0, under_stub=True,
             why="no cell was compared, so nothing was verified -- this is NOT a pass")
        return True
    note("reconcile_passed", n_cells=len(rows), tolerance=tol,
         why="the reloaded adapters reproduce the committed cells exactly, so the fresh seeds are "
             "drawn from the same instrument and pool with the published ones")
    return True


def step6_score(cli, merged_paths, device):
    """base and every trained arm, each against the real CDS set and the frame-shift control.

    `merged_paths` maps score label -> merged model path. A plain string is accepted and means the
    single conditioned arm, so the previous call shape still works.

    THE PRIMARY ARM KEEPS THE LABEL "finetuned" DELIBERATELY. step7_verdict grades
    `summary["finetuned/cds"]` against the FROZEN pre-registered bar; the control arm is recorded
    under its own label and therefore adds evidence without re-grading a frozen bar, which would be
    an authority call rather than an implementation detail.
    """
    print("=== STEP 6: scoring grid (flushed after every arm) ===", flush=True)
    if isinstance(merged_paths, str):
        merged_paths = {"finetuned": merged_paths}
    arms = [("base", "auto")] + [(k, v) for k, v in merged_paths.items()]
    if SCORE_ONLY:
        # A SCORE-ONLY RUN DOES NOT RE-SCORE `base`. It is dropped rather than kept-and-ignored
        # because base reproduces BIT-IDENTICALLY across every run measured so far (sd = 0.0000 at
        # all five published seeds, three independent sessions), so its cells are a permanent asset
        # that can be bought in any later session and pooled by seed. Spending a third of this
        # budget re-deriving numbers that are already exact would cost 50 percent more cells and
        # buy nothing. The base arm at the fresh seeds stays DECLARED as a follow-on.
        if SCORE_BASE:
            # THE FOLLOW-ON ARM THIS COMMENT NAMED IS NOW THE JOB. Keeping base is not a relaxation
            # of the drop rule above -- it is that rule's own stated exception, reached once the
            # duration contrast cleared and the open question became whether EITHER checkpoint beats
            # no training. base keeps its reconcile pin like any other arm (`base|cds|11` is
            # byte-equal across two committed grids), so the instrument is checked, not assumed.
            note("base_arm_KEPT_by_request", why="CDS_SCORE_BASE=1; the duration contrast compares "
                 "two checkpoints and cannot say whether either beats no training, which is what "
                 "this arm measures", arms=[k for k, _ in arms])
        else:
            arms = [(k, v) for k, v in merged_paths.items()]
            note("base_arm_dropped_by_design", why="score-only re-scores saved adapters; base is "
                 "bit-reproducible and is a declared follow-on arm, not a dropped one",
                 arms=[k for k, _ in arms])
    # Raises on a miss; main()'s handler records the refusal. Nothing to branch on.
    _reconcile_gate(cli, dict(arms), device)
    # THE EXPECTED GRID, declared BEFORE scoring starts, so a short run is detectable rather than
    # merely shorter. The budget cut below `return`s normally, so without this the kernel would set
    # status COMPLETE on a run that scored base and cond and dropped the CONTROL arm entirely --
    # and the control is scored LAST, so it is exactly what a cut removes. An unattributable
    # two-arm contrast reported as complete is the failure this guard exists for.
    # SEED-MAJOR ORDER, and this is the load-bearing choice rather than a style preference.
    # Arm-major order scores base, then cond, then the control -- so a budget cut deletes the
    # CONTROL ARM ENTIRELY and the run loses the one thing Step 4 added. Seed-major completes every
    # arm at seed 7 before any arm reaches seed 11, so a cut costs SEEDS (less statistical power,
    # evenly) instead of an ARM (no contrast at all). Degrade the power, never the design.
    expected = [(lab, ns, sd) for sd in SEEDS
                for lab, _ in arms for ns in SCORE_SETS]
    STATE["scoring_expected"] = {"n_cells": len(expected),
                                 "arms": [lab for lab, _ in arms]}
    done_cells = set()
    _cell_minutes = []
    for seed in SEEDS:
        for label, path in arms:
            for natural_set in SCORE_SETS:
                if mins() > TIME_BUDGET_MIN:
                    missed = [c for c in expected if c not in done_cells]
                    missed_arms = sorted({c[0] for c in missed})
                    STATE["scoring_incomplete"] = {
                        "at_min": round(mins(), 1),
                        "n_expected": len(expected), "n_scored": len(done_cells),
                        "n_missed": len(missed), "arms_affected": missed_arms,
                        "consequence": "this run cannot support an arm-to-arm comparison for the "
                                       "affected arms; status must NOT read COMPLETE",
                    }
                    note("scoring_cut_by_budget", at_min=round(mins(), 1),
                         n_scored=len(done_cells), n_missed=len(missed),
                         arms_affected=missed_arms)
                    return
                _c0 = mins()
                try:
                    got = run_arm(cli, label, path, device, natural_set, seed)
                except Exception as exc:
                    got = {"error": repr(exc)[:300], "traceback": traceback.format_exc()[-800:]}
                STATE["arms"].append({"arm": label, "natural_set": natural_set,
                                      "seed": seed, "result": got})
                _cell_minutes.append(round(mins() - _c0, 2))
                STATE["scoring_cell_minutes"] = {
                    "per_cell": _cell_minutes,
                    "median": sorted(_cell_minutes)[len(_cell_minutes) // 2],
                    "why_recorded": "nothing in this repo had ever measured what a scoring cell "
                                    "costs, so the two-arm budget projection rested on an UPPER "
                                    "bound inferred from the comparator's rate-gate allowance. "
                                    "These numbers replace that inference with a measurement.",
                }
                done_cells.add((label, natural_set, seed))
                note("arm_done", arm=label, natural_set=natural_set, seed=seed,
                     model=(got.get("model") or {}).get(PRIMARY_MODE),
                     null=(got.get("null") or {}).get(PRIMARY_MODE))


def step7_verdict():
    """Grade against the frozen bar. Per-seed PAIRED deltas against the seed-matched null."""
    print("=== STEP 7: verdict ===", flush=True)
    by = {}
    for a in STATE["arms"]:
        m = (a["result"].get("model") or {}).get(PRIMARY_MODE)
        n = (a["result"].get("null") or {}).get(PRIMARY_MODE)
        if m is None or n is None:
            continue
        by.setdefault((a["arm"], a["natural_set"]), []).append(
            {"seed": a["seed"], "model": m, "null": n, "gap": m - n})

    summary = {}
    for key, rows in sorted(by.items()):
        gaps = [r["gap"] for r in rows]
        mean = sum(gaps) / len(gaps)
        spread = (max(gaps) - min(gaps)) if len(gaps) > 1 else None
        summary["%s/%s" % key] = {
            "n_seeds": len(gaps), "per_seed_gap": [round(g, 4) for g in gaps],
            "mean_gap": round(mean, 4),
            "spread": None if spread is None else round(spread, 4),
            "n_seeds_model_beats_null": sum(1 for g in gaps if g <= 0.0),
            "note": "gap = model minus its OWN seed-matched null; LOWER IS BETTER, <= 0 means the "
                    "model is at least as good as the chain on that seed",
        }
    STATE["summary"] = summary

    ft_real = summary.get("finetuned/cds")
    ft_ctrl = summary.get("finetuned/cds_frameshift1")
    if not ft_real or ft_real["n_seeds"] < 5:
        verdict = "INDETERMINATE_UNDERPOWERED"
        why = "fewer than 5 seeds completed on the fine-tuned real-CDS arm"
    else:
        majority = ft_real["n_seeds_model_beats_null"] > ft_real["n_seeds"] / 2.0
        control_separates = bool(
            ft_ctrl and ft_ctrl["mean_gap"] > ft_real["mean_gap"]
            and (ft_real["spread"] is None
                 or (ft_ctrl["mean_gap"] - ft_real["mean_gap"]) > ft_real["spread"])
        )
        narrowed = ft_real["mean_gap"] < PROMOTER_ARM_GAP * 0.5
        if majority and control_separates:
            verdict = "FRAME_CAPACITY_DEMONSTRATED"
            why = "majority of seeds at or better than the seed-matched null AND the frame-shift control separates by more than the per-seed spread"
        elif narrowed and control_separates:
            verdict = "PARTIAL_FRAME_SIGNAL"
            why = "gap narrowed materially from the promoter arm's %.5f and the control separates, but the null is not beaten" % PROMOTER_ARM_GAP
        else:
            verdict = "NO_FRAME_CAPACITY"
            why = ("gap did not narrow materially, or it narrowed while the frame-shift control did "
                   "NOT separate -- in which case any apparent gain is composition, not frame")
    STATE["verdict"] = verdict
    STATE["verdict_why"] = why
    STATE["verdict_inputs"] = {"primary_mode": PRIMARY_MODE,
                               "promoter_arm_gap": PROMOTER_ARM_GAP,
                               "finetuned_real": ft_real, "finetuned_control": ft_ctrl}
    STATE["honest_limits"] = [
        "kmer and both are reported but are frame-INSENSITIVE and artifact-SENSITIVE, NOT "
        "frame-blind: measured, they score HIGHER on a frame-PRESERVING rotate-by-3 than on a "
        "frame-breaking rotate-by-1 (kmer 0.9715 vs 0.8561, both 0.9042 vs 0.8294, 3 of 3 "
        "genomes), so their separation is the rotation artifact rather than frame. codon responds "
        "to frame and only frame, which is why it is the primary readout. "
        "wiki/glm_cds_capacity_mode_audit_2026-12-08.json.",
        "A miss does not separate 'frame is not learnable here' from 'not enough data' -- 18 "
        "species is small for a 1.2B model.",
        "The eval genome is held out at the strain level, not the species level.",
        "Under R6 a different r/lr/epoch setting is a NEW ARM to declare, never a re-read of this one.",
    ]
    if LINK_TARGET_STEPS or RESUME_FROM or CHECKPOINT_OUT:
        # A CHAIN LINK'S VERDICT IS NOT ARM B'S ANSWER, and the two are easy to confuse because
        # this one is computed in-kernel and printed in the log. Three reasons it cannot be read
        # as the duration verdict, all structural:
        #   * it grades the CDS-CAPACITY bar (frame capacity vs the seed-matched null), not the
        #     duration contrast, which is a PAIRED comparison BETWEEN links and cannot be computed
        #     inside any single one of them;
        #   * its `spread` is max-minus-min, which Arm B's own bar rejects as anti-monotone in n --
        #     Arm A's grade stands on it only because it was frozen there;
        #   * `finetuned_shuffled_slice` appears in `summary` and is NOT graded here at all; the
        #     coverage control is read against the equivalence bound in the Arm B bar.
        STATE["VERDICT_IS_NOT_THE_ARM_B_VERDICT"] = {
            "this_verdict_grades": "the CDS-capacity bar (frame capacity against the seed-matched "
                                   "null) for the arms THIS link trained",
            "arm_B_is_graded": "across links, against wiki/glm_cds_cond_arm_b_bar_2026-12-13.json "
                               "and its amendments, from the per-seed cells in `arms`",
            "spread_here_is": "max-minus-min, which the Arm B bar replaces with sd/sqrt(5)",
            "the_coverage_control_is_scored_not_graded_here": "finetuned_shuffled_slice",
        }
    note("verdict", verdict=verdict, why=why[:200],
         is_arm_B_verdict=not bool(LINK_TARGET_STEPS or RESUME_FROM or CHECKPOINT_OUT))


def main():
    try:
        src = step0_find_input()
        unpack()
        cli, corpus_mod = step1_imports()
        step2_eval_reference(src)
        seqs = step3_corpus(src, corpus_mod)
        merged_paths = {}
        # TWO-ARM BUDGET PROJECTION, recorded between arms -- deliberately NOT a refusal.
        #
        # The rate gate inside step5_train is PER-ARM and knows nothing about how many arms follow,
        # so with STEP_CAP binding (6792 < 17826) it passes twice over without ever asking whether
        # the 30-cell scoring grid still fits. The budget arithmetic is genuinely tight and it is
        # worth stating exactly, because it is derived from the comparator's own log rather than
        # guessed: glm-cds-capacity-v1's gate capped training at 193.5 min (6792 steps x 1.709
        # s/step), leaving 236.5 min of its 430 min budget, and it COMPLETED a 20-cell grid in that
        # -- so a cell costs AT MOST 11.8 min. Scaled to 30 cells that is <= 355 min, and with two
        # arms at 41.0 min each (0.3618 s/step under longest-padding) the worst case is ~437 min
        # against 430.
        #
        # That bound is an UPPER bound, not a measurement -- nothing records what a cell ACTUALLY
        # costs, and the comparator may have finished early. Refusing on a worst case would block
        # work that very likely fits. So the projection is RECORDED, the grid is reordered below so
        # a cut degrades gracefully, and the completeness guard in step6_score catches a real
        # shortfall. The first real run MEASURES the per-cell cost and ends the guessing.
        # NOT None. MEASURED DEFECT 2026-12-19, and it cost a 2.36 h run its meaning.
        # `dev` used to start at None and is assigned ONLY inside the score-only adapter loop
        # (`tok, model, dev = step4_model()`). A base-ONLY run has zero adapters, so that loop never
        # ran, None reached run_arm, and `--device None` went into argv. argparse ACCEPTS a None in
        # argv without error (verified), so a.device became None; HFGenerator then skipped its
        # `if dev == "auto"` GPU-selection branch because None != "auto", and `.to(None)` is a
        # PyTorch NO-OP (verified), leaving the model on CPU where from_pretrained put it. Worse,
        # recommended_dtype(None) returns float16 on a T4 (None != "cpu", CC 7.5 >= 7.0), so the run
        # was fp16 EMULATED ON CPU -- which generate.py's own docstring calls slower than fp32.
        # Symptoms, all explained at once: generation at 17.4 s/seq against 2.0-2.2 everywhere else,
        # a model score of 0.97500 against the chain-shaped 0.95710, exact run-to-run reproduction
        # (CPU is deterministic), and null + ceiling untouched (neither touches the neural model).
        # device_report() kept printing "Tesla T4" throughout because it reports the HOST, not the
        # placement -- which is why the log looked clean. "auto" lets HFGenerator select cuda and
        # keep its VRAM guard; run_arm now also REFUSES a non-string device so this cannot recur
        # silently.
        dev = "auto"
        if SCORE_ONLY:
            # THE SCORE-ONLY ARM BUILD. One fresh base model per adapter, for the same correctness
            # reason the training loop reloads one per arm: merge_and_unload folds the adapter INTO
            # the base weights and returns that same object, so reusing it would merge the second
            # adapter on top of the first and silently score l3-on-top-of-l1 as if it were l3.
            _specs = parse_score_adapters(SCORE_ADAPTERS, allow_empty=SCORE_BASE)
            STATE["score_only"] = {
                "declared": [{"label": s["label"], "expected_step": s["expected_step"],
                              "pinned_digest": s["digest"]} for s in _specs],
                "trains_nothing": True,
                "why": "the Arm B duration contrast was INDETERMINATE_UNDERPOWERED at 5 scoring "
                       "seeds; the variance is in the scoring, not the training, so the repair is "
                       "more seeds on the SAME saved adapters and needs no GPU training",
                # DERIVED, never a literal: this block used to hardcode "the SAME two adapters"
                # and forbid "a third duration point". The l2b run declared and verified THREE,
                # so its artifact claimed to be about two while forbidding the very point it
                # measured. Writing "three" would be the same defect at the next N.
                "what_this_run_is_evidence_for": (
                    "the duration contrast at a larger scoring n, on the %d adapter(s) the chain "
                    "already produced (%s)"
                    % (len(_specs), ", ".join(s["label"] for s in _specs))),
                "n_adapters_declared": len(_specs),
                "what_it_must_NOT_be_read_as": (
                    "a new training run, a duration point beyond the %d declared here, or any "
                    "evidence about retraining variance" % len(_specs)),
            }
            # +1 arm when base is kept, or the declared cell count understates the run and the
            # short-run detector compares against a number smaller than the grid it will build.
            _n_arms = len(_specs) + (1 if SCORE_BASE else 0)
            note("score_only_mode", n_adapters=len(_specs), score_base=SCORE_BASE,
                 n_arms=_n_arms, seeds=SEEDS, sets=list(SCORE_SETS),
                 expected_cells=_n_arms * len(SEEDS) * len(SCORE_SETS))
            for _spec in _specs:
                tok, model, dev = step4_model()
                merged_paths[_spec["label"]] = step5_load_only(tok, model, dev, _spec)
                del model
                import gc as _gc
                _gc.collect()
                try:
                    import torch as _torch
                    if _torch.cuda.is_available():
                        _torch.cuda.empty_cache()
                        note("vram_after_score_only_arm", arm=_spec["label"],
                             allocated_gb=round(_torch.cuda.memory_allocated() / 1e9, 3),
                             reserved_gb=round(_torch.cuda.memory_reserved() / 1e9, 3))
                except Exception as _exc:
                    note("vram_probe_failed", arm=_spec["label"], error=repr(_exc),
                         impact="the free() may not have run; an OOM on the next load is the "
                                "symptom to look for")
        _arm_minutes = []
        for _arm in TRAIN_ARMS:
            if _arm_minutes:
                _spent, _next = mins(), max(_arm_minutes)
                note("two_arm_budget_projection", spent_min=round(_spent, 1),
                     next_arm_min=round(_next, 1), budget_min=TIME_BUDGET_MIN,
                     left_for_scoring_min=round(TIME_BUDGET_MIN - _spent - _next, 1),
                     upper_bound_needed_min=SCORING_RESERVE_UPPER_MIN,
                     basis="<= 11.8 min/cell, bounded from glm-cds-capacity-v1's own rate-gate "
                           "allowance; an UPPER bound, never measured directly",
                     fits_under_the_upper_bound=bool(
                         TIME_BUDGET_MIN - _spent - _next >= SCORING_RESERVE_UPPER_MIN))
            _t0 = mins()
            # A FRESH BASE MODEL PER ARM, and this is correctness rather than hygiene.
            # `peft_model.merge_and_unload()` folds the adapter INTO the base weights and returns
            # that same object, so reusing it would start the second arm from the FIRST arm's
            # trained weights -- the control would silently measure cond-then-bare instead of bare,
            # and nothing downstream could see it. The weights are cached after the first load, so
            # the cost is a local disk read.
            tok, model, dev = step4_model()
            merged_paths[_arm["score_label"]] = step5_train(tok, model, dev, seqs, arm=_arm)
            _arm_minutes.append(mins() - _t0)
            del model
            # THE VRAM HANDOFF BETWEEN ARMS -- and the dry-run is STRUCTURALLY BLIND to it, which
            # is why this is not hygiene. A stub model has no CUDA footprint, so a GREEN dry-run
            # says nothing whatever about whether arm 1's weights are gone before arm 2 loads its
            # own. Two measured facts make it load-bearing. (1) The sizing probe OOM'd at batch
            # size 4 reporting "14.54 GiB already in use" of 14.56 GiB, so ONE arm already sits
            # near the ceiling and a retained second copy (1.2B params x fp32 = 4.8 GB) cannot fit
            # beside it. (2) `del` drops a NAME, not an object: a PEFT wrapper holds parent
            # back-references, so the modules sit in a reference CYCLE that plain refcounting
            # never collects -- only the cycle collector does. Untreated, the failure mode is an
            # OOM roughly 45 minutes into a remote run, which costs a BURNED SLUG rather than a
            # retry, because a Kaggle slug is never re-pushed.
            #
            # The note is the point as much as the free() is: nothing in this project has ever
            # MEASURED the inter-arm footprint, so the first real run ends the guessing instead of
            # leaving a defensive two-liner that may be protecting against nothing.
            import gc as _gc
            _gc.collect()
            try:
                import torch as _torch
                if _torch.cuda.is_available():
                    _torch.cuda.empty_cache()
                    note("vram_after_arm", arm=_arm["score_label"],
                         allocated_gb=round(_torch.cuda.memory_allocated() / 1e9, 3),
                         reserved_gb=round(_torch.cuda.memory_reserved() / 1e9, 3),
                         why="a non-trivial allocated_gb here means the previous arm did NOT free; "
                             "that is the OOM this guard exists to prevent, measured rather than "
                             "assumed")
            except Exception as _exc:
                # RECORDED, never silently passed. A diagnostic must not break the run, but a bare
                # `except: pass` is the exact shape that hid a dropped variant in this repo's smoke
                # runner, so the failure is written down where the artifact can show it.
                note("vram_probe_failed", arm=_arm["score_label"], error=repr(_exc),
                     impact="the free() may not have run; training continues and an OOM on the "
                            "next arm is the symptom to look for")
        if SCORE_ONLY:
            STATE["trained_nothing_by_design"] = {
                "why": "CDS_SCORE_ONLY=1; every arm came from a saved, digest-verified adapter",
                "what_it_must_NOT_be_read_as": "a training failure -- train_arms is empty BY "
                                               "DESIGN and score_only_arms carries the provenance",
            }
        STATE["arm_comparability"] = ARM_COMPARABILITY
        if STUB_MODEL:
            # THE DRY-RUN'S COVERAGE BOUNDARY, stated rather than implied -- and it now INCLUDES the
            # scoring plumbing. run_arm returns a canned, deterministic, SYNTHETIC result under the
            # stub, so step6_score's grid order and completeness manifest and step7_verdict's
            # keying, per-seed arithmetic and frozen-bar comparison all EXECUTE. What a stub cannot
            # supply is a trustworthy NUMBER; that is a reason to distrust the verdict, not a reason
            # to leave the code path unrun, and this is the costliest path to get wrong.
            STATE["dryrun_scope"] = {
                "covered_steps": "0-7 (input mount, payload unpack, imports, eval reference, "
                                 "corpus build, manifest geometry, frame rail, tokenization, BOS, "
                                 "loss masking, training loop, save/merge, scoring grid order + "
                                 "completeness manifest, verdict keying + arithmetic)",
                "NOT_covered": "the real falsifier invocation inside run_arm (sampling from the "
                               "model and scoring distinguishability), and the peft dispatch guard "
                               "when peft is absent locally.",
                "every_scoring_number_is_SYNTHETIC": "the verdict this run computes is stamped "
                                                     "SYNTHETIC_DRYRUN and is a test of the "
                                                     "arithmetic, never a result.",
                "what_a_green_dryrun_does_NOT_mean": "it does not mean the arm will produce a "
                                                     "correct verdict; it means the kernel runs end "
                                                     "to end without dying on plumbing.",
            }
        if SCORE_ONLY:
            # step7_verdict grades `summary["finetuned/cds"]` against the FROZEN Arm A bar. A
            # score-only run labels its arms by DURATION POINT (l1_6792 / l3_88287), so that label
            # is absent and the verdict reads INDETERMINATE_UNDERPOWERED for a purely mechanical
            # reason. Saying so here is the point: "the bar's primary arm is not in this grid" and
            # "the duration contrast is underpowered" print the same words and mean opposite
            # things, and the second is the sentence this entire run exists to stop being true.
            STATE["VERDICT_IS_NOT_THIS_RUNS_RESULT"] = {
                "why": "this grid carries no arm labelled `finetuned`, which is what step7_verdict "
                       "grades; its INDETERMINATE_UNDERPOWERED is about that absence, not about "
                       "the duration contrast",
                "where_the_result_actually_comes_from": "scripts/build_cds_grid_from_arms.py over "
                       "this run's raw arm_*.json files, then "
                       "scripts/grade_cds_duration_nway.py --fresh <grid> under bar AMENDMENT_12",
                "do_NOT_quote": "the verdict field of this artifact as the Arm B duration verdict",
            }
        if LINK_SCORE == "none":
            # A TRAINING-ONLY MIDDLE LINK. Stated in the artifact rather than inferred from an empty
            # `arms` list, because "scored nothing by design" and "the scoring grid died" produce
            # the same absence and have opposite consequences.
            STATE["scoring_skipped_by_design"] = {
                "why": "LINK_SCORE=none; this link exists to advance optimizer steps only",
                "what_this_link_is_evidence_for": "the step count and the checkpoint it wrote, "
                                                  "nothing else",
                "what_it_must_NOT_be_read_as": "a scoring failure, and not as any Arm B number",
            }
            print("=== scoring SKIPPED by design (LINK_SCORE=none) ===", flush=True)
            STATE["status"] = "COMPLETE"
            return
        step6_score(cli, merged_paths, dev)
        step7_verdict()
        if STATE.get("scoring_is_SYNTHETIC_DRYRUN"):
            STATE["verdict"] = "SYNTHETIC_DRYRUN:" + str(STATE.get("verdict"))
            STATE["VERDICT_IS_NOT_A_RESULT"] = (
                "every scoring number in this run came from _stub_arm_result. The verdict exercises "
                "the arithmetic and the keying; it measures NOTHING about the model.")
            print("=== VERDICT ABOVE IS SYNTHETIC (dry-run plumbing only) ===", flush=True)
        if STATE.get("scoring_incomplete"):
            # A short grid is not a complete run. Saying so here is what keeps a dropped control
            # arm from being read as evidence; the scored cells are still recorded and usable.
            STATE["status"] = "INCOMPLETE_SCORING"
            print("=== INCOMPLETE: scoring grid cut by budget; see scoring_incomplete ===",
                  flush=True)
            return
        STATE["status"] = "COMPLETE"
    except SystemExit as exc:
        STATE["status"] = "REFUSED"
        STATE["refusal"] = str(exc)
        print("REFUSED: %s" % (exc,), flush=True)
    except Exception:
        STATE["status"] = "ERROR"
        STATE["traceback"] = traceback.format_exc()[-4000:]
        print(traceback.format_exc(), flush=True)
    finally:
        STATE["wall_minutes"] = round(mins(), 2)
        flush()
        print("=== %s in %.1f min ===" % (STATE["status"], mins()), flush=True)


if __name__ == "__main__":
    main()
