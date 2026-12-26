"""Assemble the self-contained CDS-capacity Kaggle kernel.

DIFFERENT FROM ITS SIBLING ON PURPOSE. `build_glm_finetune_kernel.py` holds its kernel body in a raw
triple-quoted string inside the builder, and that cost two Kaggle sessions on 2026-10-31: a literal
newline inside a `print("...")` is legal *in the builder* and an unterminated string literal *in the
emitted file*, so the builder parsed, the kernel did not, and Kaggle reported ERROR with an empty
failureMessage and zero output files -- indistinguishable from an infrastructure fault.

Here the body is a real file (`cds_capacity_kernel_template.py`) that Python parses directly, so the
whole class of error is gone rather than guarded. The `ast.parse` check on the EMITTED artifact is
kept anyway, because checking the artifact rather than its generator is the actual lesson.
"""
from __future__ import annotations

import argparse
import ast
import base64
import gzip
import io
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TEMPLATE = Path(__file__).resolve().parent / "cds_capacity_kernel_template.py"
OUT_NAME = "glm_cds_capacity_kernel.py"

#: Every module the kernel imports, directly or through `dna_decode.glm.__init__`. This list is the
#: one proven to import on Kaggle by the committed promoter kernel; the window-split script and its
#: baseline JSON are dropped because this arm does not rebuild that split. The MG1655 eval reference
#: and the genomes are NOT here -- they are gitignored and ship as the Kaggle dataset.
FILES = [
    "dna_decode/__init__.py",
    "dna_decode/data/__init__.py",
    "dna_decode/data/annotations.py",
    "dna_decode/data/refseq.py",
    "dna_decode/glm/__init__.py",
    "dna_decode/glm/baselines.py",
    "dna_decode/glm/corpus.py",
    "dna_decode/glm/edit.py",
    "dna_decode/glm/falsifier.py",
    "dna_decode/glm/generate.py",
    "dna_decode/glm/knob_contract.py",
    "dna_decode/glm/sweep_gates.py",
    "scripts/glm_generator_falsifier.py",
]


def _deterministic(ti: tarfile.TarInfo) -> tarfile.TarInfo:
    """Zero every field that varies between builds but says nothing about the content.

    MEASURED 2026-12-09, and it invalidated a planned test: two builds a second apart produced
    DIFFERENT sha256, and neither matched the committed kernel -- while the non-payload bytes, the
    member set and every member's CONTENT were identical. The whole difference was tar mtime plus
    the gzip header timestamp. A builder whose output changes on every invocation cannot be pinned
    at all, so the fix is determinism rather than a weaker assertion.
    """
    ti.mtime = 0
    ti.uid = ti.gid = 0
    ti.uname = ti.gname = ""
    ti.mode = 0o644
    return ti


def build_body(template_path: Path | None = None,
               files: list[str] | None = None) -> tuple[str, int]:
    """Assemble one kernel body. Defaults reproduce the original no-argument behaviour.

    `template_path` / `files` exist so a SECOND arm can ship its own template without forking this
    builder -- the ast.parse gate and the __PAYLOAD__ survival check are the whole point of it and
    must not be duplicated into a copy that can drift.
    """
    template_file = TEMPLATE if template_path is None else Path(template_path)
    file_list = FILES if files is None else list(files)
    buf = io.BytesIO()
    # gzip mtime=0 as well as tar mtime=0: the gzip HEADER carries its own timestamp, so zeroing
    # only the tar members leaves the output still varying between builds.
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as gz:
        with tarfile.open(fileobj=gz, mode="w") as tf:
            for rel in file_list:
                p = ROOT / rel
                if not p.is_file():
                    raise SystemExit("missing source for the payload: %s" % rel)
                tf.add(p, arcname=rel, filter=_deterministic)
    payload = base64.b64encode(buf.getvalue()).decode()
    template = template_file.read_text(encoding="utf-8")
    if "__PAYLOAD__" not in template:
        raise SystemExit("template has no __PAYLOAD__ placeholder; refusing to emit a kernel "
                         "that would unpack nothing")
    body = template.replace('"__PAYLOAD__"', '"' + payload + '"')
    if "__PAYLOAD__" in body:
        raise SystemExit("placeholder survived substitution; the quoting in the template changed")
    return body, len(payload)


#: The ONLY defaults a link kernel may bake. Every one is the default side of an
#: `os.environ.get("CDS_...", "...")`, so baking leaves the local dry-run override working on the
#: very artifact that ships -- a baked constant that removed the env read would make the shipped
#: kernel untestable by the harness meant to test it.
LINK_BAKEABLE = (
    "CDS_RESUME_FROM",
    "CDS_LINK_TARGET_STEPS",
    "CDS_CHECKPOINT_OUT",
    "CDS_TRAIN_BUDGET_MIN",
    "CDS_LINK_ARMS",
    "CDS_LINK_SCORE",
    # bar AMENDMENT_12 (2026-12-15): the score-only repair of the duration contrast.
    "CDS_SCORE_ONLY",
    "CDS_SCORE_BASE",
    "CDS_SCORE_ADAPTERS",
    "CDS_SEEDS",
    "CDS_SCORE_SETS",
    "CDS_RECONCILE",
)

#: Named link recipes, so a target is never hand-typed at a shell prompt. Only the recipes whose
#: numbers are FIXED by the bar live here; links 2 and 3 take their cumulative targets from
#: `--link-param`, because the per-step rate past 6792 steps has never been measured (bar
#: AMENDMENT_4 records that extrapolating Arm A's 0.424 s/step 13x is an assumption) and the
#: honest source for them is the rate link 1 actually reports.
LINK_RECIPES = {
    # The real-GPU transport smoke (bar AMENDMENT_8E). Tiny targets, no scoring: it tests the
    # resume path on hardware this host does not have, and NOTHING numeric.
    "smoke1": {"CDS_LINK_TARGET_STEPS": "10", "CDS_CHECKPOINT_OUT": "/kaggle/working/chain_ck",
               "CDS_LINK_ARMS": "cond", "CDS_LINK_SCORE": "none",
               "CDS_TRAIN_BUDGET_MIN": "180"},
    "smoke2": {"CDS_RESUME_FROM": "AUTO", "CDS_LINK_TARGET_STEPS": "16",
               "CDS_CHECKPOINT_OUT": "/kaggle/working/chain_ck", "CDS_LINK_ARMS": "cond",
               "CDS_LINK_SCORE": "none", "CDS_TRAIN_BUDGET_MIN": "180"},
    # Link 1: the replication/variance point AND the coverage control, both of which are guards that
    # the bar deliberately puts AHEAD of about ten hours of quota. Scores 30 cells.
    # TRAIN_BUDGET_MIN=210: `mins()` is measured from kernel start, not from the arm's start, so this
    # single cut must cover the corpus build plus BOTH arms (2 x ~48 min at Arm A's measured 0.424
    # s/step). It leaves 220 min for a 30-cell grid at the measured 4.33 min/cell = 130 min.
    "1": {"CDS_LINK_TARGET_STEPS": "6792", "CDS_CHECKPOINT_OUT": "/kaggle/working/chain_ck",
          "CDS_LINK_ARMS": "cond,cond_shuffled", "CDS_TRAIN_BUDGET_MIN": "210"},
    # Links 2 and 3 are SIZED, not frozen: bar AMENDMENT_4 pins the endpoints (6792 and 88287) and
    # leaves the middle split to measurement, because a rate measured over 6792 warm-GPU steps does
    # not extrapolate 13x. These come from size_cds_chain_links.py run against link 1's OWN results
    # (glm-cds-chain-l1: 0.408 s/step wall-clock over 6792 steps per arm, against the cold probe's
    # 0.574 -- the probe overstates, which is why the sizer ignores it). Link 2 trains only `cond`:
    # the coverage control is a SHORT-duration control, finished at link 1 and not continued, which
    # is why link 3 scores 20 cells (base + finetuned) and not 30.
    #
    # THESE LIVE HERE AS PYTHON LITERALS RATHER THAN IN A --link-param INVOCATION, FOR A MEASURED
    # REASON (2026-12-14): baking link 2 from Git Bash rewrote
    # `CDS_CHECKPOINT_OUT=/kaggle/working/chain_ck` into 'C:/Program Files/Git/kaggle/working/
    # chain_ck' by MSYS path conversion, and EVERY builder guard passed -- they check the SHAPE of a
    # bake (one pattern, one changed line, the file parses) and never the MEANING of a value, so a
    # well-formed path pointing at the wrong filesystem is invisible to all of them. It would have
    # surfaced only at the END of link 2's ~6.6 h paid session, with link 3 then finding no
    # checkpoint to resume. A Python literal never crosses a shell; link 1 was never at risk because
    # it was always baked from its recipe. See wiki/glm_cds_link_bake_pathconv_defect_2026-12-14.json.
    "2": {"CDS_RESUME_FROM": "AUTO", "CDS_LINK_TARGET_STEPS": "61198",
          "CDS_CHECKPOINT_OUT": "/kaggle/working/chain_ck", "CDS_LINK_ARMS": "cond",
          "CDS_LINK_SCORE": "none", "CDS_TRAIN_BUDGET_MIN": "395"},
    "3": {"CDS_RESUME_FROM": "AUTO", "CDS_LINK_TARGET_STEPS": "88287",
          "CDS_CHECKPOINT_OUT": "/kaggle/working/chain_ck", "CDS_LINK_ARMS": "cond",
          "CDS_TRAIN_BUDGET_MIN": "333"},
    # ---- THE SCORE-ONLY POWER REPAIR (bar AMENDMENT_12, 2026-12-15) --------------------------
    # Trains NOTHING. Attach BOTH glm-cds-chain-l1 and glm-cds-chain-l3 as kernel_sources; the
    # kernel selects each adapter by its recorded STEP and verifies its weights against the digest
    # pinned below, because l1 and l3 are both arm `cond` and the arm filter alone leaves two.
    #
    # WHY TWO BLOCKS AND NOT ONE RUN. 45 fresh seeds x 2 arms x 4.54 measured min/cell = 409 min,
    # which exceeds the kernel's own 430-minute self-budget once the ~25 min of corpus build and
    # two model loads are added, and sits above the only VERIFIED session length (8.57 h completed,
    # itself a LOWER bound -- the real cap is unresolved and must not be restated). Splitting also
    # means a reload that fails the reconcile gate costs block A rather than the whole buy. The
    # blocks pool by simple concatenation because the cells are seed-disjoint and deterministic.
    #
    # SEEDS: the first 45 primes greater than 19, disjoint from the published 7/11/13/17/19 BY
    # CONSTRUCTION. Both the amended rule and this sample size were chosen after seeing those five,
    # so the primary grade is the fresh seeds ALONE and the pooled 50-seed grade is secondary.
    #
    # RECONCILE: seed 11 on each adapter, scored FIRST, refusing unless it reproduces the committed
    # grid exactly. Seed 11 is the seed that separates the two adapters most (model 0.98030 vs
    # 0.92400), so a reload that loaded the wrong adapter cannot pass it by coincidence. It is
    # carried in BOTH blocks: each session is a fresh mount and a fresh image, and 9 minutes of 225
    # is the cheapest insurance in this run.
    "scoreonly-a": {"CDS_SCORE_ONLY": "1", "CDS_RESUME_FROM": "AUTO",
                    "CDS_SCORE_ADAPTERS": "l1_6792:6792:5ff26561b3a78e09,l3_88287:88287:0b8abe1b68981ad2", "CDS_SEEDS": "23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127",
                    "CDS_SCORE_SETS": "cds", "CDS_RECONCILE": "l1_6792:11:0.98030:0.99770:0.62260,l3_88287:11:0.92400:0.99770:0.62260"},
    "base-scoreonly-probe": {
        "CDS_SCORE_ONLY": "1",
        "CDS_SCORE_BASE": "1",
        # CDS_SCORE_ADAPTERS deliberately NOT baked: the template default is already "" and the
        # builder refuses a knob whose bake changes no line. Scoring base ALONE is the point.
        #
        # Seeds 23/29/31 are the FIRST THREE of block A's list, chosen so l3 cells already exist
        # at each -- which is what lets a seed-matched base-vs-l3 grid be assembled afterwards with
        # no further GPU spend. The grader REFUSES mismatched seed sets, so this matters.
        "CDS_SEEDS": "23,29,31",
        "CDS_SCORE_SETS": "cds",
        # THE SCORE-ONLY PIN, not the chain pin (0.9571) that caused the refusal. Pinning a fresh
        # score-only run against the score-only reference tests whether that shape reproduces
        # ITSELF -- the measurement this probe exists to make. Source:
        # wiki/glm_cds_base_scoreonly_reference_2026-12-16.json
        # STAMPED 2026-12-19 -- 0.975 IS A CPU ARTIFACT. DO NOT COPY THIS LITERAL INTO A NEW BUILD.
        # The glm-cds-base-n45 run reconciled base|cds|11 to model 0.9571 (chain-shaped, GPU) at
        # delta 0.0, so there is no kernel-shape dependence: the 4.77-point gap was the CPU-placement
        # defect (`dev` stayed None on a zero-adapter score-only run -> fp16 emulated on CPU).
        # The literal is LEFT UNCHANGED on purpose: it is correct for the probe this builder built,
        # which did reproduce 0.975 on CPU -- that WAS the measurement. Rewriting it would falsify a
        # historical record that reproduced honestly. Any NEW reconcile target must be 0.9571.
        # See wiki/glm_cds_base_n45_gate_record_2026-12-19.json.
        "CDS_RECONCILE": "base:11:0.975:0.9977:0.6226",
    },
    "base-at-blockA-seeds": {
        "CDS_SCORE_ONLY": "1",
        "CDS_SCORE_BASE": "1",
        # CDS_SCORE_ADAPTERS is deliberately NOT baked: the template default is already "" and the
        # builder refuses a knob whose bake changes no line (it did, on the first attempt here).
        # Scoring base ALONE is the point -- re-scoring l1/l3 would spend budget on cells block A
        # already produced.
        "CDS_SEEDS": "23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127",
        "CDS_SCORE_SETS": "cds",
        "CDS_RECONCILE": "base:11:0.95710:0.99770:0.62260",
    },
    # THE BASE ARM AT THE FULL n=45, the shape base-at-blockA-seeds should have had. These are the
    # UNION of block A's 23 and block B's 22 scoring seeds -- verified disjoint, 45 distinct, and
    # seed 11 deliberately absent because it is the reconcile PIN rather than a scored cell. Pairing
    # on exactly l3's seeds is the whole design: null and ceiling are bit-identical functions of
    # corpus / natural_set / seed, so a per-seed base-minus-l3 difference shares its denominator and
    # measures the model term alone. n=45 rather than 23 because the half-width cushion against the
    # 3.00 equivalence bound is 1.76x even at the upper 95 percent bound of the best paired sd
    # estimate (l3-l1, 4.4793 at 44 df), where n=23 falls to 1.23x -- too near the 1.02x already
    # rejected. The l3 half of every pair is measured already, so the extra 22 seeds cost base only.
    #
    # THE PIN IS THE CHAIN VALUE, 0.95710, AND THAT IS THIS RUN'S FIX-VERIFICATION. The 2026-12-19
    # probe returned 0.97500 because `dev` stayed None and the model never left the CPU; on the
    # fixed template base runs on the GPU and must reproduce the chain value exactly. The gate runs
    # BEFORE any fresh seed, so a still-broken fix costs ONE cell and refuses, never a session.
    "base-n45": {
        "CDS_SCORE_ONLY": "1",
        "CDS_SCORE_BASE": "1",
        # CDS_SCORE_ADAPTERS deliberately NOT baked -- the template default is already "" and the
        # builder refuses a knob whose bake changes no line.
        "CDS_SEEDS": "23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,227,229,233,239,241",
        "CDS_SCORE_SETS": "cds",
        "CDS_RECONCILE": "base:11:0.95710:0.99770:0.62260",
    },
    # ---- THE RETRAIN-VARIANCE REPLICATE (design wiki/glm_cds_retrain_variance_design_2026-12-21)
    # ONE independent trajectory to 6792 steps, cond ONLY. A PYTHON LITERAL, never --link-param: on
    # 2026-12-14 baking CDS_CHECKPOINT_OUT from Git Bash rewrote it to 'C:/Program Files/Git/...' by
    # MSYS path conversion and EVERY builder guard passed, because they check a bake's SHAPE and
    # never a value's MEANING. See wiki/glm_cds_link_bake_pathconv_defect_2026-12-14.json.
    #
    # TRAINING IS UNSEEDED AND THAT IS DELIBERATE. The template refuses torch.manual_seed because it
    # would seed the LoRA init and "convert this unseeded arm into a seeded one", making the draw
    # non-comparable to Arm A's. Independence is MEASURED, not assumed: torch.initial_seed() differs
    # across fresh processes, so each run is a genuine draw. The same bytes push under N fresh slugs.
    #
    # cond ONLY (no cond_shuffled): the coverage control is a different question and doubles training.
    # BASE IS NOT RE-SCORED: it is bit-reproducible across sessions and already measured at these very
    # seeds in wiki/glm_cds_base_n45_grid_2026-12-21.json, so each replicate pairs against that grid.
    # SEEDS: the 10 smallest UNEXPOSED seeds of the base grid's 34, chosen deterministically before
    # any replicate ran, so the pairing set carries no post-exposure choice.
    "retrain-replicate": {
        "CDS_LINK_TARGET_STEPS": "6792",
        "CDS_CHECKPOINT_OUT": "/kaggle/working/chain_ck",
        "CDS_LINK_ARMS": "cond",
        "CDS_SEEDS": "11,37,41,43,47,53,59,61,67,71,73",
        "CDS_SCORE_SETS": "cds",
        "CDS_TRAIN_BUDGET_MIN": "240",
        "CDS_RECONCILE": "base:11:0.95710:0.99770:0.62260",
    },
    "scoreonly-b": {"CDS_SCORE_ONLY": "1", "CDS_RESUME_FROM": "AUTO",
                    "CDS_SCORE_ADAPTERS": "l1_6792:6792:5ff26561b3a78e09,l3_88287:88287:0b8abe1b68981ad2", "CDS_SEEDS": "131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,227,229,233,239,241",
                    "CDS_SCORE_SETS": "cds", "CDS_RECONCILE": "l1_6792:11:0.98030:0.99770:0.62260,l3_88287:11:0.92400:0.99770:0.62260"},
}


def bake_link(body: str, params: dict) -> tuple[str, list[str]]:
    """Rewrite the DEFAULT side of each named `os.environ.get` exactly once. Returns the new body.

    REFUSES on anything but exactly one match. A silent zero-match bake is the failure that matters:
    it emits a kernel that looks baked, runs as Arm A on Kaggle, and burns a slug -- which is what
    the unbaked kernel would have done, so nothing downstream could tell the two apart.
    """
    changed = []
    for key in sorted(params):
        if key not in LINK_BAKEABLE:
            raise SystemExit("REFUSE: %r is not bakeable. Only %s are the default side of a CDS_ "
                             "env read; anything else would need a code change, not a bake."
                             % (key, ", ".join(LINK_BAKEABLE)))
        val = str(params[key])
        if '"' in val or "\\" in val or "\n" in val:
            raise SystemExit("REFUSE: value for %s contains a quote, backslash or newline (%r); it "
                             "would break the string literal it is baked into." % (key, val))
        pat = 'os.environ.get("%s", "' % key
        n = body.count(pat)
        if n != 1:
            raise SystemExit("REFUSE: %s appears %d times in the body, expected exactly 1. The "
                             "template's knob shape changed and this bake would write the wrong "
                             "line (or none at all)." % (pat, n))
        i = body.index(pat) + len(pat)
        j = body.index('"', i)
        old = body[i:j]
        body = body[:i] + val + body[j:]
        changed.append("%s: %r -> %r" % (key, old, val))
    return body, changed


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--template", default=None,
                    help="kernel body template (default: %s)" % TEMPLATE.name)
    ap.add_argument("--out", default=None,
                    help="emitted kernel filename under scripts/kaggle/ (default: %s)" % OUT_NAME)
    ap.add_argument("--extra-file", action="append", default=[],
                    help="repo-relative module to ADD to the payload, repeatable")
    ap.add_argument("--link", default=None, choices=sorted(LINK_RECIPES),
                    help="bake a named link recipe into the emitted kernel")
    ap.add_argument("--link-param", action="append", default=[], metavar="CDS_X=VALUE",
                    help="bake one knob, repeatable; overrides the recipe's value for that knob")
    a = ap.parse_args(argv)
    files = FILES + [f for f in a.extra_file if f not in FILES]
    body, n_payload = build_body(a.template, files)
    baked: list[str] = []
    if a.link or a.link_param:
        params = dict(LINK_RECIPES.get(a.link, {}))
        for kv in a.link_param:
            if "=" not in kv:
                raise SystemExit("REFUSE: --link-param %r is not KEY=VALUE" % kv)
            k, v = kv.split("=", 1)
            params[k.strip()] = v
        if not params:
            raise SystemExit("REFUSE: --link given with no parameters to bake")
        unbaked = body
        body, baked = bake_link(body, params)
        # THE DIFF IS CHECKED, not trusted. A bake that touched anything but the lines it names
        # would be a silent template edit shipped under a link's name.
        ua, ba = unbaked.splitlines(), body.splitlines()
        if len(ua) != len(ba):
            raise SystemExit("REFUSE: baking changed the LINE COUNT (%d -> %d); it must only "
                             "rewrite defaults in place." % (len(ua), len(ba)))
        diff_lines = [i for i, (x, y) in enumerate(zip(ua, ba)) if x != y]
        if len(diff_lines) != len(params):
            raise SystemExit("REFUSE: baked %d knobs but %d lines differ (%s). Exactly one line per "
                             "knob must change." % (len(params), len(diff_lines), diff_lines))
    try:
        ast.parse(body)
    except SyntaxError as e:
        raise SystemExit("REFUSING to write a kernel that does not parse: line %d: %s -- %s"
                         % (e.lineno, e.msg, (e.text or "").rstrip()))
    out = ROOT / "scripts" / "kaggle" / (a.out or OUT_NAME)
    out.write_text(body, encoding="utf-8")
    print("wrote %s  (%d KB, payload %d KB, %d files)"
          % (out, len(body) // 1024, n_payload // 1024, len(files)))
    for line in baked:
        print("  baked %s" % line)
    if not baked:
        print("  NOT a link kernel: every chain knob keeps its Arm A default. Kaggle has no env "
              "field, so pushing this runs Arm A.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
