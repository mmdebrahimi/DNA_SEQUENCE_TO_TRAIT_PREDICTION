"""The CDS-capacity kernel builder: determinism, backward compatibility, and its two refusals.

WHY A GOLDEN SHA256 TEST IS *NOT* HERE, and the reason is measured rather than stylistic. The plan
this file was written for specified exactly that: "building with no arguments produces a kernel whose
sha256 matches the committed `glm_cds_capacity_kernel.py`". Executed on 2026-12-09, two builds a
second apart produced DIFFERENT digests and NEITHER matched the committed file -- because the gzip
header and the tar member headers carry timestamps. The content was identical throughout: same
non-payload bytes, same member set, same member contents.

So the backward-compatibility guarantee is asserted in the form that is actually true and actually
load-bearing -- payload EQUIVALENCE -- and determinism is added to the builder so that a digest
becomes a usable pin going forward. A sha256 assertion against the committed artifact would have
failed for a reason unrelated to the change it was meant to guard.

SECOND CORRECTION, from the same run. The first version of this file compared a fresh build against
the COMMITTED kernel, and it went red the moment the plan's next step edited `dna_decode/glm/corpus.py`
-- which is one of the 13 sources inside the payload. The test was right and the FRAMING was wrong:
"equivalent to the committed artifact" can only hold while no payloaded source ever changes, so it
conflates a builder regression with ordinary source drift and would have to be re-baselined after
every edit. The guarantee that actually matters is about the BUILDER: the old builder and the new
one, run over the SAME working tree, must produce equivalent output. That is checked by loading the
pre-change builder out of git, and it is robust to source edits by construction.
"""
from __future__ import annotations

import base64
import ast
import hashlib
import importlib.util
import io
import re
import tarfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
BUILDER = ROOT / "scripts" / "kaggle" / "build_glm_cds_capacity_kernel.py"
COMMITTED = ROOT / "scripts" / "kaggle" / "glm_cds_capacity_kernel.py"


def _load():
    spec = importlib.util.spec_from_file_location("_cds_builder", BUILDER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _split_payload(body: str) -> tuple[str, str]:
    """Return (body-without-the-payload-literal, the payload literal)."""
    hits = [m for m in re.finditer(r'"([A-Za-z0-9+/=]{500,})"', body)]
    assert hits, "no base64 payload literal found in the emitted kernel"
    m = max(hits, key=lambda x: len(x.group(1)))
    return body[: m.start(1)] + body[m.end(1) :], m.group(1)


def _members(payload_b64: str) -> dict[str, bytes]:
    raw = base64.b64decode(payload_b64)
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as tf:
        return {t.name: tf.extractfile(t).read() for t in tf.getmembers() if t.isfile()}


def test_build_is_deterministic():
    """Two builds must be byte-identical, or no digest can ever pin this artifact."""
    mod = _load()
    a, _ = mod.build_body()
    b, _ = mod.build_body()
    assert a == b


def _load_pre_change_builder(tmp_path):
    """The builder as it was BEFORE parameterization, loaded straight out of git."""
    import subprocess
    old_src = subprocess.run(
        ["git", "show", "HEAD:scripts/kaggle/build_glm_cds_capacity_kernel.py"],
        cwd=ROOT, capture_output=True, text=True, check=True).stdout
    if "argparse" in old_src:
        pytest.skip("HEAD already contains the parameterized builder; nothing to compare against")
    f = tmp_path / "old_builder.py"
    f.write_text(old_src, encoding="utf-8")
    spec = importlib.util.spec_from_file_location("_old_cds_builder", f)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.ROOT = ROOT          # it resolves ROOT from its own file location
    mod.TEMPLATE = ROOT / "scripts" / "kaggle" / "cds_capacity_kernel_template.py"
    return mod


def test_parameterization_did_not_change_what_the_builder_emits(tmp_path):
    """Old builder vs new builder over the SAME tree: equivalent code and equivalent payload.

    This is the backward-compatibility guarantee. It compares the two BUILDERS rather than a build
    against a historical artifact, so editing a payloaded source cannot turn it red for a reason
    that has nothing to do with the builder.
    """
    old = _load_pre_change_builder(tmp_path)
    new = _load()
    old_body, _ = old.build_body()
    new_body, _ = new.build_body()
    old_text, old_p = _split_payload(old_body)
    new_text, new_p = _split_payload(new_body)
    assert old_text == new_text, "non-payload bytes changed"
    om, nm = _members(old_p), _members(new_p)
    assert set(om) == set(nm), "payload file set changed"
    assert om == nm, "payload file CONTENT changed"


# Every template/kernel pair the builder emits. Naming only ONE was the shape of the v3 defect
# itself: the fix went to one file and the test named the file that had just been edited, so the
# sibling shipped broken. Derived from the pairs rather than hand-listed per test.
PUSHED_KERNELS = {
    # HAND COPIES, recipe None -- they are not builder emissions, so they claim no recipe and are
    # excluded from the recipe-coverage check below by the `if r is not None` filter.
    # Both digests are the bytes that ACTUALLY RAN, established from Kaggle lastRunTime (UTC)
    # against this repo's commit times, not from whatever is newest on disk:
    #   curve  -- ran as glm-cds-duration-curve-l2 / l2b at 2026-12-24 17:52 / 18:11 UTC, then was
    #             edited by 0a40137f at 22:54 -0500, HOURS LATER. Reverted 2026-12-25 to the as-run
    #             bytes. It was unclassified, and an unclassified kernel has NO pin, so its drift was
    #             undetectable -- which is exactly the hole the coverage check below exists to close.
    #   link4  -- ran as glm-cds-chain-l4-chunk-a at 2026-12-25 00:20:52 UTC = 2026-12-24 19:20:52
    #             -0500, and its last edit (fea79056) is 19:20:43 -0500: NINE SECONDS EARLIER. The
    #             edit precedes the run, so the file on disk IS what ran and needs no revert. That
    #             9s gap is also what establishes lastRunTime as UTC rather than local.
    "glm_cds_scoreonly_curve_kernel.py": (
        None, "a4aa22976348f82cbf8b1e8283262edab50c007f20a7ebc17b9215401dff22a2"),
    "glm_cds_cond_link4_kernel.py": (
        None, "c44925cd127cefebbd6cfcf16ca8d793a4e190032b2cf26cb5df345a99f0f439"),
    # EVERY emitted kernel here has been PUSHED to a Kaggle slug, and a Kaggle slug is single-use in
    # this project (NEXT.md records the burned list). So the committed file's remaining value is that
    # it IS the artifact that ran -- the record of what produced the numbers in wiki/. Re-emitting it
    # from today's template would silently falsify that record.
    #
    # THAT IS WHY THIS IS A DIGEST PIN AND NOT A FRESHNESS CHECK, and the distinction is the whole
    # point: the previous shape asserted "every committed kernel equals a fresh build from today's
    # template", which is FALSE BY CONSTRUCTION for an artifact pushed before the template last moved.
    # Measured 2026-12-24: 7 of this file's tests were failing for exactly that reason, and every one
    # of the 4 kernels the check did not even cover rebuilt to IDENTICAL KERNEL TEXT from its own recipe
    # against the template of its commit day -- so nothing was corrupt, the invariant was wrong. That
    # probe compared kernel text ONLY; the payload members were not compared, so it bounds the baked
    # knobs and the template body, NOT the 13 payloaded sources. Stated narrowly on purpose: the
    # stronger reading ('reproduced exactly') would claim a check that was never run. A permanently
    # red suite trains readers to discount red, so the invariant is corrected rather than the files.
    #
    # NOT the golden-sha256 test this module's docstring rejects. That warning is about comparing a
    # FRESH BUILD's digest to the committed one, which is unstable because gzip and tar member headers
    # carry timestamps. This pins a committed file against a constant: it cannot drift on a rebuild,
    # only on an edit, which is the event it exists to catch. Digest is over newline-NORMALISED text
    # (read_text already collapses CRLF), so it survives a checkout with different line endings --
    # a raw-byte pin is what made data/raw/tb_lineage_barcode/barcode.bed fail as "barcode drift".
    #
    # recipe is the one the kernel was ACTUALLY built from, derived by rebuilding every (template,
    # recipe) pair and comparing bytes -- NOT from the filename. Two of these do not match their own
    # name: glm_cds_scoreonly_base_kernel.py came from `base-at-blockA-seeds`, and it is
    # glm_cds_base_probe_kernel.py that came from `base-scoreonly-probe`. Pairing by name would have
    # pinned both against the wrong recipe.
    "glm_cds_capacity_kernel.py":        (None,                   "de4069fe958014ed9a64cd2cc62da7f1f2e9ca07dead9b25a0d49ce9975e6dec"),
    "glm_cds_cond_kernel.py":            (None,                   "d6cb263de5f24de8166a7a2b76e7a8c60c09ca6ac8a00ba14659e8c09dfb7253"),
    "glm_cds_sizing_probe_kernel.py":    (None,                   "60b45721958a9b6d52a847f4d465078085461645cef7424ab54317f376e214de"),
    "glm_cds_cond_link1_kernel.py":      ("1",                    "8c0f3f09160f97f2b705ef0acc150cf13da1a5d91bbad8dac256b26ef205474a"),
    "glm_cds_cond_link2_kernel.py":      ("2",                    "f83aa4abc4db89cb5356fdab4f4672a33d43e96318a5872380839bb9abcf9163"),
    "glm_cds_cond_link3_kernel.py":      ("3",                    "c81415eb313021f1d9e181b1c778fa1cb5b8f834cbcb317b508e39ca7fc42650"),
    "glm_cds_cond_smoke1_kernel.py":     ("smoke1",               "806f6b452013fbbc7d2a0efec6c44c95d303b6f221e16d7984036a721c97cf20"),
    "glm_cds_cond_smoke2_kernel.py":     ("smoke2",               "33d6ab54dfa139f0de63abed163903c9cc411b56d81f855bc1606f8d13dcf12d"),
    "glm_cds_scoreonly_a_kernel.py":     ("scoreonly-a",          "ad347a1c8e403a2e0d3caf5593e11e58be03462541a51e4cf97edb5eea535539"),
    "glm_cds_scoreonly_b_kernel.py":     ("scoreonly-b",          "2a0d097b91bd8a8cd8f6f8413597ef0f39460e79bc59a5f38946c007caed9fa3"),
    "glm_cds_base_probe_kernel.py":      ("base-scoreonly-probe", "0e05c89131e057afd7da41f1fed72426e2f71bc9b2650f343926d95443472bb2"),
    "glm_cds_scoreonly_base_kernel.py":  ("base-at-blockA-seeds", "7844d611c29dba1d7e880247cc333dca39bae74b7061da254726d310777c6709"),
    "glm_cds_base_n45_kernel.py":        ("base-n45",             "e9b2d763627b24544c664cdaf302d1ed3a409686a0fe6f6f415f98cc4d4ae979"),
    # SERIES CLOSED 2026-12-25, which is what moved this entry here from OPEN_SERIES_KERNELS.
    # Earned, not convenient: Kaggle reports all five replicates (a1..a5) COMPLETE, run 2026-12-24
    # between 04:45 and 11:19 UTC, while both template-editing commits landed at 21:14 and 22:54
    # -0500 the same day -- 10-15h LATER under either timezone reading. So every replicate ran the
    # pinned bytes and Stage A's identity precondition HELD for the whole series. Nothing further
    # will be pushed to it, so the template-currency obligation (which exists only to catch an edit
    # landing MID-series) no longer has a series to protect. Its raw-byte pin did NOT lapse with the
    # closure -- see RAW_PINNED_KERNELS, which is keyed independently of open/closed for that reason.
    "glm_cds_retrain_replicate_kernel.py": (
        "retrain-replicate",     "5c5f275c5e337a90ea23deb2f6ea4fbb939c88b38c62c034447b2dcfefc4a627"),
}

# Kernels about to be pushed but NOT yet pushed. A third class, because the other two each assert
# something false about one: PUSHED claims a burned slug exists (it does not, so nothing is
# unrepeatable yet) and OPEN_SERIES claims replicates must match an in-flight run (there is none).
# What IS true is that the bytes are the ones a dry-run was driven against, so an edit between the
# dry-run and the push silently invalidates that evidence -- which is the whole reason the dry-run
# exists. A staged kernel is STILL LIVE: it must carry every guard a live kernel carries, so it is
# deliberately NOT exempted from the duplicate-digest-guard check in tests/test_cds_score_only.py.
#: WHAT WAS ACTUALLY PUSHED, pulled from Kaggle 2026-12-25 with `kaggle kernels pull` (no GPU
#: quota). Recorded because a REPO PIN IS NOT EVIDENCE OF WHAT WAS PUSHED -- the audit that produced
#: this found curve restored to the wrong commit, and these three pins matching no push at all.
#:
#: THE TABLE ABOVE CARRIES TWO DIFFERENT CONTRACTS UNDER ONE COMMENT, and that is the real finding.
#: For most entries the pin IS "the committed record of what ran". For the three below it is not, and
#: CANNOT be made so:
#:   - capacity is ALSO the committed reference the BUILDER's payload is compared against (see this
#:     file's own docstring: a golden-digest test was deliberately excluded because two builds a
#:     second apart differ on gzip/tar header timestamps). Restoring it to its pushed bytes would
#:     break that live comparison. One file cannot be both a 2026-12-08 run record and today's
#:     builder reference.
#:   - cond_kernel was pushed under FIVE slugs as FOUR distinct byte-versions. No single digest can
#:     record all five pushes; this is structural, not drift.
#:   - smoke1's post-push commit (9 minutes later) added the `arm_name` disambiguation to
#:     `resolve_resume_root`. That fix propagated to the template and all six live link kernels, so
#:     restoring smoke1 would not LOSE it -- but it would leave this one file alone in the family
#:     without it, and `verify_auto_resume_mount.py` reads it. Declared rather than reverted.
PUSHED_DIGESTS_MEASURED_2026_12_25 = {
    "glm_cds_base_n45_kernel.py": {"glm-cds-base-n45": "e9b2d763627b"},
    "glm_cds_base_probe_kernel.py": {"glm-cds-base-probe-a": "0e05c89131e0"},
    "glm_cds_capacity_kernel.py": {"glm-cds-capacity-v1": "de4069fe9580"},   # pin matches NONE -> see PIN_IS_NOT_AS_RUN
    "glm_cds_cond_kernel.py": {"glm-cds-cond-v1": "20d72beb05f2"},   # pin matches NONE -> see PIN_IS_NOT_AS_RUN
    # CORRECTED 2026-12-25: the four sizing-probe slugs were attributed to cond_kernel by the
    # run ledger. MEASURED: their pushed bytes match commits of glm_cds_sizing_probe_kernel.py
    # and no commit of cond_kernel. Trusting the ledger's kernel field over the pushed bytes
    # put a WRONG reason into this file (see PIN_IS_NOT_AS_RUN).
    "glm_cds_sizing_probe_kernel.py": {"glm-cds-sizing-probe-v1": "572b9cd97744",
                                       "glm-cds-sizing-probe-v2": "862637397a57",
                                       "glm-cds-sizing-probe-v3": "862637397a57",
                                       "glm-cds-sizing-probe-v4": "37961a4958cd"},   # pin matches NONE -> see PIN_IS_NOT_AS_RUN
    "glm_cds_cond_link1_kernel.py": {"glm-cds-chain-l1": "8c0f3f09160f"},
    "glm_cds_cond_link2_kernel.py": {"glm-cds-chain-l2": "f83aa4abc4db"},
    "glm_cds_cond_link3_kernel.py": {"glm-cds-chain-l3": "c81415eb3130"},
    "glm_cds_cond_link4_kernel.py": {"glm-cds-chain-l4-chunk-a": "c44925cd127c"},
    "glm_cds_cond_smoke1_kernel.py": {"glm-cds-chain-smoke-a": "806f6b452013"},   # pin matches NONE -> see PIN_IS_NOT_AS_RUN
    "glm_cds_cond_smoke2_kernel.py": {"glm-cds-chain-smoke-b": "33d6ab54dfa1"},
    "glm_cds_retrain_replicate_kernel.py": {"glm-cds-retrain-a1": "5c5f275c5e33", "glm-cds-retrain-a2": "5c5f275c5e33", "glm-cds-retrain-a3": "5c5f275c5e33", "glm-cds-retrain-a4": "5c5f275c5e33", "glm-cds-retrain-a5": "5c5f275c5e33"},
    "glm_cds_scoreonly_a_kernel.py": {"glm-cds-scoreonly-a": "36f5507bf6b5", "glm-cds-scoreonly-a2": "ad347a1c8e40"},
    "glm_cds_scoreonly_b_kernel.py": {"glm-cds-scoreonly-b": "2a0d097b91bd"},
    "glm_cds_scoreonly_base_kernel.py": {"glm-cds-base-at-blocka-seeds": "7844d611c29d"},
    "glm_cds_scoreonly_curve_kernel.py": {"glm-cds-duration-curve-l2": "a4aa22976348", "glm-cds-duration-curve-l2b": "a4aa22976348"},
}

#: Pins that are KNOWINGLY not the pushed bytes, each with the reason it cannot be. A pin absent
#: from both this dict and a matching pushed digest is UNEXPLAINED drift and fails the test below.
PIN_IS_NOT_AS_RUN = {
    "glm_cds_cond_kernel.py":
        "VERIFIED BY RESTORING IT, not inferred: it is the CURRENT DEFAULT EMISSION the link "
        "kernels are diffed against, and checking out its single push (glm-cds-cond-v1, 20d72beb) "
        "fails test_cds_chain_resume.py::test_the_emitted_link_kernel_differs_from_the_default_in_"
        "exactly_the_baked_lines with `assert 1194 == 1750` -- the pushed bytes are 1194 lines and "
        "link1 is 1750, so the equal-line-count precondition cannot hold. Its two SIBLING reasons "
        "(capacity, smoke1) were written the same way and BOTH turned out FALSE when the same "
        "restore was actually run: both restored clean and are now pinned to their pushed bytes",
    "glm_cds_sizing_probe_kernel.py":
        "genuinely multi-push: 4 slugs, 3 distinct byte-versions (v2 and v3 share bytes, pushed "
        "twice unchanged), so no single digest can record them all -- structural, not drift. This "
        "is the file the mis-attributed reason actually belonged to",
}


STAGED_KERNELS = {
    "glm_cds_scoreonly_chunk1_kernel.py": {
        # RE-PINNED 2026-12-25 after porting the reconcile-gate refusal + the device refusal from
        # the template, and re-running the dry-run against the ported bytes. The previous pin
        # described a kernel that would NOT have refused a vacuous reconcile on a real run.
        "recipe": None,
        "pinned": "f2d4d103de0a7ae360ddd65522d957e61e2e75109cb516d567b2c537ab57868c",
        #: PER-DIVERGENCE anchors, not one for the entry. A single `anchor` field was WRONG and
        #: measurement proved it: `main` does not match the kernel the old field named. Each
        #: divergence now names the PUSHED_KERNELS file whose identical copy of that function was
        #: actually pushed, or None when nothing that ran carries it -- and the test VERIFIES the
        #: claim by AST equality instead of trusting the sentence.
        #:
        #: ALL THREE WERE RE-DERIVED 2026-12-25 against SOURCE PULLED FROM KAGGLE
        #: (`kaggle kernels pull`, no GPU quota), because a repo pin is NOT evidence of what was
        #: pushed: 4 of 15 pinned kernels match NO push at all, and curve's pin was one of them.
        "divergences": {
            "main": (
                "5b849d3c77422e6d2c4aced76b21cfbc9e728ee4bb3a31f6fc2df709c4085d04",
                None,
                "MATCHES NO PUSHED SOURCE -- stated plainly because it is the weakest of the "
                "three. Against the PUSHED curve source it differs by exactly ONE line, read in "
                "full: a provenance string inside STATE['score_only'] that parameterises a "
                "hardcoded 'the SAME two adapters' into '%d adapter(s)' with their labels, and "
                "adds an additive `n_adapters_declared`. It writes DESCRIPTIVE METADATA into the "
                "run artifact and touches no adapter, seed, grid or computed value, so it cannot "
                "move a number. The template difference is separately the SCORE_BASE arm-"
                "composition branch, which this kernel does not use -- it keeps no base arm."),
            "step6_score": (
                "fc0a172cd81e8a374c77b11d97d8016d14b099d599a8b3fa701edf621f5b0299",
                "glm_cds_scoreonly_a_kernel.py",
                "STRONGEST anchor of the three: identical to the step6_score in FOUR pushed "
                "sources -- duration-curve-l2, l2b, scoreonly-a and scoreonly-a2 -- and curve and "
                "scoreonly-a both passed THIS kernel's own l3 seed-11 reconcile cell. The "
                "template difference is the +1-arm cell count when base is kept."),
            "parse_score_adapters": (
                "642782ee3571111bcf4c8a983854edfb3e92a20de2e7dba676b25d71c7140d84",
                # anchor None, and the test is what forced the honesty: an anchor here asserts
                # IDENTITY, and this function is a SUPERSET of the as-run one, not a copy of it.
                # Claiming it as an identity anchor failed, correctly.
                None,
                "equals the PUSHED scoreonly-a2 source PLUS three added STATEMENTS -- 13 lines "
                "with their comment block and message continuations; COUNT CORRECTED 2026-12-25 "
                "from 'exactly three added lines', which was three statements miscounted as "
                "lines. Measured by diffing this function against the PULLED a2 source: "
                "+13 / -0. The duplicate-digest guard is a REFUSAL, which can only reject and "
                "never change a computed value, and REMOVED=0 is the load-bearing half -- now "
                "measured, not described. Versus the template it lacks only "
                "`allow_empty`, inert when SCORE_BASE is unset, and this kernel never sets it."),
            "SCORE_BASE": (
                "7ecbee64688dea6f00966633c4d2b24d07daafef8b77099b00d4ea7d637461a8",
                None,
                "module-level: the template reads CDS_SCORE_BASE and this kernel does not carry "
                "the knob at all, so no pushed kernel can 'match' its absence. Porting a FEATURE "
                "into a kernel hours from a push is the riskier move; the arm it would add is one "
                "this run does not score."),
        },
    },
}

# Raw-BYTE pins, keyed independently of whether a series is open or closed. The normalised pin is
# EOL-independent; this one is not, and that is the point: the push script copies WORKING-COPY
# bytes, so on a differently-configured checkout a later push would be assembled from different
# bytes than the run already on Kaggle, and nothing downstream would notice. That hazard does not
# expire when a series closes, so this table must not be reachable only through OPEN_SERIES_KERNELS
# -- emptying that table would have silently retired both this check and its .gitattributes guard.
RAW_PINNED_KERNELS = {
    "glm_cds_retrain_replicate_kernel.py":
        "042a853a03a7b0bf6976bbd5fab4caac0ab09a47c3711fd6f97ae2d982379e36",
}

# The kernel whose push series is still OPEN. a1 is pushed and a2 is reserved, and Stage A's whole
# precondition is that every replicate runs the SAME code -- so this one carries BOTH obligations:
# pinned bytes AND currency against the template. The second is not a freshness convenience here; it
# is a tripwire for the dangerous event, a template edit landing mid-series. Its remedy is the
# OPPOSITE of the usual one, which is why it gets its own test and its own message.
OPEN_SERIES_KERNELS = {}

# Why the table above is EMPTY rather than deleted. Its two parametrized tests collect ZERO cases
# against an empty dict, and pytest reports zero collected cases as GREEN -- so emptying it silently
# retires the checks instead of failing. The machinery stays, and the emptiness is asserted to be
# DELIBERATE by test_an_empty_open_series_table_is_declared_not_accidental below.
OPEN_SERIES_CLOSED = (
    "retrain-replicate closed 2026-12-25: all five replicates COMPLETE on Kaggle, every one run "
    "10-15h BEFORE the first template edit, so the series never had an identity defect to catch. "
    "Re-open by adding an entry here the moment a new multi-replicate series is pushed.")


def _fn_digests(src):
    """top-level function name -> sha256 of its CODE-NORMALISED source. PURE, over a string.

    Deliberately a pure function of two source strings rather than a parametrized fixture: the
    STAGED table empties the moment chunk-1 is pushed, and a parametrize over an empty dict
    collects zero cases and reports GREEN -- the exact shape that let this drift ship.
    `ast.unparse` normalises comments and formatting away, so a re-flowed comment is not drift
    while a changed refusal is.
    """
    return {n.name: hashlib.sha256(ast.unparse(n).encode("utf-8")).hexdigest()
            for n in ast.parse(src.replace("\r\n", "\n")).body
            if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}


def _module_digests(src):
    """top-level ASSIGNED NAME -> sha256 of its statement, with the two BAKED shapes masked.

    Functions are only half the file: the duplicate-seed refusal, the empty-SCORE_SETS refusal and
    every derived constant live at module level, so a function-only comparison is blind exactly
    where a baked kernel differs most. Masking is BY AST SHAPE, never by a list of names:
      * `X = os.environ.get("CDS_...", <default>)` -- the default is what a baked kernel exists to
        change, so the default is masked and the STATEMENT is still compared.
      * `PAYLOAD = <str>` -- the template holds a placeholder and a kernel holds the real blob.
    Anything else that differs is real and must be DECLARED.
    """
    out = {}
    for n in ast.parse(src.replace("\r\n", "\n")).body:
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            continue
        if isinstance(n, ast.Expr) and isinstance(n.value, ast.Constant):
            continue
        if not (isinstance(n, ast.Assign) and len(n.targets) == 1
                and isinstance(n.targets[0], ast.Name)):
            continue
        name = n.targets[0].id
        m = ast.parse(ast.unparse(n))
        for sub in ast.walk(m):
            if (isinstance(sub, ast.Call) and isinstance(sub.func, ast.Attribute)
                    and sub.func.attr == "get" and len(sub.args) == 2
                    and isinstance(sub.args[0], ast.Constant)
                    and str(sub.args[0].value).startswith("CDS_")):
                sub.args[1] = ast.Constant(value="<BAKED>")
        if name == "PAYLOAD":
            for sub in ast.walk(m):
                if isinstance(sub, ast.Constant) and isinstance(sub.value, str):
                    sub.value = "<PAYLOAD>"
        out[name] = hashlib.sha256(
            ast.dump(ast.fix_missing_locations(m)).encode("utf-8")).hexdigest()
    return out


def _raw_segment_digests(src):
    """top-level NAME -> sha256 of its RAW SOURCE TEXT, newline-normalised. PURE and
    INTERPRETER-STABLE, which is the whole reason it exists alongside the AST digests.

    MEASURED 2026-12-25, and this nearly shipped: `ast.dump` output is NOT stable across Python
    versions -- the same template hashed 0102a683 under 3.14.7 and 2f0b5c4f under 3.11.17, and
    pytest here runs 3.11 while a bare `python` is 3.14. A STORED constant derived from `ast.dump`
    therefore breaks on any interpreter upgrade, and breaks as "the template CHANGED" when it did
    not -- a false accusation in the direction that wastes a reader's time. Same class as this
    repo's checkout-dependent hash-pin lesson, with the interpreter in place of the checkout.

    So the two digests have two different jobs. The AST digests decide WHETHER the staged kernel
    and the template differ -- both computed in ONE process, so consistency is guaranteed and
    comment/formatting noise is normalised away. This raw digest is what gets WRITTEN DOWN, where
    stability beats normalisation. The cost is accepted and stated: re-flowing a comment inside a
    declared function marks that declaration stale, which only asks a reader to re-read a reason
    that appeals to the code beneath it, and to re-pin. That is cheap and arguably correct.
    """
    text = src.replace("\r\n", "\n")
    lines = text.split("\n")
    out = {}
    for n in ast.parse(text).body:
        name = None
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            name = n.name
        elif (isinstance(n, ast.Assign) and len(n.targets) == 1
                and isinstance(n.targets[0], ast.Name)):
            name = n.targets[0].id
        if name is None or n.end_lineno is None:
            continue
        seg = "\n".join(lines[n.lineno - 1:n.end_lineno])
        out[name] = hashlib.sha256(seg.encode("utf-8")).hexdigest()
    return out


#: THE REGION THE OTHER TWO DIGESTERS CANNOT SEE. `_fn_digests` takes FunctionDefs and
#: `_module_digests` takes single-name Assigns; between them they cover 88 of the template's 107
#: top-level statements, leaving 19 INVISIBLE -- and three of those are `if` blocks carrying
#: REFUSALS, among them `if not SEEDS or len(set(SEEDS)) != len(SEEDS):` and `if not SCORE_SETS:`.
#: MEASURED: deleting either of those refusal blocks WHOLE from the template left the comparison
#: reporting CLEAN. This file's own docstring and ledger row had claimed the module half caught
#: exactly those two, so the claim was wrong at the place it was asserted; the gap is closed here
#: rather than the claim restated.
#:
#: Compared as ONE region, not 19 keyed units, deliberately: these statements have no names, so a
#: positional key shifts the moment anything is inserted above it, and a guard that cries wolf on
#: an insertion teaches a reader to ignore it. One region means one escape
#: (`_OTHER_TOP_LEVEL_KEY`), whose reason has to say what differs, and a template change anywhere
#: in the region correctly invalidates that declaration.
_OTHER_TOP_LEVEL_KEY = "__other_top_level__"


def _other_top_level_digest(src):
    """Digest, in order, the top-level statements the other two digesters do not reach.

    RAW source text, newline-normalised -- never `ast.dump`, whose rendering is interpreter-
    dependent (the same template hashed 0102a683 under 3.14.7 and 2f0b5c4f under 3.11.17, and
    pytest here runs 3.11 while a bare `python` is 3.14).
    """
    text = src.replace("\r\n", "\n")
    parts = []
    for node in ast.parse(text).body:
        if isinstance(node, ast.FunctionDef):
            continue
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)):
            continue
        parts.append(ast.get_source_segment(text, node) or "")
    return hashlib.sha256("\n".join(parts).encode("utf-8")).hexdigest()


def compare_staged_to_template(staged_src, template_src, declared):
    """PURE. -> (undeclared, stale, examined).

    `declared` maps a diverging name to (template_digest_at_declaration_time, reason).
    The digest is of the TEMPLATE's version, not the kernel's -- the kernel side is already
    covered by its file pin, and what nobody was watching is the TEMPLATE moving UNDER a
    divergence that was declared benign. That is precisely how chunk-1 went stale: the two
    reconcile-gate fixes landed in the template and nothing compared.

    `undeclared` = diverges and is not declared. `stale` = declared, but the template's version
    has since changed, so the reason was written about different code and must be re-read.
    """
    sf, tf = _fn_digests(staged_src), _fn_digests(template_src)
    sm, tm = _module_digests(staged_src), _module_digests(template_src)
    t_raw = _raw_segment_digests(template_src)
    undeclared, stale = [], []
    for s_side, t_side in ((sf, tf), (sm, tm)):
        for name in sorted(set(s_side) | set(t_side)):
            if s_side.get(name) == t_side.get(name):
                continue
            if name not in declared:
                undeclared.append(name)
            elif declared[name][0] != t_raw.get(name):
                # the DECLARATION is checked against the interpreter-STABLE raw digest; see
                # _raw_segment_digests for why a stored ast.dump digest cannot do this job
                stale.append(name)
    # the THIRD region -- the 19 statements neither digester above can see
    if _other_top_level_digest(staged_src) != _other_top_level_digest(template_src):
        t_other = _other_top_level_digest(template_src)
        if _OTHER_TOP_LEVEL_KEY not in declared:
            undeclared.append(_OTHER_TOP_LEVEL_KEY)
        elif declared[_OTHER_TOP_LEVEL_KEY][0] != t_other:
            stale.append(_OTHER_TOP_LEVEL_KEY)
    elif _OTHER_TOP_LEVEL_KEY in declared:
        stale.append(_OTHER_TOP_LEVEL_KEY)

    return undeclared, stale, len(tf) + len(tm) + 1


def _normalised_digest(path):
    """sha256 over newline-normalised text. read_text collapses CRLF, so this is EOL-independent."""
    return hashlib.sha256(path.read_text(encoding="utf-8").encode("utf-8")).hexdigest()


@pytest.mark.parametrize("kernel", sorted(PUSHED_KERNELS))
def test_a_pushed_kernel_is_byte_pinned_as_the_record_of_what_ran(kernel):
    out = ROOT / "scripts" / "kaggle" / kernel
    assert out.is_file(), (
        "%s is MISSING. It is the committed record of a run on a burned Kaggle slug; the slug cannot "
        "be re-pushed, so the file cannot be regenerated as the thing that ran." % kernel)
    recipe, pinned = PUSHED_KERNELS[kernel]
    got = _normalised_digest(out)
    assert got == pinned, (
        "%s DRIFTED from its pinned digest (%s != %s). This kernel was already pushed to a burned "
        "slug, so it is a historical record, NOT a template-tracking artifact. Do NOT re-emit it to "
        "make this pass -- that falsifies the record of what produced its wiki/ numbers. Revert the "
        "edit. If the file genuinely must change, that is a deliberate decision: say why in the "
        "commit and update the pin in the same commit." % (kernel, got, pinned))


@pytest.mark.parametrize("kernel", sorted(OPEN_SERIES_KERNELS))
def test_an_open_series_kernel_is_pinned_and_still_current(kernel):
    """BOTH obligations, because this kernel's replicates must be identical to each other."""
    mod = _load()
    template, recipe, pinned, raw_pinned = OPEN_SERIES_KERNELS[kernel]
    out = ROOT / "scripts" / "kaggle" / kernel
    tpl = ROOT / "scripts" / "kaggle" / template
    assert out.is_file() and tpl.is_file(), (kernel, template)

    got = _normalised_digest(out)
    assert got == pinned, (
        "%s DRIFTED (%s != %s) while its push series is OPEN. a1 is already running on Kaggle and a2 "
        "must run the SAME code -- an edit here silently breaks Stage A's identity precondition, and "
        "Stage A cannot detect it (it compares trained-adapter digests, which differ by design). "
        "Revert the edit, or close the series and move this entry to PUSHED_KERNELS."
        % (kernel, got, pinned))
    raw = hashlib.sha256(out.read_bytes()).hexdigest()
    assert raw == raw_pinned, (
        "%s raw-byte digest is %s, not the pushed %s. make_retrain_push_dir.py prints this value and "
        "a2's push dir must reproduce it; a mismatch means a2 would not be the same artifact as a1."
        % (kernel, raw, raw_pinned))

    fresh, _ = mod.build_body(tpl)
    fresh, baked = mod.bake_link(fresh, mod.LINK_RECIPES[recipe])
    assert baked, "recipe %r baked nothing, so this would compare two unbaked kernels" % recipe
    fresh_text, fresh_p = _split_payload(fresh)
    comm_text, comm_p = _split_payload(out.read_text(encoding="utf-8"))
    assert fresh_text == comm_text, (
        "the TEMPLATE moved while %s's push series is OPEN. Do NOT re-emit the kernel: a2 must match "
        "the a1 that is already running, so re-emitting is the failure this guards, not the fix. "
        "Either revert the template change until the series closes, or close the series first and "
        "accept that later replicates are a different arm." % kernel)
    fm, cm = _members(fresh_p), _members(comm_p)
    assert set(fm) == set(cm), "payload file SET moved under an OPEN series in %s" % kernel
    assert sorted(k for k in fm if fm[k] != cm[k]) == [], (
        "a PAYLOADED SOURCE changed while %s's series is OPEN. Same remedy as above -- the pushed a1 "
        "carries the old source, so re-emitting makes a2 a different arm." % kernel)


@pytest.mark.parametrize("kernel", sorted(RAW_PINNED_KERNELS))
def test_a_raw_byte_pin_is_backed_by_an_eol_declaration(kernel):
    """The raw-byte pin is only checkout-independent BECAUSE .gitattributes fixes the EOL.

    core.autocrlf=true on this host: the blob is stored LF and the working copy is CRLF, so without
    an eol declaration the raw digest describes THIS checkout rather than the repository. That is not
    merely a test-pin problem -- the push script copies the working-copy bytes, so on a LF checkout
    a2 would be assembled from different bytes than the a1 already running, and nothing downstream
    would notice. Fourth instance of the class .gitattributes documents three times.
    """
    got = hashlib.sha256((ROOT / "scripts" / "kaggle" / kernel).read_bytes()).hexdigest()
    assert got == RAW_PINNED_KERNELS[kernel], (
        "%s raw-byte digest is %s, not the pushed %s. make_retrain_push_dir.py prints this value and "
        "any later push dir must reproduce it; a mismatch means it would not be the same artifact as "
        "the run already on Kaggle." % (kernel, got, RAW_PINNED_KERNELS[kernel]))
    attrs = (ROOT / ".gitattributes").read_text(encoding="utf-8")
    want = "scripts/kaggle/%s" % kernel
    line = [l for l in attrs.splitlines() if l.strip().startswith(want)]
    assert line, (
        "%s carries a RAW-byte pin but .gitattributes does not declare its EOL, so the pin is a "
        "property of the checkout, not of the repo. Add: %s text eol=crlf" % (kernel, want))
    assert "eol=crlf" in line[0], (
        "%s is declared %r. It must be eol=crlf: the pin is to bytes ALREADY PUSHED as a1, so "
        "normalising to LF makes every later replicate differ from the run in flight."
        % (kernel, line[0]))


@pytest.mark.parametrize("kernel", sorted(STAGED_KERNELS))
def test_a_staged_kernel_is_pinned_so_it_cannot_drift_between_dryrun_and_push(kernel):
    """A staged kernel's evidence is a dry-run driven against THESE bytes.

    The dry-run exists because four Kaggle submissions were burned at 30-70 min each on defects
    that were locally detectable in seconds. An edit landing between that dry-run and the push
    silently voids its result -- and unlike a drifted RECORD, nothing else would ever reveal it,
    because there is no published number to contradict. The remedy here is the OPPOSITE of the
    record case: re-run the dry-run and update the pin, do NOT revert on principle.
    """
    out = ROOT / "scripts" / "kaggle" / kernel
    assert out.is_file(), "%s is staged for a push but MISSING" % kernel
    pinned = STAGED_KERNELS[kernel]["pinned"]
    got = _normalised_digest(out)
    assert got == pinned, (
        "%s DRIFTED (%s != %s) while STAGED for a push. Its dry-run evidence was produced against "
        "the pinned bytes, so that evidence no longer describes what would be pushed. Re-run "
        "scripts/kaggle/dryrun_kernel.py against it and update the pin in the same commit."
        % (kernel, got, pinned))


@pytest.mark.parametrize("kernel", sorted(STAGED_KERNELS))
def test_a_staged_kernel_declares_every_divergence_from_the_template(kernel):
    """THE GAP THIS CLOSES, measured rather than imagined.

    chunk-1 was pushed-ready while MISSING both reconcile-gate fixes, and nothing could see it:
    STAGED was pin-only, so it protected whatever bytes were there, and the one template-currency
    check lived in OPEN_SERIES, which had just been emptied. The dry-run cannot tell either --
    under the stub the vacuous branch is the expected path in BOTH the old and the fixed code.

    COUNTERFACTUAL, verified at b8ced2fe^: the pre-port kernel diverged in FIVE functions including
    `_reconcile_gate` and `run_arm`, so this check would have named the staleness as UNDECLARED at
    push time. Post-port it is 3 functions + 1 module name of 88 units, so the cost is four
    declarations, not eighty-four.

    THE REMEDY ON RED IS PORT, NOT REVERT. A staged kernel has no burned slug, so there is no
    record to falsify -- the right move is to bring it current, re-run the dry-run, and re-pin.
    """
    entry = STAGED_KERNELS[kernel]
    staged = (ROOT / "scripts" / "kaggle" / kernel)
    tpl = ROOT / "scripts" / "kaggle" / "cds_cond_kernel_template.py"
    assert staged.is_file() and tpl.is_file(), (kernel,)

    # EVERY declared anchor is VERIFIED, not trusted. A reason saying "identical to kernel X's
    # version of this function" is worth nothing unless X is a pinned record AND the two really
    # are identical -- the old single `anchor` field asserted neither, and measurement showed it
    # named the wrong kernel for `main`.
    anchored = 0
    for name, decl in entry["divergences"].items():
        anchor_name = decl[1] if len(decl) > 2 else None
        if anchor_name is None:
            continue
        assert anchor_name in PUSHED_KERNELS, (
            "%s anchors %r to %r, which is not in PUSHED_KERNELS -- so the thing the reason "
            "appeals to is not pinned as code that ran" % (kernel, name, anchor_name))
        apath = ROOT / "scripts" / "kaggle" / anchor_name
        assert apath.is_file(), anchor_name
        a_fns = _fn_digests(apath.read_text(encoding="utf-8"))
        s_fns = _fn_digests(staged.read_text(encoding="utf-8"))
        assert name in a_fns and a_fns[name] == s_fns.get(name), (
            "%s declares %r identical to %s's, and it is NOT. Either the reason is wrong or the "
            "anchor drifted; re-derive it against the PUSHED source (kaggle kernels pull), not "
            "against the repo copy -- a repo pin is not evidence of what was pushed."
            % (kernel, name, anchor_name))
        anchored += 1
    assert anchored >= 1, (
        "no divergence of %s names a verifiable anchor, so every reason here is unchecked prose"
        % kernel)

    undeclared, stale, examined = compare_staged_to_template(
        staged.read_text(encoding="utf-8"), tpl.read_text(encoding="utf-8"), entry["divergences"])

    assert examined >= 50, (
        "only %d units were compared, so this check is near-vacuous -- the parse probably failed "
        "rather than the files agreeing" % examined)
    assert not undeclared, (
        "%s DIVERGES from the template in %r with no declaration. This is the shape that shipped a "
        "stale kernel: a staged kernel is NOT a record, so the remedy is to PORT the template's "
        "version, re-run scripts/kaggle/dryrun_kernel.py, and re-pin in the same commit -- NOT to "
        "revert the template. If the divergence is deliberate, declare it in STAGED_KERNELS with "
        "the template's current digest for that name and a reason naming the as-run kernel it "
        "matches." % (kernel, undeclared))
    assert not stale, (
        "%s declares %r as a benign divergence, but the TEMPLATE's version of it has CHANGED since "
        "the declaration was written -- so the stated reason was written about different code. "
        "Re-read the divergence, then update the digest. This is the exact event that went "
        "unnoticed before: a template fix landing under a divergence already called benign."
        % (kernel, stale))


def test_the_divergence_comparison_actually_fires_on_both_halves():
    """Non-vacuity, and on BOTH halves: a function body AND a module-level refusal.

    CORRECTED: an earlier version of this docstring said the module half catches the duplicate-
    seed and empty-SCORE_SETS refusals. It does NOT -- those are top-level `if` blocks, and
    `_module_digests` takes only single-name Assigns, so deleting one whole measured CLEAN. They
    are caught by the THIRD region (`_other_top_level_digest`), and (c) below deletes a real
    refusal block to prove it. The module half earns its place on derived CONSTANTS instead.
    """
    tpl = (ROOT / "scripts" / "kaggle" / "cds_cond_kernel_template.py").read_text(encoding="utf-8")

    # identical input must be clean, or every later assertion is meaningless
    assert compare_staged_to_template(tpl, tpl, {})[:2] == ([], []), "a file diverges from itself"

    # (a) a changed FUNCTION is caught
    mutated_fn = tpl.replace("Pass 'auto', 'cuda' or 'cpu'.", "Pass a device.", 1)
    assert mutated_fn != tpl, "the fixture did not mutate anything"
    und, _, _ = compare_staged_to_template(mutated_fn, tpl, {})
    assert "run_arm" in und, und

    # (b) a changed MODULE-LEVEL CONSTANT is caught -- masking must not swallow it.
    # Labelled precisely: an earlier comment here called this "a dropped refusal", which it is
    # not -- BINS is a derived constant. The refusals are `if` blocks and are case (e).
    mutated_mod = tpl.replace('BINS = 6', 'BINS = 7', 1)
    assert mutated_mod != tpl
    und2, _, _ = compare_staged_to_template(mutated_mod, tpl, {})
    assert "BINS" in und2, und2

    # (c) a BAKED default is NOT flagged -- that is the whole point of the masking
    baked = tpl.replace('os.environ.get("CDS_SEEDS", "7,11,13,17,19")',
                        'os.environ.get("CDS_SEEDS", "23,29,31")', 1)
    assert baked != tpl
    und3, _, _ = compare_staged_to_template(baked, tpl, {})
    assert "SEED_LIST" not in und3, (
        "a baked CDS_ default was reported as drift; every staged kernel would be red on arrival")

    # (d) a STALE declaration is caught: declared, but the template digest no longer matches
    _, stale, _ = compare_staged_to_template(mutated_fn, tpl, {"run_arm": ("deadbeef", "declared")})
    assert stale == ["run_arm"], stale

    # (e) a DELETED TOP-LEVEL REFUSAL BLOCK is caught. This is the case the guard used to MISS:
    # `if not SCORE_SETS:` is neither a FunctionDef nor an Assign, so the first two digesters
    # never saw it and deleting it whole measured CLEAN. Deleted here as a real AST node, not by
    # a string edit, so the test exercises exactly the shape that escaped.
    text = tpl.replace("\r\n", "\n")
    lines = text.split("\n")
    target = next((n for n in ast.parse(text).body
                   if isinstance(n, ast.If) and "not SCORE_SETS" in (
                       ast.get_source_segment(text, n) or "")), None)
    assert target is not None, (
        "the `if not SCORE_SETS:` refusal is gone from the template -- either it was removed (a "
        "real regression) or renamed, and this non-vacuity case needs re-pointing")
    without_refusal = "\n".join(lines[:target.lineno - 1] + lines[target.end_lineno:])
    assert without_refusal != text, "the fixture did not delete anything"
    und5, _, _ = compare_staged_to_template(without_refusal, tpl, {})
    assert _OTHER_TOP_LEVEL_KEY in und5, (
        "a whole refusal block was deleted and the comparison did not notice: %s" % (und5,))


def test_an_empty_open_series_table_is_declared_not_accidental():
    """parametrize over an empty dict collects ZERO cases, and zero cases report GREEN.

    So emptying OPEN_SERIES_KERNELS does not fail its own tests -- it deletes them while leaving
    the file looking fully covered. This asserts the emptiness was a decision, and that the one
    obligation which does NOT expire with a closure (the raw-byte pin, plus its .gitattributes
    backing) is still reachable from a table that is not the emptied one.
    """
    if not OPEN_SERIES_KERNELS:
        assert OPEN_SERIES_CLOSED.strip(), (
            "OPEN_SERIES_KERNELS is empty and no closure is declared, so its two parametrized "
            "tests now examine nothing while reporting green. Either re-add the open series or "
            "state in OPEN_SERIES_CLOSED which series closed and on what evidence.")
        assert RAW_PINNED_KERNELS, (
            "the open series closed AND no raw-byte pin survives anywhere. The raw pin guards the "
            "push script copying working-copy bytes, which is a property of the checkout and does "
            "NOT stop mattering when a series closes.")
    for kernel in RAW_PINNED_KERNELS:
        assert (ROOT / "scripts" / "kaggle" / kernel).is_file(), (
            "%s carries a raw-byte pin but is absent, so that pin checks nothing" % kernel)


def test_the_pin_actually_fires_on_a_changed_byte(tmp_path):
    """Non-vacuity: a pin that cannot go red is decoration."""
    name = sorted(PUSHED_KERNELS)[0]
    src = ROOT / "scripts" / "kaggle" / name
    assert _normalised_digest(src) == PUSHED_KERNELS[name][1]
    copy = tmp_path / name
    copy.write_text(src.read_text(encoding="utf-8") + "# one appended byte\n", encoding="utf-8")
    assert _normalised_digest(copy) != PUSHED_KERNELS[name][1]


def test_every_emitted_kernel_and_every_recipe_is_covered_exactly_once():
    """The gap this replaced: the covered set was HAND-LISTED beside the data that defines it.

    Measured 2026-12-24: 6 of 14 emitted kernels were in NO class, including the one then being
    pushed to Kaggle. Both checks below derive their expectation from disk / from the builder, so a
    new kernel or a new recipe fails here instead of shipping unguarded.
    """
    kaggle = ROOT / "scripts" / "kaggle"
    on_disk = {p.name for p in kaggle.glob("glm_cds_*_kernel.py")}
    pushed, openish = set(PUSHED_KERNELS), set(OPEN_SERIES_KERNELS)
    staged = set(STAGED_KERNELS)
    for a, b in (("PUSHED", "OPEN_SERIES"), ("PUSHED", "STAGED"), ("OPEN_SERIES", "STAGED")):
        x, y = {"PUSHED": pushed, "OPEN_SERIES": openish, "STAGED": staged}[a], \
               {"PUSHED": pushed, "OPEN_SERIES": openish, "STAGED": staged}[b]
        assert not (x & y), (
            "a kernel is in BOTH %s and %s, whose remedies contradict each other: %r"
            % (a, b, sorted(x & y)))
    assert on_disk == pushed | openish | staged, (
        "emitted kernels on disk %r are not exactly the classified set %r -- a kernel was added or "
        "removed without classifying it" % (sorted(on_disk), sorted(pushed | openish | staged)))

    claimed = [r for r, _ in PUSHED_KERNELS.values() if r is not None]
    claimed += [v[1] for v in OPEN_SERIES_KERNELS.values()]
    assert len(claimed) == len(set(claimed)), (
        "two kernels claim the same recipe, so one of them is pinned against a recipe it was not "
        "built from: %r" % sorted(claimed))
    assert set(claimed) == set(_load().LINK_RECIPES), (
        "recipes with an emitted kernel %r != the recipes the builder offers %r -- a recipe could be "
        "added and pushed with nothing checking it" % (sorted(claimed), sorted(_load().LINK_RECIPES)))


def test_payload_equivalence_test_is_not_vacuous():
    """A genuinely different payload must fail the comparison the previous test performs."""
    mod = _load()
    fresh, _ = mod.build_body()
    fewer, _ = mod.build_body(files=mod.FILES[:-1])
    _, fp = _split_payload(fresh)
    _, qp = _split_payload(fewer)
    assert set(_members(fp)) != set(_members(qp))


def test_extra_file_is_added_to_the_payload():
    mod = _load()
    extra = "scripts/finetune_arm_run.py"
    assert extra not in mod.FILES
    _, base_p = _split_payload(mod.build_body()[0])
    _, more_p = _split_payload(mod.build_body(files=mod.FILES + [extra])[0])
    assert extra not in _members(base_p)
    assert extra in _members(more_p)


def test_template_without_the_placeholder_is_refused(tmp_path):
    bad = tmp_path / "no_placeholder.py"
    bad.write_text("print('hello')\n", encoding="utf-8")
    mod = _load()
    with pytest.raises(SystemExit) as e:
        mod.build_body(bad)
    assert "__PAYLOAD__" in str(e.value)


def test_a_template_that_would_emit_unparseable_python_is_refused_before_writing(tmp_path, monkeypatch):
    """The gate checks the EMITTED artifact, which is the whole reason this builder exists."""
    bad = tmp_path / "broken.py"
    bad.write_text('P = "__PAYLOAD__"\ndef oops(\n', encoding="utf-8")
    mod = _load()
    out_dir = ROOT / "scripts" / "kaggle"
    before = {p.name for p in out_dir.glob("*.py")}
    with pytest.raises(SystemExit) as e:
        mod.main(["--template", str(bad), "--out", "should_never_be_written.py"])
    assert "REFUSING" in str(e.value)
    assert {p.name for p in out_dir.glob("*.py")} == before, "a file was written despite the refusal"


def test_missing_payload_source_is_refused():
    mod = _load()
    with pytest.raises(SystemExit) as e:
        mod.build_body(files=["dna_decode/does_not_exist.py"])
    assert "missing source" in str(e.value)


def test_every_pin_either_matches_a_real_push_or_says_why_it_cannot():
    """A pin that is neither the pushed bytes nor DECLARED otherwise is unexplained drift.

    The table's comment calls a pin "the committed record of what ran". Measured 2026-12-25 against
    source pulled from Kaggle, that was FALSE for four of fifteen kernels -- one of them an error
    made the same night (curve, restored to the wrong commit and since fixed against the artifact).
    The other three cannot be fixed by restoring, for three DIFFERENT reasons, so each states its
    own. This test is what stops a fourth joining them silently.

    It compares against RECORDED measurements, not the network: re-measuring needs
    `run_ledger.py --verify-slugs`-style access, and a test that needs the internet is a test that
    gets skipped. The recorded digests are truncated to 12 chars, which is how they were read.
    """
    for kernel, (_recipe, pinned) in PUSHED_KERNELS.items():
        measured = PUSHED_DIGESTS_MEASURED_2026_12_25.get(kernel)
        if measured is None:
            # Not covered by the 2026-12-25 pull. 15 of 16 pins ARE covered; the exception is
            # whichever kernel has no slug in the run ledger's CDS series, and it is skipped
            # rather than guessed at. Recording ALL pulled digests (not only the 3 divergent
            # ones) is what lets this catch a NEW divergence instead of only re-checking known ones.
            continue
        if any(pinned.startswith(d) for d in measured.values()):
            assert kernel not in PIN_IS_NOT_AS_RUN, (
                "%s is declared as not-as-run, but its pin DOES match a pushed digest -- delete the "
                "declaration rather than carrying a false caveat" % kernel)
            continue
        assert kernel in PIN_IS_NOT_AS_RUN, (
            "%s's pin (%s) matches none of its pushed digests %s, and nothing says why. Either "
            "restore the file to the pushed bytes and re-pin, or declare the reason in "
            "PIN_IS_NOT_AS_RUN -- do NOT leave the table asserting it is the record of what ran."
            % (kernel, pinned[:12], sorted(set(measured.values()))))
        assert len(PIN_IS_NOT_AS_RUN[kernel]) > 40, (
            "%s's declaration is too short to be a reason" % kernel)


def test_the_not_as_run_declarations_are_not_vacuous():
    """Non-vacuity: every declared kernel must actually be in the pin table and actually diverge."""
    assert PIN_IS_NOT_AS_RUN, "an empty declaration dict would make the test above unconditional"
    for kernel in PIN_IS_NOT_AS_RUN:
        assert kernel in PUSHED_KERNELS, kernel
        measured = PUSHED_DIGESTS_MEASURED_2026_12_25.get(kernel)
        assert measured, "%s claims a reason but no pushed digest was recorded for it" % kernel
        pinned = PUSHED_KERNELS[kernel][1]
        assert not any(pinned.startswith(d) for d in measured.values()), (
            "%s carries a not-as-run reason while its pin matches a push" % kernel)
