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
        None, "6abfbe7d256778cf93910f69063d79e5de9bac6198f4d59ef00ee16cca5643a7"),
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
    "glm_cds_capacity_kernel.py":        (None,                   "0a12e2999966cb761525abaa3e7536deaa359c8bf76a38784e364622eaeb6e25"),
    "glm_cds_cond_kernel.py":            (None,                   "d6cb263de5f24de8166a7a2b76e7a8c60c09ca6ac8a00ba14659e8c09dfb7253"),
    "glm_cds_sizing_probe_kernel.py":    (None,                   "60b45721958a9b6d52a847f4d465078085461645cef7424ab54317f376e214de"),
    "glm_cds_cond_link1_kernel.py":      ("1",                    "8c0f3f09160f97f2b705ef0acc150cf13da1a5d91bbad8dac256b26ef205474a"),
    "glm_cds_cond_link2_kernel.py":      ("2",                    "f83aa4abc4db89cb5356fdab4f4672a33d43e96318a5872380839bb9abcf9163"),
    "glm_cds_cond_link3_kernel.py":      ("3",                    "c81415eb313021f1d9e181b1c778fa1cb5b8f834cbcb317b508e39ca7fc42650"),
    "glm_cds_cond_smoke1_kernel.py":     ("smoke1",               "ce2d49c6bcea7ad6148666990ab4a340f24722b19eb4efc87b9027a31fa12506"),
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
STAGED_KERNELS = {
    "glm_cds_scoreonly_chunk1_kernel.py": (
        # RE-PINNED 2026-12-25 after porting the reconcile-gate refusal + the device refusal from
        # the template, and re-running the dry-run against the ported bytes. The previous pin
        # described a kernel that would NOT have refused a vacuous reconcile on a real run.
        None, "f2d4d103de0a7ae360ddd65522d957e61e2e75109cb516d567b2c537ab57868c"),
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
    _, pinned = STAGED_KERNELS[kernel]
    got = _normalised_digest(out)
    assert got == pinned, (
        "%s DRIFTED (%s != %s) while STAGED for a push. Its dry-run evidence was produced against "
        "the pinned bytes, so that evidence no longer describes what would be pushed. Re-run "
        "scripts/kaggle/dryrun_kernel.py against it and update the pin in the same commit."
        % (kernel, got, pinned))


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
