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
TEMPLATE_KERNEL_PAIRS = [
    ("cds_capacity_kernel_template.py", "glm_cds_capacity_kernel.py"),
    ("cds_cond_kernel_template.py", "glm_cds_cond_kernel.py"),
    ("cds_sizing_probe_template.py", "glm_cds_sizing_probe_kernel.py"),
]

# The BAKED link kernels. Same template, different baked knobs, so they cannot be checked against a
# plain rebuild -- a link kernel SHOULD differ from the default one. Each is checked against a
# rebuild WITH ITS OWN RECIPE instead, which keeps the staleness guarantee for the artifacts that
# actually get pushed. Leaving them out of the coverage set was not an option: the pushed artifact
# is exactly where staleness costs a slug.
LINK_KERNEL_TRIPLES = [
    ("cds_cond_kernel_template.py", "glm_cds_cond_link1_kernel.py", "1"),
    ("cds_cond_kernel_template.py", "glm_cds_cond_link2_kernel.py", "2"),
    ("cds_cond_kernel_template.py", "glm_cds_cond_link3_kernel.py", "3"),
    ("cds_cond_kernel_template.py", "glm_cds_cond_smoke1_kernel.py", "smoke1"),
    ("cds_cond_kernel_template.py", "glm_cds_cond_smoke2_kernel.py", "smoke2"),
]


@pytest.mark.parametrize("template,kernel", TEMPLATE_KERNEL_PAIRS)
def test_every_emitted_kernel_is_current_with_its_template_and_payload(template, kernel):
    """A stale kernel is what gets PUSHED, so staleness is checked for all three, not one.

    THIS DELIBERATELY RE-INTRODUCES THE FRAMING THE MODULE DOCSTRING REJECTS, and the distinction is
    worth stating rather than glossing. That docstring's objection -- a fresh-build-vs-committed
    comparison "conflates a builder regression with ordinary source drift and would have to be
    re-baselined after every edit" -- is correct about BUILDER EQUIVALENCE, which is why
    test_a_fresh_build_equals_the_pre_change_builder loads the old builder out of git instead and is
    robust to source edits by construction.

    But STALENESS is a different question, and for an artifact that gets pushed to a paid remote it
    is the more expensive one. Here the "re-baselining burden" is not busywork: re-emitting the
    kernel is the step you MUST perform before pushing anyway, so a test that forces it is making a
    required action unskippable rather than inventing an obligation. During the 2026-12-12 dry-run
    plan the staleness fired twice in one session -- once after editing the templates and once after
    adding the dry-run step cap -- and on both occasions the stale kernel was the thing that would
    have gone to Kaggle.
    """
    mod = _load()
    tpl = ROOT / "scripts" / "kaggle" / template
    out = ROOT / "scripts" / "kaggle" / kernel
    assert tpl.is_file() and out.is_file(), (template, kernel)
    fresh, _ = mod.build_body(tpl)
    committed = out.read_text(encoding="utf-8")
    fresh_text, fresh_p = _split_payload(fresh)
    comm_text, comm_p = _split_payload(committed)
    assert fresh_text == comm_text, (
        "%s is STALE against %s -- re-emit it:\n"
        "  uv run python scripts/kaggle/build_glm_cds_capacity_kernel.py \\\n"
        "      --template scripts/kaggle/%s --out %s" % (kernel, template, template, kernel))
    fm, cm = _members(fresh_p), _members(comm_p)
    assert set(fm) == set(cm), "payload file SET drifted in %s" % (kernel,)
    drifted = sorted(k for k in fm if fm[k] != cm[k])
    assert drifted == [], (
        "payload drift in %s: %r -- a payloaded source changed and the kernel was not re-emitted"
        % (kernel, drifted))


def test_the_drift_check_covers_every_kernel_the_builder_can_emit():
    """Non-vacuity, and the guard against the hand-listed-set failure the pairs above describe."""
    kaggle = ROOT / "scripts" / "kaggle"
    on_disk = {p.name for p in kaggle.glob("glm_cds_*_kernel.py")}
    covered = {k for _, k in TEMPLATE_KERNEL_PAIRS} | {k for _, k, _ in LINK_KERNEL_TRIPLES}
    assert on_disk == covered, (
        "emitted kernels on disk %r do not match the pairs this test covers %r -- a new kernel was "
        "added without extending the staleness check" % (sorted(on_disk), sorted(covered)))
    assert len(TEMPLATE_KERNEL_PAIRS) == 3
    assert len(LINK_KERNEL_TRIPLES) == 5          # 1, 2, 3 + the two transport smokes
    # every link recipe the builder offers must have an emitted kernel under test, or a recipe
    # could be added and pushed with nothing checking it
    assert {r for _, _, r in LINK_KERNEL_TRIPLES} == set(_load().LINK_RECIPES)


@pytest.mark.parametrize("template,kernel,recipe", LINK_KERNEL_TRIPLES)
def test_every_emitted_LINK_kernel_is_current_with_its_template_and_its_recipe(
        template, kernel, recipe):
    """A stale LINK kernel is the one that gets pushed to a paid remote with the wrong target."""
    mod = _load()
    tpl = ROOT / "scripts" / "kaggle" / template
    out = ROOT / "scripts" / "kaggle" / kernel
    assert tpl.is_file() and out.is_file(), (template, kernel)
    fresh, _ = mod.build_body(tpl)
    fresh, baked = mod.bake_link(fresh, mod.LINK_RECIPES[recipe])
    assert baked, "recipe %r baked nothing, so this check compares two unbaked kernels" % recipe
    fresh_text, fresh_p = _split_payload(fresh)
    comm_text, comm_p = _split_payload(out.read_text(encoding="utf-8"))
    assert fresh_text == comm_text, (
        "%s is STALE against %s + recipe %r -- re-emit it:\n"
        "  uv run python scripts/kaggle/build_glm_cds_capacity_kernel.py \\\n"
        "      --template scripts/kaggle/%s --out %s --link %s"
        % (kernel, template, recipe, template, kernel, recipe))
    fm, cm = _members(fresh_p), _members(comm_p)
    assert set(fm) == set(cm), "payload file SET drifted in %s" % (kernel,)
    assert sorted(k for k in fm if fm[k] != cm[k]) == [], "payload drift in %s" % (kernel,)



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
