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


def test_the_committed_kernel_still_matches_on_everything_but_payloaded_sources():
    """Narrower, and honest about what it can promise.

    The committed kernel's non-payload bytes come from the TEMPLATE, which this plan does not touch,
    and its payload member SET comes from FILES, which it does not touch either. Member CONTENT is
    allowed to differ for sources edited since the kernel was built -- that is ordinary drift, and
    the files that drifted are named rather than tolerated silently.
    """
    mod = _load()
    fresh, _ = mod.build_body()
    committed = COMMITTED.read_text(encoding="utf-8")
    fresh_text, fresh_p = _split_payload(fresh)
    comm_text, comm_p = _split_payload(committed)
    assert fresh_text == comm_text, "template-derived bytes drifted from the committed kernel"
    fm, cm = _members(fresh_p), _members(comm_p)
    assert set(fm) == set(cm), "payload file SET drifted from the committed kernel"
    drifted = sorted(k for k in fm if fm[k] != cm[k])
    assert drifted == [], (
        "payload drift vs the committed kernel: %r.\n"
        "The committed kernel is STALE: a payloaded source changed and the kernel was not "
        "re-emitted. Fix by re-emitting, not by widening this list --\n"
        "  uv run python scripts/kaggle/build_glm_cds_capacity_kernel.py \\\n"
        "      --template scripts/kaggle/cds_capacity_kernel_template.py \\\n"
        "      --out glm_cds_capacity_kernel.py\n"
        "This assertion was ['dna_decode/glm/corpus.py'] while the kernel was awaiting re-emission "
        "in the 2026-12-12 dry-run plan. It is [] now that it has been, and tightening it is the "
        "point: a stale kernel is exactly what gets PUSHED to Kaggle, and during that plan the "
        "staleness arose twice in one session -- once after editing the templates and once after "
        "adding the dry-run step cap." % (drifted,))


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
