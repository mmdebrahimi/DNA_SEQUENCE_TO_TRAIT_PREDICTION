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


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--template", default=None,
                    help="kernel body template (default: %s)" % TEMPLATE.name)
    ap.add_argument("--out", default=None,
                    help="emitted kernel filename under scripts/kaggle/ (default: %s)" % OUT_NAME)
    ap.add_argument("--extra-file", action="append", default=[],
                    help="repo-relative module to ADD to the payload, repeatable")
    a = ap.parse_args(argv)
    files = FILES + [f for f in a.extra_file if f not in FILES]
    body, n_payload = build_body(a.template, files)
    try:
        ast.parse(body)
    except SyntaxError as e:
        raise SystemExit("REFUSING to write a kernel that does not parse: line %d: %s -- %s"
                         % (e.lineno, e.msg, (e.text or "").rstrip()))
    out = ROOT / "scripts" / "kaggle" / (a.out or OUT_NAME)
    out.write_text(body, encoding="utf-8")
    print("wrote %s  (%d KB, payload %d KB, %d files)"
          % (out, len(body) // 1024, n_payload // 1024, len(files)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
