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

import ast
import base64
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


def build_body() -> tuple[str, int]:
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        for rel in FILES:
            p = ROOT / rel
            if not p.is_file():
                raise SystemExit("missing source for the payload: %s" % rel)
            tf.add(p, arcname=rel)
    payload = base64.b64encode(buf.getvalue()).decode()
    template = TEMPLATE.read_text(encoding="utf-8")
    if "__PAYLOAD__" not in template:
        raise SystemExit("template has no __PAYLOAD__ placeholder; refusing to emit a kernel "
                         "that would unpack nothing")
    body = template.replace('"__PAYLOAD__"', '"' + payload + '"')
    if "__PAYLOAD__" in body:
        raise SystemExit("placeholder survived substitution; the quoting in the template changed")
    return body, len(payload)


def main(argv=None) -> int:
    body, n_payload = build_body()
    try:
        ast.parse(body)
    except SyntaxError as e:
        raise SystemExit("REFUSING to write a kernel that does not parse: line %d: %s -- %s"
                         % (e.lineno, e.msg, (e.text or "").rstrip()))
    out = ROOT / "scripts" / "kaggle" / OUT_NAME
    out.write_text(body, encoding="utf-8")
    print("wrote %s  (%d KB, payload %d KB, %d files)"
          % (out, len(body) // 1024, n_payload // 1024, len(FILES)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
