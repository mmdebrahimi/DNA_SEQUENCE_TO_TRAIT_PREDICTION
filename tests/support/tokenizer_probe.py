"""Compute every REAL-tokenizer fact the CDS tests need, in a SUBPROCESS, and print it as JSON.

WHY A SUBPROCESS AND NOT A FIXTURE. Loading the GENERator tokenizer with `trust_remote_code=True`
leaves this host's interpreter in a state where pytest's own `tmp_path` fixture crashes: a later
`os.mkdir` dies with `Windows fatal exception: access violation` inside `_pytest/tmpdir.py`.
Measured 2026-12-12 and ORDER-DEPENDENT -- `test_glm_cds_cond_masking.py` then
`test_glm_cds_cond_corpus.py` crashes, the reverse order passes 51/51. Default collection is
alphabetical, so an in-process load would make the FULL SUITE's result depend on file ordering, and
a suite that is red only in some selections trains readers to discount red.

A plain `import torch` does NOT do it (21/21 pass with torch pre-imported), so the trigger is the
remote-code tokenizer specifically, not the deep-learning stack. This is the same host instability
the project already records as "never run the full suite while a torch job holds a model".

Out-of-process also matches the dry-run driver, which executes the emitted kernel as a subprocess for
an independent reason -- so there is one story about where model code runs, not two.

Prints a single JSON object on stdout. Exit 0 on success, 2 when the snapshot is absent.
"""
from __future__ import annotations

import ast
import json
import os
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SNAPSHOT = Path(
    "D:/hf_cache/hub/models--GenerTeam--GENERator-v2-prokaryote-1.2b-base/snapshots/"
    "8b2f768b0d293953518ff91d34600f9322ef1f94"
)
COND = ROOT / "scripts" / "kaggle" / "cds_cond_kernel_template.py"


def _load_fn(path: Path, name: str):
    """Exec one function out of a kernel template, with `note` stubbed."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    fn = next(n for n in tree.body
              if isinstance(n, ast.FunctionDef) and n.name == name)
    ns: dict = {"note": lambda *a, **k: None}
    exec(compile(ast.Module(body=[fn], type_ignores=[]), "<fn>", "exec"), ns)
    return ns[name]


def _pairs(n, ctx=300, length=300, seed=11):
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        c = "".join(rng.choice("ACGT") for _ in range(ctx))
        d = "ATG" + "".join(rng.choice("ACGT") for _ in range(length - 3))
        out.append(c + d)
    return out


def main() -> int:
    if not SNAPSHOT.is_dir():
        print(json.dumps({"available": False, "snapshot": str(SNAPSHOT)}))
        return 2
    os.environ.setdefault("HF_HOME", "D:/hf_cache")
    from transformers import AutoTokenizer
    import transformers

    tok = AutoTokenizer.from_pretrained(str(SNAPSHOT), trust_remote_code=True)
    bos = tok.bos_token_id
    pairs = _pairs(16)
    p0 = pairs[0]

    whole_default = tok(p0)["input_ids"]
    whole_nospec = tok(p0, add_special_tokens=False)["input_ids"]
    ctx_default = tok(p0[:300])["input_ids"]
    cds_nospec = tok(p0[300:], add_special_tokens=False)["input_ids"]
    empty_default = tok("")["input_ids"]

    out = {
        "available": True,
        "transformers_version": transformers.__version__,
        "tokenizer_class": type(tok).__name__,
        "add_bos_token": bool(getattr(tok, "add_bos_token", False)),
        "add_eos_token": bool(getattr(tok, "add_eos_token", False)),
        "bos_token_id": bos,
        "pad_token_id": tok.pad_token_id,
        "padding_side": tok.padding_side,
        "vocab_size": int(tok.vocab_size),
        "len_pair_default": len(whole_default),
        "len_pair_nospecial": len(whole_nospec),
        "len_ctx_default": len(ctx_default),
        "len_cds_nospecial": len(cds_nospec),
        "halves_concat_equals_whole": (ctx_default + cds_nospec) == whole_default,
        "pair_first_token_is_bos": whole_default[0] == bos,
        "pair_bos_count": whole_default.count(bos),
        "empty_string_default": empty_default,
        # FakeTok's convention, for the non-vacuity check: 1 token per 3 bases, no specials.
        "faketok_len_for_600bp": 600 // 3,
    }

    # --- encode_conditioned, driven with the real tokenizer ---
    enc = _load_fn(COND, "encode_conditioned")

    ids, lab, att, st = enc(tok, pairs, 300, 512)
    rows = []
    for r in range(ids.shape[0]):
        n = int(att[r].sum())
        present = [int(x) for x in ids[r][:n]]
        rows.append({"first_is_bos": present[0] == bos, "bos_count": present.count(bos)})
    out["cond"] = {
        "stats": {k: (int(v) if hasattr(v, "item") else v) for k, v in st.items()},
        "all_rows_single_leading_bos": all(x["first_is_bos"] and x["bos_count"] == 1 for x in rows),
        "label_col0_all_masked": bool((lab[:, 0] == -100).all()),
        "n_examples": int(ids.shape[0]),
        "attn_row0_sum": int(att[0].sum()),
    }

    bare = [p[300:] for p in pairs[:10]]
    bids, blab, batt, bst = enc(tok, bare, 0, 512)
    out["bare"] = {
        "stats": {k: (int(v) if hasattr(v, "item") else v) for k, v in bst.items()},
        "label_col0_all_masked": bool((blab[:, 0] == -100).all()),
        "row0_equals_default_tokenization":
            [int(x) for x in bids[0][: int(batt[0].sum())]] == tok(bare[0])["input_ids"],
        "n_examples": int(bids.shape[0]),
    }

    # --- the BOS rail must REFUSE a tokenizer that never emits BOS (non-vacuity) ---
    class _NoBosTok:
        pad_token_id = tok.pad_token_id
        bos_token_id = tok.bos_token_id

        def __call__(self, s, add_special_tokens=True):
            return tok(s, add_special_tokens=False)

    try:
        enc(_NoBosTok(), _pairs(4), 300, 512)
        out["nobos_refused"] = False
        out["nobos_message"] = None
    except SystemExit as exc:
        out["nobos_refused"] = True
        out["nobos_message"] = str(exc)

    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
