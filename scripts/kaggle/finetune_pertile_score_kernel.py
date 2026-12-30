"""Per-tile held-out predictions for the nine fine-tuned PromoterAtlas checkpoints. CPU only.

WHY THIS EXISTS. The fine-tuned encoder beats the frozen one on 9 of 9 seeds
(`wiki/finetune_beats_frozen_2026-12-30.json`), but that comparison is not composition-adjusted:
a fine-tuned model could simply be better at reading GC content. Adjusting needs the per-tile
PREDICTIONS, which no committed file holds for this arm -- only the per-epoch curves are stored.
This kernel produces them, and nothing else. It trains nothing.

WHY KAGGLE, AND WHY CPU. The pass is ~46 minutes of CPU inference (measured: 42.5 seq/s on the
laptop), which the standing compute-placement rule keeps off the laptop; server2 was offline.
The model has 1,847,428 parameters, so it needs no GPU and spends none of the weekly GPU quota.

TWO GATES, BOTH BEFORE ANY NUMBER IS TRUSTED, because this file RE-IMPLEMENTS the repo's
`_onehot` / `_build_trainable` / `predict_in_chunks` so it can run without the repo:
  1. HARNESS GATE: predictions for seed 0's first 512 held-out tiles must match a reference slice
     produced locally by the repo's own `predict_in_chunks` (max abs diff under REF_TOL).
  2. RECONCILE GATE: each seed's held-out Spearman must reproduce the final value of the curve
     stored in its own checkpoint (rounded to 4 dp there) within CURVE_TOL.
A failed gate is RECORDED per seed and the run exits non-zero AFTER writing what it has, so a
failure is a readable artifact rather than a missing one.

LOCAL DRY RUN (seconds):  FT_INPUT=.s2probe/ftscore/inputs FT_OUT=.s2probe/ftscore/out \
    python scripts/kaggle/finetune_pertile_score_kernel.py --seeds 0 --limit 512
A limited run SKIPS the reconcile gate (a 512-tile Spearman is not the full-set one) and stamps
`DRYRUN_NOT_A_RESULT` into its output.
"""
import argparse
import glob
import importlib.util
import json
import os
import sys
import time

import numpy as np

REF_TOL = 1e-3
CURVE_TOL = 6e-4
CHUNK = 512
NUC = {"A": 0, "C": 1, "G": 2, "T": 3}
EXPECTED_PARAMS = 1_847_428


def find_input():
    env = os.environ.get("FT_INPUT")
    if env:
        return env
    hits = glob.glob("/kaggle/input/**/tiles_and_splits.json", recursive=True)
    if not hits:
        raise SystemExit("REFUSE: tiles_and_splits.json not found under /kaggle/input")
    return os.path.dirname(hits[0])


def onehot(seqs, length):
    import torch
    X = np.zeros((len(seqs), 4, length), dtype=np.float32)
    for b, s in enumerate(seqs):
        for j, ch in enumerate(s):
            k = NUC.get(ch)
            if k is not None:
                X[b, k, j] = 1.0
    return torch.from_numpy(X)


def predict(enc, head, X):
    import torch
    enc.eval()
    outs = []
    with torch.no_grad():
        for i in range(0, len(X), CHUNK):
            z = enc(X[i:i + CHUNK], return_latent=True)[2]
            outs.append(head(z.mean(dim=2)).squeeze(-1).numpy())
            del z
    return np.concatenate(outs) if outs else np.zeros(0)


def spearman(a, b):
    from scipy.stats import spearmanr
    return float(spearmanr(a, b).correlation)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", default="0,1,2,3,4,5,6,7,8")
    ap.add_argument("--limit", type=int, default=0, help="dry run: score only the first N held-out tiles")
    args = ap.parse_args(argv)
    import torch
    import torch.nn as nn

    inp = find_input()
    out_dir = os.environ.get("FT_OUT", "/kaggle/working")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "finetune_arm_pertile.json")
    torch.set_num_threads(max(1, os.cpu_count() or 1))

    spec = importlib.util.spec_from_file_location("pa_dt", os.path.join(inp, "dna_transformer.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    d = json.load(open(os.path.join(inp, "tiles_and_splits.json")))
    seqs, expr, L = d["seqs"], np.asarray(d["expression"], dtype=float), d["length"]
    assert len(seqs) == d["n_tiles"] == 44106, "tile count %d" % len(seqs)

    result = {"_schema": "finetune-arm-pertile-v1", "rung": "finetuned_encoder_linear_head_epoch6",
              "n_tiles": len(seqs), "chunk": CHUNK, "limit": args.limit,
              "torch": torch.__version__, "threads": torch.get_num_threads(),
              "gates": {"harness": None, "reconcile": {}}, "per_seed": {}, "timing_s": {}}
    if args.limit:
        result["DRYRUN_NOT_A_RESULT"] = True
    failed = []
    for s in [x.strip() for x in args.seeds.split(",") if x.strip()]:
        t0 = time.time()
        enc = mod.DNATransformer(dim=128, n_blocks=8, n_heads=8)
        n = sum(p.numel() for p in enc.parameters())
        assert n == EXPECTED_PARAMS, "%d params" % n
        head = nn.Linear(128, 1)
        st = torch.load(os.path.join(inp, "seed_%s_weights.pt" % s), map_location="cpu", weights_only=True)
        enc.load_state_dict(st["enc"], strict=True)
        head.load_state_dict(st["head"], strict=True)
        idx = d["val_indices"][s]
        if args.limit:
            idx = idx[:args.limit]
        if s == "0":
            ref = np.asarray(d["ref_seed0_first512"], dtype=float)
            got = predict(enc, head, onehot([seqs[i] for i in d["val_indices"]["0"][:512]], L))
            diff = float(np.max(np.abs(got - ref)))
            ok = diff < REF_TOL
            result["gates"]["harness"] = {"max_abs_diff_vs_repo_runner": diff, "tol": REF_TOL, "passed": ok}
            print("HARNESS GATE seed0 first512: max|diff|=%.2e %s" % (diff, "PASS" if ok else "FAIL"), flush=True)
            if not ok:
                failed.append("harness")
        pred = predict(enc, head, onehot([seqs[i] for i in idx], L))
        rho = spearman(pred, expr[idx])
        rec = {"tile_indices": [int(i) for i in idx], "pred": [round(float(x), 6) for x in pred],
               "spearman": round(rho, 6)}
        if not args.limit:
            want = d["committed_curves"][s][-1]
            ok = abs(rho - want) <= CURVE_TOL
            result["gates"]["reconcile"][s] = {"kernel": round(rho, 6), "checkpoint_curve_final": want,
                                              "delta": round(rho - want, 6), "passed": ok}
            if not ok:
                failed.append("reconcile:%s" % s)
            print("seed %s: spearman %.4f vs curve %.4f %s" % (s, rho, want, "PASS" if ok else "FAIL"), flush=True)
        else:
            print("seed %s (limit %d): spearman %.4f" % (s, args.limit, rho), flush=True)
        result["per_seed"][s] = rec
        result["timing_s"][s] = round(time.time() - t0, 1)
        result["failed_gates"] = failed
        tmp = out_path + ".tmp"
        json.dump(result, open(tmp, "w"))
        os.replace(tmp, out_path)
        print("  seed %s done in %.0f s; wrote %s" % (s, time.time() - t0, out_path), flush=True)
    print("DONE seeds=%d failed_gates=%s" % (len(result["per_seed"]), failed), flush=True)
    return 3 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
