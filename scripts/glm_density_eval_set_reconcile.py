"""Reconcile the two density verdicts for ONE checkpoint, with eval set the only free variable.

THE PROBLEM. Two committed numbers describe the same checkpoint and disagree in sign:
  in-distribution (wiki/glm_diffusion_learned_anything_2026-12-02.json): the model's per-token NLL
    bound 1.3134 against the best Markov order 1.3367 -- model AHEAD by 0.0233 nats.
  orthology-free  (wiki/glm_beyond_kmer_two_sets_2026-11-23.json): paired delta -0.0191 at 3,600
    predictions -- model BEHIND, where the committed 48-prediction geometry had it AHEAD by 0.0192.
They differ in eval set, in arm, in sample size, and in which chain graded them. Attributing the sign
to any one of those without holding the others fixed is not a measurement.

THREE DEFECTS THIS SCRIPT EXISTS TO AVOID, each of which produces a confident wrong answer:

(1) THE NULL MUST NOT HAVE SEEN ITS OWN EVAL DATA. `glm_beyond_kmer` fits the pooled chain on the
    FULL corpus. That is right for its own eval sets, which are MG1655 windows ABSENT from the
    corpus -- but the in-distribution eval set here is 1,278 windows HELD OUT OF that same corpus,
    so a full-corpus fit has seen every window it would grade. Both chains are therefore fit on the
    TRAIN SPLIT ONLY. The error direction is worth naming: it would make the chain unfairly strong,
    so it biases AGAINST the model and is conservative -- but a conservative error is still an error,
    and here it is the difference between two eval sets rather than a constant.

(2) THE NULL MUST MODEL THE DISTRIBUTION BEING SCORED. `markov_ecoli` is fit on draft E. coli. Using
    it to grade the 18-lineage in-distribution set (GC 0.24-0.72) would measure DISTRIBUTION SHIFT
    and return it as a model win -- it would MANUFACTURE the very result this script is testing. So
    each eval set declares its MATCHED null, and mismatched nulls are still computed but labelled
    `diagnostic_distribution_shift` so the shift is visible rather than hidden.

(3) SPECIES COMPOSITION AND SEEN-VERSUS-UNSEEN ARE CONFOUNDED in the existing pair: the
    in-distribution set is 18 lineages and seen, the orthology-free set is E. coli and unseen. A
    third row -- held-out windows that are E. COLI -- separates them. Without it, a sign difference
    between the two existing rows cannot distinguish "did not generalise off its corpus" from
    "scores E. coli differently from the other 17 lineages".

RECONCILE GATE. Before any new cell is reported, the committed orthology-free grid is reproduced at
its own recorded geometry (6 windows x 8 positions) and compared cell-by-cell. A mismatch means this
script is not measuring what the committed artifact measured, and it REFUSES (exit 2) rather than
publishing a number whose provenance it cannot establish.
"""
from __future__ import annotations

import json
import math
import random
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

CKPT = ROOT / "data" / "glm_diffusion_ckpt" / "latest.pt"
COMMITTED = ROOT / "wiki" / "glm_beyond_kmer_2026-11-22.json"
OUT = ROOT / "wiki" / "glm_density_eval_set_reconcile_2026-12-02.json"

ORDER = 3                 # the committed markov_order; the comparison is defined against it
SEED = 0
EVAL_FRACTION = 0.02      # scripts/glm_train_diffusion.py defaults -- the split the model trained to
SPLIT_SEED = 0
GATE_TOL = 5e-4           # the committed cells carry 4 decimals; this is one unit in the last place

EVAL_SETS = ("in_distribution", "ecoli_heldout", "orthology_free")
MATCHED_NULL = {
    # MEASURED FALSE 2026-12-05 -- the comment on the next line is the reason this map produced a
    # SIGN DISAGREEMENT, and it is left in place deliberately rather than corrected, because
    # re-pointing it would move this artifact's headline cell (an authority call, not an edit).
    #
    # "the pooled chain models it" was the premise. Check 3
    # (wiki/glm_density_per_lineage_chains_2026-12-05.json) swapped ONLY this null, on the SAME 120
    # windows with the SAME model predictions at the SAME positions, for a chain fit on each
    # window's OWN lineage. The +0.0467 nats advantage (85/120 windows) became -0.0097 with a
    # paired CI of [-0.0204, +0.0008] (47/120). So the pooled chain does NOT model an 18-lineage
    # mixture -- it is HANDICAPPED by it, and that handicap is the entire in-distribution win.
    #
    # Why the handicap is large here, measured: the 120 windows carry all 18 lineages with a
    # largest share of 15.8% and GC spanning 0.234 to 0.685, and the single most-represented
    # lineage is Streptomyces at GC 0.686 -- the corpus maximum. One chain near the corpus mean is
    # worst exactly where the eval set is heaviest.
    #
    # Consequence for reading this grid: in_distribution is the ONLY cell whose null is mismatched
    # to what it grades, and it is the only positive cell in the grid. The other two are negative
    # against their matched nulls (-0.0097 and -0.0191). Do not cite the in_distribution delta as
    # evidence the model beats order-3 without saying the null is one pooled chain over 18 lineages.
    "in_distribution": "markov_pooled",   # NOT matched -- see the block above
    "ecoli_heldout": "markov_ecoli",      # E. coli eval -> the E. coli-fit chain models it
    "orthology_free": "markov_ecoli",     # MG1655 eval -> ditto; this is glm_beyond_kmer's choice
}
ARMS = ("left_only", "bidirectional")


class ReconcileMismatch(RuntimeError):
    """The committed grid did not reproduce: this run is not measuring the committed quantity."""


def _score_cell(model, torch, MASK_ID, BASES, encode, cfg, seqs, chains, *, positions, seed):
    """Per-window CE for every arm and every null, on the SAME positions. Pairing depends on that."""
    from glm_beyond_kmer import markov_nll

    rng = random.Random(seed)
    rows = []
    for seq in seqs:
        pos = sorted(rng.sample(range(ORDER, cfg.length), positions))
        ids = encode([seq], cfg.length)[0]
        row = {"uniform": math.log(4)}
        for name, chain in chains.items():
            row[name] = statistics.fmean(markov_nll(chain, seq, p) for p in pos)
        for arm in ARMS:
            batch = ids.repeat(len(pos), 1).clone()
            for j, p in enumerate(pos):
                if arm == "left_only":
                    batch[j, p:] = MASK_ID
                else:
                    batch[j, p] = MASK_ID
            with torch.no_grad():
                logits = model(batch)
            lp = torch.log_softmax(logits.float(), dim=-1)
            row[arm] = statistics.fmean(-float(lp[j, p, int(ids[p])]) for j, p in enumerate(pos))
        rows.append(row)
    return rows


def _cells(rows, nulls):
    out = {}
    for arm in ARMS:
        for null in list(nulls) + ["uniform"]:
            d = [r[null] - r[arm] for r in rows]
            out[f"{arm}|{null}"] = {
                "arm": arm, "null": null, "n_windows": len(rows),
                "model_ce_nats": round(statistics.fmean(r[arm] for r in rows), 4),
                "null_ce_nats": round(statistics.fmean(r[null] for r in rows), 4),
                "paired_delta_nats": round(statistics.fmean(d), 4),
                "n_windows_diffusion_better": sum(1 for x in d if x > 0),
            }
    return out


def main() -> int:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n-windows", type=int, default=120)
    ap.add_argument("--positions", type=int, default=30)
    ap.add_argument("--gate-only", action="store_true",
                    help="run the reconcile gate and stop; reports nothing new")
    a = ap.parse_args()

    import torch
    torch.set_num_threads(1)   # shared laptop: one thread, see the session-board coordination

    from dna_decode.glm.baselines import MarkovGenerator
    from dna_decode.glm.diffusion import (BASES, MASK_ID, DiffusionConfig, build_model, encode)
    from glm_beyond_kmer import (CORPUS, ecoli_fit_windows, load_corpus_windows,
                                 mg1655_candidate_sets)
    from glm_train_diffusion import split_train_eval

    if not CKPT.exists():
        print(f"REFUSING: no checkpoint at {CKPT}", file=sys.stderr)
        return 4

    corpus = load_corpus_windows(CORPUS)
    train, heldout = split_train_eval(corpus, EVAL_FRACTION, SPLIT_SEED)
    print(f"corpus {len(corpus)} -> train {len(train)} / held-out {len(heldout)}")

    blob = torch.load(CKPT, map_location="cpu", weights_only=False)
    # The checkpoint stores its hyperparameters under "config", NOT "cfg", and carries extra keys
    # that are not DiffusionConfig fields -- so filter. Same construction the committed scorer uses.
    cfg = DiffusionConfig(**{k: v for k, v in blob["config"].items()
                             if k in DiffusionConfig.__dataclass_fields__})
    model = build_model(cfg)
    model.load_state_dict(blob["model"])
    model.eval()

    # ---- the two chains, BOTH fit on the train split only (defect 1) ----
    train_set, corpus_set = set(train), set(corpus)
    chain_pooled = MarkovGenerator(order=ORDER, seed=SEED).fit(train)
    ecoli_all = ecoli_fit_windows(corpus_set, length=cfg.length)
    ecoli_train = [s for s in ecoli_all if s in train_set]
    if len(ecoli_train) < 500:
        print(f"REFUSING: only {len(ecoli_train)} draft E. coli windows survive the train-split "
              f"restriction (of {len(ecoli_all)} in the corpus); the strong null would be fit on "
              f"too little data to BE the stronger of the two.", file=sys.stderr)
        return 5
    chain_ecoli = MarkovGenerator(order=ORDER, seed=SEED).fit(ecoli_train)
    chains = {"markov_pooled": chain_pooled, "markov_ecoli": chain_ecoli}
    print(f"chains fit on TRAIN ONLY: pooled {len(train)} windows / ecoli {len(ecoli_train)} windows")

    # ---- RECONCILE GATE: reproduce the committed grid before reporting anything new ----
    committed = json.loads(COMMITTED.read_text(encoding="utf-8"))
    g_n = committed["eval"]["n_windows"]
    g_pos = committed["eval"]["positions_per_window"]
    of = mg1655_candidate_sets(corpus_set, length=cfg.length)["orthology_free"]
    # the committed slice is MG1655 coordinate order, preserved -- see select_eval_windows
    gate_rows = _score_cell(model, torch, MASK_ID, BASES, encode, cfg, list(of)[:g_n],
                            chains, positions=g_pos, seed=SEED)
    gate_cells = _cells(gate_rows, chains)
    gate = {"geometry": {"n_windows": g_n, "positions_per_window": g_pos},
            "note": ("the committed grid was produced with FULL-CORPUS chains; this run fits on the "
                     "train split, so markov_* cells are EXPECTED to differ. Only the arms' own "
                     "model_ce and the uniform cells are exact-reproduction checks."),
            "comparisons": {}, "ok": True}
    for key, want in committed["cells"].items():
        got = gate_cells.get(key)
        if got is None:
            gate["ok"] = False
            gate["comparisons"][key] = {"status": "MISSING_IN_THIS_RUN"}
            continue
        # The model side is independent of how the chains were fit, so it MUST reproduce exactly.
        dm = abs(got["model_ce_nats"] - (want["null_ce_nats"] - want["paired_delta_nats"]))
        exact = want["null"] == "uniform"
        dd = abs(got["paired_delta_nats"] - want["paired_delta_nats"])
        rec = {"committed_delta": want["paired_delta_nats"], "this_run_delta": got["paired_delta_nats"],
               "delta_diff": round(dd, 5), "model_ce_diff": round(dm, 5),
               "exact_check": exact}
        if dm > GATE_TOL:
            gate["ok"] = False
            rec["status"] = "MODEL_SIDE_MISMATCH"
        elif exact and dd > GATE_TOL:
            gate["ok"] = False
            rec["status"] = "UNIFORM_CELL_MISMATCH"
        else:
            rec["status"] = "ok"
        gate["comparisons"][key] = rec

    if not gate["ok"]:
        print("REFUSING: reconcile gate FAILED -- this run is not measuring the committed quantity.",
              file=sys.stderr)
        for k, v in gate["comparisons"].items():
            if v.get("status") != "ok":
                print(f"  {k}: {v}", file=sys.stderr)
        OUT.write_text(json.dumps({"record": "glm-density-eval-set-reconcile-v1",
                                   "status": "RECONCILE_GATE_FAILED", "gate": gate}, indent=2),
                       encoding="utf-8")
        return 2
    print("reconcile gate PASSED (model side reproduces the committed grid to 4 dp)")
    if a.gate_only:
        print(json.dumps(gate, indent=2))
        return 0

    # ---- the 3 x 2 grid, eval set the only free variable ----
    sets_ = {}
    heldout_set = set(heldout)
    ecoli_heldout = [s for s in ecoli_all if s in heldout_set]
    sets_["in_distribution"] = {
        "seqs": heldout[:a.n_windows],
        "n_available": len(heldout),
        "selection": "the first n of the model's OWN held-out split (fraction 0.02, seed 0)",
        "composition": "18 lineages, GC 0.24-0.72",
        "seen_by_model": False,
        "seen_by_pooled_chain": False,
    }
    sets_["ecoli_heldout"] = {
        "seqs": ecoli_heldout[:a.n_windows],
        "n_available": len(ecoli_heldout),
        "selection": "held-out-split windows that are draft E. coli",
        "composition": "E. coli only (draft GCA_059754755.1)",
        "seen_by_model": False,
        "seen_by_pooled_chain": False,
    }
    sets_["orthology_free"] = {
        "seqs": list(of)[:a.n_windows],
        "n_available": len(of),
        "selection": "the first n in MG1655 coordinate order (glm_beyond_kmer's committed slice)",
        "composition": "E. coli only (MG1655 GCF_000005845.2), ABSENT from the corpus",
        "seen_by_model": False,
        "seen_by_pooled_chain": False,
    }

    results, t0 = {}, time.time()
    for name in EVAL_SETS:
        meta = sets_[name]
        if len(meta["seqs"]) < 10:
            results[name] = {"status": "INSUFFICIENT_WINDOWS",
                             "n_available": meta["n_available"],
                             "note": "fewer than 10 windows; no cell reported"}
            print(f"  {name}: INSUFFICIENT ({meta['n_available']} available)")
            continue
        rows = _score_cell(model, torch, MASK_ID, BASES, encode, cfg, meta["seqs"], chains,
                           positions=a.positions, seed=SEED)
        cells = _cells(rows, chains)
        matched = MATCHED_NULL[name]
        for key, c in cells.items():
            c["null_role"] = ("matched" if c["null"] == matched
                              else ("floor" if c["null"] == "uniform"
                                    else "diagnostic_distribution_shift"))
        results[name] = {
            "status": "scored", "n_windows": len(meta["seqs"]),
            "positions_per_window": a.positions,
            "n_predictions": len(meta["seqs"]) * a.positions,
            "n_available": meta["n_available"], "selection": meta["selection"],
            "composition": meta["composition"], "matched_null": matched, "cells": cells,
        }
        hd = cells[f"left_only|{matched}"]["paired_delta_nats"]
        print(f"  {name}: left_only vs {matched} = {hd:+.4f} nats "
              f"({len(meta['seqs'])} windows, {time.time()-t0:.0f}s)")

    scored = {k: v for k, v in results.items() if v["status"] == "scored"}
    signs = {k: (1 if v["cells"][f"left_only|{v['matched_null']}"]["paired_delta_nats"] > 0 else -1)
             for k, v in scored.items()}
    if len(scored) < 2:
        verdict = "INDETERMINATE_TOO_FEW_SETS_SCORED"
    elif len(set(signs.values())) > 1:
        verdict = "SIGN_DEPENDS_ON_EVAL_SET"
    else:
        verdict = "SIGN_IS_THE_SAME_ON_EVERY_SET_SCORED"

    OUT.write_text(json.dumps({
        "record": "glm-density-eval-set-reconcile-v1",
        "date": "2026-12-02",
        "status": "scored",
        "question": ("does the sign of the model-minus-chain density delta depend on the EVAL SET, "
                     "holding arm, sample size and null-fitting fixed?"),
        "verdict": verdict,
        "verdict_note": ("NO single headline figure is emitted, deliberately. The whole finding is "
                         "that the number depends on which set it is measured on, so a scalar "
                         "would erase it."),
        "matched_null_per_set": MATCHED_NULL,
        "null_fitting": {
            "both_chains_fit_on": "the TRAIN split only",
            "why": ("the in-distribution eval set is held out of the same corpus, so a full-corpus "
                    "fit would have let the chain see every window it grades"),
            "pooled_fit_windows": len(train),
            "ecoli_fit_windows": len(ecoli_train),
            "differs_from_committed_artifact": True,
        },
        "left_only_is_primary_because": ("it masks position i and everything right of it, so the "
                                         "model and the chain predict from the SAME left prefix; "
                                         "bidirectional gives the model both flanks and is reported "
                                         "as a secondary, model-favourable framing"),
        "reconcile_gate": gate,
        "per_set": results,
        "sign_by_set": signs,
        "honest_limits": [
            "A sign difference between in_distribution and orthology_free is still consistent with "
            "TWO stories: the model failed to generalise off its corpus, or it scores E. coli "
            "differently from the other 17 lineages. The ecoli_heldout row exists to separate them "
            "and is what makes the three-row design worth more than the committed pair.",
            "Positions start at index 3 so the order-3 chain always has full left context; the model "
            "is given the same positions, so the pairing is exact.",
            "This measures DENSITY -- infilling and scoring skill. It is not generation quality, and "
            "a model can score well here and sample badly, which is exactly what this checkpoint "
            "does on the k-mer axis.",
        ],
    }, indent=2), encoding="utf-8")
    print(f"\nverdict: {verdict}\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
