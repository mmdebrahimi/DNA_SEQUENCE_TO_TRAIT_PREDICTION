#!/usr/bin/env python
"""Reconcile one CDS-chain link against the link before it. The added-steps gate, for THIS kernel.

WHY THIS EXISTS RATHER THAN `reconcile_finetune_session.py`. The Arm B bar named that script as a
non-negotiable between links, and it CANNOT READ THIS KERNEL. Measured: it selects files with
`scripts/finetune_arm_run.py::CKPT_NAME_RE` = '^(seed|null)_\\d+(_curve\\.json|\\.pt)$' and
reconciles per-EPOCH curves; this kernel writes `cds_cond_results.json`, `arm_<label>_<set>_s<seed>
.json` and `chain_state.pt`. Not one filename matches, so it would report ZERO accumulated progress
for a link that trained correctly -- a requirement copied across kernel families, failing by
reporting a false zero. (Bar amendment 8A re-points the requirement here; it does not relax it.)

WHAT IT PROVES AND WHAT IT DOES NOT. It proves the chain ADVANCED and that the WEIGHTS CARRIED OVER:
the link resumed from exactly the step the previous link saved, it skipped the rate probe, its
optimizer came back with real state, the adapter it loaded hashes to what was saved, and the step
count went up. It does NOT prove resume EQUIVALENCE to an uninterrupted run -- that is what
`verify_chain_on_real_kernel.py` establishes locally, and it cannot be re-established remotely
because training here is unseeded by design.

  uv run python scripts/kaggle/reconcile_cds_chain.py --link <pulled_dir_or_results.json> \\
      [--against <previous link's results.json>] [--expect-target N] [--out wiki/....json]

Exit 0 reconciled / 1 a property failed / 2 the inputs could not be read.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ARM = "cond"
#: Bar AMENDMENT_8C. The null and the uniform ceiling are functions of (corpus, natural_set, seed,
#: markov order) and NOT of the model -- measured as bit-identical across arms at all 10 cells of
#: the committed Arm A run. They are therefore the fingerprint of the SCORING SUBSTRATE, which is
#: exactly what a paired cross-link contrast must hold fixed. Committed here so the gate cannot be
#: re-derived after a result is seen.
SUBSTRATE = ROOT / "wiki" / "glm_cds_cond_arm_b_bar_amendment8_2026-12-13.json"
#: Bar AMENDMENT_9A. `base` is the UNTRAINED model, so its score carries no training at all and is a
#: pure function of (weights, corpus, seed) through the GPU SAMPLING path -- the one thing
#: AMENDMENT_8C's substrate fingerprint does NOT cover. If sampling is reproducible across sessions
#: base must reproduce exactly; if it is not, base is where that shows.
BASE_REF = ROOT / "wiki" / "glm_cds_cond_arm_b_bar_amendment9_2026-12-13.json"


def load_results(spec: str) -> dict:
    p = Path(spec)
    if p.is_dir():
        hits = sorted(p.rglob("cds_cond_results.json"))
        if len(hits) != 1:
            raise SystemExit("REFUSE: %d cds_cond_results.json under %s. Reconcile ONE link at a "
                             "time, or the comparison silently mixes two runs." % (len(hits), p))
        p = hits[0]
    if not p.is_file():
        raise SystemExit("REFUSE: no results file at %s" % p)
    return json.loads(p.read_text(encoding="utf-8"))


def notes(res: dict, name: str, arm: str | None = ARM) -> list[dict]:
    out = [s for s in res.get("steps", []) if s.get("step") == name]
    if arm is not None:
        out = [s for s in out if s.get("arm") in (arm, None)]
    return out


def check_substrate(res: dict, fails: list[str]) -> dict:
    """Cross-link substrate identity, against the committed reference. Scored links only."""
    if not SUBSTRATE.is_file():
        fails.append("the committed substrate reference %s is missing, so cross-link pairing "
                     "cannot be checked at all" % SUBSTRATE)
        return {"checked": False}
    ref = json.loads(SUBSTRATE.read_text(encoding="utf-8"))
    gate = ref["AMENDMENT_8C_THE_DEFINING_CONTRAST_SPANS_TWO_SESSIONS_AND_THE_BAR_CALLED_IT_IN_RUN"][
        "CROSS_LINK_SUBSTRATE_IDENTITY_GATE"]
    got_sha = (res.get("manifest") or {}).get("corpus_sha256")
    want_sha = gate["corpus_sha256_must_equal"]
    rep = {"checked": True, "corpus_sha256_matches": got_sha == want_sha,
           "corpus_sha256": got_sha, "cells_compared": 0, "cells_differing": []}
    if got_sha != want_sha:
        fails.append("corpus_sha256 %r != the committed %r -- this link and Arm A are NOT the same "
                     "substrate, so nothing cross-link is comparable" % (got_sha, want_sha))
    if not res.get("arms"):
        rep["note"] = "this link scored nothing; substrate identity is not applicable to it"
        rep["checked"] = False
        return rep
    want_cells = gate["per_cell_null_and_uniform_must_equal_EXACTLY"]
    for a in res["arms"]:
        key = "%s|%s" % (a["natural_set"], a["seed"])
        want = want_cells.get(key)
        if want is None:
            continue
        r = a.get("result") or {}
        for field in ("null", "uniform"):
            got = r.get(field) or {}
            for mode, v in want[field].items():
                rep["cells_compared"] += 1
                if got.get(mode) != v:
                    rep["cells_differing"].append(
                        {"cell": key, "field": field, "mode": mode,
                         "got": got.get(mode), "want": v, "arm": a.get("arm")})
    if rep["cells_differing"]:
        fails.append("%d null/uniform values differ from the committed Arm A substrate (e.g. %s). "
                     "The two duration points were not scored against the same nulls, so a paired "
                     "margin across links is not admissible."
                     % (len(rep["cells_differing"]), rep["cells_differing"][0]))
    return rep


def base_values(res: dict) -> dict:
    """Per-cell base MODEL scores, keyed `<natural_set>|<seed>`. Empty if this link scored no base."""
    out = {}
    for a in res.get("arms", []):
        if a.get("arm") == "base":
            out["%s|%s" % (a["natural_set"], a["seed"])] = (a.get("result") or {}).get("model")
    return out


def check_base_reproduction(cur: dict, prev: dict | None, fails: list[str]) -> dict:
    """AMENDMENT_9A. Link 1 against Arm A's committed base; a later link against the link before it.

    WHY THIS IS A SEPARATE GATE FROM THE SUBSTRATE ONE. The nulls and ceilings prove the two duration
    points were scored against the same corpus, sets and seeds. They say nothing about GPU SAMPLING,
    which is where a model score comes from and which differs in machine and session between link 1
    and link 3. Base shares that path and carries no adapter, so it isolates it.
    """
    got = base_values(cur)
    rep = {"checked": bool(got), "cells_compared": 0, "cells_differing": [], "source": None}
    if not got:
        rep["note"] = "this link scored no base arm, so the sampling path is not checkable here"
        return rep
    if prev is not None and base_values(prev):
        want, rep["source"] = base_values(prev), "the previous link"
    else:
        if not BASE_REF.is_file():
            fails.append("the committed base reference %s is missing, so the cross-session "
                         "sampling path cannot be checked at all" % BASE_REF)
            return rep
        ref = json.loads(BASE_REF.read_text(encoding="utf-8"))
        want = ref["AMENDMENT_9A_8C_COVERS_THE_SUBSTRATE_AND_NOT_THE_SAMPLING_PATH"][
            "THE_BASE_REPRODUCTION_GATE"]["arm_A_committed_base_model_values"]
        rep["source"] = "Arm A's committed base values"
    for cell, modes in sorted(want.items()):
        have = got.get(cell) or {}
        for mode, v in modes.items():
            rep["cells_compared"] += 1
            if have.get(mode) != v:
                rep["cells_differing"].append({"cell": cell, "mode": mode,
                                               "got": have.get(mode), "want": v})
    if rep["cells_differing"]:
        fails.append(
            "base does NOT reproduce %s at %d of %d cells (e.g. %s). Base is the UNTRAINED model, "
            "so this is the GPU sampling path differing across sessions, not training noise. Under "
            "AMENDMENT_9A the cross-session paired margin becomes inadmissible and the duration "
            "contrast reverts to DIRECTION ONLY."
            % (rep["source"], len(rep["cells_differing"]), rep["cells_compared"],
               rep["cells_differing"][0]))
    return rep


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--link", required=True, help="pulled dir or cds_cond_results.json for THIS link")
    ap.add_argument("--against", default=None, help="the PREVIOUS link's results.json (omit for link 1)")
    ap.add_argument("--expect-target", type=int, default=None,
                    help="this link's baked cumulative step target")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    try:
        cur = load_results(a.link)
        prev = load_results(a.against) if a.against else None
    except SystemExit as exc:
        print(str(exc), file=sys.stderr)
        return 2

    fails: list[str] = []
    rep: dict = {"record": "cds-chain-link-reconciliation", "link": a.link, "against": a.against}

    status = cur.get("status")
    rep["status"] = status
    if status != "COMPLETE":
        fails.append("link status is %r, not COMPLETE" % status)
    if str(cur.get("verdict", "")).startswith("SYNTHETIC_DRYRUN") or cur.get("VERDICT_IS_NOT_A_RESULT"):
        fails.append("this is a SYNTHETIC dry run, not a remote result")
    # AND THE CASE THE VERDICT MARKER CANNOT COVER. A training-only link (LINK_SCORE=none) returns
    # before the scoring grid, so `scoring_is_SYNTHETIC_DRYRUN` is never set and the verdict is
    # absent -- a stubbed middle link would otherwise reconcile exactly like a real one. The stub
    # marks itself in `dryrun_scope` regardless of whether it scores, so that is what is checked.
    if cur.get("dryrun_scope") is not None:
        fails.append("this link ran under the LOCAL STUB (dryrun_scope is present), so its step "
                     "counts describe a stub and not a trained model. Reconciling it would report "
                     "a dry run as remote progress.")

    trained = notes(cur, "trained")
    rep["steps_done"] = trained[-1].get("steps_done") if trained else None
    if not trained:
        fails.append("no `trained` note for arm %s: the link did not train it" % ARM)

    written = notes(cur, "chain_checkpoint_written")
    written = [w for w in written if w.get("arm") == ARM]
    rep["checkpoint_at_step"] = written[-1].get("at_step") if written else None
    rep["checkpoint_digest"] = written[-1].get("trainable_digest") if written else None
    if not written:
        fails.append("this link wrote NO checkpoint for arm %s, so no later link can resume" % ARM)

    short = [s for s in cur.get("link_shortfalls", []) if s.get("arm") == ARM]
    rep["shortfall"] = short[-1] if short else None

    if prev is None:
        rep["link_position"] = "first (nothing to resume from)"
        if notes(cur, "chain_resumed"):
            fails.append("link 1 reports chain_resumed; it should have started fresh")
    else:
        rep["link_position"] = "resumed"
        prev_written = [w for w in notes(prev, "chain_checkpoint_written") if w.get("arm") == ARM]
        if not prev_written:
            fails.append("the PREVIOUS link wrote no checkpoint for arm %s" % ARM)
        else:
            prev_step = prev_written[-1].get("at_step")
            prev_digest = prev_written[-1].get("trainable_digest")
            rep["previous_at_step"], rep["previous_digest"] = prev_step, prev_digest
            resumed = notes(cur, "chain_resumed")
            if not resumed:
                fails.append("no chain_resumed note: this link started FRESH while being given a "
                             "checkpoint, which adds steps and discards every prior one")
            else:
                r = resumed[-1]
                if r.get("from_step") != prev_step:
                    fails.append("resumed from step %r but the previous link saved %r"
                                 % (r.get("from_step"), prev_step))
                if r.get("probe_skipped") is not True:
                    fails.append("the rate probe re-ran, retraining batches 0-5 and inflating the "
                                 "cumulative count against the chain's own target")
                if not r.get("optimizer_state_entries"):
                    fails.append("the optimizer was restored with EMPTY state, so AdamW's moments "
                                 "were silently zeroed at the link boundary")
                rep["optimizer_state_entries"] = r.get("optimizer_state_entries")
            # THE NOTE THE KERNEL WRITES AND THEN CONTINUES PAST. `cuda_rng_restore_failed` is
            # recorded rather than raised on purpose -- a diagnostic must not kill a paid run -- but
            # its own stated impact is that "dropout masks diverge from the uninterrupted stream;
            # this link is not bit-equivalent to one", which is precisely the property this chain
            # exists to preserve. Nothing read it until now, so a link could have carried a broken
            # dropout stream through a clean reconciliation.
            rng_fail = notes(cur, "cuda_rng_restore_failed", arm=None)
            if rng_fail:
                fails.append("cuda_rng_restore_failed: %r. LoRA dropout draws from the CUDA "
                             "generator, so this link's masks diverge from an uninterrupted run's "
                             "even though it resumed and added steps."
                             % (rng_fail[-1].get("error") or "")[:160])
            rep["cuda_rng_restore_failed"] = bool(rng_fail)
            ver = notes(cur, "adapter_roundtrip_verified")
            if not ver:
                fails.append("no adapter_roundtrip_verified note: the resumed weights were never "
                             "checked against what was saved")
            elif prev_digest and ver[-1].get("digest") != prev_digest:
                fails.append("the resumed adapter hashes to %r but the previous link saved %r -- "
                             "these are not the same weights"
                             % (ver[-1].get("digest"), prev_digest))
            # THE QUESTION THAT DECIDES WHETHER TO KEEP CHAINING.
            if trained and rep.get("previous_at_step") is not None:
                added = (trained[-1].get("steps_done") or 0) - prev_step
                rep["steps_added"] = added
                if added <= 0:
                    fails.append("this link ADDED %d steps. A link that seeds correctly and adds "
                                 "nothing is a STALL: stop the chain and apply the bar's stall "
                                 "rule rather than pushing another link." % added)
        prev_sha = (prev.get("manifest") or {}).get("corpus_sha256")
        cur_sha = (cur.get("manifest") or {}).get("corpus_sha256")
        if prev_sha != cur_sha:
            fails.append("corpus_sha256 changed between links (%r -> %r): one training run would "
                         "be continuing across two different corpora" % (prev_sha, cur_sha))

    if a.expect_target is not None:
        rep["expected_target"] = a.expect_target
        if trained and trained[-1].get("steps_done") != a.expect_target:
            fails.append("steps_done %r != this link's baked target %d (a shortfall is a "
                         "first-class outcome -- read link_shortfall before adding a link)"
                         % (trained[-1].get("steps_done"), a.expect_target))

    rep["substrate"] = check_substrate(cur, fails)
    rep["base_reproduction"] = check_base_reproduction(cur, prev, fails)
    rep["RECONCILED"] = not fails
    rep["failures"] = fails
    rep["what_this_does_not_prove"] = (
        "resume EQUIVALENCE to an uninterrupted run. This shows the chain advanced and the weights "
        "carried over; equivalence is established locally by verify_chain_on_real_kernel.py and "
        "cannot be re-established remotely because training is unseeded.")

    print(json.dumps(rep, indent=1))
    if a.out:
        Path(a.out).write_text(json.dumps(rep, indent=1) + "\n", encoding="utf-8")
        print("\nwrote %s" % a.out)
    print("\nVERDICT: %s" % ("RECONCILED" if not fails else "NOT RECONCILED"))
    return 0 if not fails else 1


if __name__ == "__main__":
    raise SystemExit(main())
