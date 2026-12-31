"""Score a GENERATED sample set against the frozen human design bar, and grade it.

    uv run python scripts/score_generated_design_bar.py \
        --samples <samples_CELL_size_seedN.tsv> --cell K562 [--manifest <run_manifest.json>]

WHY THIS EXISTS AND WHY IT LIVES HERE, NOT ON THE GPU HOST. The generator
(scripts/server1/glm_human_diffusion_server1.py) DELIBERATELY DOES NOT SCORE -- its own docstring
says so: if the GPU box scored its own output with its own re-derived oracle, every number it
produced would be a different generator seen through a different judge, and two runs would not be
comparable. It emits SAMPLES plus a MANIFEST. This is the repo-host half of that contract: ONE
frozen oracle, ONE reserved shard, every run scored the same way.

WHAT IT DOES NOT DO. It does not fit, tune or select anything on the held-out folds, and it does
not re-define a single comparator. The ceiling and the nulls were measured on 2026-11-22 and are
READ from their committed artifact; re-deriving them here would be a second definition of the
denominator the whole arm turns on.

THE RECONCILE GATE COMES FIRST, BEFORE ANY GENERATED SEQUENCE IS SCORED. This scorer refits the
oracle from scratch, so the first thing it must prove is that its oracle IS the committed one. It
recomputes `ceiling_diagnostics.all_held_out_records_rho` -- chosen because it is the one ceiling
quantity with NO seed in it (all held-out records per stratum, no sampling), so a mismatch is a
real divergence and never a draw. On mismatch it REFUSES and withholds every number, because a
scorer that silently disagrees with its own comparators reports a difference between two
instruments as a result about a generator.

THE GEOMETRY TRAP, FROM BOTH SIDES. The bar's primary geometry is element_200nt_adaptors_stripped.
Dataset rows carry 15 nt adaptors and must be stripped; generated samples are ALREADY element-only
and must NOT be. Feeding a 230 nt row to the oracle, or stripping an already-200 nt sample down to
170, both produce a number rather than an error. So the sample geometry is asserted, not assumed --
the mirror of the refusal that caught a 198 bp k-mer-framed shard being fed to this 200 bp arm.

FOLD 10 IS REFUSED BY DEFAULT. It is FINAL_ONLY reserved (wiki/human_final_shard_reservation_
2026-11-22.json). Scoring against it during development spends the one shard that exists to settle
the question at the end, and nothing would announce that it had been spent.

THE SECONDARY'S SUBTRAHEND IS AN OPEN USER DECISION, SO BOTH ANSWERS SHIP. The bar's secondary
compares top-target lift against the stratified null's. That null was ONE draw, and its own seed
spread was measured on 2026-12-31 (K562 sd 0.0752, HepG2 sd 0.0593) with the two cells' committed
draws erring in OPPOSITE directions. Which estimator the bar subtracts -- that single draw, or a
multi-seed mean -- is a USER AUTHORITY call that has been surfaced and NOT taken. So the verdict is
computed under BOTH and any disagreement is reported loudly, rather than one being picked quietly.
"""
from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dna_decode.glm.baselines import UniformGenerator  # noqa: E402
from dna_decode.glm.design_bar_verdict import (  # noqa: E402
    ArmScore, CellMeasurement, MissingMeasurement, grade_cell,
)
from dna_decode.glm.lentimpra import load_cell  # noqa: E402
from scripts.glm_copying_penalty import profile, verdict as copying_verdict  # noqa: E402
from scripts.glm_human_activity_oracle import (  # noqa: E402
    ADAPTOR, LOCAL_DIR, ORACLE_TRAIN_FOLDS, WORKING_HELD_OUT_FOLDS, spearman,
)
from scripts.glm_human_stratified_null import (  # noqa: E402
    ELEMENT_BP, GENERATOR_FOLDS, fit_oracle, quintiles,
)

NULL_ARTIFACT = ROOT / "wiki" / "glm_human_stratified_null_fold9_2026-11-22.json"
BAR_ARTIFACT = ROOT / "wiki" / "human_design_bar_2026-11-22.json"
SPREAD_ARTIFACT = ROOT / "wiki" / "null_lift_seed_spread_2026-12-31.json"
RECONCILE_TOL = 1e-4
N_BINS = 5
FINAL_ONLY_FOLD = 10


def _strip(s: str) -> str:
    return s[ADAPTOR:len(s) - ADAPTOR]


def read_samples(path: Path) -> list[tuple[int, str]]:
    """Read target_bin/sequence rows, asserting the geometry the oracle expects."""
    rows: list[tuple[int, str]] = []
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        if head[:2] != ["target_bin", "sequence"]:
            raise SystemExit("REFUSE: %s header is %r, expected ['target_bin','sequence']"
                             % (path.name, head[:2]))
        for i, line in enumerate(fh, start=2):
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                raise SystemExit("REFUSE: %s line %d has %d fields" % (path.name, i, len(parts)))
            tb, seq = parts[0], parts[-1]
            if len(seq) != ELEMENT_BP:
                raise SystemExit(
                    "REFUSE: %s line %d sequence is %d bp, expected %d. The bar's primary geometry "
                    "is element-only; a sample set at another length is a different question."
                    % (path.name, i, len(seq), ELEMENT_BP))
            bad = set(seq) - set("ACGT")
            if bad:
                raise SystemExit("REFUSE: %s line %d has non-ACGT %r" % (path.name, i, sorted(bad)))
            rows.append((int(tb), seq))
    if not rows:
        raise SystemExit("REFUSE: %s holds no sample rows." % path.name)
    return rows


def score_arm(oracle, by_target: dict[int, list[str]]) -> dict:
    """The committed arm formula, reused verbatim: rho(requested target, oracle prediction)."""
    targets: list[int] = []
    preds: list[float] = []
    counts: list[int] = []
    for qi in range(N_BINS):
        seqs = by_target.get(qi, [])
        p = oracle(seqs) if seqs else []
        counts.append(len(p))
        targets.extend([qi] * len(p))
        preds.extend(p)
    if len(set(targets)) < 2:
        return {"target_monotonicity_spearman": None, "predicted_activity_by_target": [],
                "top_minus_bottom_lift": None, "n_scored": len(preds),
                "note": "fewer than two distinct targets carry a sequence; rho is undefined"}
    rho = spearman(targets, preds)
    by_q, off = [], 0
    for cnt in counts:
        by_q.append(round(statistics.fmean(preds[off:off + cnt]), 4) if cnt else None)
        off += cnt
    lift = None
    if by_q[0] is not None and by_q[-1] is not None:
        lift = round(by_q[-1] - by_q[0], 4)
    return {"target_monotonicity_spearman": round(rho, 4),
            "predicted_activity_by_target": by_q,
            "top_minus_bottom_lift": lift, "n_scored": len(preds)}


class ReconcileFailed(RuntimeError):
    """The refit oracle does not reproduce the committed ceiling. No number may be reported."""


def fit_and_reconcile(cell: str, data_dir: Path, held_fold: int, *, verbose: bool = True):
    """Fit the oracle ONCE and prove it is the committed one. Returns (oracle, reconcile_dict).

    Factored out of main() so a multi-run driver fits ONE judge for a whole set. That is not an
    optimisation -- scoring N runs with N independently refit oracles would reintroduce exactly the
    problem the generator's no-self-scoring rule exists to prevent, one run per judge.
    """
    null = json.loads(NULL_ARTIFACT.read_text(encoding="utf-8"))
    committed = null["cells"][cell]
    committed_ceiling = committed["ceiling_diagnostics"]["all_held_out_records_rho"]

    recs, _ = load_cell(cell, Path(data_dir))
    ora_recs = [r for r in recs if r.fold in ORACLE_TRAIN_FOLDS]
    held = [r for r in recs if r.fold == held_fold]
    gen_recs = [r for r in recs if r.fold in GENERATOR_FOLDS]
    if verbose:
        print("  oracle-fit rows %d (folds %s) | held fold %d rows %d | training-corpus rows %d"
              % (len(ora_recs), sorted(ORACLE_TRAIN_FOLDS), held_fold, len(held), len(gen_recs)))

    oracle = fit_oracle([_strip(r.seq) for r in ora_recs], [r.activity for r in ora_recs])

    held_strata = quintiles(held, N_BINS)
    t, p = [], []
    for qi, st in enumerate(held_strata):
        pr = oracle([_strip(r.seq) for r in st])
        t.extend([qi] * len(pr))
        p.extend(pr)
    reproduced = round(spearman(t, p), 4)
    delta = reproduced - committed_ceiling
    if verbose:
        print("  reconcile: all-held-out-records rho %.4f vs committed %.4f (delta %+.4f)"
              % (reproduced, committed_ceiling, delta))
    if abs(delta) > RECONCILE_TOL:
        raise ReconcileFailed(
            "the refit oracle does not reproduce the committed ceiling for %s (%.4f vs %.4f). Every "
            "comparator in the bar was measured with that oracle, so a generated number scored here "
            "would be compared against a DIFFERENT instrument. No number is reported."
            % (cell, reproduced, committed_ceiling))
    return oracle, {
        "quantity": "ceiling_diagnostics.all_held_out_records_rho",
        "committed": committed_ceiling, "reproduced": reproduced,
        "delta": round(delta, 6), "tolerance": RECONCILE_TOL, "passed": True,
        "why_this_quantity": ("the one ceiling figure with no seed in it, so a mismatch is a "
                              "divergence and never a draw"),
    }, {"null": null, "committed": committed, "held": held, "gen_recs": gen_recs}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--cell", required=True, choices=["K562", "HepG2"])
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--data-dir", default=str(LOCAL_DIR))
    ap.add_argument("--out", default=None)
    ap.add_argument("--held-fold", type=int, default=sorted(WORKING_HELD_OUT_FOLDS)[0])
    ap.add_argument("--spend-final-shard", action="store_true",
                    help="allow fold %d, which is FINAL_ONLY reserved" % FINAL_ONLY_FOLD)
    ap.add_argument("--copy-haystack-rows", type=int, default=4000,
                    help="rows of training corpus used as the copying haystack (0 = all)")
    ap.add_argument("--monotonicity-spread", type=float, default=None,
                    help="seed-to-seed dispersion of the PRIMARY. Omitted for a single run, which "
                         "makes the ladder refuse rather than grade a margin with no scale. "
                         "scripts/score_run_set.py derives it from the seeds themselves.")
    ap.add_argument("--copy-baseline-n", type=int, default=240,
                    help="sequences used for the REAL and UNIFORM copying reference arms. The "
                         "GENERATED arm is always scored COMPLETE -- it carries the verbatim "
                         "invalidator and its max, and subsampling there could miss a copier. The "
                         "two reference arms only need a stable median, so they are bounded. "
                         "Measured 0.2203 s per sequence, so 3 complete arms at 1200 = 792 s.")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    if a.held_fold == FINAL_ONLY_FOLD and not a.spend_final_shard:
        print("REFUSE: fold %d is FINAL_ONLY reserved (wiki/human_final_shard_reservation_"
              "2026-11-22.json). Pass --spend-final-shard to spend it deliberately." % FINAL_ONLY_FOLD)
        return 5

    cell = a.cell
    t0 = time.time()
    try:
        oracle, reconcile, ctx = fit_and_reconcile(cell, Path(a.data_dir), a.held_fold)
    except ReconcileFailed as exc:
        print("REFUSE: %s" % exc)
        return 4
    null, committed, held, gen_recs = ctx["null"], ctx["committed"], ctx["held"], ctx["gen_recs"]
    committed_ceiling = reconcile["committed"]
    committed_null_lift = committed["arms"]["stratified"]["top_minus_bottom_lift"]
    bar = json.loads(BAR_ARTIFACT.read_text(encoding="utf-8"))
    print("cell %s | committed ceiling (all held-out records) %.4f | committed null lift %+.4f"
          % (cell, committed_ceiling, committed_null_lift))

    # ---- the generated arm --------------------------------------------------------------------
    rows = read_samples(Path(a.samples))
    by_target: dict[int, list[str]] = {}
    for tb, seq in rows:
        by_target.setdefault(tb, []).append(seq)
    targets_present = sorted(by_target)
    print("  samples %d rows | targets present %s | per target %s"
          % (len(rows), targets_present, {k: len(v) for k, v in sorted(by_target.items())}))

    gen_arm = score_arm(oracle, by_target)
    print("  generated   rho %s | lift %s | by target %s"
          % (gen_arm["target_monotonicity_spearman"], gen_arm["top_minus_bottom_lift"],
             gen_arm.get("predicted_activity_by_target")))

    # ---- matched-n UNIFORM sanity arm: the gate the bar evaluates FIRST ------------------------
    uni = UniformGenerator(seed=a.seed)
    uni_by_target = {qi: uni.generate(len(by_target.get(qi, [])), ELEMENT_BP)
                     for qi in targets_present if by_target.get(qi)}
    uni_arm = score_arm(oracle, uni_by_target)
    print("  uniform(=n) rho %s | lift %s"
          % (uni_arm["target_monotonicity_spearman"], uni_arm["top_minus_bottom_lift"]))

    # ---- copying check: delegated, never re-implemented ---------------------------------------
    corpus_rows = [_strip(r.seq) for r in gen_recs]
    if a.copy_haystack_rows and a.copy_haystack_rows < len(corpus_rows):
        import random as _rnd
        corpus_rows = _rnd.Random(a.seed).sample(corpus_rows, a.copy_haystack_rows)
    haystack = "N".join(corpus_rows)
    gen_seqs = [s for _, s in rows]
    base_n = min(a.copy_baseline_n, len(gen_seqs)) if a.copy_baseline_n else len(gen_seqs)
    real_sample = [_strip(r.seq) for r in held][:base_n]
    print("  copying: generated arm COMPLETE at n=%d; reference arms bounded at n=%d"
          % (len(gen_seqs), base_n))
    gp = profile("generated", gen_seqs, haystack, verbose=False)
    rp = profile("real_held_out", real_sample, haystack, verbose=False)
    up = profile("uniform", uni.generate(base_n, ELEMENT_BP), haystack, verbose=False)
    cv, cv_why = copying_verdict(gp, rp, up)
    print("  copying: %s | generated median %s bp vs real %s bp vs uniform %s bp"
          % (cv, gp["median_bp"], rp["median_bp"], up["median_bp"]))

    # ---- grade, under BOTH null-lift estimators (the open user decision) -----------------------
    spread = None
    mean_null_lift = None
    if SPREAD_ARTIFACT.exists():
        sp = json.loads(SPREAD_ARTIFACT.read_text(encoding="utf-8"))
        for blob in (sp.get("cells") or {}), sp:
            if isinstance(blob, dict) and cell in blob and isinstance(blob[cell], dict):
                spread = blob[cell].get("lift_sd") or blob[cell].get("sd")
                mean_null_lift = blob[cell].get("lift_mean") or blob[cell].get("mean")
                break

    gate = bar["control_zero_oracle_validity"]
    oracle_cleared = str(gate.get("status", "")).startswith("CLEARED")
    oracle_own_rho = (gate.get("result", {}).get(cell) or {}).get("best_learned")

    verdicts = {}
    for est_name, null_lift in (("committed_single_draw", committed_null_lift),
                                ("multi_seed_mean", mean_null_lift)):
        if null_lift is None:
            verdicts[est_name] = {"outcome": None,
                                  "reason": "estimator unavailable in the spread artifact"}
            continue
        m = CellMeasurement(
            cell=cell,
            oracle_gate_passed=oracle_cleared,
            targets_requested=N_BINS,
            targets_scored=len([q for q in targets_present if by_target.get(q)]),
            copying_verdict=cv,
            sanity_arms=(ArmScore("generated_monotonicity_vs_matched_uniform",
                                  gen_arm["target_monotonicity_spearman"],
                                  uni_arm["target_monotonicity_spearman"]),),
            monotonicity=gen_arm["target_monotonicity_spearman"],
            # The matched uniform arm at the SAME n is the primary's own noise floor. Without
            # it the ladder graded a positive SIGN as target control (fixed 2026-12-31).
            control_monotonicity=uni_arm["target_monotonicity_spearman"],
            # ONE run has no seed spread for the primary, so this is None here by construction
            # and the ladder REFUSES rather than grading a margin with no scale. A spread
            # arrives only from a run SET; scripts/score_run_set.py is what supplies it.
            monotonicity_spread=a.monotonicity_spread,
            top_target_lift=gen_arm["top_minus_bottom_lift"],
            null_top_target_lift=round(null_lift, 4),
            lift_seed_spread=spread,
            notes={"null_lift_estimator": est_name},
        )
        try:
            verdicts[est_name] = grade_cell(m).as_dict()
        except MissingMeasurement as exc:
            # Not a crash: a one-seed run genuinely cannot be graded on the primary, and the
            # frozen multi-seed rule says so too (MIN_SEEDS=3). Record the refusal verbatim.
            verdicts[est_name] = {
                "outcome": None, "refused": True, "reason": str(exc),
                "how_to_resolve": ("score the whole run SET with scripts/score_run_set.py, which "
                                   "derives the spread from the seeds themselves"),
                "reportable": {"monotonicity": gen_arm["target_monotonicity_spearman"],
                               "control_monotonicity": uni_arm["target_monotonicity_spearman"],
                               "monotonicity_margin_over_control": round(
                                   gen_arm["target_monotonicity_spearman"]
                                   - uni_arm["target_monotonicity_spearman"], 6)}}

    outs = {k: v.get("outcome") for k, v in verdicts.items()}
    distinct = {o for o in outs.values() if o}
    estimator_changes_verdict = len(distinct) > 1
    print("  VERDICT %s" % outs)
    if estimator_changes_verdict:
        print("  *** THE OPEN NULL-ESTIMATOR DECISION IS OUTCOME-DETERMINATIVE FOR THIS RUN ***")

    rec = {
        "record": "generated-design-bar-score-v1",
        "cell": cell,
        "samples_file": Path(a.samples).name,
        "manifest_file": Path(a.manifest).name if a.manifest else None,
        "bar": "wiki/human_design_bar_2026-11-22.json",
        "geometry": "element_%dnt_no_strip_samples_are_already_element_only" % ELEMENT_BP,
        "held_fold_scored": a.held_fold,
        "final_shard_spent": bool(a.held_fold == FINAL_ONLY_FOLD),
        "reconcile": reconcile,
        "MANDATORY_CO_REPORTING": {
            "oracle_own_held_out_spearman": oracle_own_rho,
            "text": gate.get("MANDATORY_CO_REPORTING"),
        },
        "arms": {"generated": gen_arm, "matched_uniform": uni_arm},
        "comparators_read_not_rederived": {
            "ceiling_all_records": committed_ceiling,
            "ceiling_matched_n_sd": null["ceiling_relative"]
                                        ["ceiling_sd_from_matched_n_draws"].get(cell),
            "stratified_null_rho":
                committed["arms"]["stratified"]["target_monotonicity_spearman"],
            "stratified_null_lift_committed_draw": committed_null_lift,
            "stratified_null_lift_multi_seed_mean": mean_null_lift,
            "stratified_null_lift_seed_sd": spread,
        },
        "copying": {"verdict": cv, "why": cv_why,
                    "generated_n_COMPLETE": len(gen_seqs),
                    "reference_arms_n": base_n,
                    "why_asymmetric": ("the generated arm is complete because it carries the "
                                       "VERBATIM_REPRODUCTION invalidator and the max, where "
                                       "subsampling could miss a copier; the real and uniform arms "
                                       "are reference medians and are bounded for cost"),
                    "generated_median_bp": gp["median_bp"],
                    "real_median_bp": rp["median_bp"],
                    "uniform_median_bp": up["median_bp"],
                    "haystack_rows": len(corpus_rows)},
        "verdicts_by_null_estimator": verdicts,
        "estimator_changes_verdict": estimator_changes_verdict,
        "seconds": round(time.time() - t0, 1),
    }
    out = Path(a.out) if a.out else (ROOT / "wiki" /
                                     ("generated_design_bar_score_%s.json" % cell))
    out.write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    print("-> %s  (%.1f s)" % (out, rec["seconds"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
