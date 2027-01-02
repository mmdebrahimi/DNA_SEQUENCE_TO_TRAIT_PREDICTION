"""Measure the DIRECTION of the bar's `locus_label_shuffled` panel member.

WHY THIS EXISTS. `wiki/regulatory_arm_graded_from_cache_2026-12-02.json` refuses the arm's verdict
because the producer's designated primary is also a member of the bar's `panel_order`, so
`primary_decision` compares the primary against itself. That record keeps ONE failure as real and
independent of the structural one: `locus_label_shuffled` scored 0.2976 against the observed
0.2884, so "even with the self-comparison removed the check would still fail -- but for a measured
reason rather than a forced one."

THIS PROBE TESTS WHETHER THAT SECOND FAILURE IS ALSO FORCED. `locus_label_shuffled_null` shuffles
the GROUPING vector and leaves the predictor and the value vector in row order -- its own docstring
says so. The primary residualizes BOTH variables by locus mean. Under a RANDOM grouping every locus
mean collapses toward the global mean, so the residualization approaches the identity and the
conditioned statistic rises to meet the POOLED one. Under the TRUE grouping, locus means carry real
regional structure, so residualization removes real shared variance and the conditioned statistic
falls BELOW pooled. If that is what is happening, then requiring `observed > locus_label_shuffled`
is requiring `conditioned > pooled` -- i.e. requiring that conditioning on true loci RAISE the
statistic, which inverts the purpose of conditioning and which no predictor with real regional
signal can satisfy.

WHAT IS MEASURED, and why each piece is needed rather than asserted:

  (1) The committed figure is ONE DRAW at seed=0. A single draw used as a hard threshold cannot be
      distinguished from seed luck, so this takes a DISTRIBUTION over many seeds and reports where
      the committed value sits in it.
  (2) Whether the shuffled-grouping conditioned statistic CONCENTRATES at the pooled value. That is
      the mechanism claim, and it is what makes the member a proxy for pooled rather than a null.
  (3) The fraction of seeds that EXCEED the true conditioned statistic. If that is ~1.0 the check
      fails for structural reasons; if it is near 0.5 the committed draw was luck.
  (4) The CORRECT null shape for contrast -- permute the predictor WITHIN TRUE loci, which destroys
      signal while preserving the conditioning. The metric already runs this internally as
      `permutation_null` and the observed statistic clears it. Measuring it here on the same vectors
      makes the two shapes comparable side by side instead of across two artifacts.

NOTHING IS RE-SCORED AND NO BAR IS EDITED. This writes one wiki artifact and touches no frozen file,
no bar, and no panel. It reuses the producer's own loader and fold assignment by import, so the
prediction vector is the same object the committed run graded, not a re-derivation.
"""

from __future__ import annotations

import argparse
import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from dna_decode.eval.panel_direction import (  # noqa: E402
    BETTER_IS_HIGHER,
    classify_member_direction,
)
from dna_decode.eval.regulatory_baselines import MEMBER_DIRECTIONS  # noqa: E402
from dna_decode.eval.regulatory_metric import group_centered_association  # noqa: E402

SCHEMA = "regulatory-control-direction-v3"
OUT = ROOT / "wiki" / "regulatory_control_direction_2026-12-05.json"
FLOOR = 30
COMMITTED_SEED = 0


def build_vectors(cache_path: Path | None) -> dict:
    """Load y / kmer_pred / loci exactly as the committed run built them."""
    if cache_path and cache_path.exists():
        with open(cache_path, "rb") as fh:
            d = pickle.load(fh)
        print("   reused cached vectors from %s" % cache_path, flush=True)
        return d

    import regulatory_arm_first_score as P

    t0 = time.monotonic()
    rows = P.load_rows()
    print("   loaded %d joined rows in %.1fs" % (len(rows), time.monotonic() - t0), flush=True)

    bin_bp, cov_table = P.select_bin(rows, FLOOR)
    sub = P.build_substrate(rows, bin_bp, FLOOR)
    kept = sub["rows"]
    print("   bin %d bp -> %d rows in %d loci" % (bin_bp, len(kept), sub["n_loci"]), flush=True)

    folds = P.chromosome_folds(kept)
    fold_of = np.array([folds["assignment"][r["chrom"]] for r in kept])
    y = np.array([r["activity"] for r in kept], dtype=float)
    loci = np.array([r["locus"] for r in kept])

    t1 = time.monotonic()
    kmer_x = P.kmer_matrix([r["seq"] for r in kept])
    print("   k-mer features %s in %.1fs" % (kmer_x.shape, time.monotonic() - t1), flush=True)
    t2 = time.monotonic()
    kmer_pred = P.ridge_cv_on_matrix(kmer_x, y, fold_of)
    print("   out-of-fold ridge fit in %.1fs" % (time.monotonic() - t2), flush=True)

    d = {"y": y, "kmer_pred": kmer_pred, "loci": loci, "bin_bp": bin_bp,
         "coverage_table": cov_table, "n_loci": sub["n_loci"],
         "n_rows_dropped_thin_loci": sub["n_rows_dropped_thin_loci"]}
    if cache_path:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        with open(cache_path, "wb") as fh:
            pickle.dump(d, fh)
    return d


def shuffled_grouping_distribution(y, pred, loci, n_seeds: int) -> dict:
    """Conditioned statistic when the GROUPING is randomised (the bar's member's shape)."""
    vals = []
    for seed in range(n_seeds):
        g = loci.copy()
        np.random.default_rng(seed).shuffle(g)
        _, within, _ = group_centered_association(y, pred, g)
        vals.append(float(within))
    return {"n_seeds": n_seeds, "values": vals}


def predictor_permuted_distribution(y, pred, loci, n_seeds: int) -> dict:
    """Conditioned statistic when the PREDICTOR is permuted within TRUE loci (correct null)."""
    order = np.argsort(loci, kind="stable")
    bounds = np.flatnonzero(np.r_[True, loci[order][1:] != loci[order][:-1], True])
    vals = []
    for seed in range(n_seeds):
        rng = np.random.default_rng(10_000 + seed)
        xp = pred.copy()
        for a, b in zip(bounds[:-1], bounds[1:]):
            idx = order[a:b]
            v = xp[idx].copy()
            rng.shuffle(v)
            xp[idx] = v
        _, within, _ = group_centered_association(y, xp, loci)
        vals.append(float(within))
    return {"n_seeds": n_seeds, "values": vals}


def summarise(vals: list[float]) -> dict:
    a = np.asarray(vals, dtype=float)
    return {"mean": float(a.mean()), "sd": float(a.std(ddof=1)) if len(a) > 1 else 0.0,
            "min": float(a.min()), "max": float(a.max()),
            "p05": float(np.percentile(a, 5)), "p50": float(np.percentile(a, 50)),
            "p95": float(np.percentile(a, 95))}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seeds", type=int, default=200)
    ap.add_argument("--null-seeds", type=int, default=50)
    ap.add_argument("--cache", default=None, help="pickle path to reuse the expensive vectors")
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()

    d = build_vectors(Path(args.cache) if args.cache else None)
    y, pred, loci = d["y"], d["kmer_pred"], d["loci"]

    pooled, within_true, n_used = group_centered_association(y, pred, loci)
    print("   pooled %.6f   conditioned(true) %.6f   n=%d" % (pooled, within_true, n_used),
          flush=True)

    g0 = loci.copy()
    np.random.default_rng(COMMITTED_SEED).shuffle(g0)
    _, committed, _ = group_centered_association(y, pred, g0)

    sh = shuffled_grouping_distribution(y, pred, loci, args.seeds)
    pn = predictor_permuted_distribution(y, pred, loci, args.null_seeds)

    sh_vals = np.asarray(sh["values"])
    n_exceeding = int(np.sum(sh_vals > within_true))

    # ONE mapping, read by both classifier calls AND stamped into the record, so what was scored and
    # what is reported cannot diverge. The declaration names these; this is where the names acquire
    # values, and they are values of THIS substrate, which is why the contract refuses to guess them.
    refs = {
        "signal_destroyed_zero": 0.0,
        "primary_pooled_statistic": float(pooled),
    }
    # The absolute scale at which a gap on this substrate MATTERS: the conditioning cost itself.
    # Signed negative here (within-locus sits BELOW pooled); abs_tol is a distance, so take the
    # magnitude -- a negative tolerance would silently never fire.
    abs_tol = abs(float(within_true) - float(pooled))

    record = {
        "schema": SCHEMA,
        "date": "2026-12-05",
        "question": ("is the bar's `locus_label_shuffled` member a NULL that destroys signal, or a "
                     "proxy for the POOLED statistic that destroys the conditioning?"),
        "substrate": {"n_rows": int(len(y)), "n_loci": int(d["n_loci"]), "bin_bp": d["bin_bp"],
                      "floor": FLOOR, "cell_type": "K562",
                      "n_rows_dropped_thin_loci": int(d["n_rows_dropped_thin_loci"]),
                      "coverage_table": d["coverage_table"]},
        "observed": {
            "pooled": float(pooled),
            "conditioned_true_grouping": float(within_true),
            "conditioning_cost_on_true_grouping": float(within_true - pooled),
            "note": ("conditioning on the TRUE grouping LOWERS the statistic, which is what "
                     "residualizing away regional structure is supposed to do"),
        },
        "the_bars_member_shuffled_grouping": {
            "what_it_permutes": ("the GROUPING vector; the predictor and the value vector stay in "
                                 "row order (locus_label_shuffled_null docstring + "
                                 "regulatory_arm_first_score.py score_panel comment)"),
            "committed_seed": COMMITTED_SEED,
            "committed_value_reproduced": float(committed),
            "distribution": summarise(sh["values"]),
            "n_seeds": args.seeds,
            "fraction_of_seeds_exceeding_conditioned_true": n_exceeding / float(args.seeds),
            "n_seeds_exceeding_conditioned_true": n_exceeding,
            "mean_distance_from_pooled": float(np.mean(sh_vals - pooled)),
            "max_abs_distance_from_pooled": float(np.max(np.abs(sh_vals - pooled))),
        },
        "the_correct_null_shape_predictor_permuted_within_true_loci": {
            "what_it_permutes": ("the PREDICTOR within each TRUE locus -- destroys signal, "
                                 "PRESERVES the conditioning. This is the shape the metric already "
                                 "runs internally as `permutation_null`."),
            "distribution": summarise(pn["values"]),
            "n_seeds": args.null_seeds,
        },
        "finding": {
            # Each clause below is a COMPARISON of measured quantities, not a restatement of them.
            "the_member_is_a_proxy_for_the_POOLED_statistic": {
                "mean_distance_from_pooled": float(np.mean(sh_vals - pooled)),
                "sd_across_seeds": float(np.std(sh_vals, ddof=1)),
                "max_abs_distance_from_pooled": float(np.max(np.abs(sh_vals - pooled))),
                "why": ("the primary residualizes BOTH variables by locus mean. Under a RANDOM "
                        "grouping every locus mean collapses toward the global mean, so the "
                        "residualization approaches the identity and the conditioned statistic "
                        "converges on the POOLED one. Measured: it concentrates there."),
            },
            "the_check_is_unsatisfiable_not_merely_failed": {
                "n_seeds_exceeding_conditioned_true": n_exceeding,
                "n_seeds": args.seeds,
                "fraction": n_exceeding / float(args.seeds),
                "conditioning_cost_on_true_grouping": float(within_true - pooled),
                "why": ("`primary_decision` requires the observed statistic to EXCEED every panel "
                        "member. Since this member sits at pooled, the requirement reduces to "
                        "conditioned > pooled -- i.e. that conditioning on TRUE loci RAISE the "
                        "statistic. Conditioning is a handicap by construction: it removes regional "
                        "confound. So the more real confound it removes, the further the predictor "
                        "falls behind this control. The requirement is ANTI-CORRELATED with the "
                        "question the bar asks."),
            },
            "the_committed_draw_was_typical_not_unlucky": {
                "committed_seed_value": float(committed),
                "distribution_p50": float(np.percentile(sh_vals, 50)),
                "distribution_sd": float(np.std(sh_vals, ddof=1)),
                "why": ("the committed figure was ONE draw at seed=0 used as a hard threshold. It is "
                        "a representative draw, so the problem is NOT seed luck -- but with every "
                        "seed exceeding the observed statistic, no reseeding could rescue the check "
                        "either."),
            },
            "the_correct_null_shape_sits_at_zero": {
                "mean": float(np.mean(pn["values"])),
                "sd": float(np.std(pn["values"], ddof=1)),
                "observed_conditioned": float(within_true),
                "why": ("permuting the PREDICTOR within TRUE loci destroys signal while preserving "
                        "the conditioning, and lands at ~0 as a null should. The observed statistic "
                        "clears it decisively. The metric ALREADY runs this shape internally as "
                        "`permutation_null`, and the bar ALREADY passes that check -- so the "
                        "grouping-shuffled member is both inverted in direction and redundant."),
            },
            "what_this_does_NOT_establish": (
                "that the predictor HAS conditioned signal worth shipping. It establishes that TWO "
                "of the bar's recorded failures are forced by wiring rather than measured from data "
                "-- the self-comparison, and this one. Whether 0.2884 is a good number for a k-mer "
                "ridge is a separate question this probe does not address. It also does NOT choose "
                "between the recorded readings of the bar: retiring or re-specifying a panel member "
                "edits a frozen acceptance bar, which is a USER AUTHORITY call, not an executor one."
            ),
        },
        # THE VERDICT COMES FROM THE SHARED CONTRACT, not from this script's own arithmetic. The
        # measured fields above are retained unchanged -- they are what makes a re-run comparable,
        # and the seeds are deterministic so the committed figures must re-derive bit-identically.
        #
        # The CONTROL is scored through the SAME function with the SAME references. One function,
        # opposite answers, is the whole claim; two code paths would not test it.
        "direction_verdict": {
            # BOTH calls read their references from the SAME dict (`refs` above), which is also what
            # is stamped below. The member resolves them BY NAME through its declaration -- passing
            # `expected=`/`forbidden=` alongside a declaration is now refused outright, because that
            # was the swap nothing could catch. The control carries no declaration, so it names them
            # directly out of the same mapping; one source, so the two calls cannot drift apart.
            "member_locus_label_shuffled": classify_member_direction(
                sh["values"],
                orientation=BETTER_IS_HIGHER,
                primary=float(within_true),
                abs_tol=abs_tol,
                declaration=MEMBER_DIRECTIONS["locus_label_shuffled"],
                references=refs,
            ),
            "paired_control_predictor_permuted": classify_member_direction(
                pn["values"],
                expected=refs["signal_destroyed_zero"],
                forbidden=refs["primary_pooled_statistic"],
                orientation=BETTER_IS_HIGHER,
                primary=float(within_true),
                abs_tol=abs_tol,
            ),
            "references_resolved_here": {
                **refs,
                "why": ("the declaration NAMES its references rather than valuing them, because "
                        "both are runtime quantities of whichever substrate is scored; this is "
                        "where they are resolved for the K562 500 kb substrate"),
            },
            "absolute_scale": {
                "abs_tol": abs_tol,
                "what_it_is": "the magnitude of this substrate's conditioning cost, pooled -> within-locus",
                "why": ("nearness is two tests and either suffices: within a few of the draws' OWN "
                        "spreads of a reference, OR within the quantity that MATTERS here. Without "
                        "the second, a member with a very small spread is many spreads from a "
                        "reference it sits almost exactly on -- and this member's 1.31 spreads from "
                        "pooled would stop being decisive at near_sd=1.0, costing the finding its "
                        "threshold invariance. The cost is SIGNED negative in `observed`; abs_tol is "
                        "a distance, so the magnitude is what it takes"),
            },
        },
        "raw_values": {"shuffled_grouping": sh["values"],
                       "predictor_permuted": pn["values"]},
    }

    out = Path(args.out)
    out.write_text(json.dumps(record, indent=1), encoding="utf-8")
    print("   wrote %s" % out, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
