"""The regulatory arm's FIRST actual model score, on a substrate where the primary is estimable.

WHY THIS EXISTS. The arm has carried a frozen acceptance bar since 2026-11-26 and has never scored
a model. The reason was located on 2026-11-30 and it is structural, not a shortage of data: the arm
defined a LOCUS as one 200 nt element and the ROWS inside it as the different CELL TYPES measured
for that element. The DNA is byte-identical across every row of such a locus, so any predictor that
is a function of sequence alone emits one number per locus, residualizes to identically zero, and
`regulatory_association` refuses it as UNSCORABLE_ZERO_VARIANCE_PREDICTOR -- the same mechanism that
makes `mean_profile` vacuous. Measured on the real ENCODE values: sequence-only -> refused,
tissue-aware -> SCORED. So acquiring MORE TISSUES raised rows-per-locus from 2 to 30 and left
within-locus SEQUENCE variation at exactly zero. It satisfied the floor and could never make the
statistic estimable.

WHAT THIS CHANGES, and it is the ROW definition, not the bar. A locus here is a genomic REGION and
the rows inside it are the MANY DISTINCT ELEMENTS measured in that region. Within-locus variation is
then variation in DNA, which is the thing a sequence model can explain. Nothing about the bar's
formula, group keyword or floor is touched; the bar never defined what a locus IS, and that silence
is what made both readings admissible.

HOW THE GROUPING WAS CHOSEN, stated before any score so it cannot be fitted to one.
Choosing a grouping AFTER finding that another grouping is unscorable has the SHAPE of bar-shopping,
so the rule is fixed, mechanical, and independent of any model output:

    From the pre-declared ladder (50 kb, 100 kb, 500 kb, 1 Mb) take the FINEST bin size at which
    MORE THAN HALF of the activity substrate lies in loci that clear the bar's 30-row floor.

Finer grouping removes more confounding, so the rule prefers it and spends coarseness only to buy
the floor. Measured on the K562 activity set (98,332 elements, all joined to hg38): 50 kb -> 0.0%,
100 kb -> 0.2%, 500 kb -> 52.5%, 1 Mb -> 83.5%. The rule selects 500 kb. The ladder, the rule and
the percentages are recorded in the artifact so the selection is auditable and so a later reader can
see that 1 Mb was AVAILABLE AND REJECTED rather than unconsidered.

WHY ONE CELL TYPE. K562 alone carries 98,332 measured elements against 7,321 measured in BOTH K562
and HepG2. The two-cell design is the one that admits a tissue axis, and it needs 5 Mb loci to reach
30 rows, at which scale residualizing by the locus mean removes almost nothing. This run takes the
estimable design and PAYS FOR IT HONESTLY: with no tissue dimension, `tissue_label_shuffled` has
nothing to shuffle, so the bar's panel stays incomplete and its verdict stays INDETERMINATE. That is
reported, not worked around. The deliverable is the first measured conditioned statistic, not a pass.

SPLITS. Folds are whole CHROMOSOME groups. The predictors are fit on training chromosomes and score
held-out ones, so no locus and no chromosome spans the split. The repo's standing rule is
biologically-motivated splits only -- a random split inflates these numbers roughly threefold.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import statistics
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from dna_decode.eval.regulatory_baselines import (  # noqa: E402
    gc_baseline_predictor,
    kmer_ridge_predictor,
    locus_label_shuffled_null,
)
from dna_decode.eval.regulatory_metric import regulatory_association  # noqa: E402
from dna_decode.eval.regulatory_metric import mean_profile_predictor  # noqa: E402

SCHEMA = "regulatory-arm-first-score-v1"
BAR_PATH = ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"
DATA = ROOT / "data" / "mpra_human"
XLSX = DATA / "Table S3 - large-scale lib design.xlsx"
SHEET = "K562 large-scale"
HEADER_ROW = 2
COL_NAME, COL_CHROM, COL_START = "name", "chr.hg38", "start.hg38"

CELL = "K562"
#: Fixed BEFORE any score. The rule below picks from this ladder; it is never re-opened per run.
BIN_LADDER_BP = (50_000, 100_000, 500_000, 1_000_000)
#: "More than half the substrate in loci that clear the floor." A majority, not a tuned percentile.
COVERAGE_RULE = 0.50
N_FOLDS = 5


class ScoreError(RuntimeError):
    pass


def sha256_of(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def load_rows() -> list[dict]:
    """Elements with measured activity, joined to hg38 coordinates WITHIN one design-sheet row.

    The join is name-column to coordinate-columns in the same row. It never DERIVES a coordinate
    from an element name -- the assembly rail this repo records, earned when a peer session derived
    windows from element ids, confirmed the rule on the single row where it held, and was wrong by a
    constant ~64,620 bp on 399 of 400.
    """
    import openpyxl

    from dna_decode.glm.lentimpra import load_cell

    records = load_cell(CELL, DATA)[0]
    by_name = {r.name: r for r in records}
    if not by_name:
        raise ScoreError("no %s activity records" % CELL)

    workbook = openpyxl.load_workbook(str(XLSX), read_only=True, data_only=True)
    try:
        sheet = workbook[SHEET]
        header = None
        rows = []
        seen = set()
        for i, raw in enumerate(sheet.iter_rows(values_only=True), start=1):
            if i < HEADER_ROW:
                continue
            if i == HEADER_ROW:
                names = [str(c).strip() if c is not None else "" for c in raw]
                for col in (COL_NAME, COL_CHROM, COL_START):
                    if col not in names:
                        raise ScoreError("column %r absent from the design sheet header" % col)
                header = {k: names.index(v) for k, v in
                          (("name", COL_NAME), ("chrom", COL_CHROM), ("start", COL_START))}
                continue
            try:
                name = str(raw[header["name"]]).strip()
                rec = by_name.get(name)
                if rec is None or name in seen:
                    continue
                chrom = str(raw[header["chrom"]]).strip()
                start = int(str(raw[header["start"]]).strip())
            except (TypeError, ValueError, IndexError):
                continue
            if not chrom.startswith("chr"):
                continue
            seen.add(name)
            rows.append({"name": name, "chrom": chrom, "start": start,
                         "activity": float(rec.activity), "seq": str(rec.seq)})
    finally:
        workbook.close()
    if not rows:
        raise ScoreError("no element joined to a coordinate")
    return rows


def coverage_at(rows: list[dict], bin_bp: int, floor: int) -> dict:
    """Share of the substrate sitting in loci that clear the floor, at one bin size."""
    counts = Counter((r["chrom"], r["start"] // bin_bp) for r in rows)
    clearing = {k for k, n in counts.items() if n >= floor}
    covered = sum(counts[k] for k in clearing)
    return {"bin_bp": bin_bp, "n_loci": len(counts), "n_loci_clearing_floor": len(clearing),
            "n_rows_in_clearing_loci": covered,
            "coverage": round(covered / len(rows), 4) if rows else 0.0}


def select_bin(rows: list[dict], floor: int, ladder=BIN_LADDER_BP,
               rule=COVERAGE_RULE) -> tuple[int, list[dict]]:
    """The FINEST bin in the ladder whose coverage exceeds the rule. Independent of any score."""
    table = [coverage_at(rows, b, floor) for b in sorted(ladder)]
    for entry in table:
        if entry["coverage"] > rule:
            return entry["bin_bp"], table
    raise ScoreError(
        "no bin size in the ladder puts more than %.0f%% of the substrate in loci clearing the "
        "%d-row floor; coarsening further would stop de-confounding anything" % (rule * 100, floor)
    )


def build_substrate(rows: list[dict], bin_bp: int, floor: int) -> dict:
    counts = Counter((r["chrom"], r["start"] // bin_bp) for r in rows)
    keep = {k for k, n in counts.items() if n >= floor}
    kept = [r for r in rows if (r["chrom"], r["start"] // bin_bp) in keep]
    for r in kept:
        r["locus"] = "%s:%d" % (r["chrom"], r["start"] // bin_bp)
    return {"rows": kept, "n_loci": len(keep),
            "n_rows_dropped_thin_loci": len(rows) - len(kept)}


def chromosome_folds(rows: list[dict], n_folds: int = N_FOLDS) -> dict:
    """Assign whole chromosomes to folds, largest-first into the currently smallest fold.

    Chromosome-level so that no locus and no chromosome spans a split. Deterministic: the greedy
    order is by (-count, name), so there is no seed and no run-to-run drift.
    """
    if n_folds < 2:
        raise ScoreError(
            "n_folds=%d is not a held-out split: with one fold the training set is empty and every "
            "prediction would be in-sample" % n_folds
        )
    per_chrom = Counter(r["chrom"] for r in rows)
    if len(per_chrom) < n_folds:
        raise ScoreError(
            "%d chromosomes cannot fill %d folds; a fold with no chromosome leaves another fold "
            "with an empty training set" % (len(per_chrom), n_folds)
        )
    loads = [0] * n_folds
    assignment = {}
    for chrom, n in sorted(per_chrom.items(), key=lambda kv: (-kv[1], kv[0])):
        f = min(range(n_folds), key=lambda i: (loads[i], i))
        assignment[chrom] = f
        loads[f] += n
    return {"assignment": assignment, "rows_per_fold": loads,
            "n_chromosomes": len(per_chrom)}


def cross_val_predict(rows: list[dict], folds: dict, predictor) -> np.ndarray:
    """Out-of-fold predictions, fitting only on the chromosomes outside each held-out fold."""
    out = np.full(len(rows), np.nan)
    assignment = folds["assignment"]
    n_folds = len(folds["rows_per_fold"])
    fold_of = np.array([assignment[r["chrom"]] for r in rows])
    seqs = [r["seq"] for r in rows]
    y = np.array([r["activity"] for r in rows], dtype=float)
    for f in range(n_folds):
        test = np.flatnonzero(fold_of == f)
        train = np.flatnonzero(fold_of != f)
        if len(train) == 0:
            # Refuse rather than skip. Skipping left the vector partly NaN and surfaced later as a
            # generic "no out-of-fold prediction", which names the symptom and hides the cause.
            raise ScoreError("fold %d has an empty training set, so nothing can be fit" % f)
        if len(test) == 0:
            continue
        out[test] = predictor([seqs[i] for i in train], y[train], [seqs[i] for i in test])
    if np.any(np.isnan(out)):
        raise ScoreError("%d rows received no out-of-fold prediction" % int(np.sum(np.isnan(out))))
    return out


def kmer_matrix(seqs, k: int = 4) -> np.ndarray:
    """Featurize ONCE using the shipped `kmer_counts`, not a local re-implementation.

    WHY THIS EXISTS. `kmer_ridge_predictor` takes SEQUENCES, so a 5-fold loop re-featurizes the
    whole corpus five times. `kmer_counts` is a pure-Python loop over every position of every
    sequence, so on ~51,600 elements that was the dominant cost and the first attempt ran ~50
    minutes and then died without writing anything. Features do not depend on the fold, so they are
    computed once here and the per-fold work is reduced to the Ridge fit.

    The seam is gated, not assumed: `test_the_precomputed_path_matches_the_shipped_predictor`
    asserts this path reproduces `kmer_ridge_predictor` exactly. A re-implemented harness that is
    not checked against its runner is how a quiet divergence gets published as a result.
    """
    from dna_decode.eval.regulatory_baselines import kmer_counts

    return np.asarray([kmer_counts(s, k=k) for s in seqs], dtype=float)


def ridge_cv_on_matrix(X: np.ndarray, y: np.ndarray, fold_of: np.ndarray,
                       alpha: float = 10.0) -> np.ndarray:
    """Out-of-fold Ridge predictions over a PRECOMPUTED design matrix.

    `alpha=10.0` mirrors `regulatory_baselines.kmer_ridge_predictor` and
    `gc_baseline_predictor`; changing it here would silently score a different baseline than the
    bar's panel names.
    """
    from sklearn.linear_model import Ridge

    out = np.full(len(y), np.nan)
    for f in sorted(set(fold_of.tolist())):
        test = np.flatnonzero(fold_of == f)
        train = np.flatnonzero(fold_of != f)
        if len(train) == 0:
            raise ScoreError("fold %d has an empty training set, so nothing can be fit" % f)
        if len(test) == 0:
            continue
        out[test] = Ridge(alpha=alpha).fit(X[train], y[train]).predict(X[test])
    if np.any(np.isnan(out)):
        raise ScoreError("%d rows received no out-of-fold prediction" % int(np.sum(np.isnan(out))))
    return out


def score_panel(rows: list[dict], folds: dict, floor: int, draws: int) -> dict:
    y = np.array([r["activity"] for r in rows], dtype=float)
    loci = np.array([r["locus"] for r in rows])
    members = {}

    from dna_decode.eval.regulatory_baselines import gc_content

    fold_of = np.array([folds["assignment"][r["chrom"]] for r in rows])
    seqs = [r["seq"] for r in rows]

    t0 = time.monotonic()
    gc_x = np.asarray([[gc_content(s)] for s in seqs], dtype=float)
    gc_pred = ridge_cv_on_matrix(gc_x, y, fold_of)
    members["gc_content"] = regulatory_association(y, gc_pred, loci, min_n=floor,
                                                   permutation_draws=draws)
    t1 = time.monotonic()
    print("   gc_content scored in %.1fs" % (t1 - t0), flush=True)
    kmer_x = kmer_matrix(seqs)
    t_feat = time.monotonic()
    print("   k-mer features built in %.1fs (%s)" % (t_feat - t1, kmer_x.shape), flush=True)
    kmer_pred = ridge_cv_on_matrix(kmer_x, y, fold_of)
    members["kmer_ridge"] = regulatory_association(y, kmer_pred, loci, min_n=floor,
                                                    permutation_draws=draws)
    t2 = time.monotonic()
    print("   kmer_ridge scored in %.1fs" % (t2 - t_feat), flush=True)

    # mean_profile predicts every row by its own locus mean, so its within-locus residual is
    # identically zero BY CONSTRUCTION. Run it anyway: the refusal is the evidence that the
    # residualization is doing its job, and a NUMBER here would mean the metric was broken.
    members["mean_profile"] = regulatory_association(
        y, mean_profile_predictor(y, loci), loci, min_n=floor, permutation_draws=draws)

    # The locus-label null destroys the grouping while preserving the value vector. Scored against
    # the best real predictor so "beats its own null" is a like-for-like comparison.
    #
    # MEASURED 2026-12-05, AND BOTH CLAUSES ABOVE ARE CONTRADICTED. They are LEFT AS WRITTEN
    # because they state the INTENT of a frozen acceptance bar, and correcting a frozen
    # surface's stated intent is a user authority call rather than an executor one. What is
    # added is only a POINTER, so a reader who arrives at this line finds the measurement
    # instead of inheriting the claim -- nothing here is discoverable from this file otherwise.
    #
    #   wiki/panel_direction_2026-12-05.md
    #   wiki/regulatory_control_direction_*.json  (direction_verdict)
    #
    # In short: it is NOT "scored against the best real predictor" -- it hardcodes `kmer_pred`;
    # and it is NOT "like-for-like" -- it compares a CONDITIONED figure against a POOLED one.
    # Shuffling the grouping makes the residualization a near-identity, so the member converges
    # on POOLED rather than on zero: 378 of its own spreads from zero, 1.31 from pooled, with
    # all 200 seeds above the observed conditioned value.
    y_sh, loci_sh = locus_label_shuffled_null(y, loci, seed=0)
    members["locus_label_shuffled"] = regulatory_association(
        y_sh, kmer_pred, loci_sh, min_n=floor, permutation_draws=draws)

    # tissue_label_shuffled has NO SUBSTRATE in a one-cell design: there is no tissue column to
    # permute. Recorded as absent rather than given a stand-in number.
    members["tissue_label_shuffled"] = None

    return {"members": members,
            "seconds": {"gc": round(t1 - t0, 1), "kmer": round(t2 - t1, 1)}}


def _jsonable(obj):
    if isinstance(obj, dict):
        return {k: _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return [float(v) for v in obj.ravel()]
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    return obj


def panel_fingerprint(bin_bp: int, substrate: dict, folds: dict, floor: int, draws: int) -> dict:
    """What a cached panel is only valid FOR. A cache without this is a silent wrong-substrate risk."""
    return {"bin_bp": bin_bp, "n_rows": len(substrate["rows"]), "n_loci": substrate["n_loci"],
            "rows_per_fold": list(folds["rows_per_fold"]), "floor": floor, "draws": draws,
            "cell_type": CELL}


def save_panel_cache(path: Path, panel: dict, fingerprint: dict) -> None:
    """Persist the EXPENSIVE half immediately after it is computed, before any formatting runs.

    Earned: the first full run died mid-scoring and the second COMPLETED both scoring stages and
    then lost every number to a truthiness check in the report builder. The scoring is ~24 minutes;
    the formatting is microseconds and is where the bugs were.
    """
    path.write_text(json.dumps({"fingerprint": fingerprint, "panel": _jsonable(panel)}, indent=2)
                    + "\n", encoding="utf-8")


def load_panel_cache(path: Path, fingerprint: dict) -> dict:
    cached = json.loads(path.read_text(encoding="utf-8"))
    if cached.get("fingerprint") != fingerprint:
        raise ScoreError(
            "panel cache at %s was built for a different substrate and is REFUSED.\ncached: %r\n"
            "now:    %r" % (path, cached.get("fingerprint"), fingerprint)
        )
    return cached["panel"]


def build_report(bar: dict, rows_all: list[dict], ladder_table: list[dict], bin_bp: int,
                 substrate: dict, folds: dict, panel: dict, floor: int, draws: int) -> dict:
    members = panel["members"]

    def fig(name):
        rec = members.get(name)
        if rec is None:
            return {"status": "ABSENT_NO_SUBSTRATE", "within_locus": None, "pooled": None}
        # min_n / n_loci_below_min / below_min are the FLOOR PROVENANCE the grader requires and
        # this helper used to drop. They were computed by `regulatory_association` on every call and
        # survived only in the panel-cache sidecar, so the committed report could not be graded at
        # all: `regulatory_arm_score` refused with "the metric returned status 'None'" because none
        # of them existed at top level. They are three scalars and an almost-always-empty mapping,
        # so recording them costs nothing and not recording them cost the arm its first verdict.
        return {"status": rec["status"], "within_locus": rec.get("within_locus"),
                "pooled": rec.get("pooled"), "n_used": rec.get("n_used"),
                "n_loci": rec.get("n_loci"), "min_n": rec.get("min_n"),
                "n_loci_below_min": rec.get("n_loci_below_min"),
                "below_min": rec.get("below_min")}

    scored = {k: v for k, v in members.items()
              if v is not None and v["status"] == "SCORED"}
    primary = members.get("kmer_ridge")
    # `permutation_null` is a numpy ARRAY from the live metric and a list from hand-built fixtures.
    # `array or []` raises ValueError on a multi-element array, so the emptiness test must be
    # explicit. This cost a completed 24-minute scoring run: both stages finished and the numbers
    # were discarded by a truthiness check in the REPORT BUILDER, after all the real work was done.
    raw_null = (primary or {}).get("permutation_null")
    null_draws = [] if raw_null is None else list(np.asarray(raw_null, dtype=float).ravel())
    null_summary = None
    if len(null_draws) and primary and primary.get("within_locus") is not None:
        arr = np.asarray(null_draws, dtype=float)
        arr = arr[np.isfinite(arr)]
        if arr.size:
            observed = float(primary["within_locus"])
            null_summary = {
                "draws": int(arr.size),
                "null_mean": round(float(arr.mean()), 4),
                "null_max_abs": round(float(np.max(np.abs(arr))), 4),
                "observed": round(observed, 4),
                "exceeds_null_max_abs": bool(abs(observed) > float(np.max(np.abs(arr)))),
            }

    return {
        "schema": SCHEMA,
        "date": "2026-11-30",
        "question": ("What does the regulatory arm's primary measurement actually return, on a "
                     "substrate where a sequence-only predictor can vary within a locus?"),
        "bar": {"path": "wiki/regulatory_activity_acceptance_bar.json",
                "sha256": sha256_of(BAR_PATH), "floor": floor, "read_only": True,
                "untouched": "no key of the bar is read for anything but its own value"},
        "why_the_row_definition_changed": (
            "A locus was one element and its rows were cell types, so the DNA was identical in "
            "every row and a sequence-only predictor residualized to identically zero. Rows here "
            "are distinct ELEMENTS inside a genomic region, so within-locus variation is variation "
            "in DNA. The bar's formula, group keyword and floor are unchanged; the bar never "
            "defined what a locus is."
        ),
        "grouping_rule_fixed_before_any_score": {
            "rule": ("finest bin in the pre-declared ladder whose share of the substrate in "
                     "floor-clearing loci exceeds %.0f%%" % (COVERAGE_RULE * 100)),
            "ladder_bp": list(BIN_LADDER_BP),
            "selected_bin_bp": bin_bp,
            "ladder_measurements": ladder_table,
            "why_finest": ("a finer grouping removes more confounding, so coarseness is spent only "
                           "to buy the floor; 1 Mb was available and rejected, not unconsidered"),
            "independent_of_any_model_output": True,
        },
        "substrate": {
            "cell_type": CELL,
            "n_elements_with_activity_joined": len(rows_all),
            "n_rows_scored": len(substrate["rows"]),
            "n_rows_dropped_in_thin_loci": substrate["n_rows_dropped_thin_loci"],
            "n_loci": substrate["n_loci"],
            "rows_per_locus": {
                "min": min(Counter(r["locus"] for r in substrate["rows"]).values()),
                "median": statistics.median(
                    Counter(r["locus"] for r in substrate["rows"]).values()),
                "max": max(Counter(r["locus"] for r in substrate["rows"]).values()),
            },
            "workbook_sha256": sha256_of(XLSX),
        },
        "splits": {"kind": "held-out whole chromosomes", "n_folds": len(folds["rows_per_fold"]),
                   "n_chromosomes": folds["n_chromosomes"],
                   "rows_per_fold": folds["rows_per_fold"],
                   "deterministic_no_seed": True,
                   "why": ("the repo's standing rule is biologically-motivated splits only; a "
                           "random split inflates these numbers roughly threefold")},
        "panel": {name: fig(name) for name in
                  ("gc_content", "kmer_ridge", "mean_profile",
                   "locus_label_shuffled", "tissue_label_shuffled")},
        # EVERYTHING `regulatory_arm_score` reads off a result record, in ONE place, so a report is
        # gradeable without reaching into the panel-cache sidecar.
        #
        # DELIBERATELY NOT SPREAD ACROSS THE REPORT'S TOP LEVEL. Putting `status` and `within_locus`
        # up there would make the report gradeable by passing it straight in, and would thereby
        # ENSHRINE this member as THE primary. Which member is the primary is an unresolved
        # authority call: `panel_order` lists gc_content and kmer_ridge (it listed
        # locus_label_shuffled too until 2026-12-06, when that member was retired for being the
        # wrong KIND of quantity -- `wiki/regulatory_panel_threshold_kind_2026-12-06.md`), both
        # of which are baselines, and `primary` below selects one of them -- so
        # `primary_decision`, which requires the observed statistic to exceed EVERY panel member,
        # compares the primary against itself and can never pass. The data belongs in the report;
        # the claim that this is the arm's primary does not.
        "primary_record_for_grading": (
            None if primary is None else {
                "member": "kmer_ridge",
                "member_is_also_in_panel_order": True,
                "so_this_record_is_NOT_the_arms_verdict_input_until_that_is_resolved": True,
                "status": primary.get("status"),
                "within_locus": primary.get("within_locus"),
                "min_n": primary.get("min_n"),
                "n_loci_below_min": primary.get("n_loci_below_min"),
                "below_min": primary.get("below_min"),
                "refusal_reason": primary.get("refusal_reason"),
                "permutation_null": null_draws,
                "n_cell_types": 1,
                "n_cell_types_note": f"the substrate is a single cell type ({CELL})",
            }
        ),
        "n_panel_members_scored": len(scored),
        "permutation_null_vs_primary": null_summary,
        "permutation_draws": draws,
        "timings_s": panel["seconds"],
        "bar_verdict_expectation": (
            "panel_complete is the bar's FIRST check and two members carry no figure here -- "
            "mean_profile is vacuous by construction and tissue_label_shuffled has no tissue "
            "column to permute in a one-cell design -- so the bar's mechanical outcome is "
            "INDETERMINATE_PANEL_INCOMPLETE. That is reported, not worked around. What is new is "
            "that the PRIMARY measurement now carries a number at all."
        ),
        "honest_limits": [
            "This is ONE cell type. There is no tissue dimension, so the arm's tissue-specificity "
            "question is not addressed by this run at all -- only the within-region conditioned "
            "association is.",
            "A 500 kb locus removes a REGIONAL baseline, roughly compartment scale. It is weaker "
            "de-confounding than an element's own local context, and it is the finest grouping the "
            "floor permits on this substrate.",
            "Rows in loci below the floor are DROPPED and counted. The filter semantics is used "
            "here because the grouping is chosen to make loci clear the floor; the deployed metric "
            "would refuse globally on any thin locus, which is why none is passed to it.",
            "lentiMPRA activity is an episomal reporter readout, not endogenous function.",
            "The baselines are the bar's own GC and k-mer panel members. No learned sequence model "
            "is scored here, so this bounds the BASELINE level and is not a model result.",
        ],
    }


def self_check() -> int:
    rows = []
    for c, n in (("chr1", 40), ("chr2", 35), ("chr3", 10)):
        for i in range(n):
            rows.append({"name": "%s_%d" % (c, i), "chrom": c,
                         "start": 10_000 + i * 100, "activity": float(i), "seq": "ACGT" * 50})
    cov = coverage_at(rows, 500_000, floor=30)
    assert cov["n_loci"] == 3 and cov["n_loci_clearing_floor"] == 2, cov
    assert cov["n_rows_in_clearing_loci"] == 75, cov

    chosen, table = select_bin(rows, floor=30, ladder=(500_000, 1_000_000), rule=0.5)
    assert chosen == 500_000, chosen
    assert [t["bin_bp"] for t in table] == [500_000, 1_000_000], "ladder must stay sorted finest-first"
    try:
        select_bin(rows, floor=1000, ladder=(500_000,), rule=0.5)
    except ScoreError:
        pass
    else:
        raise AssertionError("an unreachable floor must be refused, not coarsened silently")

    sub = build_substrate(rows, 500_000, floor=30)
    assert sub["n_loci"] == 2 and sub["n_rows_dropped_thin_loci"] == 10, sub
    assert all("locus" in r for r in sub["rows"])

    folds = chromosome_folds(sub["rows"], n_folds=2)
    assert folds["n_chromosomes"] == 2
    assert set(folds["assignment"]) == {"chr1", "chr2"}, folds["assignment"]
    assert sum(folds["rows_per_fold"]) == len(sub["rows"])
    again = chromosome_folds(sub["rows"], n_folds=2)
    assert again["assignment"] == folds["assignment"], "fold assignment must be deterministic"

    # A locus must never span a fold, or the within-locus statistic leaks across the split.
    by_locus = defaultdict(set)
    for r in sub["rows"]:
        by_locus[r["locus"]].add(folds["assignment"][r["chrom"]])
    assert all(len(v) == 1 for v in by_locus.values()), "a locus spanned a fold"

    # A constant-within-locus predictor must be REFUSED, which is the whole finding this run rests
    # on. If this ever returns a number, the metric stopped residualizing.
    y = np.array([r["activity"] for r in sub["rows"]], dtype=float)
    loci = np.array([r["locus"] for r in sub["rows"]])
    const = regulatory_association(y, mean_profile_predictor(y, loci), loci, min_n=30,
                                   permutation_draws=10)
    assert const["status"] == "UNSCORABLE_ZERO_VARIANCE_PREDICTOR", const["status"]
    varying = regulatory_association(y, y * 0.5 + np.arange(len(y)) * 0.01, loci, min_n=30,
                                     permutation_draws=10)
    assert varying["status"] == "SCORED", varying["status"]
    print("self-check OK: ladder rule, substrate filter, chromosome folds, zero-variance refusal")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--bar", default=str(BAR_PATH))
    parser.add_argument("--out")
    parser.add_argument("--permutation-draws", type=int, default=None,
                        help="default: the bar's own permutation_null_draws")
    parser.add_argument("--panel-cache", default=None,
                        help="where to persist the expensive panel; defaults beside --out")
    parser.add_argument("--reuse-panel-cache", action="store_true",
                        help="skip scoring and rebuild the report from a cached panel")
    parser.add_argument("--self-check", action="store_true")
    args = parser.parse_args(argv)

    if args.self_check:
        return self_check()

    bar = json.loads(Path(args.bar).read_text(encoding="utf-8"))
    floor = int(bar["primary_measurement"]["minimum_rows_per_locus"])
    draws = args.permutation_draws or int(
        bar["thresholds_fixed_before_any_model_score"]["permutation_null_draws"])

    rows = load_rows()
    print("elements with activity, joined : %d" % len(rows))
    bin_bp, table = select_bin(rows, floor)
    for t in table:
        print("   %7d bp | loci %5d | clearing %5d | coverage %.4f"
              % (t["bin_bp"], t["n_loci"], t["n_loci_clearing_floor"], t["coverage"]))
    print("selected locus size            : %d bp (finest clearing the %.0f%% rule)"
          % (bin_bp, COVERAGE_RULE * 100))

    substrate = build_substrate(rows, bin_bp, floor)
    print("rows scored / loci             : %d / %d"
          % (len(substrate["rows"]), substrate["n_loci"]))
    folds = chromosome_folds(substrate["rows"])
    print("folds (held-out chromosomes)   : %s over %d chromosomes"
          % (folds["rows_per_fold"], folds["n_chromosomes"]))

    fingerprint = panel_fingerprint(bin_bp, substrate, folds, floor, draws)
    cache_path = Path(args.panel_cache) if args.panel_cache else (
        Path(str(args.out) + ".panel-cache.json") if args.out else None)

    if args.reuse_panel_cache:
        if cache_path is None or not cache_path.exists():
            raise ScoreError("--reuse-panel-cache given but no cache at %s" % cache_path)
        panel = load_panel_cache(cache_path, fingerprint)
        print("reused panel cache          : %s" % cache_path)
    else:
        panel = score_panel(substrate["rows"], folds, floor, draws)
        if cache_path is not None:
            save_panel_cache(cache_path, panel, fingerprint)
            print("panel cached                : %s" % cache_path)

    report = build_report(bar, rows, table, bin_bp, substrate, folds, panel, floor, draws)

    print("\n--- panel ---")
    for name, f in report["panel"].items():
        print("%-22s %-38s within_locus=%s pooled=%s"
              % (name, f["status"], f["within_locus"], f["pooled"]))
    if report["permutation_null_vs_primary"]:
        n = report["permutation_null_vs_primary"]
        print("\nprimary vs its own null: observed %s | null mean %s | null max|.| %s | exceeds=%s"
              % (n["observed"], n["null_mean"], n["null_max_abs"], n["exceeds_null_max_abs"]))
    print("\nbar verdict expectation: INDETERMINATE_PANEL_INCOMPLETE (two members carry no figure)")
    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
