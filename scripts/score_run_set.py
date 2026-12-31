"""Score a WHOLE run set with ONE judge and grade its seed spread.

    uv run python scripts/score_run_set.py --run-dir <dir with run_manifest_*.json> --cell K562

WHY A SET AND NOT N SINGLE RUNS. Three real seeds plus a shuffled-label control were bought to
produce a SPREAD, and a spread is not four numbers printed next to each other. Two things have to be
true before it is one: every run must have been judged by the SAME oracle, and every run must differ
from the others ONLY by its seed. This driver enforces both, then hands the set to the frozen rule in
dna_decode/glm/seed_spread.py.

ONE ORACLE FOR THE SET, NOT ONE PER RUN. The fit happens once, via
score_generated_design_bar.fit_and_reconcile, and the reconcile against the committed ceiling runs
once before any sample is read. Scoring four runs with four independently refit oracles would
reintroduce exactly the problem the generator's refusal-to-self-score exists to prevent -- one
generator per judge -- in a quieter place.

THE CONTROL IS IDENTIFIED FROM THE MANIFEST, NEVER THE FILENAME. The trainer writes
`arm: "no_information_shuffled_labels"` or `arm: "conditioned"`, so the question is answered by data
the run itself recorded. A filename convention would be a second, weaker source of truth that drifts
the first time someone renames a directory -- and the cost of getting it wrong is asymmetric: a
control mistaken for a real seed silently dilutes the spread, and a real seed mistaken for the
control can withhold a genuine result.

THE HELD-FIXED CHECK IS THE POINT OF THIS FILE. The whole design rests on "everything fixed except
the seed". The manifest records the shard checksum, model size, step target, batch, sampling
settings and the validation split seed, so that premise is CHECKABLE rather than assumed -- and a set
that violates it is REFUSED rather than graded, because a spread across runs that differed in two
ways measures neither of them.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dna_decode.glm.baselines import UniformGenerator  # noqa: E402
from dna_decode.glm.seed_spread import SeedRun, grade_spread  # noqa: E402
from scripts.glm_human_activity_oracle import LOCAL_DIR, WORKING_HELD_OUT_FOLDS  # noqa: E402
from scripts.score_generated_design_bar import (  # noqa: E402
    ELEMENT_BP, N_BINS, ReconcileFailed, fit_and_reconcile, read_samples, score_arm,
)

CONTROL_ARM = "no_information_shuffled_labels"
CONDITIONED_ARM = "conditioned"
#: Every one of these must match across the whole set, or the spread is not a seed spread.
HELD_FIXED = (
    ("cell", lambda m: m.get("cell")),
    ("size", lambda m: m.get("size")),
    ("shard_md5", lambda m: (m.get("data") or {}).get("shard_md5")),
    ("steps_target", lambda m: (m.get("training") or {}).get("steps_target")),
    ("batch", lambda m: (m.get("training") or {}).get("batch")),
    ("lr", lambda m: (m.get("training") or {}).get("lr")),
    ("sample_per_bin", lambda m: (m.get("samples") or {}).get("per_bin")),
    ("sample_steps", lambda m: (m.get("samples") or {}).get("sample_steps")),
    ("val_split_seed", lambda m: (m.get("data") or {}).get("val_split_seed")),
)


class RunSetError(RuntimeError):
    """A set that cannot honestly be read as a seed spread. Refused, never graded."""


def load_run_set(run_dir: Path) -> list[dict]:
    """Read every run_manifest_*.json under run_dir, pairing each with its samples file."""
    mans = sorted(run_dir.rglob("run_manifest_*.json"))
    if not mans:
        raise RunSetError("no run_manifest_*.json under %s" % run_dir)
    out = []
    for mp in mans:
        m = json.loads(mp.read_text(encoding="utf-8"))
        sname = (m.get("samples") or {}).get("file")
        if not sname:
            raise RunSetError("%s records no samples.file" % mp.name)
        sp = mp.parent / sname
        if not sp.exists():
            raise RunSetError("%s names samples file %s, which is not beside it" % (mp.name, sname))
        out.append({"manifest_path": mp, "samples_path": sp, "manifest": m})
    return out


def partition(runs: list[dict]) -> tuple[list[dict], dict]:
    """Split real seeds from THE control, using the manifest's own arm field."""
    real, ctrl = [], []
    for r in runs:
        arm = r["manifest"].get("arm")
        if arm == CONTROL_ARM:
            ctrl.append(r)
        elif arm == CONDITIONED_ARM:
            real.append(r)
        else:
            raise RunSetError(
                "%s records arm %r, which is neither %r nor %r. An unrecognised arm is refused as a "
                "VALUE rather than guessed at, because guessing wrong either dilutes the spread or "
                "withholds a real result."
                % (r["manifest_path"].name, arm, CONDITIONED_ARM, CONTROL_ARM))
    if not ctrl:
        raise RunSetError(
            "the set has NO shuffled-label control. It is evaluated first and can withhold every "
            "real number, so a set without one cannot be graded -- run the control rather than "
            "grading three seeds alone.")
    if len(ctrl) > 1:
        raise RunSetError(
            "the set has %d shuffled-label controls (%s). Which one is THE control is not something "
            "to pick; a permutation is a DRAW, so several controls are a shuffle-seed sweep and want "
            "their own treatment."
            % (len(ctrl), ", ".join(c["manifest_path"].name for c in ctrl)))
    seeds = [r["manifest"].get("seed") for r in real]
    dupes = {s for s in seeds if seeds.count(s) > 1}
    if dupes:
        raise RunSetError(
            "real seeds %s appear more than once. Two runs at one seed are a REPEAT, not a spread, "
            "and counting them would shrink the apparent scatter." % sorted(dupes))
    return real, ctrl[0]


def code_drift(runs: list[dict]) -> dict:
    """ADVISORY: did the same CODE produce every run in this set?

    Measured 2026-12-31: the manifest carried NOTHING identifying the code, so a change to the
    training script between two runs of one seed-comparison set was invisible to every guard --
    assert_held_fixed compares manifest fields and none named the code. The script now records
    its own sha256, and this reports across the set.

    Deliberately NOT part of HELD_FIXED. A field added today cannot retroactively bind on runs
    that predate it: absent from EVERY manifest is the LEGACY case, reported as such, never a
    refusal. Absent from only SOME is itself the signal -- the set straddles the change.
    """
    seen = {}
    for r in runs:
        d = ((r["manifest"].get("environment") or {}).get("code_sha256"))
        seen.setdefault(d, []).append(r["manifest_path"].name)
    if list(seen) == [None]:
        return {"status": "legacy_no_code_hash", "distinct": 0,
                "note": ("no run records a code hash. These predate the field, so code identity "
                         "across the set is UNVERIFIED -- not verified-identical. What protected "
                         "such a set was only that nobody changed the script between runs.")}
    if None in seen:
        return {"status": "STRADDLES_THE_CHANGE", "distinct": len(seen) - 1,
                "without_hash": seen[None],
                "with_hash": {k: v for k, v in seen.items() if k is not None},
                "note": ("some runs record a code hash and some do not, so this set spans the "
                         "commit that added it. Whether the CODE also changed cannot be settled "
                         "from these manifests.")}
    if len(seen) > 1:
        return {"status": "CODE_DIFFERS_ACROSS_RUNS", "distinct": len(seen), "by_hash": seen,
                "note": ("the runs were produced by DIFFERENT code. Their spread measures the "
                         "code change as well as the seed.")}
    return {"status": "identical", "distinct": 1, "code_sha256": next(iter(seen))}


def assert_held_fixed(runs: list[dict]) -> dict:
    """REFUSE a set whose runs differ in anything but the seed."""
    fixed, drift, vacuous = {}, [], []
    for name, get in HELD_FIXED:
        vals = {}
        for r in runs:
            vals.setdefault(repr(get(r["manifest"])), []).append(r["manifest_path"].name)
        if list(vals) == [repr(None)]:
            # A field absent from EVERY manifest resolves to None in every run, compares
            # equal, and passes this gate while checking nothing -- a guard that binds on
            # no data reads exactly like one that passed. Measured against the real
            # manifest 2026-12-31: all nine carry real values, so None here means the
            # manifest SHAPE moved and the accessor now points at nothing.
            vacuous.append(name)
        elif len(vals) > 1:
            drift.append("%s differs: %s" % (name, "; ".join(
                "%s in %s" % (k, ",".join(v)) for k, v in sorted(vals.items()))))
        else:
            fixed[name] = get(runs[0]["manifest"])
    if vacuous:
        raise RunSetError(
            "REFUSE: these held-fixed fields are ABSENT from every manifest, so comparing them "
            "across runs checks nothing: %s. The manifest shape moved; fix the accessor in "
            "HELD_FIXED rather than accept a gate that cannot bind." % ", ".join(vacuous))
    if drift:
        raise RunSetError(
            "the runs differ in more than the seed, so their spread measures neither quantity. "
            + " | ".join(drift))
    return fixed


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--cell", required=True, choices=["K562", "HepG2"])
    ap.add_argument("--data-dir", default=str(LOCAL_DIR))
    ap.add_argument("--held-fold", type=int, default=sorted(WORKING_HELD_OUT_FOLDS)[0])
    ap.add_argument("--out", default=None)
    ap.add_argument("--seed", type=int, default=0, help="seed for the matched uniform control arms")
    a = ap.parse_args()

    t0 = time.time()
    # A REFUSAL IS A RESULT, NOT A CRASH. Driven on the real single run 2026-12-31, the
    # uncaught RunSetError exited 1 with a stack trace -- indistinguishable from a genuine
    # fault, and the refusal REASON (the valuable part) was buried in the traceback. This
    # driver runs once on a finished set and its output is what gets read, so a refusal that
    # reads as a crash invites debugging the script instead of running the control.
    try:
        runs = load_run_set(Path(a.run_dir))
        print("found %d runs under %s" % (len(runs), a.run_dir))
        real, ctrl = partition(runs)
        fixed = assert_held_fixed(runs)
    except RunSetError as exc:
        print("REFUSED: %s" % exc)
        print("  This is a REFUSAL, not a fault: the set as it stands cannot honestly be read "
              "as a seed spread. Exit 3 distinguishes it from a crash (1).")
        return 3
    print("  real seeds %s | control %s | held fixed: %s"
          % (sorted(r["manifest"].get("seed") for r in real), ctrl["manifest_path"].name,
             {k: v for k, v in fixed.items() if k in ("size", "steps_target", "sample_per_bin")}))

    try:
        oracle, reconcile, ctx = fit_and_reconcile(a.cell, Path(a.data_dir), a.held_fold)
    except ReconcileFailed as exc:
        print("REFUSE: %s" % exc)
        return 4
    committed = ctx["committed"]
    null_rho = committed["arms"]["stratified"]["target_monotonicity_spearman"]
    ceiling = reconcile["committed"]

    uni = UniformGenerator(seed=a.seed)
    scored: dict[str, dict] = {}
    for r in runs:
        rows = read_samples(r["samples_path"])
        by_t: dict[int, list[str]] = {}
        for tb, seq in rows:
            by_t.setdefault(tb, []).append(seq)
        arm = score_arm(oracle, by_t)
        uni_by_t = {q: uni.generate(len(v), ELEMENT_BP) for q, v in by_t.items() if v}
        uarm = score_arm(oracle, uni_by_t)
        tag = r["manifest"].get("tag") or r["manifest_path"].stem
        scored[tag] = {"arm": r["manifest"].get("arm"), "seed": r["manifest"].get("seed"),
                       "generated": arm, "matched_uniform": uarm,
                       "n_samples": len(rows),
                       "distinct_fraction": (r["manifest"].get("samples") or {})
                                               .get("distinct_fraction"),
                       "final_losses": r["manifest"].get("final_losses")}
        print("  %-28s arm=%-28s rho %s | lift %s"
              % (tag, r["manifest"].get("arm"), arm["target_monotonicity_spearman"],
                 arm["top_minus_bottom_lift"]))

    ctrl_tag = ctrl["manifest"].get("tag") or ctrl["manifest_path"].stem
    verdict = grade_spread(
        seeds=[SeedRun(r["manifest"].get("seed"),
                       scored[r["manifest"].get("tag") or r["manifest_path"].stem]
                             ["generated"]["target_monotonicity_spearman"],
                       scored[r["manifest"].get("tag") or r["manifest_path"].stem]
                             ["generated"]["top_minus_bottom_lift"]) for r in real],
        control_monotonicity=scored[ctrl_tag]["generated"]["target_monotonicity_spearman"],
        null_monotonicity=null_rho, ceiling_monotonicity=ceiling,
    ).as_dict()
    print("  SPREAD VERDICT: %s" % verdict["outcome"])
    print("  %s" % verdict["reason"])

    rec = {
        "record": "generated-run-set-score-v1",
        "cell": a.cell, "run_dir": str(a.run_dir), "held_fold_scored": a.held_fold,
        "one_oracle_for_the_whole_set": True,
        "reconcile": reconcile,
        "held_fixed_across_runs": fixed,
        "control_identified_from": "manifest arm field, never the filename",
        "control_tag": ctrl_tag,
        "runs": scored,
        "spread_verdict": verdict,
        "code_identity_ADVISORY": code_drift(runs),
        "comparators_read_not_rederived": {
            "stratified_null_rho": null_rho, "ceiling_all_records": ceiling},
        "MANDATORY_CO_REPORTING": (
            "quote the spread with the oracle's own held-out Spearman for this cell; a moderate "
            "judge bounds the verdict's precision"),
        "seconds": round(time.time() - t0, 1),
    }
    out = Path(a.out) if a.out else ROOT / "wiki" / ("generated_run_set_score_%s.json" % a.cell)
    out.write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    print("-> %s  (%.1f s)" % (out, rec["seconds"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
