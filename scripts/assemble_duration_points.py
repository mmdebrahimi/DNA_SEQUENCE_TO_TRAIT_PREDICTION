#!/usr/bin/env python
"""Assemble the five-point duration curve from four checkpoint draw directories.

Turns `draws_step54000/ .. draws_step108000/` into the `points.json` that
`score_duration_curve.py` reads, by running the two COMMITTED scorers per directory and adding
the 36,000-step anchor READ FROM ITS OWN ARTIFACTS -- never retyped. A retyped anchor is a
number whose provenance has been severed from the file that measured it.

THE GEOMETRY GATE, and it is the reason this script exists rather than a shell loop.
`kmer_gap_at_the_oracles_order.py` sets `n_per_band = min(len(v) for v in gen.values())` -- it
DERIVES the sample size from whatever the directory holds. Run A's anchor was measured at
n=1920 (240 per bin x 8 draws). A checkpoint directory that ends up with seven draws instead of
eight silently becomes n=1680, its distance-to-floor ratio shifts for a BOOKKEEPING reason, and
the secondary readout reports "distance moved" -- corroborating a win that did not happen. So
every checkpoint's derived n must equal the anchor's, or the secondary is REFUSED and the
primary runs alone (`--allow-missing-secondary` on the scorer records that deliberately).

The same trap in its other form, found while writing this: run A has TWO published distance
numbers -- 2.021 at n=1920 from `kmer_gap_at_oracle_order`, and 1.40 at n=600 from
`score_vs_sixmer_distance`. Same quantity, different geometry. The anchor here is the n=1920
one because the checkpoints are scored by that same script at that same derived n; mixing the
two would put an incommensurable point on a five-point trend.

The primary rho needs NO such gate: Spearman over band index is scale-free in the draw count,
and the per-draw count is checked separately by the scorer's own 8-draw invalidator.
"""
from __future__ import annotations

import argparse
import json
import math
import statistics
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

#: Where the 36,000-step anchor is READ from, PER ARM. Both members of a pair are committed
#: artifacts measured on the same cell, the same geometry and the same oracle.
#:
#: THE ANCHOR IS KEYED BY ARM BECAUSE NOTHING ELSE DISTINGUISHES THE ARMS. Measured on the
#: committed artifacts: the conditioned and shuffled-label spread files carry the IDENTICAL
#: `record` string ("human-sampling-spread-at-fixed-weights-v1") and the IDENTICAL geometry
#: (per_bin 240, n_bins 5, n_per_band_each_side 1920). So `check_geometry` -- the one guard
#: this assembler already had -- is BLIND to an arm mismatch by construction, and so is any
#: check on the record name. Hardcoding one pair meant pointing this script at the shuffled
#: draws would have spliced a CONDITIONED first rung (+0.0631) onto four SHUFFLED rungs and
#: scored the step from one arm to the other as if it were a step in training duration.
ARM_ANCHORS = {
    "conditioned": (
        ROOT / "wiki" / "human_sampling_spread_2026-12-31.json",
        ROOT / "wiki" / "kmer_gap_at_oracle_order_2026-12-31.json",
    ),
    "no_information_shuffled_labels": (
        ROOT / "wiki" / "human_control_sampling_spread_2026-12-31.json",
        ROOT / "wiki" / "kmer_gap_control_2026-12-31.json",
    ),
}
ANCHOR_STEP = 36000
#: The oracle's own order. The secondary readout is about THIS k, not k=1 or k=4.
ORACLE_K = 6


class AssemblyRefused(RuntimeError):
    """Raised instead of writing a points file that would be scored as if it were sound."""


def se_from_sd(sd: float, n_draws: int) -> float:
    """Standard error of the MEAN across draws. The spread artifacts publish the SD across
    draws; the curve compares means, so dividing by sqrt(n) is the conversion -- quoting the SD
    as the error bar would overstate every interval by sqrt(8) = 2.83x."""
    if n_draws < 1:
        raise AssemblyRefused("cannot form a standard error from %d draws" % n_draws)
    return sd / math.sqrt(n_draws)


def median_distance_at_k(dist_record: dict, k: int = ORACLE_K) -> tuple[float, float, int]:
    """(median per-band distance, median ratio, derived n per band) at the oracle's order."""
    rows = [r for r in dist_record["by_order"] if r["k"] == k]
    if not rows:
        raise AssemblyRefused("distance record carries no k=%d row" % k)
    row = rows[0]
    dists = [b["distance"] for b in row["by_band"]]
    n = dist_record.get("n_per_band_each_side")
    if n is None:
        raise AssemblyRefused(
            "distance record does not state n_per_band_each_side, so its geometry cannot be "
            "compared with the anchor's. Refusing rather than assuming they match.")
    return statistics.median(dists), row["median_ratio"], int(n)


def _check_arm_against_checkpoint(name: str, arm: str, ckpt: str | None) -> None:
    """Cross-check the declared arm against the checkpoint it was drawn FROM.

    The arm string and the checkpoint filename are written from different places, so they are
    two independent witnesses to the same fact and a disagreement is a defect in one of them.
    This catches the real failure mode: the draw driver derives `arm` from the --shuffle-labels
    FLAG, so a draw launched in a separate invocation that forgets the flag records
    arm="conditioned" while sampling a shuffled checkpoint. Measured instance, 2026-12-31:
    eight control draws (seeds 201-208, step 36000) carry arm="conditioned" alongside
    sampled_from_checkpoint="ckpt_K562_l_seed0_shuffled.pt". Nothing read `arm` at the time, so
    no published number moved -- the control's -0.0008 re-derives bit-identically from those
    same samples -- but a later curve keyed on `arm` would have silently taken the conditioned
    anchor and produced exactly the splice this module now refuses.

    It catches a wrong flag in EITHER direction (a shuffled label on a conditioned checkpoint
    too). What it CANNOT catch is a checkpoint whose filename does not encode the arm at all,
    or both fields being wrong together in the same direction; a manifest that states no
    checkpoint is passed through rather than guessed at."""
    if not ckpt:
        return
    ckpt_says_shuffled = "shuffled" in ckpt.lower()
    arm_says_shuffled = arm == "no_information_shuffled_labels"
    if ckpt_says_shuffled != arm_says_shuffled:
        raise AssemblyRefused(
            "%s CONTRADICTS ITSELF: arm=%r but sampled_from_checkpoint=%r. The arm is derived "
            "from the --shuffle-labels flag at draw time, so the likely cause is a draw launched "
            "without the flag it was trained with. Refusing rather than trusting either field -- "
            "one of them is wrong and this cannot tell which." % (name, arm, ckpt))


def detect_arm(draws_root: Path, steps: list[int], prefix: str = "draws_step") -> str:
    """The arm the DRAWS were produced under, read from their own run manifests.

    Every manifest in every step directory must agree. A mixed set is refused rather than
    resolved by majority: two arms in one curve is not a curve, and picking the commoner one
    would silently discard the minority while still producing a scoreable file."""
    arms: dict[str, list[str]] = {}
    for st in steps:
        d = draws_root / ("%s%d" % (prefix, st))
        mans = sorted(d.glob("run_manifest_*.json")) if d.is_dir() else []
        if not mans:
            raise AssemblyRefused(
                "no run manifests under %s, so the arm cannot be read. The arm is not "
                "inferable from the sample files -- refusing rather than assuming one." % d)
        for m in mans:
            rec = json.loads(m.read_text(encoding="utf-8"))
            arm = rec.get("arm")
            if not arm:
                raise AssemblyRefused(
                    "%s states no arm. An unlabelled draw cannot be matched to an anchor." % m.name)
            _check_arm_against_checkpoint(m.name, arm, rec.get("sampled_from_checkpoint"))
            arms.setdefault(arm, []).append(m.name)
    if len(arms) > 1:
        detail = "; ".join("%s (%d draws, e.g. %s)" % (k, len(v), v[0])
                           for k, v in sorted(arms.items()))
        raise AssemblyRefused(
            "the draws span MORE THAN ONE ARM: %s. A curve built across arms measures the arm "
            "change, not the step change." % detail)
    arm = next(iter(arms))
    if arm not in ARM_ANCHORS:
        raise AssemblyRefused(
            "draws are from arm %r, which has no committed 36k anchor. Known arms: %s. "
            "Refusing rather than borrowing another arm's anchor."
            % (arm, ", ".join(sorted(ARM_ANCHORS))))
    return arm


def read_anchor(arm: str) -> dict:
    """The 36k point for THIS ARM, from the artifacts that measured it."""
    if arm not in ARM_ANCHORS:
        raise AssemblyRefused("no anchor registered for arm %r" % arm)
    ANCHOR_SPREAD, ANCHOR_DIST = ARM_ANCHORS[arm]
    sp = json.loads(ANCHOR_SPREAD.read_text(encoding="utf-8"))
    ds = json.loads(ANCHOR_DIST.read_text(encoding="utf-8"))
    n_draws = len(sp["draws"])
    dist, ratio, n_band = median_distance_at_k(ds)
    return {"rho": sp["mean_monotonicity"], "sd": sp["observed_sd"], "n_draws": n_draws,
            "se": round(se_from_sd(sp["observed_sd"], n_draws), 4),
            "distance": round(dist, 5), "ratio": ratio, "n_per_band_each_side": n_band,
            "arm": arm,
            "provenance": {"rho_and_sd": ANCHOR_SPREAD.name, "distance": ANCHOR_DIST.name}}


def check_geometry(points: dict[int, dict]) -> list[str]:
    """Every point's derived per-band n must match the anchor's, else the distances are not the
    same measurement. Returns the offending steps."""
    ref = points[ANCHOR_STEP]["n_per_band_each_side"]
    return [s for s, p in points.items()
            if p.get("n_per_band_each_side") is not None and p["n_per_band_each_side"] != ref]


def _run(cmd: list[str], label: str) -> None:
    print("    $ %s" % " ".join(cmd[-6:]))
    r = subprocess.run(cmd, cwd=str(ROOT))
    if r.returncode != 0:
        raise AssemblyRefused("%s exited %d -- its own refusal is the result, not a crash to "
                              "work around" % (label, r.returncode))



def _assert_reuse_provenance(work: Path, step: int, draws_dir: Path, *, reuse: bool) -> None:
    """Refuse to REUSE a work-dir artifact produced from different draws.

    The work-dir filenames key on the step number alone, so two runs over different draws
    collide by construction. This records which draws each step's artifacts came from and
    refuses a mismatch -- the failure it prevents is SILENT (a plausible curve), not loud.
    """
    ledger = work / "provenance.json"
    seen = json.loads(ledger.read_text(encoding="utf-8")) if ledger.is_file() else {}
    key, now = str(step), str(draws_dir.resolve())
    prior = seen.get(key)
    if reuse and prior is not None and prior != now:
        raise AssemblyRefused(
            "work dir %s already holds step %d scored from a DIFFERENT draws dir:\n"
            "    recorded: %s\n    this run: %s\n"
            "--reuse would splice that artifact into this curve and every downstream check "
            "would pass. Use a separate --work dir, or drop --reuse to rescore."
            % (work, step, prior, now))
    seen[key] = now
    work.mkdir(parents=True, exist_ok=True)
    ledger.write_text(json.dumps(seen, indent=1) + "\n", encoding="utf-8")


def _assert_artifact_names_these_draws(path: Path, spread: dict, draws_dir: Path) -> None:
    """Check a spread artifact's own draws name sample files that EXIST in this draws dir.

    Complements _assert_reuse_provenance rather than duplicating it, and the two catch
    DIFFERENT collisions:

      * the provenance ledger catches SAME-step-DIFFERENT-draws-dir (a dry-run, a re-pull) --
        the artifact's contents look right there, because a faithful rebuild rewrites them.
      * this catches CROSS-ARM adoption: a control artifact picked up by a conditioned run
        names `..._shuffled_step54000.tsv`, which is simply not present among conditioned
        draws. The two real arms avoided that only by CONVENTION (separate --work dirs), with
        no guard behind the convention.

    Runs on every read, reuse or not, because a freshly written artifact naming files that are
    not there means the scorer and the assembler disagree about which directory they are on.
    """
    named = {str(x.get("samples_file")) for x in (spread.get("draws") or [])
             if isinstance(x, dict) and x.get("samples_file")}
    if not named:
        return  # older artifacts carry no per-draw filename; absence is not evidence
    present = {f.name for f in draws_dir.glob("samples_*.tsv")}
    if not present:
        return  # nothing to compare against -- do not invent a mismatch
    missing = sorted(named - present)
    if missing:
        raise AssemblyRefused(
            "%s names sample files that are NOT in %s (e.g. %s). That artifact was produced "
            "from different draws -- most likely another arm or another pull. Scoring it into "
            "this curve would pass every downstream check."
            % (path.name, draws_dir, ", ".join(missing[:3])))

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--draws-root", required=True,
                    help="directory holding draws_step<N>/ subdirectories")
    ap.add_argument("--steps", default="54000,72000,90000,108000")
    ap.add_argument("--draws-prefix", default="draws_step",
                    help="directory-name prefix before the step number. The shuffled-label arm "
                         "writes draws_shuffled_step<N>, so its folders are NOT found by the "
                         "default -- the assembler refuses a missing directory rather than "
                         "silently assembling fewer rungs than the curve claims.")
    ap.add_argument("--cell", default="K562")
    ap.add_argument("--work", default=".duration_scoring")
    ap.add_argument("--out", required=True)
    ap.add_argument("--reuse", action="store_true",
                    help="skip a per-checkpoint scorer run whose output already exists")
    a = ap.parse_args()

    root, work = Path(a.draws_root), Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    steps = [int(s) for s in a.steps.split(",") if s.strip()]

    arm = detect_arm(root, steps, a.draws_prefix)
    print("arm     %s  (read from the draws' own run manifests, not assumed)" % arm)
    points: dict[int, dict] = {ANCHOR_STEP: read_anchor(arm)}
    print("anchor  step %d  rho %+.4f +- %.4f (%d draws)  distance %.5f  ratio %.3f  n/band %d"
          % (ANCHOR_STEP, points[ANCHOR_STEP]["rho"], points[ANCHOR_STEP]["se"],
             points[ANCHOR_STEP]["n_draws"], points[ANCHOR_STEP]["distance"],
             points[ANCHOR_STEP]["ratio"], points[ANCHOR_STEP]["n_per_band_each_side"]))
    print("        read from %s + %s, not retyped"
          % (points[ANCHOR_STEP]["provenance"]["rho_and_sd"],
             points[ANCHOR_STEP]["provenance"]["distance"]))

    for st in steps:
        d = root / ("%s%d" % (a.draws_prefix, st))
        if not d.is_dir():
            raise AssemblyRefused("missing draw directory %s" % d)
        sp_out, ds_out = work / ("spread_%d.json" % st), work / ("dist_%d.json" % st)
        print("  step %d  <- %s" % (st, d))
        # --reuse adopts whatever already sits at these names, and the names carry ONLY the step
        # number -- not which draws produced it. So a run over a DIFFERENT draws_root writing the
        # same step (a dry-run on synthetic folders, another arm, a re-pull) leaves a file that a
        # later --reuse silently splices into a real curve. It would pass every downstream check:
        # same n per band, same arm, same record string. Found 2027-01-02 when a synthetic
        # extension dry-run wrote spread_126000..180000 into the REAL .duration_scoring dir.
        _assert_reuse_provenance(work, st, d, reuse=a.reuse)
        if not (a.reuse and sp_out.exists()):
            _run([sys.executable, "scripts/score_sampling_spread.py", "--run-dir", str(d),
                  "--cell", a.cell, "--out", str(sp_out)], "score_sampling_spread")
        if not (a.reuse and ds_out.exists()):
            _run([sys.executable, "scripts/kmer_gap_at_the_oracles_order.py",
                  "--samples-dir", str(d), "--cell", a.cell, "--out", str(ds_out)],
                 "kmer_gap_at_the_oracles_order")
        sp = json.loads(sp_out.read_text(encoding="utf-8"))
        ds = json.loads(ds_out.read_text(encoding="utf-8"))
        _assert_artifact_names_these_draws(sp_out, sp, d)
        n_draws = len(sp["draws"])
        dist, ratio, n_band = median_distance_at_k(ds)
        points[st] = {"rho": sp["mean_monotonicity"], "sd": sp["observed_sd"],
                      "n_draws": n_draws,
                      "se": round(se_from_sd(sp["observed_sd"], n_draws), 4),
                      "distance": round(dist, 5), "ratio": ratio,
                      "n_per_band_each_side": n_band,
                      "spread_verdict": sp.get("verdict")}
        print("          rho %+.4f +- %.4f (%d draws)  distance %.5f  ratio %.3f  n/band %d"
              % (points[st]["rho"], points[st]["se"], n_draws, dist, ratio, n_band))

    bad = check_geometry(points)
    if bad:
        print("\nGEOMETRY GATE FAILED at steps %s: derived n per band differs from the anchor's "
              "%d. The distances are not the same measurement, so the secondary readout is "
              "DROPPED rather than reported as a trend." % (bad, points[ANCHOR_STEP]["n_per_band_each_side"]))
        for p in points.values():
            p.pop("distance", None)
            p.pop("ratio", None)
        print("Score with --allow-missing-secondary to record that it was dropped on purpose.")
    else:
        print("\ngeometry gate PASS -- every checkpoint derived n per band = %d, the anchor's, so "
              "the five distances are one measurement."
              % points[ANCHOR_STEP]["n_per_band_each_side"])

    Path(a.out).write_text(json.dumps({str(k): v for k, v in sorted(points.items())}, indent=2)
                           + "\n", encoding="utf-8")
    print("wrote %s (%d points)" % (a.out, len(points)))
    print("next: uv run python scripts/score_duration_curve.py --points %s --out "
          "wiki/duration_curve_scored_2026-12-31.json%s"
          % (a.out, " --allow-missing-secondary" if bad else ""))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except AssemblyRefused as exc:
        print("REFUSE: %s" % exc)
        raise SystemExit(3)
