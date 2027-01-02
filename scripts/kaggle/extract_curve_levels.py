"""Turn a score-only raw grid into the three ABSOLUTE duration-curve levels.

WHY THIS IS A SEPARATE THIN SCRIPT AND NOT A FORMULA. `scripts/grade_cds_duration_nway.py` owns
`percent_closed` and is the grader the duration record names, but it emits a pairwise CONTRAST
(DEFAULT_MINUEND l3_88287 minus DEFAULT_SUBTRAHEND l1_6792) and NO absolute levels -- while a curve
needs the levels. The gap is real, so this closes it by IMPORTING the owner's four functions
(`load_grid`, `seeds_in`, `cell`, `percent_closed`) rather than restating the arithmetic. A second
copy of `(null - model) / (null - ceiling) * 100` is how a sign or a denominator silently diverges,
and the whole point is that these levels be computed by the SAME code that produced the published
5.8291 and 10.3364.

THE INPUT IS A BUILT GRID, NOT THE KERNEL SUMMARY -- AND THAT IS NOT A STYLE CHOICE. The scoring
kernel writes `cds_cond_results.json` by dumping its whole STATE, whose `arms` is a LIST, and it
carries model and null but DROPS `control_self_natural_vs_natural_max` -- which IS the denominator of
percent_closed. So the summary cannot be graded AT ALL, no matter how it is parsed. The gradeable
inputs are the RAW per-arm files the kernel also writes (`arm_<label>_<set>_s<seed>.json`, line 1675
of the score-only kernel), and `scripts/build_cds_grid_from_arms.py` is their OWNER -- it is the
thing that reconstructs the ceiling and keys cells as `<label>|<set>|<seed>`. The pipeline is:

  uv run python scripts/kaggle_push_poll.py pull <slug> <dir> --pattern 'arm_.*\.json'
  uv run python scripts/build_cds_grid_from_arms.py --dir <dir> --out grid.json
  uv run python scripts/kaggle/extract_curve_levels.py grid.json
  uv run python scripts/kaggle/duration_curve_verdict.py --l1=.. --l2=.. --l3=.. --n-seeds=..

`refuse_if_not_a_grid` below exists because the natural mistake -- handing this the summary -- used
to surface as "grid holds no cell for arm 'l1_6792'", which is TRUE and tells the reader nothing
about what to run instead. It now names the converter.

THE SEED SET, NOT THE SEED COUNT. The curve's levels are only comparable to each other if every arm
was scored on the SAME seeds, because `percent_closed` is per-seed against THAT seed's own chain and
ceiling. Equal counts are not enough -- two arms can each hold 23 seeds and not the same 23 -- so
this refuses on a set mismatch and names the symmetric difference. (The sibling rule, that a curve
may not mix seed COUNTS across runs, lives in duration_curve_verdict.py; this is the within-run
half.)
"""
from __future__ import annotations

import importlib.util
import io
import json
import re
import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[2]
_SPEC = importlib.util.spec_from_file_location(
    "grade_cds_duration_nway", _ROOT / "scripts" / "grade_cds_duration_nway.py")
_G = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_G)

CURVE_ARMS = {"l1_6792": 6792, "l2_61198": 61198, "l3_88287": 88287}


def refuse_if_grid_declares_a_curve_arm_we_would_DROP(raw_path: str, declared: dict,
                                                     explicit: bool = False) -> "list[str] | None":
    """A grid names its OWN arms; this extractor names three. Reconcile them LOUDLY.

    load_grid() is `obj.get("grid", obj)` -- it UNWRAPS and throws the `arms` field away, so the
    producer's own declaration has to be re-read from the raw file. Without this check a grid
    rebuilt with a fourth duration point yields a SILENTLY three-point curve: main() iterates
    CURVE_ARMS, the extra arm is never touched, and the verdict module then reports a curvature
    shape for a curve that is missing a point nobody was told about.

    The fix is a REFUSAL rather than auto-inclusion, and the reason is measured downstream:
    duration_curve_verdict's CLI accepts exactly --l1/--l2/--l3 and its curvature() raises on any
    count other than 3. Auto-including a fourth arm would therefore only move the failure one step
    later, into an unrecognised --l4=. Which three of four to use is a CHOICE, and a choice made
    after seeing the levels is the optional-stopping hazard the frozen bar forbids -- so it must be
    declared, not defaulted.
    """
    try:
        raw = json.loads(Path(raw_path).read_text(encoding="utf-8"))
    except Exception:
        return None
    if not isinstance(raw, dict) or "arms" not in raw:
        return None                       # an older grid without the field: nothing to reconcile
    in_grid = [str(a) for a in raw["arms"] if re.match(r"^l\d+_\d+$", str(a))]
    extra = [a for a in in_grid if a not in declared]
    if extra and explicit:
        # A DECLARED triple necessarily excludes an arm once the grid holds four -- that exclusion
        # is the whole point of --arms, so refusing it would make the escape hatch unusable (found
        # by running it, not by reading it). It is still RECORDED, never silent: main() puts the
        # excluded arms in the artifact under curve_arms_excluded_by_declaration.
        return extra
    if extra:
        raise SystemExit(
            "REFUSE: the grid declares curve arm(s) %s that this extractor would silently DROP.\n"
            "        Configured arms: %s\n"
            "        A fourth duration point is NOT a config bump: duration_curve_verdict takes\n"
            "        exactly --l1/--l2/--l3 and its curvature() refuses any count but 3, so which\n"
            "        three to use is a CHOICE. Choosing it after seeing the levels is optional\n"
            "        stopping. Pass the declared triple with --arms=a,b,c (steps are read from the\n"
            "        labels) per the pre-registered choice in\n"
            "        wiki/glm_cds_duration_curve_stage0_result_2026-12-24.json."
            % (extra, sorted(declared)))
    # Return the EXCLUDED set or None -- never in_grid. Returning the arms that were USED made
    # main() write every used arm into curve_arms_excluded_by_declaration, i.e. a field whose name
    # contradicted its contents. Caught by reading the emitted JSON, not by reading the code.
    return None


def arms_from_labels(labels: "list[str]") -> dict:
    """Steps come from the LABEL, never a hand-kept table -- l3_88287 IS 88287 steps."""
    out = {}
    for lab in labels:
        m = re.match(r"^l\d+_(\d+)$", lab)
        if not m:
            raise SystemExit("REFUSE: %r is not a curve-arm label of the form l<n>_<steps>." % lab)
        out[lab] = int(m.group(1))
    return out


def refuse_unless_instrument_verified(summary: dict, path: str) -> dict:
    """The grid says WHAT was scored; only the summary says the instrument was VERIFIED.

    The kernel's reconcile gate re-scores committed seed cells through the RELOADED adapter and
    demands they reproduce the committed record -- because, in its own words, a miss means "the
    reload is NOT the same instrument as the committed record". That verdict lives in the SUMMARY
    (`cds_cond_results.json`), never in the per-arm files the grid is built from, so a pipeline that
    reads only the grid grades an UNVERIFIED instrument and cannot tell.

    THREE STATES, and the third is the one a boolean read would get wrong:
      True  -> reproduced; grading is licensed.
      False -> failed. In practice the gate RAISES SystemExit instead of returning, precisely so the
               refusal survives to the artifact rather than being overwritten by step7 stamping
               COMPLETE -- so seeing False here means something bypassed that path.
      None  -> VACUOUS: cells were declared and NONE was compared, so the gate verified nothing.
               `all_reproduced` is set to None and a `VACUOUS` key is written beside it. A truthiness
               test reads this as "not True" or, worse, `is not False` reads it as fine. Neither is
               right: it is an ABSENCE of evidence and must refuse.
    """
    rec = summary.get("reconcile")
    status = summary.get("status")
    if rec is None:
        raise SystemExit(
            "REFUSE: %s carries no `reconcile` block, so nothing attests that the reloaded adapter "
            "reproduces the committed record. status=%r. Grading would report numbers from an "
            "unverified instrument." % (path, status))
    ok = rec.get("all_reproduced")
    if ok is None:
        raise SystemExit(
            "REFUSE: %s reconcile is VACUOUS -- all_reproduced is null, meaning cells were declared "
            "and NONE was compared, so the gate verified nothing.\n        %s\n"
            "        A check that passed while examining nothing is not a pass."
            % (path, rec.get("VACUOUS") or "(no VACUOUS note recorded)"))
    if ok is not True:
        raise SystemExit(
            "REFUSE: %s reconcile did NOT reproduce (all_reproduced=%r). The reloaded adapter is a "
            "different instrument from the committed record, so fresh seeds cannot be pooled with "
            "the published ones. Widening the tolerance is not the fix." % (path, ok))
    return {"status": status, "all_reproduced": True,
            "n_cells_compared": len(rec.get("cells") or []),
            "tolerance": rec.get("tolerance")}


def refuse_if_not_a_grid(obj: dict, path: str) -> None:
    """A kernel SUMMARY handed here is the natural mistake; say what to run, not just what is absent.

    The summary has `arms` as a list and no `<label>|<set>|<seed>` keys. It is not merely the wrong
    shape -- it lacks the ceiling entirely, so no parser can rescue it.
    """
    if any("|" in k for k in obj):
        return
    looks_like_summary = isinstance(obj.get("arms"), list) or "scoring_cell_minutes" in obj
    raise SystemExit(
        "REFUSE: %s is %s, not a built grid -- it has no '<label>|<set>|<seed>' cells.\n"
        "        The kernel summary carries model and null but DROPS "
        "control_self_natural_vs_natural_max,\n"
        "        which IS percent_closed's denominator, so it cannot be graded at all.\n"
        "        Pull the RAW per-arm files and build the grid first:\n"
        "          kaggle_push_poll.py pull <slug> <dir> --pattern 'arm_.*\\.json'\n"
        "          build_cds_grid_from_arms.py --dir <dir> --out grid.json"
        % (path, "a kernel summary (STATE dump)" if looks_like_summary else "not grid-shaped"))


def levels(grid: dict, arms: dict[str, int], natural_set: str = "cds",
           restrict_to: "set[int] | None" = None) -> dict:
    seeds = {}
    for arm in arms:
        seeds[arm] = _G.seeds_in(grid, arm, natural_set)   # reads seeds FROM the grid, not a constant
    if restrict_to is not None:
        # EXPLICIT restriction, never a silent intersection. The grid legitimately holds cells that
        # are NOT curve points -- the reconcile gate scores its own seed (11) for the arms its spec
        # pins, so l1/l3 carry 24 seeds and l2 carries 23. Averaging a reconcile cell into one arm's
        # level while the others lack it is precisely the incomparability the set check catches.
        # Intersecting silently would ALSO swallow a genuinely missing cell, so the caller must NAME
        # the curve's seeds and every named seed must be present in EVERY arm.
        for arm in sorted(arms):
            missing = sorted(restrict_to - set(seeds[arm]))
            if missing:
                raise SystemExit(
                    "REFUSE: arm %r is missing requested seed(s) %s. A restriction may DROP cells "
                    "that are not curve points; it may never INVENT coverage that was not scored."
                    % (arm, missing))
            seeds[arm] = [s for s in seeds[arm] if s in restrict_to]
    first = arms and sorted(arms)[0]
    ref = set(seeds[first])
    for arm in sorted(arms):
        got = set(seeds[arm])
        if got != ref:
            raise SystemExit(
                "REFUSE: arm %r was scored on a DIFFERENT seed set than %r. percent_closed is "
                "per-seed against that seed's own chain and ceiling, so levels from unequal seed "
                "sets are not comparable and the curve would measure the seeds.\n"
                "        only in %s: %s\n        only in %s: %s"
                % (arm, first, arm, sorted(got - ref) or "none", first, sorted(ref - got) or "none"))
    out = {}
    for arm, step in sorted(arms.items(), key=lambda kv: kv[1]):
        vals = [_G.percent_closed(_G.cell(grid, arm, natural_set, s)) for s in seeds[arm]]
        out[arm] = {"steps": step, "n_seeds": len(vals),
                    "mean_percent_closed": round(sum(vals) / len(vals), 6),
                    "per_seed": [round(v, 4) for v in vals]}
    return out


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        print("usage: extract_curve_levels.py <raw-grid.json> [--natural-set cds] [--summary cds_cond_results.json] [--seeds 23,29,...]")
        return 2
    ns = "cds"
    restrict = None
    for a in argv[1:]:
        if a.startswith("--natural-set="):
            ns = a.split("=", 1)[1]
        elif a.startswith("--seeds="):
            restrict = {int(x) for x in a.split("=", 1)[1].split(",") if x.strip()}
    summary_path = None
    for a in argv[1:]:
        if a.startswith("--summary="):
            summary_path = a.split("=", 1)[1]
    recon = None
    if summary_path:
        recon = refuse_unless_instrument_verified(
            json.loads(Path(summary_path).read_text(encoding="utf-8")), summary_path)
    grid = _G.load_grid(argv[0])
    refuse_if_not_a_grid(grid, argv[0])
    arms, explicit = dict(CURVE_ARMS), False
    for a in argv[1:]:
        if a.startswith("--arms="):
            arms = arms_from_labels([x for x in a.split("=", 1)[1].split(",") if x.strip()])
            explicit = True
    excluded = refuse_if_grid_declares_a_curve_arm_we_would_DROP(argv[0], arms, explicit=explicit)
    lv = levels(grid, arms, ns, restrict_to=restrict)
    n = {v["n_seeds"] for v in lv.values()}
    flags = " ".join("--l%d=%s" % (i + 1, lv[a]["mean_percent_closed"])
                     for i, a in enumerate(sorted(lv, key=lambda k: lv[k]["steps"])))
    print(json.dumps({"record": "cds-duration-curve-levels", "natural_set": ns,
                      "instrument_verified": recon,
                      "seeds_restricted_to": (sorted(restrict) if restrict else None),
                      "curve_arms_declared_explicitly": explicit,
                      "curve_arms_excluded_by_declaration": (sorted(excluded) if excluded else None),
                      "levels": lv, "n_seeds": sorted(n),
                      "next_command": ("uv run python scripts/kaggle/duration_curve_verdict.py "
                                       "%s --n-seeds=%d" % (flags, sorted(n)[0]))}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
