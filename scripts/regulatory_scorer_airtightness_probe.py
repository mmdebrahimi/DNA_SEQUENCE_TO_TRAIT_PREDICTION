"""Which malformed inputs and which bar mutations can make the regulatory scorer return a verdict?

WHY THIS EXISTS. `scripts/regulatory_arm_score.py` validates the BAR exhaustively -- an unknown check
name refuses (exit 3), an undeclared outcome refuses (exit 3), an unmapped metric status refuses
(exit 4) -- and validates the `result` and `panel` records it is handed NOT AT ALL. This probe
enumerates what that asymmetry admits, by RUNNING each case rather than reasoning about it. Written
2026-11-29 after a review round found three confirmed wrong-verdict paths that reading had missed;
it then caught five more on 2026-12-01 that an amendment had just made reachable, which is the case
for keeping a probe runnable rather than retiring it once its findings are fixed.

TWO FAMILIES, and they differ in how reachable they are:

  * INPUT family -- a malformed `result` or `panel` record. CLOSED 2026-12-01; every case in this
    family now REFUSES. It was reachable from the shipped CLI, because `main()` parses with plain
    `json.loads`, which accepts the bare literals `Infinity` / `-Infinity` / `NaN`, and because
    Python's `bool` is a subclass of `int`, so `float(False)` is `0.0` and a panel of JSON `false`
    values read as SCORED members at zero.
  * BAR family -- a `check_order` that omits a check, or reorders it. `--bar <path>` accepts any
    file, and the canonical bar's byte-pins never see a substituted one.

READ THE DATES, BECAUSE THE THREAT MODEL CHANGED UNDER THIS PROBE. When it was written the
`result` and `panel` records were validated NOT AT ALL, yet the INPUT family was LATENT rather than
live: on the live configuration `panel_complete` failed first on a permanently inert member, so
nothing downstream was reachable however malformed the record. **The 2026-12-01 amendment retired
that member to make the bar gradable, and in the same stroke made five INPUT paths LIVE on a bar
that can now return REGULATORY_SIGNAL.** They were hardened in that change, so this family now
refuses throughout and its `wrong` declarations were updated with the fixes.

The BAR family was never latent and is still open -- a bar missing `panel_complete` reaches a signal
verdict, because `_check_primary_decision` consults `_member_value` and never consults
reachability. It is a different threat model: it needs `--bar <substituted file>`, i.e. an operator
grading against a pre-registration that is not the canonical one, whose bytes are pinned by test.

Read-only with respect to the repo. Writes only its own report to --out.
"""
from __future__ import annotations

import argparse
import copy
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))


def _outcome(mod, bar, result, panel):
    """Verdict string, or a refusal/raw-exception marker. Never raises."""
    try:
        return mod.score(bar, result, panel)["verdict"]
    except mod.ScoreRefused as exc:
        return "REFUSED(%d)" % exc.code
    except Exception as exc:                                        # noqa: BLE001
        return "RAW_%s" % type(exc).__name__


def run(bar: dict) -> list[dict]:
    import numpy as np

    import regulatory_arm_score as scorer
    from dna_decode.eval import regulatory_baselines as baselines

    live_unreachable = dict(baselines.UNREACHABLE_MEMBERS)
    # Prefix for a case whose path has since been CLOSED. Kept as one constant so the six
    # notes cannot drift apart, and so a reader can grep for what this probe no longer finds.
    CLOSED = (
        "CLOSED 2026-12-01 -- now REFUSED. Was wrong=True while the path was live; the "
        "amendment that made the bar gradable removed the panel_complete shield that had kept "
        "it latent, so it was hardened in the same change. "
    )
    draws = np.random.default_rng(5).normal(0, 0.05, 200).tolist()

    def record(**over):
        # `n_cell_types` ADDED 2026-12-01 with the amendment. Without it every case below refuses
        # at the conditional-panel gate, which turned this probe's controls into uniform REFUSED(4)
        # and destroyed its diagnostic value -- a probe whose cases all error looks like a finding.
        # 1 models the single-cell-type substrate every run of this arm has used; the conditional
        # member is then waived, which is the state the other cases are designed to probe.
        base = {"status": "SCORED", "primary": "within_locus", "pooled": 0.95,
                "within_locus": 0.80, "n_used": 300, "n_loci": 6, "n_loci_below_min": 0,
                "min_n": 30, "below_min": {}, "n_cell_types": 1,
                "permutation_null": draws}
        base.update(over)
        return base

    numeric = {m: 0.10 for m in bar["panel_order"]}
    cases: list[dict] = []

    def case(family, label, result, panel, use_bar=None, live=False, expected_safe=None,
             wrong=False):
        """`wrong` is DECLARED per case, never derived from the verdict.

        Deriving it ("REGULATORY_SIGNAL means wrong") over-counts: a record whose `within_locus` is
        the STRING "0.80" reaches REGULATORY_SIGNAL, and that is the CORRECT verdict for an observed
        of 0.80 against a panel of 0.10 -- the defect there is loose typing, not a wrong answer.
        Counting it as wrong inflated the headline by one on the first run of this probe.
        """
        baselines.UNREACHABLE_MEMBERS = live_unreachable if live else {}
        verdict = _outcome(scorer, use_bar or bar, result, panel)
        cases.append({
            "family": family,
            "case": label,
            "live_config": live,
            "verdict": verdict,
            "reaches_a_signal_verdict": verdict in ("REGULATORY_SIGNAL", "NO_CONDITIONED_SIGNAL"),
            "wrong_verdict": wrong,
            "note": expected_safe,
        })

    # --- INPUT family -------------------------------------------------------------------------
    #
    # HISTORY MATTERS FOR READING THIS SECTION. When this probe was written (2026-11-29) the
    # record and panel were validated NOT AT ALL, and every case below returned a verdict. They
    # were nonetheless LATENT on the live configuration, because `panel_complete` failed first on
    # a permanently inert panel member, so nothing downstream was reachable. The 2026-12-01
    # amendment retired that member and made the bar gradable -- which made all of these LIVE in
    # the same stroke, so they were hardened in the same change. Every INPUT case now REFUSES.
    # The declarations below were updated with the fixes; `wrong=True` survives only where a path
    # is still open, which is now the BAR family alone.
    # --- INPUT family: all CLOSED as of 2026-12-01 -------------------------
    case("input", "within_locus = +inf (json.loads accepts bare Infinity)",
         record(within_locus=float("inf")), numeric,
         expected_safe=CLOSED + "inf <= upper was False so it CLEARED the null, then exceeded "
                       "every member; score() now validates the observed statistic as a finite "
                       "real in [-1, 1] before any check reads it")
    case("input", "within_locus = NaN",
         record(within_locus=float("nan")), numeric,
         expected_safe="verdict is safe BY ACCIDENT of NaN comparison; permutation_null records "
                       "passed=True with a detail string that is a false statement")
    case("input", "within_locus = JSON true (bool is a subclass of int)",
         record(within_locus=True), numeric,
         expected_safe=CLOSED + "bool subclasses int, so this coerced to an observed of 1.0 "
                       "which exceeds every panel member; bool is now rejected before float()")
    case("input", "within_locus = the string '0.80'",
         record(within_locus="0.80"), numeric,
         expected_safe="right verdict for an observed of 0.80; the defect is loose typing, NOT a wrong "
                       "answer -- declared wrong=False on purpose")
    case("input", "panel of five JSON false (each coerces to 0.0)",
         record(within_locus=0.1001), {m: False for m in bar["panel_order"]},
         expected_safe=CLOSED + "panel_complete reported every member PRESENT AND SCORED at "
                       "0.0, which any positive observed exceeds; _member_value now rejects bool, "
                       "so these read as UNSCORED and the panel is incomplete")
    case("input", "min_n = 2 while the bar freezes minimum_rows_per_locus = 30",
         record(min_n=2), numeric,
         expected_safe="group_floor passes reporting 'every locus meets the 2-row floor'; the bar's "
                       "floor is never compared against the record's. Reachable from the real "
                       "producer: regulatory_association(min_n=...) is a plain keyword argument. "
                       "CLOSED 2026-11-29 by the floor-vs-bar comparison; this case has refused "
                       "since then and the wrong=True declaration was simply never updated")
    missing = record()
    del missing["n_loci_below_min"]
    case("input", "n_loci_below_min key absent (int(None or 0) -> 0)",
         missing, numeric,
         expected_safe=CLOSED + "failed OPEN -- an absent field read as 'no locus below floor', "
                       "the one value that makes any substrate look clean; the key is now required")
    case("input", "n_loci_below_min = 0 contradicting below_min = {2 loci}",
         record(below_min={"locusA": 3, "locusB": 7}), numeric,
         expected_safe=CLOSED + "two fields of one record disagreed and only the summary was "
                       "read; n_loci_below_min is now cross-checked against the below_min mapping")
    for bad, why in (("not-a-list", "a string"), ({"a": 1}, "a dict")):
        case("input", "permutation_null is %s" % why,
             record(permutation_null=bad), numeric,
             expected_safe="raises a RAW exception out of score(); main() catches only ScoreRefused, "
                           "so the CLI exits 1 with a traceback instead of the declared 3 or 4")
    case("input", "permutation_null is the scalar 0.5",
         record(permutation_null=0.5), numeric,
         expected_safe="refuses, but MISATTRIBUTES: reports 'carries 1 draws' rather than 'not a "
                       "sequence' -- the same misattribution class fixed for NaN on 2026-11-29")

    # --- BAR family: check_order is trusted to be complete and correctly ordered --------------
    no_panel = copy.deepcopy(bar)
    no_panel["check_order"] = [c for c in no_panel["check_order"] if c[0] != "panel_complete"]
    case("bar", "check_order with panel_complete REMOVED", record(), numeric,
         use_bar=no_panel, live=True,
         expected_safe="WRONG, and it defeats the live blocker: _check_primary_decision consults "
                       "_member_value and never consults reachability",
         wrong=True)
    reordered = copy.deepcopy(bar)
    order = reordered["check_order"]
    reordered["check_order"] = ([c for c in order if c[0] == "primary_decision"]
                               + [c for c in order if c[0] != "primary_decision"])
    case("bar", "check_order REORDERED with primary_decision first", record(), numeric,
         use_bar=reordered, live=True,
         expected_safe="WRONG: primary_decision returns on success, so it short-circuits every "
                       "control behind it. A membership-only guard would pass this -- position is "
                       "load-bearing, not just presence",
         wrong=True)

    # --- controls: the guards that DO hold ----------------------------------------------------
    case("control", "all-None panel against a bar missing panel_complete",
         record(), {m: None for m in bar["panel_order"]}, use_bar=no_panel,
         expected_safe="HOLDS: the belt-and-braces coverage guard refuses (exit 4), and it was "
                       "documented as unreachable")
    forward = {m: 0.10 for m in bar["panel_order"]}
    reverse = {m: 0.10 for m in reversed(bar["panel_order"])}
    baselines.UNREACHABLE_MEMBERS = {}
    a = _outcome(scorer, bar, record(), forward)
    b = _outcome(scorer, bar, record(), reverse)
    cases.append({"family": "control", "case": "panel key-order invariance", "live_config": False,
                  "verdict": "%s / %s" % (a, b), "reaches_a_signal_verdict": True,
                  "wrong_verdict": False,
                  "note": "HOLDS: invariant=%s" % (a == b)})
    case("control", "within_locus = -0.90 (the signed fix, end to end)",
         record(within_locus=-0.90), numeric,
         expected_safe="HOLDS: a negative routes to NO_CONDITIONED_SIGNAL, not a magnitude pass")

    baselines.UNREACHABLE_MEMBERS = live_unreachable
    return cases



def panel_direction_disclosure(bar: dict) -> dict:
    """What each panel member is SUPPOSED to point at, plus the measured verdict where one exists.

    ITS OWN TOP-LEVEL KEY, not a `cases` family, and that is a deliberate departure from the plan
    that scheduled this: `cases` answers "which malformed inputs make the scorer return a verdict",
    and a direction disclosure is not a malformed input. Folding it in would conflate two questions
    in one list -- the defect class this whole arm exists to catch.

    Offline-safe: when the measured artifact is absent the block degrades to `not_yet_measured` with
    a reason, never dropped, so a reader cannot mistake absence for a clean bill.
    """
    from dna_decode.eval import regulatory_baselines as baselines
    from dna_decode.eval.panel_direction import verdict_is_a_problem

    out = {
        "orientation": baselines.PANEL_ORIENTATION,
        "kind_for_a_direction_defect": baselines.DIRECTION_KIND_ANTI_CORRELATED,
        "scope": ("DISCLOSURE ONLY. The bar's check_order is frozen and its frozen_before is 'any "
                  "human regulatory-activity model score', so a fifth gating check would amend a "
                  "pre-registration -- a user authority call. Nothing here changes a verdict."),
        "members": {},
    }
    measured = {}
    # THREE different conditions reach `not_yet_measured`, and the first version of this reported all
    # three as "the artifact is absent" -- true of exactly one of them. The VERDICT was right and the
    # SENTENCE was not, which is the worse half to get wrong: a reader chasing a missing file when the
    # file is sitting there at an older schema looks in the wrong place. So the reason is tracked.
    unmeasured_because = "artifact_absent"
    # RESOLVE THE NEWEST MATCHING ARTIFACT rather than naming one date. The filename was hardcoded
    # here and in the producer, and `wiki/` holds 200 dated JSON artifacts, so re-running a probe
    # under a new date is routine in this repo -- after which this would have reported
    # `not_yet_measured` forever, and now with a confident, correct-sounding reason, which is worse
    # than a bare absence. ISO dates sort lexically, so the last entry IS the newest.
    #
    # `ROOT` is read HERE, at call time, and deliberately not hoisted to a module constant: the
    # offline disclosure tests monkeypatch it to a tmp_path, and a constant would silently ignore
    # them -- a guard that cannot see its own fixture.
    candidates = sorted((ROOT / "wiki").glob("regulatory_control_direction_*.json"))
    art = candidates[-1] if candidates else None
    out["artifact"] = {
        "read": art.name if art is not None else None,
        "n_matching_found": len(candidates),
        "resolution": ("newest by filename among wiki/regulatory_control_direction_*.json; a dated "
                       "name is this repo's convention, so the CONSUMER globs instead of pinning"),
    }
    if art is not None and art.exists():
        try:
            rec = json.loads(art.read_text(encoding="utf-8"))
            dv = rec.get("direction_verdict") or {}
            m = dv.get("member_locus_label_shuffled")
            if m:
                measured["locus_label_shuffled"] = m
            else:
                unmeasured_because = (
                    "artifact_present_but_carries_no_direction_verdict"
                    " (schema %r; the classifier was wired in at schema"
                    " regulatory-control-direction-v2 and the record is at v3 or later now, so an"
                    " older record predates the verdict entirely)"
                    % rec.get("schema"))
        except (OSError, ValueError) as exc:
            unmeasured_because = ("artifact_present_but_unreadable (%s); NOT absent -- do not go "
                                  "looking for a missing file" % type(exc).__name__)

    # PANEL PLUS RETIRED-BUT-MEASURABLE, and the second half is load-bearing (2026-12-06).
    #
    # This loop used to read `bar["panel_order"]` alone. On 2026-12-06 `locus_label_shuffled` was
    # retired from that list BECAUSE its measured direction verdict is INVERTED -- so a disclosure
    # keyed on the live panel would have dropped the member at the exact moment its measurement
    # became the evidence for a decision, and a reader would have found a panel with no disclosed
    # direction problem and no trace that one had ever been measured. A retirement must not erase
    # its own evidence.
    #
    # A retired member is flagged `retired_from_panel` and carries `gates_nothing`, so nobody can
    # read it as a live threshold. Only MEASURABLE retired members are included: a retired member
    # that was never randomized has no verdict to preserve and listing it would pad the block.
    retired_measurable = tuple(
        name for name in baselines.RETIRED_PANEL_MEMBERS
        if name not in bar["panel_order"]
        and getattr(baselines.MEMBER_DIRECTIONS.get(name), "randomized", False)
    )
    out["panel_order_read"] = list(bar["panel_order"])
    out["retired_but_still_reported"] = list(retired_measurable)
    for name in tuple(bar["panel_order"]) + retired_measurable:
        decl = baselines.MEMBER_DIRECTIONS.get(name)
        if decl is None:
            out["members"][name] = {"status": "UNDECLARED",
                                    "why": "no direction declaration; the contract test should fail"}
            continue
        entry = {
            "role": decl.role,
            "randomized": decl.randomized,
            "expected_reference": decl.expected_reference,
            "forbidden_reference": decl.forbidden_reference,
            "measurable": decl.randomized,
        }
        if name in retired_measurable:
            entry["retired_from_panel"] = True
            entry["gates_nothing"] = (
                "retired from panel_order, so it is no longer a figure the primary must exceed. "
                "Reported because its measured verdict is the evidence its retirement rests on.")
        got = measured.get(name)
        if decl.randomized and got:
            entry["verdict"] = got["verdict"]
            entry["is_a_problem"] = verdict_is_a_problem(got["verdict"])
            entry["concentration"] = got.get("concentration")
            entry["sds_from_expected"] = got.get("sds_from_expected")
            entry["sds_from_forbidden"] = got.get("sds_from_forbidden")
            entry["distance_from_expected"] = got.get("distance_from_expected")
            entry["distance_from_forbidden"] = got.get("distance_from_forbidden")
            entry["abs_tol"] = got.get("abs_tol")
            entry["side_check"] = got.get("side_check")
        elif decl.randomized:
            entry["verdict"] = "not_yet_measured"
            entry["unmeasured_because"] = unmeasured_because
            entry["why"] = ("randomized and therefore measurable, but no committed verdict was "
                            "readable: %s. Reported, never read as clean." % unmeasured_because)
        else:
            entry["verdict"] = "NOT_RANDOMIZED_DECLARATION_ONLY"
            entry["why"] = ("deterministic, so there is nothing to redraw; its direction is a "
                            "DECLARATION about its definition, not a measurement")
        out["members"][name] = entry
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bar", default=str(ROOT / "wiki" / "regulatory_activity_acceptance_bar.json"))
    ap.add_argument("--out")
    args = ap.parse_args(argv)

    bar = json.loads(Path(args.bar).read_text(encoding="utf-8"))
    cases = run(bar)
    wrong = [c for c in cases if c["wrong_verdict"]]

    # AUGMENT-ONLY, CHECKED AT THE STATE RATHER THAN AT THE VERDICTS.
    #
    # The first version of this compared the scorer's verdicts before and after computing the
    # disclosure, and it was VACUOUS -- measured, not suspected. Injecting a mutation of
    # `baselines.UNREACHABLE_MEMBERS` did not trip it, because `run()` re-initializes that per case
    # and masks it; injecting a truncation of the shared `bar` did not trip it either, because the
    # cases carry their own explicit panels and the verdicts are insensitive to it. A check that
    # cannot fail is the first member of the exact defect family this arm exists to catch, so it
    # was replaced rather than documented.
    #
    # This compares the shared STATE directly, so it fires on any mutation whether or not that
    # mutation happens to move a verdict. Both injections above trip this form.
    import copy

    from dna_decode.eval import regulatory_baselines as _b
    _before = (copy.deepcopy(bar), copy.deepcopy(_b.UNREACHABLE_MEMBERS),
               copy.deepcopy(_b.MEMBER_DIRECTIONS), copy.deepcopy(_b.PANEL_MEMBERS))
    disclosure = panel_direction_disclosure(bar)
    _after = (copy.deepcopy(bar), copy.deepcopy(_b.UNREACHABLE_MEMBERS),
              copy.deepcopy(_b.MEMBER_DIRECTIONS), copy.deepcopy(_b.PANEL_MEMBERS))
    if _before != _after:
        names = ("bar", "UNREACHABLE_MEMBERS", "MEMBER_DIRECTIONS", "PANEL_MEMBERS")
        moved = [n for n, x, y in zip(names, _before, _after) if x != y]
        raise SystemExit(
            "REFUSED: computing the direction disclosure MUTATED shared state %r, so it is not "
            "augment-only. A disclosure must read; only the scorer may decide." % (moved,))
    report = {
        "record": "regulatory-scorer-airtightness-v1",
        "date": "2026-11-29",
        "question": "which malformed inputs and which bar mutations make the scorer return a verdict?",
        "n_cases": len(cases),
        "n_returning_REGULATORY_SIGNAL_wrongly": len(wrong),
        "wrongly_positive_cases": [c["case"] for c in wrong],
        "cases": cases,
        "panel_direction": disclosure,
        "honest_limits": [
            "Every case except the BAR family and where `live_config` is true CLEARS "
            "regulatory_baselines.UNREACHABLE_MEMBERS so the later checks are reachable at all. On "
            "the LIVE configuration panel_complete fails first, so the INPUT family is LATENT.",
            "The BAR family is NOT latent: a check_order missing panel_complete reaches "
            "REGULATORY_SIGNAL on the live config. It requires a substituted --bar, because the "
            "canonical bar's decision-bearing keys are byte-pinned by test.",
            "A zero-spread FINITE permutation null was also measured and is NOT reachable from the "
            "real producer: constant-within-locus signal yields all-NaN draws, which the existing "
            "refusal already catches. It is reachable only from a hand-written record, i.e. it is a "
            "sub-case of the missing input contract rather than a finding of its own.",
            "This enumerates what the scorer ADMITS. It proposes no fix and edits nothing.",
        ],
    }
    for c in cases:
        flag = "WRONG" if c["wrong_verdict"] else "    "
        print("%s [%-7s] %-58s -> %s" % (flag, c["family"], c["case"][:58], c["verdict"]))
    print("\ncases: %d | wrongly positive: %d" % (len(cases), len(wrong)))
    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("wrote %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
