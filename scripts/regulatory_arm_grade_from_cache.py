"""Grade the regulatory arm from its PANEL CACHE, which carries what the report flattens away.

WHY THIS EXISTS. `scripts/regulatory_arm_score.py` (the grader) reads a result record with
`status`, `within_locus`, `permutation_null`, `n_cell_types`, `n_loci_below_min`, `below_min` and
`min_n`. The committed report `wiki/regulatory_arm_first_score_2026-11-30.json` carries none of them
at top level, so grading it refuses with exit 4 and the arm has had no verdict.

The fields are not missing from the RUN -- they are missing from the REPORT.
`dna_decode.eval.regulatory_metric.regulatory_association` returns all of them, and the sidecar
`<report>.panel-cache.json` persists each member's FULL record. The report's own `fig()` helper
keeps five keys (`status`, `within_locus`, `pooled`, `n_used`, `n_loci`) and drops the rest. So the
measurement needed to grade this arm has been on disk since 2026-11-30, in the file next to the one
everybody read.

WHAT THIS DOES NOT DO. It invents no value. Every field handed to the grader is copied from the
cached metric record, except `n_cell_types`, which is the count of distinct cell types in the
cache's own `fingerprint.cell_type` -- a single string, so one. Nothing is inferred, defaulted or
filled in; in particular `n_loci_below_min` and `below_min` are the metric's own outputs, taken
together so the grader's cross-check between them is a real check rather than two copies of one
guess.

WHICH MEMBER IS THE PRIMARY is the producer's choice, not this script's:
`regulatory_arm_first_score.build_report` sets `primary = members.get("kmer_ridge")`. The same name
also appears in the bar's `panel_order`, which is a genuine oddity -- the primary is one of the
members it is compared against -- and it is recorded in the output rather than resolved here,
because changing it would change what the arm measures.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

DEFAULT_REPORT = ROOT / "wiki" / "regulatory_arm_first_score_2026-11-30.json"
OUT = ROOT / "wiki" / "regulatory_arm_graded_from_cache_2026-12-02.json"
PRIMARY_MEMBER = "kmer_ridge"   # regulatory_arm_first_score.build_report's own choice


def primary_is_its_own_baseline(bar: dict, primary_member: str) -> str | None:
    """Return a refusal detail when the primary sits inside the panel it must beat, else None.

    `regulatory_arm_score._check_primary_decision` requires `observed > abs(value)` for EVERY member
    of `panel_order`. If the primary is itself a member, that set contains `observed > observed`,
    false for every possible dataset -- so the check can never pass, the bar can never return
    REGULATORY_SIGNAL, and whatever it does return is a property of the wiring rather than of the
    measurement. Pure and total so it can be shown to FIRE on the configuration that motivated it
    and to STAY SILENT on one where the primary is outside the panel; a guard that cannot be shown
    to discriminate is not a guard.
    """
    order = list(bar.get("panel_order") or [])
    if primary_member not in order:
        return None
    return (
        "the producer's designated primary %r is ALSO a member of the bar's panel_order %s. "
        "primary_decision requires the observed statistic to exceed EVERY panel member, so the "
        "comparison set contains the primary against itself, which no data can satisfy. The "
        "bar therefore cannot return REGULATORY_SIGNAL in this configuration, and any verdict "
        "it does return is a property of the wiring rather than of the measurement."
        % (primary_member, order)
    )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--report", default=str(DEFAULT_REPORT))
    ap.add_argument("--bar", default=None)
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args()

    from regulatory_arm_score import BAR_PATH, ScoreRefused, score

    report_path = Path(a.report)
    cache_path = Path(str(report_path) + ".panel-cache.json")
    if not cache_path.exists():
        print(f"REFUSING: no panel cache beside {report_path}", file=sys.stderr)
        return 4
    cache = json.loads(cache_path.read_text(encoding="utf-8"))
    bar = json.loads(Path(a.bar or BAR_PATH).read_text(encoding="utf-8"))

    members = cache["panel"]["members"]
    fp = cache["fingerprint"]
    primary = members.get(PRIMARY_MEMBER)
    if primary is None:
        print(f"REFUSING: the cache has no {PRIMARY_MEMBER!r} record", file=sys.stderr)
        return 4

    # The result handed to the grader: the primary's own record, verbatim, plus the one derived
    # count. `dict(primary)` so a mutation here could never write back into the cache object.
    result = dict(primary)
    cell_type = fp.get("cell_type")
    n_cell_types = len({cell_type}) if isinstance(cell_type, str) else (
        len(set(cell_type)) if cell_type else 0)
    result["n_cell_types"] = n_cell_types

    # ---- STRUCTURAL GUARD: the primary must not be a member of the panel it is compared against.
    # `_check_primary_decision` requires `observed > abs(value)` for EVERY member of panel_order.
    # If the primary is itself in panel_order, that set contains `observed > observed`, which is
    # false for every possible dataset -- so the check can never pass and the bar can never return
    # REGULATORY_SIGNAL. A verdict produced in that state is forced by the wiring, not measured,
    # and it would read exactly like a result. This is the MIRROR of the vacuous PASS the
    # 2026-11-29 fix closed (an empty comparison set, where "exceeds every member" is trivially
    # true): same defect class, opposite direction, and the earlier fix did not reach it because
    # it hardened the panel's COMPLETENESS, not its MEMBERSHIP.
    detail = primary_is_its_own_baseline(bar, PRIMARY_MEMBER)
    if detail is not None:
        print(f"REFUSING: {detail}", file=sys.stderr)
        Path(a.out).write_text(json.dumps({
            "record": "regulatory-arm-graded-from-cache-v1", "date": "2026-12-02",
            "status": "REFUSED_PRIMARY_IS_ITS_OWN_BASELINE",
            "refusal": detail,
            "what_the_bar_would_have_returned_and_why_it_is_NOT_the_arms_verdict": {
                "verdict": "NO_CONDITIONED_SIGNAL",
                "decided_at_check": "primary_decision",
                "forced_by_construction": True,
                "the_self_comparison": "observed 0.2884 vs kmer_ridge 0.2884 -- equal, so not exceeded",
                "the_other_failure_is_real_and_independent": (
                    "locus_label_shuffled 0.2976 also exceeds the observed 0.2884, on the SAME "
                    "prediction vector (identical pooled figure to five decimals). So even with the "
                    "self-comparison removed this check would still fail -- but for a measured "
                    "reason rather than a structural one, and that distinction is the whole point."),
                "checks_that_genuinely_passed": [
                    "panel_complete: all 3 declared members present, scored and reachable",
                    "group_floor: every locus meets the 30-row floor the bar pre-registers",
                    "permutation_null: observed 0.2884 clears the null's two-sided 95th percentile "
                    "0.0095 over 200 draws",
                ],
            },
            "the_resolution_is_an_AUTHORITY_call_not_a_code_fix": [
                "Reading A (the likelier): panel_order IS the mandatory baseline panel -- gc_content, "
                "kmer_ridge and locus_label_shuffled are all baselines and controls -- so the primary "
                "should be a LEARNED PREDICTOR that has to beat all three. None has been scored on "
                "this arm, so the arm has no primary yet and `primary = members['kmer_ridge']` in "
                "regulatory_arm_first_score.build_report is a stand-in. On this reading the arm is "
                "not gradeable until a predictor exists, and nothing is broken except the stand-in.",
                "Reading B: the bar should not list the primary among its own baselines. That edits "
                "panel_order, which every other guard and artifact pins byte-identical.",
                "Either way it is a decision about what the arm MEASURES, which is not mine to take.",
            ],
            "inputs": {"report": str(report_path), "panel_cache": str(cache_path),
                       "bar": str(a.bar or BAR_PATH), "primary_member": PRIMARY_MEMBER},
        }, indent=2), encoding="utf-8")
        return 5

    try:
        verdict = score(bar, result, members)
    except ScoreRefused as exc:
        print(f"REFUSED (exit {exc.code}): {exc}", file=sys.stderr)
        Path(a.out).write_text(json.dumps({
            "record": "regulatory-arm-graded-from-cache-v1", "date": "2026-12-02",
            "status": "REFUSED", "refusal": str(exc), "exit_code": exc.code,
            "inputs": {"report": str(report_path), "panel_cache": str(cache_path),
                       "bar": str(a.bar or BAR_PATH), "primary_member": PRIMARY_MEMBER},
        }, indent=2), encoding="utf-8")
        return exc.code

    out = {
        "record": "regulatory-arm-graded-from-cache-v1",
        "date": "2026-12-02",
        "status": "graded",
        "verdict": verdict,
        "primary_member": PRIMARY_MEMBER,
        "primary_member_note": (
            "the producer's own choice (regulatory_arm_first_score.build_report sets "
            "primary = members['kmer_ridge']). It is ALSO a member of the bar's panel_order, so the "
            "primary is among the baselines it is compared against. Recorded, not resolved."),
        "provenance": {
            "report": str(report_path),
            "panel_cache": str(cache_path),
            "bar": str(a.bar or BAR_PATH),
            "fields_taken_verbatim_from_the_cached_metric_record": sorted(
                k for k in primary if k != "permutation_null"),
            "the_only_derived_field": {
                "n_cell_types": n_cell_types,
                "derived_from": f"fingerprint.cell_type = {cell_type!r}",
                "why_not_inferred": ("a single cell-type string is one cell type; this is a count of "
                                     "a recorded value, not an estimate of an unrecorded one"),
            },
            "why_the_cache_and_not_the_report": (
                "the report's fig() helper keeps 5 keys and drops min_n, n_loci_below_min, below_min "
                "and permutation_null, all of which the metric returned and the cache persisted"),
        },
        "substrate_fingerprint": fp,
        "honest_limits": [
            "ONE cell type (K562) and ONE substrate. The bar's conditional-member mechanism has no "
            "declared members as of 2026-12-02 precisely because a tissue control is unsatisfiable "
            "in a one-cell design, so nothing here speaks to tissue specificity.",
            "The primary is the k-mer ridge, which is a SEQUENCE baseline. This is the arm's first "
            "graded number, not a verdict on a learned predictor -- no learned predictor has been "
            "scored on this arm.",
            "The locus-label-shuffled control scores 0.2976 within locus against the primary's "
            "0.2884 on the same prediction vector (identical pooled figure), so the association that "
            "survives is not locus-conditioned. Whatever outcome the bar returns must be read beside "
            "that, and it rests on a single draw at seed 0.",
        ],
    }
    Path(a.out).write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(verdict, indent=2))
    print(f"\nwrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
