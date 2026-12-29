"""Lineage-weighted (ST-collapsed) view of the Oxford external validation.

The committed `wiki/external_validation_oxford_2026-06-15.json` reports ISOLATE-level
sens/spec for ciprofloxacin / ceftriaxone / gentamicin on ~2,870 Oxford bacteraemia
isolates and carries NO lineage block. Raw isolate-level counts give one vote per
isolate, so an over-sampled clone carries the metric -- the exact inflation the repo's
`clonality` module exists to disclose for the NCBI-PD provdisjoint cells.

The Oxford cohort ships `mlst.tsv` (guuid -> MLST sequence type), so the lineage unit is
available with NO Mash and NO Docker. MLST is the canonical interpretable E. coli lineage
unit and this repo already validated that its STs recover real clonal structure
(`wiki/mlst_serotype_purity_2026-09-05.json`: purity 0.786 vs a shuffle-null MAXIMUM of
0.258 over 1000 draws).

AUGMENT ONLY. This writes its own artifact; the June artifact is neither edited nor
re-scored, and nothing here lands in the `external_validation_*` glob the roll-up reads.

RECONCILE GATE (M4, borrowed from compute_lineage_metrics): the isolate-level confusion
is recomputed from the cohort's own AMRFinder through the DEPLOYED `call_resistance` and
asserted EQUAL to the committed artifact BEFORE any weighted number is produced. A
mismatch exits 2 and emits no weighted metric -- a weighted number off an unreproduced
pipeline is worse than none.

Run: uv run python scripts/oxford_lineage_metrics.py
"""
from __future__ import annotations

import csv
import json
import sys
import tempfile
from collections import Counter
from datetime import date as _date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from dna_decode.eval.clonality import cluster_weighted_confusion, wilson_ci
from dna_decode.eval.amr_rules import call_resistance
from scripts.independent_cohort_validate import _conf
from scripts.oxford_score import (
    PILOT_DRUGS,
    REGISTRY_ORGANISM,
    build_binary_labels,
    group_amrfinder,
)

BASE = Path("data/raw/oxford")
COMMITTED = Path("wiki/external_validation_oxford_2026-06-15.json")
OUT = Path("wiki/oxford_lineage_metrics_2026-12-29.json")


class ReconcileMismatch(RuntimeError):
    """The deployed rule did not reproduce the committed isolate-level confusion."""


def top5_deterministic(counter) -> list:
    """Top 5 by count, ties broken by the sequence-type STRING.

    `Counter.most_common` breaks ties by INSERTION order, and the insertion order here
    comes from iterating a set of guuids -- so two runs over identical data reported
    different tail entries (`('7236', 2)` vs `('95', 2)`). Same class as the repo's
    `.genes`-is-a-set lesson: an unsorted tie makes a reported value vary with hash seed.
    """
    return [list(t) for t in sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))[:5]]


def load_mlst(path: Path) -> tuple[dict[str, str], dict[str, str]]:
    """Return (guuid -> sequence type, guuid -> species). '-' / '' are NOT a lineage."""
    st: dict[str, str] = {}
    spec: dict[str, str] = {}
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            g = (row.get("guuid") or "").strip()
            if not g:
                continue
            spec[g] = (row.get("spec") or "").strip()
            v = (row.get("mlst") or "").strip()
            if v and v != "-":
                st[g] = v
    return st, spec


def main() -> int:
    rows = list(csv.DictReader(BASE.joinpath("main_data.csv").open(newline="", encoding="utf-8", errors="replace")))
    header, amr = group_amrfinder(BASE / "amrfinder.tsv")
    st_map, spec_map = load_mlst(BASE / "mlst.tsv")
    committed = json.loads(COMMITTED.read_text(encoding="utf-8"))["drugs"]

    # ST string -> dense integer cluster id (clusters dict is what the weighting wants)
    st_ids = {s: i for i, s in enumerate(sorted(set(st_map.values())), start=1)}

    tmp = Path(tempfile.mkdtemp(prefix="oxford_lineage_"))
    cache: dict[tuple[str, str], str] = {}

    def predict(guuid: str, drug: str) -> str:
        key = (guuid, drug)
        if key not in cache:
            p = tmp / f"{guuid}.tsv"
            if not p.exists():
                p.write_text(header + "\n" + "\n".join(amr.get(guuid, [])) + "\n", encoding="utf-8")
            cache[key] = call_resistance(p, drug, organism=REGISTRY_ORGANISM)["prediction"]
        return cache[key]

    spec_counts = Counter(spec_map.get(r["guuid"].strip(), "(no mlst row)") for r in rows)
    out: dict = {
        "_schema": "oxford-lineage-metrics-v1",
        "date": _date.today().isoformat(),
        "cohort": "oxford_lipworth_ecoli_mic_arg",
        "organism_flag_used": REGISTRY_ORGANISM,
        "augments": str(COMMITTED).replace("\\", "/"),
        "augment_only": "The committed artifact is neither edited nor re-scored.",
        "lineage_unit": "MLST sequence type (Achtman 7-locus) from the cohort's own mlst.tsv",
        "why_mlst_not_mash": "Mash needs Docker (absent). MLST is the canonical interpretable "
                             "E. coli lineage unit and this repo measured that its STs recover real "
                             "clonal structure (mlst_serotype_purity_2026-09-05).",
        "species_composition_all_mic_rows": dict(spec_counts.most_common()),
        "prior_art_that_scopes_the_ceftriaxone_result": {
            "found_by": "grep for the RESOURCE (blaEC), not the capability -- R21",
            "already_diagnosed": "2026-06: of 765 cef false positives, 649 (85%) are driven by "
                                 "blaEC-5, the chromosomal AmpC near-universal in E. coli and "
                                 "ceftriaxone-SUSCEPTIBLE, which the cohort's own AMRFinder files "
                                 "under Subclass=CEPHALOSPORIN -- a subclass the deployed rule counts.",
            "already_CLOSED_and_correctly_scoped": "A later ledger row SUPERSEDED that as a fix target: "
                                 "the deployed DB (v4.2.7) files blaEC under BETA-LACTAM, which the cef "
                                 "{CEPHALOSPORIN,CARBAPENEM} refinement ALREADY excludes. So Oxford's cef "
                                 "0.709 is a genotype-CALLER-VERSION confound, NOT a deployed-decoder gap. "
                                 "The frozen rule was deliberately left untouched (no blaEC denylist).",
            "NOT_re-verified_here": "data/amrfinder_db is EMPTY and 0 cached frozen-pipeline runs exist on "
                                 "this host, so the June check against fam.tsv could not be reproduced. It "
                                 "stands on the ledger's own record, not on anything measured in this run.",
            "consequence_for_this_artifact": "The ceftriaxone weighted-spec RISE is arithmetically real but "
                                 "must NOT be read as 'the deployed rule is better than published'. The "
                                 "lineage weighting is partly cancelling a KNOWN CALLER-VERSION ARTIFACT that "
                                 "happens to concentrate in one clone (ST73), not a biological clonality "
                                 "effect. Ciprofloxacin and gentamicin key on different subclasses and are "
                                 "NOT affected, so THEIR weighted numbers are clean lineage corrections.",
        },
        "what_is_new_here": "The June artifact carries NO lineage block. This is the first clonality-"
                            "corrected view of the Oxford external validation, and the first time the "
                            "cohort's own MLST table has been used at all.",
        "drugs": {},
    }

    for drug, col in PILOT_DRUGS.items():
        labels = build_binary_labels(rows, drug, col)
        preds = {g: predict(g, drug) for g in labels}

        # --- RECONCILE GATE: raw isolate-level must match the committed artifact ---
        raw = _conf([(preds[g], 1 if rs == "R" else 0) for g, rs in labels.items()])
        ref = committed[drug]["binary"]
        for k in ("tp", "fp", "tn", "fn", "n_scored"):
            if int(raw[k]) != int(ref[k]):
                raise ReconcileMismatch(
                    f"{drug}: recomputed {k}={raw[k]} but committed artifact says {ref[k]}. "
                    "Refusing to emit any weighted metric off an unreproduced pipeline."
                )

        scored = set(labels)
        typed = {g for g in scored if g in st_map}
        clusters = {g: st_ids[st_map[g]] for g in typed}
        w = cluster_weighted_confusion(
            {g: preds[g] for g in typed}, {g: labels[g] for g in typed}, clusters
        )
        sens_lo, sens_hi = wilson_ci(w["tp"], w["tp"] + w["fn"])
        spec_lo, spec_hi = wilson_ci(w["tn"], w["tn"] + w["fp"])

        # species-restricted isolate-level (DISCLOSURE: the cohort is multispecies)
        eco = [g for g in scored if spec_map.get(g) == "ecoli"]
        raw_eco = _conf([(preds[g], 1 if labels[g] == "R" else 0) for g in eco])

        # where do the errors sit? concentration of FPs/FNs across lineages
        err = [g for g in typed if preds[g] != ("R" if labels[g] == "R" else "S")
               and preds[g] in ("R", "S")]
        err_st = Counter(st_map[g] for g in err)

        out["drugs"][drug] = {
            "isolate_level_reproduced": {k: int(raw[k]) for k in ("n_scored", "tp", "fp", "tn", "fn")}
                                        | {"sens": raw["sens"], "spec": raw["spec"]},
            "reconcile": "MATCHES the committed artifact exactly on tp/fp/tn/fn/n_scored",
            "n_scored_isolates": len(scored),
            "n_without_a_sequence_type": len(scored) - len(typed),
            "n_distinct_sequence_types": len({st_map[g] for g in typed}),
            "lineage_weighted": w,
            "lineage_weighted_sens_ci95": [sens_lo, sens_hi],
            "lineage_weighted_spec_ci95": [spec_lo, spec_hi],
            "species_restricted_ecoli_only_isolate_level":
                {k: int(raw_eco[k]) for k in ("n_scored", "tp", "fp", "tn", "fn")}
                | {"sens": raw_eco["sens"], "spec": raw_eco["spec"]},
            "n_errors_in_typed_isolates": len(err),
            "error_concentration_top5_sequence_types": top5_deterministic(err_st),
            "error_share_in_top5_sequence_types":
                round(sum(n for _, n in top5_deterministic(err_st)) / len(err), 4) if err else None,
        }

        print(f"\n{drug}")
        print(f"  isolate-level (reproduced, MATCHES committed): n={raw['n_scored']} "
              f"sens={raw['sens']} spec={raw['spec']}")
        print(f"  lineage-weighted: n_scored={w['n_scored']} of {w['n_clusters_R']+w['n_clusters_S']} "
              f"pure lineages ({w['n_discordant']} DISCORDANT, excluded)")
        print(f"    sens={w['sens']} CI95 [{sens_lo}, {sens_hi}]   "
              f"spec={w['spec']} CI95 [{spec_lo}, {spec_hi}]")
        print(f"  E. coli only (isolate-level): n={raw_eco['n_scored']} "
              f"sens={raw_eco['sens']} spec={raw_eco['spec']}")
        if err:
            print(f"  errors: {len(err)}; top-5 STs hold "
                  f"{sum(n for _, n in top5_deterministic(err_st))/len(err):.1%} -> {top5_deterministic(err_st)}")

    OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
