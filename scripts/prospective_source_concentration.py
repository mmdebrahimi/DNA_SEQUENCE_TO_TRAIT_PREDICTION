"""How source-concentrated is the 2026-12-29 prospective accrual?

WHY. The accrual sweep (wiki/prospective_accrual_sweep_2026-12-29.json) recorded that its new cells
look like single submission batches -- Klebsiella puts 469 of 490 rows on ONE first_public_date -- but
flagged that as a PROXY, because the cohort TSV carries no BioProject column. This turns the proxy into
a measurement, using the fields the PD metadata table actually holds.

It matters for one specific reason, already measured once in this repo: a cohort holding none of a
determinant family cannot detect a rule blind to it, which is exactly how the gentamicin rmt gap stayed
invisible through validation. A prospective cell drawn from one lab is leakage-free BY CONSTRUCTION and
still a single-site estimate.

WHAT THIS REUSES RATHER THAN REBUILDS (R21 -- the repo already owns this resource):
  * fetch_provenance + concentration  <- scripts/provdisjoint_source_concentration.py  (the resolver and
    the PURE concentration math, both already tested; NULL stays UNKNOWN rather than merging into one
    pseudo-source, which would manufacture concentration out of missing metadata)
  * MIN_BIOPROJECTS / MAX_SOURCE_SHARE <- scripts/source_diverse_validate.py (the bar is IMPORTED, never
    restated, so this cannot drift from the gate it is being judged against)

NOT a re-scoring and NOT a demotion: nothing here changes a label or a count. The accrual stands; the
reader learns how many independent sources stand behind it.

Run: uv run python scripts/prospective_source_concentration.py [--cohort <tsv>] [--out <json>]
     uv run python scripts/prospective_source_concentration.py --self-check   (offline, no network)
"""
from __future__ import annotations

import argparse, csv, json, sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

from provdisjoint_source_concentration import concentration, fetch_provenance, FIELDS  # noqa: E402
from source_diverse_validate import MIN_BIOPROJECTS, MAX_SOURCE_SHARE                  # noqa: E402

DEFAULT_COHORT = ROOT / "wiki" / "prospective_cohort_2026-12-29.tsv"


def load_cohort(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verdict(prof: dict) -> tuple[str, str]:
    """The SAME bar source_diverse_validate applies, imported not restated."""
    if prof["n_known"] == 0:
        return "unresolved", "no BioProject resolved for any accession"
    if prof["distinct"] < MIN_BIOPROJECTS:
        return "source_concentrated", f"only {prof['distinct']} BioProject(s), bar is {MIN_BIOPROJECTS}"
    if prof["largest_share"] is not None and prof["largest_share"] > MAX_SOURCE_SHARE:
        return "source_concentrated", (f"largest source holds {prof['largest_share']:.0%}, "
                                       f"bar is {MAX_SOURCE_SHARE:.0%}")
    return "source_diverse", f"{prof['distinct']} BioProjects, largest {prof['largest_share']:.0%}"


def build(rows: list[dict], prov: dict) -> dict:
    cells = defaultdict(set)
    for r in rows:
        cells[(r["organism"], r["drug"])].add(r["gca"])
    per_cell = {}
    for (org, drug), accs in sorted(cells.items()):
        sub = {a: v for a, v in prov.items() if a in accs}
        if not sub:
            per_cell[f"{org}|{drug}"] = {"n_accessions": len(accs), "status": "unresolved",
                                         "reason": "no metadata row matched any accession"}
            continue
        bp = concentration(sub, "bioproject_acc")
        st, why = verdict(bp)
        per_cell[f"{org}|{drug}"] = {
            "n_accessions": len(accs), "status": st, "reason": why, "bioproject": bp,
            "sra_center": concentration(sub, "sra_center"),
            "geo_loc_name": concentration(sub, "geo_loc_name")}
    conc = [k for k, v in per_cell.items() if v["status"] == "source_concentrated"]
    return {"schema": "prospective-source-concentration-v1", "per_cell": per_cell,
            "bar": {"MIN_BIOPROJECTS": MIN_BIOPROJECTS, "MAX_SOURCE_SHARE": MAX_SOURCE_SHARE,
                    "imported_from": "scripts/source_diverse_validate.py"},
            "n_cells": len(per_cell), "n_source_concentrated": len(conc),
            "source_concentrated_cells": conc,
            "IS_A_DISCLOSURE_NOT_A_DEMOTION":
              "No label, count or accrual verdict changes. A concentrated prospective cell is still "
              "leakage-free BY CONSTRUCTION; it is additionally a single-site estimate, and those are "
              "different properties."}


FROZEN_DIR = ROOT / "data" / "raw"
ORG_DIR = {"Campylobacter": "campylobacter", "Escherichia_coli_Shigella": "escherichia_coli_shigella",
           "Klebsiella": "klebsiella"}


def frozen_accessions(organism: str, drug: str) -> set[str]:
    """The frozen-era provdisjoint cohort's accessions, from its own selected.tsv."""
    sel = FROZEN_DIR / f"{ORG_DIR.get(organism, organism.lower())}_provdisjoint_{drug}" / "selected.tsv"
    if not sel.exists():
        return set()
    out = set()
    for line in sel.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.split("\t")
        if len(parts) >= 2 and parts[1].strip().upper() in ("R", "S"):
            out.add(parts[0].strip())
    return out


def compare_sets(new_prov: dict, frozen_prov: dict, rows: list[dict]) -> dict:
    """FULL SET comparison, closing the dominant-vs-dominant limit stated on 2026-12-29.

    A dominant-vs-dominant check says the top source differs; it CANNOT see a minority tail that
    overlaps. This compares the whole BioProject SET per cell, so 'independent' is a claim about every
    source, not just the biggest one.
    """
    cells = defaultdict(set)
    for r in rows:
        cells[(r["organism"], r["drug"])].add(r["gca"])
    out = {}
    for (org, drug), accs in sorted(cells.items()):
        fa = frozen_accessions(org, drug)
        if not fa:
            out[f"{org}|{drug}"] = {"status": "no_frozen_counterpart"}
            continue
        new_set = {(new_prov[a]["bioproject_acc"] or "").strip()
                   for a in accs if a in new_prov}
        old_set = {(frozen_prov[a]["bioproject_acc"] or "").strip()
                   for a in fa if a in frozen_prov}
        new_set.discard(""); old_set.discard("")
        shared = sorted(new_set & old_set)
        out[f"{org}|{drug}"] = {
            "n_frozen_accessions": len(fa), "n_frozen_resolved": sum(1 for a in fa if a in frozen_prov),
            "prospective_bioprojects": sorted(new_set), "frozen_bioprojects": sorted(old_set),
            "shared_bioprojects": shared,
            "verdict": "DISJOINT_SOURCES" if not shared else "SHARES_A_SOURCE"}
    return out


def self_check() -> int:
    """Exercise the PURE path with no network, and show the verdict can come out BOTH ways."""
    rows = ([{"organism": "X", "drug": "d", "gca": f"GCA_{i}"} for i in range(10)] +
            [{"organism": "Y", "drug": "d", "gca": f"GCB_{i}"} for i in range(10)])
    prov = {f"GCA_{i}": {"bioproject_acc": "PRJNA1", "sra_center": "c", "geo_loc_name": "g"}
            for i in range(10)}
    prov.update({f"GCB_{i}": {"bioproject_acc": f"PRJNA{i}", "sra_center": "c", "geo_loc_name": "g"}
                 for i in range(10)})
    rep = build(rows, prov)
    x, y = rep["per_cell"]["X|d"], rep["per_cell"]["Y|d"]
    assert x["status"] == "source_concentrated", x
    assert y["status"] == "source_diverse", y
    assert x["bioproject"]["largest_share"] == 1.0 and y["bioproject"]["distinct"] == 10
    miss = build([{"organism": "Z", "drug": "d", "gca": "NOPE"}], prov)
    assert miss["per_cell"]["Z|d"]["status"] == "unresolved", miss
    print("self-check OK: concentrated / diverse / unresolved all reachable; bar imported "
          f"(MIN_BIOPROJECTS={MIN_BIOPROJECTS}, MAX_SOURCE_SHARE={MAX_SOURCE_SHARE})")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", default=str(DEFAULT_COHORT))
    ap.add_argument("--out", default=str(ROOT / "wiki" / "prospective_source_concentration_2026-12-29.json"))
    ap.add_argument("--self-check", action="store_true")
    ap.add_argument("--frozen-sets", action="store_true",
                    help="also resolve the frozen-era provdisjoint cohorts and compare BioProject SETS")
    a = ap.parse_args()
    if a.self_check:
        return self_check()

    rows = load_cohort(Path(a.cohort))
    want = defaultdict(set)
    for r in rows:
        want[r["organism"]].add(r["gca"])
    print(f"[prospective-source-conc] {len(rows)} rows, {len({r['gca'] for r in rows})} accessions, "
          f"groups={sorted(want)}", flush=True)

    prov, errors = {}, {}
    for group, accs in want.items():
        print(f"  streaming {group} ({len(accs)} wanted) ...", flush=True)
        try:
            got = fetch_provenance(group, accs)
            prov.update(got)
            print(f"  {group}: resolved {len(got)}/{len(accs)}", flush=True)
        except Exception as exc:
            errors[group] = f"{type(exc).__name__}: {exc}"
            print(f"  {group}: FAILED ({errors[group]})", flush=True)

    rep = build(rows, prov)
    if a.frozen_sets:
        fwant = defaultdict(set)
        for r in rows:
            fwant[r["organism"]] |= frozen_accessions(r["organism"], r["drug"])
        fprov = {}
        for group, accs in fwant.items():
            if not accs:
                continue
            print(f"  [frozen] streaming {group} ({len(accs)} wanted) ...", flush=True)
            try:
                got = fetch_provenance(group, accs)
                fprov.update(got)
                print(f"  [frozen] {group}: resolved {len(got)}/{len(accs)}", flush=True)
            except Exception as exc:
                errors[f"frozen:{group}"] = f"{type(exc).__name__}: {exc}"
        rep["frozen_set_comparison"] = compare_sets(prov, fprov, rows)
        shares = [k for k, v in rep["frozen_set_comparison"].items() if v.get("verdict") == "SHARES_A_SOURCE"]
        rep["n_cells_sharing_a_source_with_frozen_era"] = len(shares)
        rep["cells_sharing_a_source"] = shares
    rep["errors"] = errors
    if errors:
        rep["INCOMPLETE"] = ("at least one metadata table failed, so an 'unresolved' cell below may be a "
                            "FETCH failure rather than a real absence -- do not read it as a finding")
    Path(a.out).write_text(json.dumps(rep, indent=2), encoding="utf-8")
    print(f"\n{'cell':46}{'n':>5}{'BioProj':>9}{'largest':>9}  status", flush=True)
    for k, v in rep["per_cell"].items():
        bp = v.get("bioproject") or {}
        ls = bp.get("largest_share")
        print(f"{k:46}{v['n_accessions']:>5}{bp.get('distinct','-'):>9}"
              f"{(f'{ls:.0%}' if ls is not None else '-'):>9}  {v['status']}", flush=True)
    print(f"\nsource-concentrated: {rep['n_source_concentrated']}/{rep['n_cells']} -> {a.out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
