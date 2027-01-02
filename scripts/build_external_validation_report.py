"""External-validation roll-up — render the external cells + inline clonality.

Globs the SEPARATE `wiki/external_validation_*.json` namespace (NOT the frozen
provenance_disjoint_validation_* surface) and renders
`wiki/external_validation_report_card.{md,json}`. The FROZEN
`build_validation_report_card.py` + `compute_lineage_metrics.py` are NOT touched
or invoked — this is the Fix-C parallel roll-up.

Per cell:
  - raw STRICT + RELAXED acc/sens/spec (from the artifact)
  - cluster-weighted STRICT sens/spec + Wilson CI + effective-lineage-N, computed
    INLINE by reusing clonality.py {greedy_representative_clusters,
    cluster_weighted_confusion, wilson_ci, effective_lineage_n} on the cohort
    genomes (Mash via the existing Docker path). On a non-Docker host the lineage
    block degrades to `{"status": "unavailable"}` with a reason — raw stays.

The Mash call lives only in `compute_lineage_for_cohort`/`main`; all aggregation,
CI, and rendering is pure + offline-testable.
"""
from __future__ import annotations

import argparse
import glob
import json
import sys
from datetime import date as _date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from dna_decode.eval.clonality import (
    cluster_weighted_confusion,
    effective_lineage_n,
    wilson_ci,
)

FROZEN_REPORT_CARD = "decoder_validation_report_card"      # must NOT be our output
OUR_REPORT_CARD = "external_validation_report_card"


# --------------------------------------------------------------------------- #
# Pure: artifact loading + lineage block + rendering
# --------------------------------------------------------------------------- #
def _publishable(d: dict, allow_degraded: bool) -> bool:
    """A cell publishes iff it is NOT a powering hard-fail and (not degraded OR allowed)."""
    if (d.get("powering") or {}).get("hard_fail"):
        return False
    if d.get("run_degraded") and not allow_degraded:
        return False
    return True


def load_external_artifacts(wiki_dir: str | Path, *, run_id: str | None = None,
                            artifacts: list[str] | None = None,
                            allow_unscoped_glob: bool = False,
                            allow_degraded: bool = False) -> list[dict]:
    """Load external-validation-v1 artifacts, RUN-SCOPED by default.

    Scope precedence: explicit `artifacts` list > `run_id` filter > glob-all (ONLY when
    `allow_unscoped_glob`, else refuse with a ValueError — stale prior cells must not
    silently roll up). Always excludes the roll-up itself, hard-fail cells, and
    (unless allow_degraded) run_degraded cells.
    """
    if artifacts is not None:
        paths = list(artifacts)
    elif run_id is not None:
        paths = sorted(glob.glob(str(Path(wiki_dir) / f"external_validation_*_{run_id}_*.json")))
    elif allow_unscoped_glob:
        paths = sorted(glob.glob(str(Path(wiki_dir) / "external_validation_*.json")))
    else:
        raise ValueError("run-scoped roll-up requires --run-id or --artifacts "
                         "(pass --allow-unscoped-glob to glob all, NOT recommended — stale cells)")
    out: list[dict] = []
    for f in paths:
        if Path(f).stem == OUR_REPORT_CARD:
            continue
        try:
            d = json.loads(Path(f).read_text(encoding="utf-8"))
        except (ValueError, OSError):
            continue
        if d.get("_schema") == "external-validation-v1" and _publishable(d, allow_degraded):
            d["_path"] = f
            out.append(d)
    return out


def cluster_weighted_with_ci(preds: dict[str, str], labels: dict[str, object],
                             clusters: dict[str, int]) -> dict:
    """clonality.cluster_weighted_confusion + Wilson CIs + effective-lineage-N.

    sens CI on (tp, tp+fn); spec CI on (tn, tn+fp). Reuses the already-tested
    clonality math — this adds only the CI/effective-N wrapper the report card needs.
    """
    conf = cluster_weighted_confusion(preds, labels, clusters)
    tp, fp, tn, fn = conf["tp"], conf["fp"], conf["tn"], conf["fn"]
    conf["sens_ci"] = wilson_ci(tp, tp + fn)
    conf["spec_ci"] = wilson_ci(tn, tn + fp)
    conf["effective_lineage_n_R"] = effective_lineage_n(clusters, labels, "R")
    conf["effective_lineage_n_S"] = effective_lineage_n(clusters, labels, "S")
    return conf


_TIERS = ("strict", "relaxed", "binary")


def _declared_tier(artifact: dict) -> str | None:
    """The tier an artifact DECLARES its untiered metrics belong to, or None.

    Read from a top-level `primary_metric` whose FIRST token names one of strict / relaxed
    / binary -- Oxford's is "binary (clean measured MIC; strict/relaxed tiers over-exclude
    gold-standard labels)". A declaration is the ONLY thing that makes a flat per-drug block
    renderable: without it the tier would be GUESSED, and on this card the tier changes what
    the number means, so a guess is a mislabel. Anything the enum does not name returns None
    and the caller refuses -- an unrecognised declaration is not a licence.
    """
    pm = artifact.get("primary_metric")
    if not isinstance(pm, str):
        return None
    head = pm.strip().split()[0].lower().rstrip(":,;") if pm.strip() else ""
    return head if head in _TIERS else None


class UnrenderableArtifact(ValueError):
    """An artifact this roll-up cannot render as a cell -- REFUSED, never blank-filled."""


def expand_multidrug(artifact: dict) -> list[dict]:
    """One artifact -> one-or-more SINGLE-drug artifacts, or REFUSE.

    TWO shapes share the `external-validation-v1` schema string AND the
    `wiki/external_validation_*.json` namespace:

      * SINGLE-cell -- a top-level `drug` with top-level strict/relaxed/binary. This is
        what the TMP-SMX scorer emits and what `build_cell` was written against.
      * MULTI-drug  -- NO top-level `drug`, instead a `drugs` dict of
        {drug: {strict, relaxed, binary, ...}}. This is what `scripts/oxford_score.py`
        emits, and `wiki/external_validation_oxford_2026-06-15.json` is one.

    `build_cell` reads a SINGLE top-level `drug`, so the multi-drug shape rendered as ONE
    cell with `drug=None`, `strict={}`, `binary=None` -- a blank row indistinguishable
    from a scored external cell, written with exit 0 and a "1 cells" success line. The
    project's three largest external validations (ciprofloxacin / ceftriaxone /
    gentamicin, ~2,870 isolates each) were therefore unrenderable on their own standing
    trust surface. Measured, not inferred: run with `--artifacts <that file>` before this
    change and the card carries exactly that blank cell.

    REFUSALS, both deliberate: an artifact with NEITHER key cannot be rendered and is
    refused rather than blank-filled; an artifact with BOTH is ambiguous and is refused
    rather than silently preferring one. Order is the producer's own `drugs` insertion
    order, which json preserves, so the card diffs stably.

    CONSIDERED AND REJECTED: rendering an unrenderable artifact as a visible cell carrying a
    `status: unrenderable` field. That is the disclosure-layer pattern and is arguably more
    informative, but it adds a new cell state to a trust-surface schema; a refusal naming the
    producer-side fix is the smaller change, and loud beats half-rendered.
    """
    has_one, has_many = artifact.get("drug") is not None, isinstance(artifact.get("drugs"), dict)
    path = artifact.get("_path", "<artifact>")
    if has_one and has_many:
        raise UnrenderableArtifact(
            f"{path}: carries BOTH a top-level 'drug' and a 'drugs' dict -- ambiguous. "
            "Refusing rather than silently preferring one shape."
        )
    if has_one:
        return [artifact]
    if has_many:
        shared = {k: v for k, v in artifact.items() if k != "drugs"}
        out = []
        for name, blk in artifact["drugs"].items():
            if not isinstance(blk, dict):
                raise UnrenderableArtifact(f"{path}: drugs[{name!r}] is not a dict")
            if not any(k in blk for k in ("strict", "relaxed", "binary")):
                tier = _declared_tier(artifact)
                if tier is not None:
                    out.append({**shared, "drug": name, "strict": {}, "relaxed": {},
                                "binary": None, tier: blk})
                    continue
                raise UnrenderableArtifact(
                    f"{path}: drugs[{name!r}] is UNTIERED -- it carries metrics "
                    f"({', '.join(sorted(k for k in ('n_scored', 'sens', 'spec') if k in blk))}) "
                    "directly, with no strict/relaxed/binary key and no top-level "
                    "'primary_metric' naming which tier they are. Refusing rather than filing "
                    "them under a tier the artifact never claimed: on this card strict-vs-binary "
                    "is load-bearing (strict over-excludes gold-standard labels), so a guessed "
                    "tier is a mislabel on a trust surface. FIX IS PRODUCER-SIDE: emit the metrics "
                    "under their tier, or declare 'primary_metric'."
                )
            out.append({**shared, "drug": name, "strict": blk.get("strict", {}),
                        "relaxed": blk.get("relaxed", {}), "binary": blk.get("binary")})
        return out
    raise UnrenderableArtifact(
        f"{path}: has neither a top-level 'drug' nor a 'drugs' dict, so it cannot be "
        "rendered as a cell. Refusing rather than emitting a blank cell that looks scored."
    )


def build_cell(artifact: dict, lineage: dict | None) -> dict:
    """One report-card cell from an artifact + an optional clonality block.

    Experimental-overlay artifacts (scorer-local rules NOT in the frozen deployed surface) carry
    `rule_status`/`rule_scope`/`not_in_shipped_surface`/`strata_reproduced`; these pass through (default
    None) so an experimental cell renders visibly distinct from a frozen-decoder external cell. Also
    carries `binary` when present (the honest metric for clean measured MIC where strict over-excludes)."""
    return {
        "cohort": artifact.get("cohort"),
        "organism": artifact.get("organism"),
        "drug": artifact.get("drug"),
        "evidence_tier": artifact.get("evidence_tier"),
        "strict": artifact.get("strict", {}),
        "relaxed": artifact.get("relaxed", {}),
        "binary": artifact.get("binary"),
        "lineage": lineage or {"status": "unavailable", "reason": "no clonality computed"},
        "independence_tier": artifact.get("independence_tier"),
        "rule_status": artifact.get("rule_status"),
        "rule_scope": artifact.get("rule_scope"),
        "not_in_shipped_surface": artifact.get("not_in_shipped_surface"),
        "strata_reproduced": artifact.get("strata_reproduced"),
    }


def render_json(cells: list[dict]) -> dict:
    return {
        "_schema": "external-validation-report-card-v1",
        "date": _date.today().isoformat(),
        "n_cells": len(cells),
        "note": ("external clinical re-validation of the frozen decoder; strict-tier is the "
                 "primary metric, relaxed secondary; raw sens/spec is clonality-inflated — see "
                 "the cluster-weighted block. Separate from the frozen decoder report card."),
        "cells": cells,
    }


def _fmt_ci(ci) -> str:
    if not ci or not isinstance(ci, (list, tuple)) or len(ci) != 2:
        return "—"
    return f"[{ci[0]}, {ci[1]}]"


def render_md(cells: list[dict]) -> str:
    lines = [
        f"# External-validation report card — {_date.today().isoformat()}",
        "",
        "External clinical re-validation of the FROZEN decoder on independent measured-MIC "
        "cohorts (different country / lab / AST method than the US-NCBI-PD tuning provenance). "
        "**Strict tier (HIGH_R/HIGH_S) is the primary metric**; relaxed (+DECISIVE) is secondary. "
        "Raw sens/spec is clonality-inflated — the cluster-weighted block (one vote per lineage, "
        "Wilson CI) is the honest companion. This is SEPARATE from the frozen decoder report card.",
        "",
        "| cohort | drug | metric | sens | spec | n | lineage-wt sens (CI) | lineage-wt spec (CI) | eff-N R/S | scope |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for c in cells:
        # Primary display metric: strict (HIGH_R/HIGH_S) when it scored anything; otherwise fall back to
        # binary (the honest metric for clean measured MIC where the 4x-margin strict tier over-excludes
        # — e.g. co-trimoxazole, whose strict HIGH_S needs MIC<=0.5).
        s = c.get("strict") or {}
        b = c.get("binary") or {}
        # strict is usable only if it scored BOTH classes (sens AND spec computable). Co-trimoxazole's
        # 4x-margin strict tier is S-degenerate on Oxford (no MIC<=0.5) -> spec None -> fall back to the
        # binary metric (the honest one for clean measured MIC).
        strict_usable = s.get("n_scored") and s.get("sens") is not None and s.get("spec") is not None
        if strict_usable or not b.get("n_scored"):
            metric, m = "strict", s
        else:
            metric, m = "binary", b
        lin = c["lineage"]
        if lin.get("status") == "unavailable":
            lw_sens = lw_spec = effn = "n/a"
        else:
            lw_sens = f"{lin.get('sens')} {_fmt_ci(lin.get('sens_ci'))}"
            lw_spec = f"{lin.get('spec')} {_fmt_ci(lin.get('spec_ci'))}"
            effn = f"{lin.get('effective_lineage_n_R')}/{lin.get('effective_lineage_n_S')}"
        if c.get("rule_status"):
            scope = f"{c['rule_status']} ({c.get('rule_scope') or 'overlay'})"
        else:
            scope = "deployed-decoder"
        lines.append(
            f"| {c['cohort']} | {c['drug']} | {metric} | {m.get('sens')} | {m.get('spec')} | "
            f"{m.get('n_scored')} | {lw_sens} | {lw_spec} | {effn} | {scope} |"
        )
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------- #
# Docker Mash composition (not unit-tested) + main
# --------------------------------------------------------------------------- #
def compute_lineage_for_cohort(artifact: dict, *, threshold: float = 0.001,
                               use_docker: bool = True) -> dict:
    """Compute the cluster-weighted STRICT block for one cohort artifact.

    Reads predictions_strict.json + the cohort refseq FASTAs, runs greedy-representative
    Mash clustering, and applies cluster_weighted_with_ci. Returns {"status":"unavailable",
    "reason":...} if Docker/Mash or the genomes are not available.
    """
    cohort, drug = artifact.get("cohort"), artifact.get("drug")
    base = Path(f"data/raw/{cohort}_extval_{drug}")
    pred_path = base / "predictions_strict.json"
    if not pred_path.exists():
        return {"status": "unavailable", "reason": f"no {pred_path}"}
    records = json.loads(pred_path.read_text(encoding="utf-8"))
    # keep only HIGH_R/HIGH_S-scored strains that produced an R/S call
    records = [r for r in records if str(r.get("prediction", "")).upper() in ("R", "S")]
    if not records:
        return {"status": "unavailable", "reason": "no R/S strict predictions"}
    try:
        from dna_decode.data import refseq
        from dna_decode.eval.clonality import greedy_representative_clusters
        gcache = base / "refseq"
        genomes = {r["gca"]: Path(refseq.fasta_path(r["gca"], gcache)) for r in records}
        genomes = {g: p for g, p in genomes.items() if p.exists()}
        if len(genomes) < 2:
            return {"status": "unavailable", "reason": f"only {len(genomes)} genome FASTAs on disk"}
        clusters = greedy_representative_clusters(genomes, threshold, use_docker=use_docker)
        preds = {r["gca"]: r["prediction"] for r in records if r["gca"] in clusters}
        labels = {r["gca"]: r["label"] for r in records if r["gca"] in clusters}
        block = cluster_weighted_with_ci(preds, labels, clusters)
        block["status"] = "ok"
        block["threshold"] = threshold
        return block
    except Exception as e:  # noqa: BLE001 — Mash/Docker absent or failed -> degrade, keep raw
        return {"status": "unavailable", "reason": f"{type(e).__name__}: {e}"}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--wiki-dir", default="wiki")
    ap.add_argument("--no-clonality", action="store_true", help="skip the Docker Mash lineage block")
    ap.add_argument("--threshold", type=float, default=0.001)
    ap.add_argument("--run-id", default=None, help="roll up only this run's artifacts (run-scoped)")
    ap.add_argument("--artifacts", nargs="*", default=None, help="explicit artifact paths to roll up")
    ap.add_argument("--allow-unscoped-glob", action="store_true",
                    help="glob ALL external_validation_*.json (NOT recommended — may include stale cells)")
    ap.add_argument("--allow-degraded", action="store_true",
                    help="include run_degraded cells (stamped; never headline). hard_fail never included.")
    a = ap.parse_args()

    artifacts = load_external_artifacts(
        a.wiki_dir, run_id=a.run_id, artifacts=a.artifacts,
        allow_unscoped_glob=a.allow_unscoped_glob, allow_degraded=a.allow_degraded)
    cells = []
    for art in artifacts:
        for one in expand_multidrug(art):          # refuse-or-expand; never a blank cell
            lineage = None if a.no_clonality else compute_lineage_for_cohort(one, threshold=a.threshold)
            cells.append(build_cell(one, lineage))

    out_json = Path(a.wiki_dir) / f"{OUR_REPORT_CARD}.json"
    out_md = Path(a.wiki_dir) / f"{OUR_REPORT_CARD}.md"
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(render_json(cells), indent=2), encoding="utf-8")
    out_md.write_text(render_md(cells), encoding="utf-8")
    print(f"wrote {out_md} + {out_json} ({len(cells)} cells)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
