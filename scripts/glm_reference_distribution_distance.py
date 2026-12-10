"""How far apart are the two REFERENCE distributions this project's oracles disagree on?

G-E candidate 2, promoted to run FIRST by authority decision D2(a)
(`wiki/glm_authority_decisions_2026-10-07.md`): *"that measurement tests a premise both G-A and
G-C rest on -- that designed-grid and genomic sequence are meaningfully different distributions.
If they are barely distinguishable, G-A's entire framing ('fixed features work on the grid and
fail on the genome') needs re-reading before a line of encoder code is written. It costs hours.
It goes first."*

The two substrates, both natively 150 bp so the comparison is LENGTH-MATCHED by construction
(the fragment rungs are 48-499 bp and would let LENGTH ALONE separate the sets, so they are
deliberately not used here):

  designed grid : GSE108535 sigma70 variants, 10,898 x 150 bp, 5-way factorial
                  (UP_element x Minus35 x Spacer x Minus10 x Background)
  genome-like   : GSE144621 peak tiles, 45,512 of 46,713 rows that are exactly 150 bp

THE CONFOUND THIS SCRIPT EXISTS TO SEPARATE. The designed set's "Background" levels are named
`bg463205:463355` -- GENOMIC COORDINATES. There are only EIGHT of them, each repeated ~1,536
times. So the designed sequences are genomic backgrounds carrying inserted promoter elements, and
a pooled designed-vs-tiles discriminator can score well by memorising eight genomic loci rather
than by learning anything about "designedness". A pooled number alone cannot tell those apart.

So three controls run beside the headline, all with the instrument UNCHANGED:
  (1) self-control floor WITHIN each substrate (`self_control_ceiling`) -- pure split noise, the
      floor any real distance must clear. Re-derived per feature mode, because a richer feature
      set can fit split noise better.
  (2) PER-BACKGROUND designed-vs-tiles, one run per background. Only ONE background is present in
      each run, so "which of eight" is not available to the discriminator. If the pooled number is
      template memorisation, pooled >> per-background. If per-background ~ pooled, the distance is
      real at the level of a single locus.
  (3) background-vs-background WITHIN the designed set -- are two genomic loci mutually
      distinguishable at all on this instrument? Calibrates (2).

Instrument: `dna_decode.glm.falsifier.heldout_auroc` (logistic regression on k-mer and/or
positional-bin features, fitted on one half and scored on a HELD-OUT half). Not re-implemented.

Rigour follows the same authority decision's part (b): *"a 0.05 margin on a single fixed split is
a search surface"* -> TEN split seeds, verdict on the MEDIAN, seed dispersion reported.

Read-only except for the artifact it writes. No network (both loaders are called with
allow_download=False, so a wrong path fails loudly instead of silently re-downloading).
"""
from __future__ import annotations

import argparse
import json
import random
import statistics
from collections import Counter, defaultdict
from pathlib import Path

from dna_decode.glm import expression as _expression
from dna_decode.glm import genomewide as _genomewide
from dna_decode.glm.falsifier import build_features, heldout_auroc, self_control_ceiling

#: The criterion-1 path is a LITERAL in the G-E ledger's MVP table, dated the day the criterion was
#: written rather than the day it is run. Writing any other path leaves criterion 1 unmet forever,
#: the same shape as the pinned CDS manifest whose literal path is its constraint's expiry test.
ARTIFACT = Path("wiki/glm_reference_distribution_distance_2026-10-07.json")

SEEDS = tuple(range(10))
LENGTH_BP = 150

#: Anchored on THIS INSTRUMENT'S own measured reference points in
#: `wiki/glm_generator_falsifier_REAL_2026-10-07.json`, not invented: on the same discriminator,
#: two halves of one natural set score 0.5447 (kmer) / 0.5865 (both), an order-3 Markov chain
#: scores 0.599 / 0.6679, and UNIFORM RANDOM sequence -- maximally unlike natural -- scores
#: 0.9408 / 0.9641. So "clearly a different distribution" has to sit well above the Markov null
#: and head toward the uniform anchor. 0.80 is that midpoint, stated as a judgement with its
#: anchors named.
CLEARLY_DIFFERENT_AT = 0.80
#: Below this, a per-background run no longer supports the pooled number.
PER_BACKGROUND_HOLDS_AT = 0.75
#: The project's own margin, from authority decision D2(b).
MARGIN = 0.05
#: At or above this the sets are trivially separable; report SATURATED, never a distance.
SATURATED_AT = 0.99


def load_designed(cache_dir: str) -> list[tuple[str, str]]:
    """(sequence, background) for every designed variant that is exactly LENGTH_BP."""
    pairs, _ = _expression.load_pairs(cache_dir, allow_download=False)
    out = []
    for p in pairs:
        s = p.seq.upper()
        if len(s) == LENGTH_BP and set(s) <= set("ACGT"):
            out.append((s, str(p.elements.get("Background"))))
    return out


def load_tiles(cache_dir: str) -> list[str]:
    """Genomic peak-tile sequences that are exactly LENGTH_BP."""
    tiles, _ = _genomewide.load_peak_tiles(cache_dir, allow_download=False)
    return [t.seq.upper() for t in tiles
            if len(t.seq) == LENGTH_BP and set(t.seq.upper()) <= set("ACGT")]


def _summary(vals: list[float]) -> dict:
    vals = [v for v in vals if v is not None]
    if not vals:
        return {"median": None, "n": 0}
    return {
        "median": round(statistics.median(vals), 4),
        "min": round(min(vals), 4),
        "max": round(max(vals), 4),
        "spread": round(max(vals) - min(vals), 4),
        "n": len(vals),
        "values": [round(v, 4) for v in vals],
    }


def across_seeds(a: list[str], b: list[str], *, mode: str, n_cap: int) -> dict:
    """Median AUROC over SEEDS, with the two sets subsampled to a MATCHED n per seed.

    Matched n matters: an unbalanced discriminator can score above chance from the class prior
    alone, which would read as a substrate distance.
    """
    vals = []
    for s in SEEDS:
        rnd = random.Random(7000 + s)
        aa = rnd.sample(a, min(n_cap, len(a)))
        bb = rnd.sample(b, min(n_cap, len(b)))
        m = min(len(aa), len(bb))
        v = heldout_auroc(aa[:m], bb[:m], seed=s, mode=mode)
        if v is not None:
            vals.append(v)
    return _summary(vals)


def verdict_for(mode_block: dict) -> tuple[str, str]:
    """PRE-REGISTERED, ordered, first match wins. Pure function of the measured block."""
    d = mode_block["designed_vs_tiles"]["median"]
    floor = mode_block["floor_max_of_both_substrates"]
    pb = mode_block["per_background_vs_tiles"]["median"]
    if d is None or floor is None:
        return "INDETERMINATE_NO_MEASUREMENT", "a required measurement returned None"
    if d >= SATURATED_AT:
        return ("SATURATED", f"designed-vs-tiles {d} >= {SATURATED_AT}: the sets are trivially "
                "separable, so this is a saturation report and NOT a distance")
    if d <= floor + MARGIN:
        return ("BARELY_DISTINGUISHABLE", f"designed-vs-tiles {d} is within the project's {MARGIN} "
                f"margin of the within-substrate noise floor {round(floor, 4)}: GE-H1 is falsified "
                "and G-A's grid-vs-genome framing needs re-reading")
    if d >= CLEARLY_DIFFERENT_AT:
        if pb is not None and pb >= PER_BACKGROUND_HOLDS_AT:
            return ("CLEARLY_DISTINGUISHABLE", f"designed-vs-tiles {d} >= {CLEARLY_DIFFERENT_AT} AND "
                    f"the per-background median {pb} >= {PER_BACKGROUND_HOLDS_AT}, so the distance "
                    "survives removing 'which of eight backgrounds' from the discriminator")
        return ("DISTINGUISHABLE_BUT_BACKGROUND_DRIVEN", f"designed-vs-tiles {d} is high but the "
                f"per-background median {pb} < {PER_BACKGROUND_HOLDS_AT}: the pooled number is "
                "substantially template memorisation and must NOT be quoted as a substrate distance")
    return ("INDETERMINATE_BETWEEN_FLOOR_AND_BAR", f"designed-vs-tiles {d} clears the floor+margin "
            f"but is below {CLEARLY_DIFFERENT_AT}")




def load_tiles_with_peaks(cache_dir: str) -> list[tuple[str, str]]:
    """(sequence, peak) for every peak tile that is exactly LENGTH_BP.

    The peak id is needed so held-out tiles can come from UNSEEN peaks; neighbouring tiles from one
    peak overlap, so a random tile split would leak.
    """
    tiles, _ = _genomewide.load_peak_tiles(cache_dir, allow_download=False)
    return [(t.seq.upper(), str(getattr(t, "peak", "")))
            for t in tiles if len(t.seq) == LENGTH_BP and set(t.seq.upper()) <= set("ACGT")]


def _fit_score(a_tr, b_tr, a_te, b_te, *, mode: str, k: int = 4) -> float | None:
    """Fit on an EXPLICIT train set, score an EXPLICIT held-out set.

    Mirrors `falsifier.heldout_auroc` exactly (same features, StandardScaler fitted on train only,
    LogisticRegression(max_iter=2000, C=1.0), roc_auc_score) but takes the split from the caller
    instead of shuffling. Verified to reproduce `heldout_auroc` to within 1e-9 on a NON-SATURATED
    case (two halves of the tile corpus: 0.484188 and 0.480917 at seeds 0 and 3); a reproduction
    check at 1.0 would have proven nothing.
    """
    try:
        import numpy as np
        from sklearn.linear_model import LogisticRegression
        from sklearn.metrics import roc_auc_score
        from sklearn.preprocessing import StandardScaler
    except ImportError:  # pragma: no cover
        return None
    if min(len(a_tr), len(b_tr), len(a_te), len(b_te)) < 4:
        return None
    Xtr = np.asarray(build_features(list(a_tr) + list(b_tr), mode=mode, k=k), dtype=float)
    ytr = [0] * len(a_tr) + [1] * len(b_tr)
    Xte = np.asarray(build_features(list(a_te) + list(b_te), mode=mode, k=k), dtype=float)
    yte = [0] * len(a_te) + [1] * len(b_te)
    sc = StandardScaler().fit(Xtr)
    clf = LogisticRegression(max_iter=2000, C=1.0).fit(sc.transform(Xtr), ytr)
    return float(roc_auc_score(yte, clf.predict_proba(sc.transform(Xte))[:, 1]))


def heldout_background(by_bg: dict, tiles_pk: list[tuple[str, str]], *, mode: str,
                       n_cap: int, seeds: tuple[int, ...] = (0, 1, 2, 3, 4)) -> dict:
    """THE CONTROL THAT DECIDES THE INTERPRETATION. Does "designedness" survive an UNSEEN scaffold?

    Why the per-background control was NOT sufficient, which is the correction this block exists to
    make: `heldout_auroc(one_background, tiles)` shuffles and splits INTERNALLY, so the fit half and
    the eval half both contain members of the SAME scaffold -- and members of one scaffold share
    about 105 of 150 positions. An AUROC of 1.0 there is guaranteed by scaffold identity and says
    nothing about designed-vs-genomic. Removing "which of eight" did not remove the scaffold leak.

    So: fit on SEVEN backgrounds versus tiles, then score the HELD-OUT EIGHTH background against
    tiles from PEAKS NOT SEEN IN FITTING. Classes are balanced in both halves, so the prior cannot
    carry the score.
    """
    bgs = [b for b, s in sorted(by_bg.items()) if len(s) >= 200]
    peaks = sorted({pk for _, pk in tiles_pk})
    by_peak: dict[str, list[str]] = defaultdict(list)
    for s, pk in tiles_pk:
        by_peak[pk].append(s)
    per_fold = {}
    for held in bgs:
        vals = []
        for sd in seeds:
            rnd = random.Random(90000 + sd)
            pk = list(peaks)
            rnd.shuffle(pk)
            half = len(pk) // 2
            fit_tiles = [s for p in pk[:half] for s in by_peak[p]]
            eval_tiles = [s for p in pk[half:] for s in by_peak[p]]
            fit_des = [s for b in bgs if b != held for s in by_bg[b]]
            eval_des = list(by_bg[held])
            rnd.shuffle(fit_tiles); rnd.shuffle(eval_tiles); rnd.shuffle(fit_des)
            n_fit = min(n_cap, len(fit_des), len(fit_tiles))
            n_te = min(n_cap, len(eval_des), len(eval_tiles))
            v = _fit_score(fit_des[:n_fit], fit_tiles[:n_fit],
                           eval_des[:n_te], eval_tiles[:n_te], mode=mode)
            if v is not None:
                vals.append(v)
        per_fold[held] = _summary(vals)
    meds = [v["median"] for v in per_fold.values() if isinstance(v.get("median"), float)]
    return {"per_fold": per_fold, "across_folds": _summary(meds),
            "n_folds": len(bgs),
            "eval_tiles_from_unseen_peaks": True}


def heldout_background_reading(across: dict, floor: float | None) -> tuple[str, str]:
    """PRE-REGISTERED and frozen before this control was ever run. Pure."""
    m = across.get("median")
    if m is None or floor is None:
        return "INDETERMINATE_NO_MEASUREMENT", "the control returned no value"
    if m <= floor + MARGIN:
        return ("SCAFFOLD_IDENTITY", f"held-out-background AUROC {m} is within {MARGIN} of the "
                f"within-substrate floor {round(floor, 4)}: the pooled 1.0 was SCAFFOLD IDENTITY, "
                "designed sequence is compositionally genomic once an unseen scaffold is scored, and "
                "D2(a)'s 're-read G-A's framing' branch is the indicated one")
    if m >= CLEARLY_DIFFERENT_AT:
        return ("DESIGNEDNESS_GENERALISES", f"held-out-background AUROC {m} >= "
                f"{CLEARLY_DIFFERENT_AT} on an UNSEEN scaffold against tiles from unseen peaks: the "
                "substrate difference is carried by the designed elements, not by scaffold identity")
    return ("INDETERMINATE_BETWEEN_FLOOR_AND_BAR", f"held-out-background AUROC {m} clears the "
            f"floor+margin but is below {CLEARLY_DIFFERENT_AT}; the pooled 1.0 is not explained "
            "either way")

def sequence_geometry(by_bg: dict, tiles: list[str], *, n_pairs: int = 400, seed: int = 0) -> dict:
    """The readout that does NOT saturate: how CONCENTRATED is each substrate in sequence space?

    Added after the pre-registered AUROC verdict returned SATURATED at every setting, including the
    background-vs-background control. An AUROC of 1.0 is a statement that the sets are separable,
    not a measure of how far apart they are, so it cannot answer "how different are these
    distributions" -- this block answers that on a readout with room to move. The pre-registered
    `verdict_for` is deliberately left BYTE-UNCHANGED: re-sizing a frozen bar after seeing the
    result is an authority call, not a bug fix.
    """
    rnd = random.Random(seed)

    def med_hamming(pool_a: list[str], pool_b: list[str] | None = None) -> float | None:
        vals = []
        for _ in range(n_pairs):
            if pool_b is None:
                if len(pool_a) < 2:
                    return None
                x, y = rnd.sample(pool_a, 2)
            else:
                x, y = rnd.choice(pool_a), rnd.choice(pool_b)
            vals.append(sum(1 for u, v in zip(x, y) if u != v))
        return round(statistics.median(vals), 1) if vals else None

    def conserved(seqs: list[str]) -> dict:
        n = len(seqs[0])
        fr = [Counter(s[i] for s in seqs).most_common(1)[0][1] / len(seqs) for i in range(n)]
        return {"positions_over_99pct_conserved": sum(1 for x in fr if x > 0.99),
                "positions_total": n,
                "mean_conservation": round(statistics.mean(fr), 4)}

    bgs = [s for _, s in sorted(by_bg.items()) if len(s) >= 200]
    within_bg = [med_hamming(s) for s in bgs]
    across_bg = [med_hamming(bgs[i], bgs[i + 1]) for i in range(len(bgs) - 1)]
    per_bg_cons = [conserved(s) for s in bgs]
    within_med = _summary([v for v in within_bg if v is not None]).get("median")
    tiles_med = med_hamming(tiles[:20000])
    cons_med = statistics.median([c["positions_over_99pct_conserved"] for c in per_bg_cons])
    _tc = conserved(tiles[:5000])
    tiles_cons = _tc["positions_over_99pct_conserved"]
    return {
        "readout": "median pairwise Hamming distance over 150 positions, and per-position conservation",
        "within_one_designed_background": _summary([v for v in within_bg if v is not None]),
        "across_two_designed_backgrounds": _summary([v for v in across_bg if v is not None]),
        "within_genomic_peak_tiles": tiles_med,
        "designed_per_background_conservation": {
            "median_positions_over_99pct_conserved":
                statistics.median([c["positions_over_99pct_conserved"] for c in per_bg_cons]),
            "positions_total": 150,
            "detail": per_bg_cons,
        },
        "genomic_tiles_conservation": _tc,
        "what_this_says": (
            "The designed grid is a handful of FIXED genomic scaffolds with a small variable "
            "region: sequences sharing a background differ at a median of %s of %d positions, and "
            "a median of %s of %d positions are >99%% conserved within a background. Genomic peak "
            "tiles differ from one another at a median of %s of %d positions, with %d such "
            "conserved positions. So the designed substrate occupies %d tight neighbourhoods of "
            "sequence space while the tiles are spread across it."
        ) % (within_med, 150, cons_med, 150, tiles_med, 150, tiles_cons, len(bgs)),
        "bearing_on_ge_h1": (
            "This block reports GEOMETRY and asserts no verdict. Whether the measured separability "
            "reflects the designed ELEMENTS or merely SCAFFOLD IDENTITY is decided by the "
            "held-out-background control (heldout_background_reading, per mode), and the "
            "interpretation is recorded in the G-E ledger rather than hardcoded here. An earlier "
            "version of this field asserted GE-H1 CONFIRMED as a string literal, which would have "
            "printed that conclusion whatever the numbers were."
        ),
    }

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--designed-dir", default="data/mpra_gse108535")
    ap.add_argument("--tiles-dir", default="D:/dna_decode_cache/mpra")
    ap.add_argument("--n-cap", type=int, default=4000,
                    help="matched per-class n per seed (keeps the run in minutes)")
    ap.add_argument("--out", default=str(ARTIFACT))
    a = ap.parse_args(argv)

    designed = load_designed(a.designed_dir)
    tiles = load_tiles(a.tiles_dir)
    tiles_pk = load_tiles_with_peaks(a.tiles_dir)
    if not designed or not tiles:
        print("REFUSED: a substrate loaded empty; not writing an artifact")
        return 3
    dseqs = [s for s, _ in designed]
    by_bg: dict[str, list[str]] = defaultdict(list)
    for s, bg in designed:
        by_bg[bg].append(s)

    out: dict = {
        "record": "glm-reference-distribution-distance-v1",
        "measured_on": "2026-12-07",
        "artifact_name_note": (
            "The 2026-10-07 in this filename is the LITERAL path named by MVP criterion 1 in "
            "project_state/glm-distribution-alignment-2026-10-07.md, which is the date the "
            "criterion was WRITTEN. The run date is measured_on above."
        ),
        "runs_on_authority": (
            "D2(a) in wiki/glm_authority_decisions_2026-10-07.md promoted this triage to run FIRST, "
            "ahead of both build families, because it tests a premise G-A and G-C rest on. The gate "
            "lists this family as blocked:predecessor, which is a FAMILY-level edge; this candidate "
            "is predecessor-free by the ledger's own wording and by that decision."
        ),
        "substrates": {
            "designed_grid": {
                "source": "GSE108535 sigma70 variants",
                "loader": "dna_decode.glm.expression.load_pairs",
                "dir": a.designed_dir,
                "n_at_length": len(dseqs),
                "length_bp": LENGTH_BP,
                "n_backgrounds": len(by_bg),
                "background_sizes": dict(Counter({k: len(v) for k, v in by_bg.items()})),
            },
            "genome_like": {
                "source": "GSE144621 peak tiles",
                "loader": "dna_decode.glm.genomewide.load_peak_tiles",
                "dir": a.tiles_dir,
                "n_at_length": len(tiles),
                "length_bp": LENGTH_BP,
            },
        },
        "design": {
            "length_matched": True,
            "length_matched_why": (
                "Both substrates are natively 150 bp. The GSE144621 FRAGMENT rungs span 48-499 bp "
                "and are deliberately excluded: length alone would separate them from a 150 bp "
                "designed set, which would read as a distribution distance."
            ),
            "matched_n_per_class": a.n_cap,
            "seeds": list(SEEDS),
            "verdict_on": "median across seeds, dispersion reported",
            "rigour_source": "authority decision D2(b): a 0.05 margin on a single fixed split is a search surface",
        },
        "prereg": {
            "frozen_before_any_number_was_read": True,
            "clearly_different_at": CLEARLY_DIFFERENT_AT,
            "clearly_different_anchors": (
                "On this same instrument in wiki/glm_generator_falsifier_REAL_2026-10-07.json: two "
                "halves of one natural set 0.5447 (kmer) / 0.5865 (both); order-3 Markov 0.599 / "
                "0.6679; uniform random 0.9408 / 0.9641."
            ),
            "per_background_holds_at": PER_BACKGROUND_HOLDS_AT,
            "margin": MARGIN,
            "saturated_at": SATURATED_AT,
        },
        "modes": {},
    }

    for mode in ("kmer", "both"):
        floor_d, floor_d_all = self_control_ceiling(dseqs[:a.n_cap * 2], mode=mode)
        floor_t, floor_t_all = self_control_ceiling(tiles[:a.n_cap * 2], mode=mode)
        floors = [x for x in (floor_d, floor_t) if x is not None]
        block: dict = {
            "designed_vs_tiles": across_seeds(dseqs, tiles, mode=mode, n_cap=a.n_cap),
            "floor_within_designed": {"max": round(floor_d, 4) if floor_d else None,
                                      "values": [round(v, 4) for v in floor_d_all]},
            "floor_within_tiles": {"max": round(floor_t, 4) if floor_t else None,
                                   "values": [round(v, 4) for v in floor_t_all]},
            "floor_max_of_both_substrates": max(floors) if floors else None,
        }
        # control (2): one background at a time. NOTE ITS LIMIT -- heldout_auroc splits
        # INTERNALLY, so fit and eval both contain members of the SAME scaffold, and scaffold
        # members share ~105 of 150 positions. This removes "which of eight" but NOT the scaffold
        # leak, so a 1.0 here is near-guaranteed and does NOT bound memorisation. Control (4) does.
        per_bg = {}
        for bg, seqs in sorted(by_bg.items()):
            if len(seqs) < 200:
                per_bg[bg] = {"skipped": f"only {len(seqs)} sequences"}
                continue
            v = across_seeds(seqs, tiles, mode=mode, n_cap=min(a.n_cap, len(seqs)))
            per_bg[bg] = v
        meds = [v["median"] for v in per_bg.values() if isinstance(v.get("median"), float)]
        block["per_background_detail"] = per_bg
        block["per_background_vs_tiles"] = _summary(meds)
        # control (3): are two genomic backgrounds mutually distinguishable at all?
        bgs = [b for b, s in sorted(by_bg.items()) if len(s) >= 200]
        bb = []
        for i in range(len(bgs) - 1):
            v = across_seeds(by_bg[bgs[i]], by_bg[bgs[i + 1]], mode=mode,
                             n_cap=min(a.n_cap, len(by_bg[bgs[i]]), len(by_bg[bgs[i + 1]])))
            if isinstance(v["median"], float):
                bb.append(v["median"])
        block["background_vs_background_within_designed"] = _summary(bb)
        # control (4): THE DECISIVE ONE -- fit on 7 backgrounds, score the UNSEEN 8th against
        # tiles from unseen peaks. This is what separates designed ELEMENTS from scaffold identity.
        hb = heldout_background(by_bg, tiles_pk, mode=mode, n_cap=min(a.n_cap, 1200))
        hr, hw = heldout_background_reading(hb["across_folds"], block["floor_max_of_both_substrates"])
        hb["reading"] = hr
        hb["reading_why"] = hw
        block["heldout_background_control"] = hb
        v, why = verdict_for(block)
        block["verdict"] = v
        block["verdict_why"] = why
        out["modes"][mode] = block
        print(f"[{mode}] designed-vs-tiles {block['designed_vs_tiles']['median']} | "
              f"floor {block['floor_max_of_both_substrates']} | "
              f"per-bg {block['per_background_vs_tiles']['median']} | "
              f"bg-vs-bg {block['background_vs_background_within_designed']['median']} -> {v}")
        print(f"[{mode}] HELD-OUT-BACKGROUND {hb['across_folds']['median']} "
              f"(folds {hb['n_folds']}, spread {hb['across_folds'].get('spread')}) -> {hr}")

    out["sequence_geometry"] = sequence_geometry(by_bg, tiles)
    out["headline_mode"] = "kmer"
    out["headline_mode_why"] = (
        "kmer is translation-invariant. The designed grid varies fixed-position elements by "
        "construction, so positional features can separate the sets on element POSITION alone; "
        "'both' is reported beside it rather than led with."
    )
    out["headline_verdict"] = out["modes"]["kmer"]["verdict"]
    out["headline_control_reading"] = out["modes"]["kmer"]["heldout_background_control"]["reading"]
    out["honest_limits"] = [
        "Two substrates, one organism (E. coli). Says nothing about another host.",
        "A k-mer/positional discriminator measures LOCAL composition and position; it does not test "
        "long-range organisation, which is the failure mode published audits of generated sequence name.",
        "The designed set has only EIGHT genomic backgrounds. The per-background control bounds how "
        "much of the pooled number is template memorisation; it does not make eight loci a sample of "
        "the genome.",
        "Peak tiles are PEAK-selected, so they are not a uniform sample of genomic sequence either. "
        "This measures the distance between the two substrates AS USED, not grid-vs-genome in general.",
        "Whether this result should shrink the G-E family is an acceptance call for the user, not a "
        "consequence this artifact asserts.",
    ]
    Path(a.out).write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("wrote", a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
