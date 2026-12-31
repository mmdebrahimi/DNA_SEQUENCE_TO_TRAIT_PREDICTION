"""Export a SELF-CONTAINED generator-training shard for an off-repo GPU box.

WHY A SHARD AND NOT THE WORKBOOK. The obvious handoff is "copy the lentiMPRA deposit to the other
machine and let its script load it". That is worse on four counts, three of them silent:

1. LEAKAGE SURFACE. The deposit carries folds 1-10. The generator trains on 1-6; 7-8 are the
   oracle's and 9-10 are held out, with fold 10 reserved FINAL_ONLY
   (`wiki/human_final_shard_reservation_2026-11-22.json`). Shipping the workbook puts the
   final-only shard on a third machine running a live session. This export contains folds 1-6 and
   NOTHING ELSE, so the reserved shard physically cannot be touched there.
2. DATA VINTAGE. The remote copy is on a different disk and may be a different download. A
   mismatched vintage changes the quintile boundaries and therefore the conditioning LABEL, which
   is the one quantity that must be identical across machines or the two runs are not comparable.
   The manifest pins the md5 of every source file and of the shard itself.
3. RE-IMPLEMENTED PARSING. `lentimpra.load_cell` is ~200 lines carrying two measured traps (the
   header row MOVES between sheets; the 230 nt INCLUDES cloning adaptors) plus a join-rate gate.
   Re-implementing that standalone is the "re-implemented harness must be gated against its
   runner" hazard with no runner to gate against. The remote script parses NOTHING: it reads two
   columns of text.
4. COST. Table S3 is 56 MB and openpyxl takes tens of seconds per read_only pass.

WHAT THE REMOTE SCRIPT THEREFORE NEVER DOES: derive a quintile boundary, strip an adaptor, or
decide a fold. Those are decided here, once, and travel as data.

THE N FILTER IS NOT COSMETIC. `lentimpra` admits `[ACGTN]+` by design, but
`dna_decode.glm.diffusion.encode` REFUSES a non-ACGT character -- correctly, since an N mapped to a
base teaches the model that an ambiguity code is real sequence. Unfiltered, a single N would abort
a remote run hours in. They are dropped here and the count is reported.

AMENDED 2026-12-31, two additions, both from measurements taken that day.

A. OVERLAP EXCLUSION (default ON). The published folds are leakage-safe at SEQUENCE IDENTITY and
   NOT at coordinate overlap -- `lentimpra` says so in its own error text. Measured at the one
   boundary this shard's consumer cares about, 231 of these 58,998 K562 elements (0.39%) and 35 of
   36,876 HepG2 (0.095%) sit on top of an element the ORACLE was fitted on
   (`wiki/generator_fold_role_overlap_2026-12-31.json`). A generator trained on those and then
   reproducing them scores for MEMORISATION, and the frozen bar's copying check cannot catch it --
   a near-copy from coordinate overlap is not verbatim reproduction. They are dropped BEFORE
   binning, so the quintile boundaries come from the set actually trained on. Cost: under half a
   percent. `--no-exclude-overlap` opts out and says so in the manifest.

B. `--kmer-frame K` (default OFF, 0). The GENERator tokenizer splits DNA into NON-OVERLAPPING
   k-mers and 200 %% 6 == 2, so a 200 bp element tokenizes to 33 clean six-mers PLUS a two-base
   fragment that is OUT OF VOCABULARY. Unframed, every training example ends in <oov> and the model
   learns to emit it. `--kmer-frame 6` emits 198 bp instead. It is OPT-IN so the documented
   "sequence exactly 200 ACGT" contract is not silently redefined; the real guard belongs in the
   CONSUMER, which should refuse a shard whose length is not a multiple of its k.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dna_decode.glm.lentimpra import S3_FILE, S6_FILE, load_cell  # noqa: E402

ADAPTOR = 15            # 5' and 3', per the publishers' own column name
ELEMENT_LEN = 200       # the frozen bar's primary geometry
GENERATOR_FOLDS = (1, 2, 3, 4, 5, 6)
N_BINS = 5


def md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def equal_count_bins(recs, n_bins: int):
    """Equal-COUNT strata by activity rank, mirroring `glm_human_stratified_null.quintiles`.

    Equal-count, NOT equal-width: activity is skewed, so equal-width bins leave the top stratum
    nearly empty. The remote job receives the bin as a COLUMN, so this rule never has to be
    reproduced anywhere else -- which is the point of exporting a shard at all.
    """
    s = sorted(recs, key=lambda r: r.activity)
    step = len(s) / n_bins
    out = []
    for i in range(n_bins):
        for r in s[int(i * step):int((i + 1) * step)]:
            out.append((i, r))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-dir", required=True,
                    help="lentiMPRA deposit directory. REQUIRED: lentimpra.DEFAULT_DIR points at "
                         "D:/dna_decode_cache/mpra_human, which does not exist on this host, and a "
                         "bare load reports absent-data for data that is present.")
    ap.add_argument("--cell", default="K562", choices=("K562", "HepG2"))
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--overlap-artifact",
                    default=str(ROOT / "wiki" / "generator_fold_role_overlap_2026-12-31.json"),
                    help="measured generator-vs-oracle coordinate overlap; its "
                         "EXCLUDE_THESE_FROM_GENERATOR_TRAINING list is dropped before binning")
    ap.add_argument("--no-exclude-overlap", action="store_true",
                    help="keep elements that sit on sequence the oracle was fitted on (NOT advised)")
    ap.add_argument("--kmer-frame", type=int, default=0,
                    help="emit floor(len/K)*K bp so a non-overlapping K-mer tokenizer produces no "
                         "out-of-vocabulary tail. 0 = off (keeps the full element).")
    a = ap.parse_args(argv)
    if a.kmer_frame < 0:
        print("REFUSE: --kmer-frame must be >= 0", file=sys.stderr)
        return 2

    data_dir, out_dir = Path(a.data_dir), Path(a.out_dir)
    if not data_dir.is_dir():
        print("REFUSE: --data-dir %s is not a directory" % data_dir, file=sys.stderr)
        return 2
    out_dir.mkdir(parents=True, exist_ok=True)

    recs, st = load_cell(a.cell, data_dir)
    print("%s: joined %d at %d-%d bp (join rate %.4f)"
          % (a.cell, len(recs), st.length_min, st.length_max, st.join_rate))

    train = [r for r in recs if r.fold in GENERATOR_FOLDS]
    print("generator folds %s: %d records" % (list(GENERATOR_FOLDS), len(train)))

    kept, n_dropped_n, n_dropped_len = [], 0, 0
    for r in train:
        el = r.seq[ADAPTOR:len(r.seq) - ADAPTOR].upper()
        if len(el) != ELEMENT_LEN:
            n_dropped_len += 1
            continue
        if set(el) - set("ACGT"):
            n_dropped_n += 1
            continue
        kept.append((el, r))
    if n_dropped_len:
        print("REFUSE: %d elements are not %d bp after trimming %d bp from each end"
              % (n_dropped_len, ELEMENT_LEN, ADAPTOR), file=sys.stderr)
        return 3
    print("dropped %d with a non-ACGT base in the element; kept %d" % (n_dropped_n, len(kept)))
    if not kept:
        print("REFUSE: zero usable training elements", file=sys.stderr)
        return 4

    excl_info = {"applied": False, "reason": "--no-exclude-overlap passed"}
    if not a.no_exclude_overlap:
        ap_path = Path(a.overlap_artifact)
        if not ap_path.is_file():
            print("REFUSE: --overlap-artifact %s not found. The generator-vs-oracle coordinate "
                  "overlap is a MEASURED leak, not an optional nicety; pass --no-exclude-overlap "
                  "only if you mean to keep it." % ap_path, file=sys.stderr)
            return 5
        art = json.loads(ap_path.read_text(encoding="utf-8"))
        cell_block = (art.get("cells") or {}).get(a.cell)
        if cell_block is None:
            print("REFUSE: %s carries no entry for cell %s" % (ap_path, a.cell), file=sys.stderr)
            return 5
        drop = set(cell_block.get("EXCLUDE_THESE_FROM_GENERATOR_TRAINING") or [])
        if not drop:
            print("REFUSE: the overlap artifact lists ZERO names for %s. An empty exclusion is "
                  "either a real clean result or a schema change, and this script cannot tell "
                  "them apart -- check the artifact." % a.cell, file=sys.stderr)
            return 5
        before = len(kept)
        kept = [(el, r) for el, r in kept if r.name not in drop]
        removed = before - len(kept)
        print("overlap exclusion: dropped %d of %d (%.3f%%); %d listed names not in these folds"
              % (removed, before, 100.0 * removed / before, len(drop) - removed))
        excl_info = {"applied": True, "artifact": str(ap_path.name),
                     "names_listed": len(drop), "rows_removed": removed,
                     "rows_before": before, "rows_after": len(kept),
                     "why": ("these elements sit on sequence the ORACLE was fitted on, so a "
                             "generator reproducing them scores for memorisation; dropped BEFORE "
                             "binning so the quintile boundaries come from the trained-on set")}
        if not kept:
            print("REFUSE: exclusion removed every element", file=sys.stderr)
            return 5

    frame_info = {"applied": False, "emitted_bp": ELEMENT_LEN}
    if a.kmer_frame:
        keep_bp = (ELEMENT_LEN // a.kmer_frame) * a.kmer_frame
        if keep_bp <= 0:
            print("REFUSE: --kmer-frame %d leaves nothing of a %d bp element"
                  % (a.kmer_frame, ELEMENT_LEN), file=sys.stderr)
            return 6
        kept = [(el[:keep_bp], r) for el, r in kept]
        print("kmer frame %d: emitting %d bp (dropped the %d bp tail that has no whole k-mer)"
              % (a.kmer_frame, keep_bp, ELEMENT_LEN - keep_bp))
        frame_info = {"applied": True, "k": a.kmer_frame, "emitted_bp": keep_bp,
                      "tail_bp_dropped": ELEMENT_LEN - keep_bp,
                      "why": ("a non-overlapping k-mer tokenizer maps a partial trailing k-mer to "
                              "<oov>, so every unframed example would end in a token the model "
                              "must never emit")}

    binned = equal_count_bins([r for _el, r in kept], N_BINS)
    el_by_name = {r.name: el for el, r in kept}

    shard = out_dir / ("train_%s_folds1-6.tsv" % a.cell)
    per_bin: dict[int, int] = {}
    with shard.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("bin\tsequence\n")
        for b, r in binned:
            fh.write("%d\t%s\n" % (b, el_by_name[r.name]))
            per_bin[b] = per_bin.get(b, 0) + 1

    ranges = {}
    for b in range(N_BINS):
        ys = sorted(r.activity for bb, r in binned if bb == b)
        ranges[b] = {"n": len(ys), "activity_min": round(ys[0], 6),
                     "activity_max": round(ys[-1], 6)}

    manifest_name = "shard_manifest_%s.json" % a.cell
    man = {
        "record": "glm-server1-training-shard-v1",
        "overlap_exclusion": excl_info,
        "token_frame": frame_info,
        "date": "2026-11-22",
        "cell": a.cell,
        "bar": "wiki/human_design_bar_2026-11-22.json",
        "geometry": "element_200nt_adaptors_stripped",
        "adaptor_bp_trimmed_each_end": ADAPTOR,
        "folds_included": list(GENERATOR_FOLDS),
        "folds_DELIBERATELY_ABSENT": {
            "7_8": "the oracle's training folds -- the judge must stay independent of the generator",
            "9": "WORKING_HELD_OUT",
            "10": "FINAL_ONLY, reserved by wiki/human_final_shard_reservation_2026-11-22.json",
            "why_absent_rather_than_present_and_unused": (
                "a fold that is not on the machine cannot be read by a script that is edited later. "
                "This is the leakage control, not a size optimisation."),
        },
        "conditioning": {
            "n_bins": N_BINS,
            "rule": "equal-COUNT activity strata by rank, mirroring "
                    "glm_human_stratified_null.quintiles",
            "bin_0_is": "lowest activity",
            "bin_4_is": "highest activity",
            "why_binned_not_raw": (
                "raw log2(RNA/DNA) is a sufficient RETRIEVAL KEY for 1.2-3.5% of records (726 K562 / "
                "1291 HepG2 have a unique value; 12.3 bits of target against 15.8 needed to name one "
                "sequence). Five bins carry 2.3 bits with a largest bin of 40,987, so retrieval is "
                "impossible by BOUND rather than unlikely by argument. Free, because the bar's "
                "decision quantity is already quintile monotonicity."),
            "per_bin": ranges,
        },
        "counts": {"joined_all_folds": len(recs), "generator_folds": len(train),
                   "kept": len(kept), "dropped_non_acgt": n_dropped_n,
                   "per_bin": dict(sorted(per_bin.items()))},
        "shard": {"file": shard.name, "md5": md5(shard), "bytes": shard.stat().st_size,
                  "format": "TSV, header `bin<TAB>sequence`, LF endings, bin in 0..4, "
                            "sequence exactly 200 ACGT"},
        "source_md5": {S3_FILE: md5(data_dir / S3_FILE), S6_FILE: md5(data_dir / S6_FILE)},
        "loader_stats": st.as_dict(),
        "honest_limits": [
            "Equal-count bins are computed over folds 1-6 ONLY -- the generator's own "
            "conditioning scale. The frozen bar fits the activity-stratified null per activity "
            "quintile of folds 1-6 TOO, and that is deliberate, not leakage: the null exists to "
            "ask whether a 4-mer model conditioned on the SAME target reproduces the "
            "activity-sequence relationship, which it cannot do from a different conditioning "
            "scale. It mirrors the strong null, fit on the generator's own training folds for "
            "the reason the bar records.",
            "What keeps the readout independent is a DIFFERENT separation: the judge is the "
            "folds-7-8 oracle, which never saw folds 1-6, and the scored sequence is held out. "
            "Nothing here is fit to folds 9 or 10.",
            "CORRECTION 2026-11-22: an earlier version of this field claimed the scorer "
            "re-derives its strata on the fold it scores, and that reusing these boundaries "
            "would be fitting the readout to the training set. Both are wrong. The bar says "
            "folds 1-6, and a reader following the old text would have built a null the bar "
            "does not specify, then read the generator against it.",
            "The shard carries no fold column: every row is a generator fold by construction, so a "
            "column would only create the chance of filtering on it wrongly.",
        ],
    }
    (out_dir / manifest_name).write_text(json.dumps(man, indent=2), encoding="utf-8")

    print("-> %s  (%d bytes, md5 %s)" % (shard, shard.stat().st_size, man["shard"]["md5"]))
    print("-> %s" % (out_dir / manifest_name))
    print("per-bin: %s" % man["counts"]["per_bin"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
