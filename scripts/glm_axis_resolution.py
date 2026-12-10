"""Step 8: measure what each eval axis can RESOLVE, by replicating each over its own noise source.

WHY THIS INSTRUMENT EXISTS, AND WHY IT IS WORTH MORE THAN THE AXES IT MEASURES. Two verdicts were
withheld on 2026-12-02/03 for resolution failures that only became visible after the fact:

  - The infill ladder produced a clean monotone rise which turned out to be its own k-mer counting;
    matching the counts removed the rise and left an instrument at 1.29 observations per 4-mer cell,
    where natural-vs-natural (0.93) and uniform-vs-natural (0.98) are nearly equidistant.
  - The temperature sweep reported two of five settings as indistinguishable from the default when the
    floor-to-uniform span was only 0.15 of the reference's own seed spread -- so "indistinguishable"
    was the instrument talking, not the model.

Both were caught by chasing a number that disagreed with another number. That is luck, not method.
This script asks the question up front: for each axis, how large must a difference be before the axis
can see it?

THE DESIGN POINT THAT MATTERS, and it is not what the plan assumed. The plan asked for all three axes
replicated "across generation seeds" with a standard deviation each. Two of the three do vary with the
generation seed. The DENSITY BOUND does not: `E_t[c(t)]` is the model's cross-entropy on held-out
windows at a dense grid of masking fractions, and it never calls the generator at all -- its randomness
is the MASKING draw (`scripts/glm_diffusion_learned_anything.py` seeds exactly one
`torch.Generator()` for that). Replicate it over generation seeds and it returns the identical number
every time, reporting a standard deviation of zero, which reads as a perfectly precise axis. That is
the flattering direction, so this script replicates each axis over its OWN noise source, names that
source in the artifact beside every standard deviation, and DEMONSTRATES the degenerate case rather
than merely warning about it.

NEVER POOLED. A single pooled "measurement error" across three axes denominated in different units
(AUROC, L1 distance, nats) is meaningless, and pooling would hide exactly the asymmetry this script
exists to surface.

Read-only with respect to every frozen file. No network, no Docker, CPU.
"""

from __future__ import annotations

import json
import re
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from dna_decode.glm.kmer import BASES, freq, l1, position  # noqa: E402

CKPT = ROOT / "data" / "glm_diffusion_ckpt" / "latest.pt"
SCORER = ROOT / "scripts" / "glm_diffusion_first_score.py"
PREREG = ROOT / "wiki" / "glm_eval_axis_preregistration_v2_2026-12-02.json"
def out_path(n: int) -> Path:
    """The artifact path CARRIES N, deliberately.

    A resolution is a function of N -- that is this script's entire subject -- so a fixed path lets a
    run at one N silently overwrite a run at another, which is the shared-key overwrite trap applied
    to the one variable that changes the answer. The first N=60 run was clobber-bound by the N=120
    re-run before this existed.
    """
    return ROOT / "wiki" / f"glm_axis_resolution_n{n}_2026-12-03.json"

K = 4
STEPS = 256                 # the pre-registration's best rung; held fixed, this is not a sweep
DECLARED_SEEDS = 5          # the script REFUSES to report a resolution from fewer than this
EPS, N_T_GRID = 1e-3, 20    # the density bound's t grid, matching the committed instrument


def _vocab(k: int) -> list[str]:
    import itertools
    return ["".join(t) for t in itertools.product(BASES, repeat=k)]


def _sd(xs) -> float | None:
    """Sample standard deviation, or None below two observations. Never a silent 0.0."""
    return statistics.stdev(xs) if len(xs) > 1 else None


def _mark_derived(ax: dict, derived_from: str) -> dict:
    """Flag an axis that is another axis rescaled by a constant, so it is not read as corroboration.

    position = (observed - floor) / (uniform - floor), with the floor and the anchor each estimated
    ONCE for the whole run. So across generation seeds only the numerator moves, and position_sd is
    exactly l1_sd divided by the span -- measured: 0.014517 / 0.127664 = 0.11371, the reported
    position_sd to five decimals. It carries no information the L1 row does not, and the floor's and
    anchor's own sampling noise is omitted from it entirely, so the TRUE spread is LARGER than shown.
    """
    ax["is_derived_not_independent"] = True
    ax["derived_from"] = derived_from
    ax["do_not_read_as_corroboration"] = (
        f"This is {derived_from} divided by a span estimated once, so across generation seeds only "
        "the numerator varies and its spread is the other axis's spread rescaled by a constant. It "
        "is not a second measurement. The floor's and the anchor's own sampling noise is NOT "
        "propagated into it, so the true spread is LARGER than the value reported here.")
    return ax


def summarise(name: str, values: list[float], noise_source: str, lower_is_better: bool,
              scope: str = "comparisons that vary exactly this noise source") -> dict:
    """One axis's resolution. `noise_source` is REQUIRED because it is the whole point.

    A standard deviation is meaningless without the question "over what?", and this project has
    already seen an axis whose variation over the WRONG source is exactly zero.

    `scope` EXISTS BECAUSE THE GENERIC WORDING MISLED ME ON THIS SCRIPT'S OWN OUTPUT. The density
    row varies the MASK seed, so its spread is the error of re-scoring the same model on the same
    windows -- and I read that spread as the axis's resolution against a model-versus-chain margin,
    which is governed instead by WHICH WINDOWS were drawn. A resolution is only a resolution for
    comparisons that vary the same thing the replicates varied, and now every row has to say which.
    See scripts/glm_density_axis_noise.py for the window-level measurement.
    """
    sd = _sd(values)
    mean = statistics.mean(values) if values else None
    return {
        "axis": name,
        "noise_source": noise_source,
        "lower_is_better": lower_is_better,
        "n_replicates": len(values),
        "values": [round(v, 6) for v in values],
        "mean": round(mean, 6) if mean is not None else None,
        "sd": round(sd, 6) if sd is not None else None,
        "min": round(min(values), 6) if values else None,
        "max": round(max(values), 6) if values else None,
        "observed_range": round(max(values) - min(values), 6) if len(values) > 1 else None,
        "smallest_resolvable_difference": (
            "a difference must exceed roughly this axis's own replicate spread to be readable; "
            "below it, two conditions are indistinguishable BY THIS INSTRUMENT, which is not the "
            "same as having no effect -- AND IT IS READABLE ONLY FOR COMPARISONS THAT VARY THE "
            f"SAME THING THIS ROW VARIED, namely: {noise_source}"),
        "resolution_scope": scope,
    }


DIFFUSION_CANDIDATE = "diffusion-masked-150bp"   # the row this axis is ABOUT
FEATURE_MODE = "both"                            # the mode the reading rule is written against


def select_diffusion_row(art: dict, candidate: str = DIFFUSION_CANDIDATE,
                         mode: str = FEATURE_MODE) -> dict:
    """Pick the ONE row this axis is about, and REFUSE rather than guess.

    THE SCORER ARTIFACT CARRIES SIX ROWS -- three candidates (markov-k3, uniform, the diffusion
    model) crossed with two feature modes -- and the FIRST row whose feature_mode is "both" is
    `markov-k3`, the NULL. An earlier version of this function returned the first mode match, which
    would have reported the null's distinguishability for every generation seed: a value that barely
    moves across seeds, reads as a precise axis, and is not the quantity being named. Requiring the
    candidate as well as the mode, and refusing on absence or ambiguity, is the whole fix.
    """
    rows = art.get("rows")
    if not isinstance(rows, list) or not rows:
        raise KeyError("scorer artifact has no `rows` list")
    hits = [r for r in rows
            if r.get("candidate") == candidate and r.get("feature_mode") == mode]
    if not hits:
        seen = sorted({(r.get("candidate"), r.get("feature_mode")) for r in rows})
        raise KeyError(f"no row for candidate={candidate!r} mode={mode!r}; artifact has {seen}")
    if len(hits) > 1:
        raise KeyError(f"{len(hits)} rows match candidate={candidate!r} mode={mode!r}; "
                       "ambiguous, refusing to pick one")
    return hits[0]


def check_null_reproduction(art: dict) -> None:
    """The gate that licenses placing one run's number beside another's. Now actually checked.

    This was cited as the reason the scorer's sample-size refusal is a contract rather than a defect,
    and it was never verified here. The sibling step sweep read the key `null_reproduced` while the
    scorer writes `null_reproduction`, so its own version of this check ran zero times on every
    committed artifact.
    """
    repro = art.get("null_reproduction")
    if not repro:
        raise KeyError("scorer artifact carries no `null_reproduction` block, so the cross-run "
                       "comparison it licenses cannot be checked")
    bad = {m: r for m, r in repro.items() if not r.get("reproduces")}
    if bad:
        raise KeyError(f"the Markov null did not reproduce in mode(s) {sorted(bad)}; "
                       "this run is not comparable to the committed rows")


def score_distinguishability(seqs: list[str], tag: str, keep_dir: Path) -> dict:
    """Invoke the COMMITTED scorer. A failure is NEVER a silent drop, and the artifact is KEPT.

    The smoke-runner lesson in CLAUDE.md is explicit: a `try/except Exception` that swallowed a
    variant's failure produced result tables silently missing a third of their rows. So a scorer
    failure returns an INDETERMINATE row carrying the exit code and stderr tail.

    ARTIFACTS ARE KEPT rather than written to a TemporaryDirectory. They used to be deleted with the
    temp dir, which meant a mis-parse could not be audited or repaired after a run -- and a mis-parse
    is exactly what this function had.
    """
    keep_dir.mkdir(parents=True, exist_ok=True)
    spath, opath = keep_dir / f"samples_{tag}.txt", keep_dir / f"score_{tag}.json"
    spath.write_text("\n".join(seqs) + "\n", encoding="utf-8")
    proc = subprocess.run(
        [sys.executable, str(SCORER), "--samples", str(spath), "--out", str(opath)],
        cwd=str(ROOT), capture_output=True, text=True,
    )
    if not opath.exists():
        return {"status": f"INDETERMINATE_SCORER_PRODUCED_NO_ARTIFACT_exit_{proc.returncode}",
                "stderr_tail": proc.stderr[-600:], "artifact": None}
    art = json.loads(opath.read_text(encoding="utf-8"))
    try:
        check_null_reproduction(art)
        row = select_diffusion_row(art)
    except KeyError as e:
        return {"status": f"INDETERMINATE_{type(e).__name__}", "reason": str(e),
                "artifact": str(opath)}
    d = row.get("distinguishability_auroc_LOWER_IS_BETTER")
    if d is None:
        return {"status": "INDETERMINATE_ROW_CARRIES_NO_AUROC", "artifact": str(opath)}
    return {"status": "ok", "distinguishability_both": float(d),
            "candidate": row.get("candidate"), "markov_null": row.get("markov_null_distinguishability"),
            "scorer_verdict": row.get("verdict"), "artifact": str(opath)}


def main() -> int:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", type=int, default=60, help="sequences per generation replicate")
    ap.add_argument("--steps", type=int, default=STEPS)
    ap.add_argument("--k", type=int, default=K)
    ap.add_argument("--seeds", type=int, default=DECLARED_SEEDS)
    ap.add_argument("--max-minutes", type=float, default=40.0)
    ap.add_argument("--no-distinguishability", action="store_true",
                    help="skip the scorer subprocess; the axis is then reported as NOT MEASURED, "
                         "never as absent")
    a = ap.parse_args()

    if a.seeds < 2:
        print(f"REFUSING: --seeds {a.seeds} cannot yield a spread; a resolution needs >= 2 "
              f"replicates and this script declares {DECLARED_SEEDS}", file=sys.stderr)
        return 2
    for pth, what in ((PREREG, "pre-registration"), (CKPT, "checkpoint")):
        if not pth.exists():
            print(f"REFUSING: no {what} at {pth}", file=sys.stderr)
            return 2
    # READ the pre-registration rather than merely confirming it exists. An existence check on a
    # record of predictions verifies nothing about whether this run is on the same scale as them.
    prereg = json.loads(PREREG.read_text(encoding="utf-8"))

    import torch
    import torch.nn.functional as F
    torch.set_num_threads(1)
    from dna_decode.glm.diffusion import DiffusionConfig, build_model, corrupt, encode, sample
    from glm_beyond_kmer import CORPUS, load_corpus_windows
    from glm_train_diffusion import split_train_eval

    corpus = load_corpus_windows(CORPUS)
    _, heldout = split_train_eval(corpus, 0.02, 0)
    blob = torch.load(CKPT, map_location="cpu", weights_only=False)
    cfg = DiffusionConfig(**{k: v for k, v in blob["config"].items()
                             if k in DiffusionConfig.__dataclass_fields__})
    model = build_model(cfg)
    model.load_state_dict(blob["model"])
    model.eval()

    vocab = _vocab(a.k)
    if len(heldout) < a.n * 2:
        print(f"REFUSING: need {a.n * 2} held-out windows, have {len(heldout)}", file=sys.stderr)
        return 2
    half_a, half_b = heldout[: a.n], heldout[a.n : a.n * 2]
    nat = freq(half_a + half_b, a.k)
    floor = l1(freq(half_a, a.k), freq(half_b, a.k), vocab)
    import random
    rng = random.Random(0)
    L = len(heldout[0])
    unif_l1 = l1(freq(["".join(rng.choice(BASES) for _ in range(L)) for _ in range(a.n)], a.k),
                 nat, vocab)
    print(f"k={a.k} N={a.n} steps={a.steps} seeds={a.seeds}")
    print(f"  floor {floor:.4f}   uniform anchor {unif_l1:.4f}   span {unif_l1 - floor:.4f}")

    # Is this run on the pre-registration's SCALE? Compared, not assumed. The prereg's own text
    # warns that a multiple of the noise floor is specific to both k and the natural set it was
    # computed against, so a matching N does not make two positions comparable -- a matching floor
    # and anchor would. Reported either way; this never gates the run.
    pre_k = ((prereg.get("WHAT_WAS_WRONG") or {}).get("measured_model_free") or {}).get(f"k{a.k}")
    scale_match = None
    if pre_k:
        pf, pu = pre_k.get("floor_median"), pre_k.get("uniform")
        if pf is not None and pu is not None:
            d_f, d_u = abs(floor - pf), abs(unif_l1 - pu)
            scale_match = {
                "prereg_floor": pf, "this_run_floor": round(floor, 6), "floor_delta": round(d_f, 6),
                "prereg_uniform": pu, "this_run_uniform": round(unif_l1, 6),
                "uniform_delta": round(d_u, 6),
                "same_scale": bool(d_f < 0.01 and d_u < 0.01),
                "why_it_matters": (
                    "A position is denominated in THIS run's floor-to-uniform span. Where the floor "
                    "or the anchor differs from the pre-registered one, the positions are not on the "
                    "same scale and must not be compared to the pre-registered values -- the "
                    "pre-registration says so itself. Matching N does NOT establish this; matching "
                    "the natural set does."),
            }
            print(f"  prereg k={a.k} scale: floor {pf} vs {floor:.4f} (delta {d_f:.4f}), "
                  f"uniform {pu} vs {unif_l1:.4f} (delta {d_u:.4f}) -> "
                  f"{'SAME scale' if scale_match['same_scale'] else 'DIFFERENT scale, positions NOT comparable'}")

    # ---- timed projection on ONE replicate, before committing to the rest -------------------
    t0 = time.time()
    first = sample(model, a.n, cfg, steps=a.steps, seed=0)
    gen_secs = time.time() - t0
    dist_secs = 0.0
    if not a.no_distinguishability:
        t1 = time.time()
        keep_dir = ROOT / "wiki" / f".axis_resolution_scores_n{a.n}"
        first_dist = score_distinguishability(first, "probe", keep_dir)
        dist_secs = time.time() - t1
        print(f"  scorer probe: {first_dist.get('status')} in {dist_secs:.1f}s")
    projected = (gen_secs + dist_secs) * a.seeds / 60.0
    print(f"  timed one replicate: {gen_secs:.1f}s generate + {dist_secs:.1f}s score -> "
          f"{a.seeds} replicates = {projected:.1f} min projected")
    if projected > a.max_minutes:
        print(f"REFUSING: projection {projected:.1f} min exceeds --max-minutes {a.max_minutes}. "
              f"Lower --n/--seeds/--steps or raise the budget deliberately.", file=sys.stderr)
        return 4

    # ---- AXES 1 and 2: generation seed is the noise source ----------------------------------
    kmer_vals, kmer_pos, dist_vals, dist_rows = [], [], [], []
    for s in range(a.seeds):
        gen = first if s == 0 else sample(model, a.n, cfg, steps=a.steps, seed=s)
        raw = l1(freq(gen, a.k), nat, vocab)
        kmer_vals.append(raw)
        p = position(raw, floor, unif_l1)
        if p is not None:
            kmer_pos.append(p)
        if not a.no_distinguishability:
            row = first_dist if s == 0 else score_distinguishability(gen, f"s{s}", keep_dir)
            row["seed"] = s
            dist_rows.append(row)
            if row.get("status") == "ok":
                dist_vals.append(row["distinguishability_both"])
        print(f"    seed {s}: kmer_l1={raw:.4f}"
              + (f"  distinguishability={dist_vals[-1]:.4f}" if dist_vals and
                 dist_rows and dist_rows[-1].get("status") == "ok" else ""))

    # ---- AXIS 3: the MASK seed is the noise source. The generation seed is NOT. --------------
    x0 = encode(half_a + half_b, cfg.length)
    grid = [EPS + (1.0 - EPS) * (i + 0.5) / N_T_GRID for i in range(N_T_GRID)]

    def density_bound(mask_seed: int) -> float:
        rows = []
        with torch.no_grad():
            for tv in grid:
                tot, n = 0.0, 0
                gg = torch.Generator().manual_seed(mask_seed)
                for i in range(0, len(x0), 256):
                    b = x0[i:i + 256]
                    xt, mask = corrupt(b, torch.full((b.shape[0],), float(tv)), generator=gg)
                    if not bool(mask.any()):
                        continue
                    tot += float(F.cross_entropy(model(xt)[mask], b[mask], reduction="sum"))
                    n += int(mask.sum())
                if n:
                    rows.append(tot / n)
        return sum(rows) / len(rows)

    dens_vals = [density_bound(ms) for ms in range(a.seeds)]
    print(f"    density bound over {a.seeds} MASK seeds: "
          + ", ".join(f"{v:.4f}" for v in dens_vals))

    # ---- the degeneracy demonstration: the WRONG noise source for axis 3 ---------------------
    # Two generation seeds, identical mask seed. The bound cannot move, because generation is not an
    # input to it. Shown rather than asserted, so the artifact carries the evidence for the design.
    wrong_source = [density_bound(0), density_bound(0)]
    wrong_sd = _sd(wrong_source)

    axes = [
        summarise("kmer_l1_vs_natural", kmer_vals, "generation seed (sample(seed=...))", True),
        _mark_derived(
            summarise("kmer_position_floor_to_uniform", kmer_pos,
                      "generation seed (sample(seed=...))", True),
            derived_from="kmer_l1_vs_natural"),
        summarise("density_bound_E_t_c_t_nats", dens_vals,
                  "MASK seed (corrupt generator) -- NOT the generation seed", True,
                  scope=("ONLY the reproducibility of re-scoring THE SAME model on THE SAME "
                         "windows. It does NOT license a model-vs-chain or eval-set-vs-eval-set "
                         "comparison -- those are governed by WHICH WINDOWS were drawn, measured "
                         "separately in scripts/glm_density_axis_noise.py. Reading this spread as "
                         "the axis's resolution overstates it: the 0.0233-nat Markov margin is 14x "
                         "this sd but its window-level interval spans zero at 40 windows.")),
    ]
    if a.no_distinguishability:
        axes.insert(0, {"axis": "distinguishability_both", "status": "NOT_MEASURED_BY_REQUEST",
                        "note": "--no-distinguishability was passed; the axis is unmeasured, "
                                "which is not the same as having no spread"})
    else:
        ax = summarise("distinguishability_both", dist_vals,
                       "generation seed (sample(seed=...))", True)
        ax["scorer_rows"] = dist_rows
        ax["n_indeterminate"] = sum(1 for r in dist_rows if r.get("status") != "ok")
        # The scorer REFUSES a sample size other than the one its null-reproduction gate was
        # calibrated on, which is a contract rather than a defect: that gate is what licenses
        # cross-run comparison. Extract the required size and name the remedy, so a reader is not
        # left to re-derive it from a stderr tail.
        want = None
        for r in dist_rows:
            m = re.search(r"expected (\d+) sequences, found (\d+)", r.get("stderr_tail") or "")
            if m:
                want = int(m.group(1))
                break
        if want is not None and want != a.n:
            ax["remedy"] = (
                f"the committed scorer requires exactly {want} sequences and REFUSES other sizes "
                f"(its null-reproduction gate is calibrated at that size and is what licenses "
                f"cross-run comparison); this run passed --n {a.n}. Re-run with --n {want}. Do NOT "
                f"relax the scorer: a sample scored against calibrations built for a different size "
                f"is not comparable to anything.")
            ax["scorer_required_n"] = want
        axes.insert(0, ax)

    underpowered = [ax["axis"] for ax in axes
                    if ax.get("n_replicates", 0) < a.seeds and "status" not in ax]
    out = {
        "record": "glm-axis-resolution",
        "date": "2026-12-03",
        "question": "for each eval axis, how large must a difference be before the axis can see it",
        "declared_seeds": a.seeds, "k": a.k, "n_per_replicate": a.n, "steps": a.steps,
        "artifact_is_keyed_on_n": True,
        "prereg_scale_comparison": scale_match,
        "verdict": ("RESOLUTION_MEASURED" if not underpowered
                    else "INCOMPLETE_FEWER_REPLICATES_THAN_DECLARED: " + ", ".join(underpowered)),
        "floor_l1": round(floor, 6), "uniform_anchor_l1": round(unif_l1, 6),
        "floor_to_uniform_span": round(unif_l1 - floor, 6),
        "axes": axes,
        "standard_deviations_are_never_pooled": (
            "Each axis is replicated over ITS OWN noise source and carries its own standard "
            "deviation, named beside it. The three are denominated in different units (AUROC, L1 "
            "distance, nats), so a single pooled measurement error would be meaningless and would "
            "hide the asymmetry this script exists to surface."),
        "wrong_noise_source_demonstration": {
            "what_was_done": "the density bound computed twice at the SAME mask seed, which is what "
                             "replicating it across GENERATION seeds amounts to",
            "values": [round(v, 6) for v in wrong_source],
            "sd": round(wrong_sd, 6) if wrong_sd is not None else None,
            "why_it_matters": (
                "The plan asked for all three axes replicated across generation seeds. The density "
                "bound never calls the generator -- it is the model's cross-entropy on held-out "
                "windows at a grid of masking fractions -- so that replication returns an identical "
                "number and a standard deviation of zero. Zero reads as a perfectly precise axis, "
                "which is the flattering direction. Hence the per-axis noise sources above."),
        },
        "honest_limits": [
            "A replicate spread is a lower bound on what the axis cannot see, not a confidence "
            "interval. It captures seed-to-seed variation at a FIXED N, step count and eval set; "
            "changing any of those changes the resolution, as the infill ladder demonstrated when "
            "equalising its counts collapsed its budget to 7 positions per window.",
            "One step count and one N. Resolution is a function of both and this measures a point.",
            "Standard deviation over a handful of replicates is itself poorly estimated. The "
            "observed range is reported beside it and is the more conservative read.",
            "The distinguishability axis routes through a separate committed scorer, so its spread "
            "includes that scorer's own variation, which is not separable here.",
        ],
    }
    dest = out_path(a.n)
    dest.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nVERDICT: {out['verdict']}")
    for ax in axes:
        if "status" in ax and "n_replicates" not in ax:
            print(f"  {ax['axis']:<34} {ax['status']}")
            continue
        sd = ax["sd"]
        print(f"  {ax['axis']:<34} mean {ax['mean']}  sd {sd}  range {ax['observed_range']}"
              f"   [over {ax['noise_source']}]")
    print(f"  wrong-source control: density bound sd over a FIXED mask seed = {wrong_sd}")
    print(f"wrote {dest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
