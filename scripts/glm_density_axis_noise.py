"""Which noise source governs the density axis -- the masking draw, or the choice of windows?

THE ERROR THIS CORRECTS IS MY OWN, AND IT IS THE SAME ONE `glm_axis_resolution.py` EXISTS TO PREVENT,
ONE LEVEL DOWN. That script replicates each axis over its own noise source, and for the density bound
it varies the MASK seed. Then I read the resulting standard deviation (0.001632 nats at N=60) against
the model's 0.0233-nat win over the best Markov chain, concluded the margin was 14x the noise, and
called the axis adequate. Mask-seed noise is the Monte Carlo error of re-scoring THE SAME MODEL ON THE
SAME WINDOWS. Every claim the axis actually serves -- model versus chain, one eval set versus another,
the pending per-lineage check -- is governed instead by WHICH WINDOWS were drawn.

The refutation is already in this project's own ledger. Evidence row 7 called a margin of -0.0097
nats at 22 of 55 windows a TIE, and -0.0097 is about six times the mask-seed standard deviation. If
mask noise governed, that margin would have been comfortably resolvable and would have been reported
as a result. It was correctly called a tie, because window-to-window variation is the binding noise.
So the 0.0233 win is licensed by its 85-of-120 sign test, NOT by the mask standard deviation, and
quoting the latter as the axis's resolution overstates it by a wide and unknown factor.

WHAT THIS MEASURES. Per-window (best-Markov minus model) deltas on held-out windows, bootstrapped
over WINDOWS, reported beside the mask-seed noise, with each labelled by the source it varies and the
claims it does and does not license. No generation: the density axis never calls the generator, so
this is a few minutes of CPU forward passes.

IT GATES ITSELF AGAINST ITS RUNNER. The configuration is read from `glm_diffusion_learned_anything.py`
rather than restated -- full held-out set, the same t-grid, the same EPS, the same Markov orders and
seed -- so the aggregate bound and margin here must reproduce the committed artifact's. If they do
not, the per-window decomposition is not measuring the committed quantity and this script REFUSES
rather than reporting a decomposition of something else. An earlier version of this comparison was
NOT apples-to-apples: it averaged a 120-window prefix on a 20-rung grid and agreed with the committed
1.3134 to 0.0004, which looked like a reproduction and was two different estimators on different
subsets.

Read-only with respect to every frozen file. No network, no Docker, CPU.
"""

from __future__ import annotations

import json
import math
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

CKPT = ROOT / "data" / "glm_diffusion_ckpt" / "latest.pt"
COMMITTED = ROOT / "wiki" / "glm_diffusion_learned_anything_2026-12-02.json"
def out_path(n_windows: int) -> Path:
    """The artifact path CARRIES the window count.

    The sibling scripts/glm_axis_resolution.py was given this fix hours earlier and this script was
    not, so a 40-window smoke sat in the name a 1278-window run would write to -- and the window
    count is precisely what decides whether the reconcile gate can pass, so the two artifacts make
    opposite claims under one filename.
    """
    return ROOT / "wiki" / f"glm_density_axis_noise_w{n_windows}_2026-12-03.json"

# The committed artifact's own figures, for the reconcile gate. Read from the artifact, never typed.
RECONCILE_TOL_BOUND = 0.002     # nats; the bound is a mean over many rungs and should match closely
RECONCILE_TOL_MARGIN = 0.004    # nats; the margin is a difference of two such means


def bootstrap_ci(xs: list[float], n_draws: int, seed: int,
                 lo: float = 2.5, hi: float = 97.5) -> dict:
    """Percentile bootstrap over the SAMPLING UNIT, which here is the window.

    The unit is the point. Bootstrapping over mask draws would resample the Monte Carlo error of
    scoring one fixed set of windows and would report a far tighter interval that licenses nothing
    about a different set of windows.
    """
    import random
    if len(xs) < 2:
        return {"n": len(xs), "mean": xs[0] if xs else None, "ci_lo": None, "ci_hi": None,
                "note": "fewer than two units; no interval"}
    rng = random.Random(seed)
    n = len(xs)
    means = []
    for _ in range(n_draws):
        means.append(sum(xs[rng.randrange(n)] for _ in range(n)) / n)
    means.sort()
    return {
        "n": n, "n_bootstrap_draws": n_draws,
        "mean": round(statistics.mean(xs), 6),
        "sd_of_units": round(statistics.stdev(xs), 6),
        "standard_error_of_mean": round(statistics.stdev(means), 6),
        "ci_lo": round(means[int(lo / 100 * n_draws)], 6),
        "ci_hi": round(means[min(int(hi / 100 * n_draws), n_draws - 1)], 6),
        "frac_draws_above_zero": round(sum(1 for m in means if m > 0) / n_draws, 4),
    }


def sign_test_two_sided(n_pos: int, n_total: int) -> float:
    """Exact two-sided binomial sign test at p=0.5, computed in LOG space. Pure, no SciPy.

    Weaker than a bootstrap -- it discards the magnitudes -- and anti-conservative when the units are
    not independent, which cuts AGAINST significance and so cannot manufacture a result.

    LOG SPACE IS NOT A STYLE CHOICE. The direct form, math.comb(n, k) * 0.5 ** n, is exact at n=120
    and raises OverflowError at n=1278: the coefficient is a 384-digit integer and 0.5 ** 1278
    underflows to exactly 0.0, which Python will not multiply. The full-scale run died on precisely
    that, having already spent its expensive forward passes, because every test of this function used
    a sample size from the ledger (85/120, 22/55) rather than the size the call site passes -- the
    number of held-out windows.
    """
    if n_total <= 0:
        return 1.0
    if not 0 <= n_pos <= n_total:
        raise ValueError(f"n_pos {n_pos} outside 0..{n_total}")

    log_half_n = n_total * math.log(0.5)
    lg_n1 = math.lgamma(n_total + 1)

    def log_pmf(k: int) -> float:
        return lg_n1 - math.lgamma(k + 1) - math.lgamma(n_total - k + 1) + log_half_n

    obs = log_pmf(n_pos)
    # Terms at most as probable as the observed one, summed. exp() of a very negative log underflows
    # to 0.0, which is the correct contribution for a negligible tail rather than an error.
    tol = 1e-9                      # lgamma is symmetric, so exact ties land within this
    total = 0.0
    for k in range(n_total + 1):
        lk = log_pmf(k)
        if lk <= obs + tol:
            total += math.exp(lk)
    return min(1.0, total)


def per_window_markov_nll(fit_seqs: list[str], eval_seqs: list[str], order: int,
                          seed: int) -> list[float]:
    """Per-window per-base NLL of an order-k chain, using TRUE left context.

    Mirrors `glm_diffusion_learned_anything.markov_conditional_ce` exactly, except that it keeps each
    window's value instead of accumulating one total -- the aggregate is recovered by weighting on
    each window's position count, and the reconcile gate checks that it does.
    """
    from dna_decode.glm.baselines import MarkovGenerator
    m = MarkovGenerator(order=order, seed=seed).fit(fit_seqs)
    counts = m._counts
    idx = {b: i for i, b in enumerate("ACGT")}
    out = []
    for s in eval_seqs:
        s = s.upper()
        tot, n = 0.0, 0
        for i in range(order, len(s)):
            nb = idx.get(s[i])
            if nb is None:
                continue
            row = counts.get(s[i - order:i]) or [1, 1, 1, 1]
            tot += -math.log(row[nb] / sum(row))
            n += 1
        out.append(tot / n if n else float("nan"))
    return out


def main() -> int:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mask-seeds", type=int, default=5,
                    help="replicates for the MASK-noise row (the one that licenses little)")
    ap.add_argument("--bootstrap", type=int, default=2000)
    ap.add_argument("--limit-windows", type=int, default=None,
                    help="debug only; NOTE this breaks the reconcile gate by construction")
    a = ap.parse_args()

    if not CKPT.exists():
        print(f"REFUSING: no checkpoint at {CKPT}", file=sys.stderr)
        return 2
    if not COMMITTED.exists():
        print(f"REFUSING: no committed artifact at {COMMITTED}; the reconcile gate needs it",
              file=sys.stderr)
        return 2

    import torch
    import torch.nn.functional as F
    torch.set_num_threads(1)
    from dna_decode.glm.diffusion import DiffusionConfig, build_model, corrupt, encode

    # THE CONFIGURATION IS READ FROM THE RUNNER, NOT RESTATED. A restated constant is a constant
    # that can drift away from the thing it is supposed to match.
    import glm_diffusion_learned_anything as runner
    from glm_beyond_kmer import CORPUS, load_corpus_windows
    from glm_train_diffusion import split_train_eval

    cfg_src = {"EVAL_FRACTION": runner.EVAL_FRACTION, "SPLIT_SEED": runner.SPLIT_SEED,
               "N_T_GRID": runner.N_T_GRID, "EPS": runner.EPS, "SEED": runner.SEED,
               "MARKOV_ORDERS": list(runner.MARKOV_ORDERS)}
    print("config read from glm_diffusion_learned_anything.py: "
          + ", ".join(f"{k}={v}" for k, v in cfg_src.items()))

    corpus = load_corpus_windows(CORPUS)
    train, heldout = split_train_eval(corpus, runner.EVAL_FRACTION, runner.SPLIT_SEED)
    if a.limit_windows:
        heldout = heldout[: a.limit_windows]
    print(f"  corpus {len(corpus)} -> train {len(train)}, held-out {len(heldout)}")

    blob = torch.load(CKPT, map_location="cpu", weights_only=False)
    cfg = DiffusionConfig(**{k: v for k, v in blob["config"].items()
                             if k in DiffusionConfig.__dataclass_fields__})
    model = build_model(cfg)
    model.load_state_dict(blob["model"])
    model.eval()

    x0 = encode(heldout, cfg.length)
    grid = [runner.EPS + (1.0 - runner.EPS) * (i + 0.5) / runner.N_T_GRID
            for i in range(runner.N_T_GRID)]

    def per_window_bound(mask_seed: int) -> tuple[list[float], float]:
        """Each window's E_t[c(t)] contribution, plus the position-weighted aggregate.

        The aggregate is computed the runner's way -- total CE over total masked positions per rung,
        then averaged across rungs -- so the reconcile gate compares like with like. The per-window
        values average each window's own masked positions, which is the quantity a window bootstrap
        needs and is NOT the same weighting; both are reported and the gate checks the aggregate.
        """
        # Vectorised scatter. A Python loop over masked positions would run roughly
        # 1278 windows x 48 rungs x ~75 masked positions = ~4.6M iterations; index_add_ does the
        # same accumulation in C.
        w_tot_t = torch.zeros(len(heldout), dtype=torch.float64)
        w_n_t = torch.zeros(len(heldout), dtype=torch.float64)
        rung_means = []
        with torch.no_grad():
            for tv in grid:
                gg = torch.Generator().manual_seed(mask_seed)
                rung_tot, rung_n = 0.0, 0
                for i in range(0, len(x0), 256):
                    b = x0[i:i + 256]
                    xt, mask = corrupt(b, torch.full((b.shape[0],), float(tv)), generator=gg)
                    if not bool(mask.any()):
                        continue
                    ce = F.cross_entropy(model(xt)[mask], b[mask], reduction="none")
                    rung_tot += float(ce.sum())
                    rung_n += int(mask.sum())
                    # scatter each masked position's CE back to the window it came from
                    rows = torch.nonzero(mask, as_tuple=False)[:, 0] + i
                    w_tot_t.index_add_(0, rows, ce.double())
                    w_n_t.index_add_(0, rows, torch.ones_like(ce, dtype=torch.float64))
                if rung_n:
                    rung_means.append(rung_tot / rung_n)
        per_window = [float(w_tot_t[k] / w_n_t[k]) if float(w_n_t[k]) > 0 else float("nan")
                      for k in range(len(heldout))]
        return per_window, sum(rung_means) / len(rung_means)

    print("  computing per-window density bound (no generation; this is forward passes only) ...")
    model_pw, agg_bound = per_window_bound(runner.SEED)
    print(f"    aggregate bound E_t[c(t)] = {agg_bound:.4f} nats")

    # the Markov comparator, best order chosen the runner's way (on the aggregate)
    sweep = [runner.markov_conditional_ce(train, heldout, k) for k in runner.MARKOV_ORDERS]
    best = min(sweep, key=lambda r: r["per_base_nll_nats"])
    print(f"    best Markov order {best['order']} at {best['per_base_nll_nats']:.4f} nats")
    markov_pw = per_window_markov_nll(train, heldout, best["order"], runner.SEED)

    agg_margin = best["per_base_nll_nats"] - agg_bound

    # ---- RECONCILE GATE: does this reproduce the committed artifact? -----------------------
    com = json.loads(COMMITTED.read_text(encoding="utf-8"))
    com_bound = com.get("per_token_nll_upper_bound")
    com_margin = com.get("margin_nats_model_vs_best_markov")
    reconcile = {
        "committed_bound": com_bound, "this_run_bound": round(agg_bound, 6),
        "bound_delta": round(abs(agg_bound - com_bound), 6) if com_bound is not None else None,
        "committed_margin": com_margin, "this_run_margin": round(agg_margin, 6),
        "margin_delta": round(abs(agg_margin - com_margin), 6) if com_margin is not None else None,
        "tolerances": {"bound": RECONCILE_TOL_BOUND, "margin": RECONCILE_TOL_MARGIN},
    }
    reconcile["reproduces"] = bool(
        com_bound is not None and com_margin is not None
        and abs(agg_bound - com_bound) <= RECONCILE_TOL_BOUND
        and abs(agg_margin - com_margin) <= RECONCILE_TOL_MARGIN)
    print(f"    reconcile vs committed: bound {com_bound} (delta "
          f"{reconcile['bound_delta']}), margin {com_margin} (delta "
          f"{reconcile['margin_delta']}) -> "
          f"{'REPRODUCES' if reconcile['reproduces'] else 'DOES NOT REPRODUCE'}")
    if not reconcile["reproduces"] and not a.limit_windows:
        out_path(len(heldout)).write_text(json.dumps({
            "record": "glm-density-axis-noise", "date": "2026-12-03",
            "verdict": "REFUSED_DOES_NOT_REPRODUCE_THE_COMMITTED_QUANTITY",
            "reconcile": reconcile, "config_read_from_runner": cfg_src,
            "why": ("A per-window decomposition is only meaningful if the aggregate it decomposes is "
                    "the committed quantity. It is not, so this run would be a decomposition of "
                    "something else wearing the committed numbers' name."),
        }, indent=2), encoding="utf-8")
        print("REFUSED: see the artifact; not reporting a decomposition of a different quantity",
              file=sys.stderr)
        return 3

    # ---- the two noise sources, side by side, each labelled by what it licenses -------------
    deltas = [m - d for m, d in zip(markov_pw, model_pw)
              if not (m != m or d != d)]          # drop NaN windows, counted below
    n_dropped = len(markov_pw) - len(deltas)
    win = sum(1 for d in deltas if d > 0)
    window_row = bootstrap_ci(deltas, a.bootstrap, seed=runner.SEED)
    window_row["n_windows_model_better"] = win
    window_row["n_windows_dropped_nan"] = n_dropped
    window_row["sign_test_p_two_sided"] = round(sign_test_two_sided(win, len(deltas)), 8)

    print(f"  window-level: mean delta {window_row['mean']} nats, "
          f"95% CI [{window_row['ci_lo']}, {window_row['ci_hi']}], "
          f"model better on {win}/{len(deltas)}, sign-test p "
          f"{window_row['sign_test_p_two_sided']}")

    print(f"  mask-level: re-scoring the SAME windows at {a.mask_seeds} mask seeds ...")
    mask_aggs = [agg_bound] + [per_window_bound(ms)[1] for ms in range(1, a.mask_seeds)]
    mask_sd = statistics.stdev(mask_aggs) if len(mask_aggs) > 1 else None
    print(f"    mask-seed sd {mask_sd:.6f} nats over {len(mask_aggs)} seeds")

    ratio = (window_row["standard_error_of_mean"] / mask_sd) if mask_sd else None
    out = {
        "record": "glm-density-axis-noise", "date": "2026-12-03",
        "question": ("which noise source governs the density axis -- the masking draw, or the choice "
                     "of held-out windows"),
        "verdict": "WINDOW_CHOICE_GOVERNS" if (ratio or 0) > 1.0 else "MASK_DRAW_GOVERNS",
        "config_read_from_runner": cfg_src,
        "n_heldout_windows": len(heldout),
        "artifact_is_keyed_on_window_count": True,
        "aggregate_bound_nats": round(agg_bound, 6),
        "best_markov": {"order": best["order"], "per_base_nll_nats": best["per_base_nll_nats"]},
        "aggregate_margin_nats": round(agg_margin, 6),
        "reconcile": reconcile,
        "noise_sources": [
            {
                "source": "choice of held-out WINDOWS (bootstrap over windows)",
                "governs": ("model vs chain, one eval set vs another, any per-lineage or per-subset "
                            "comparison -- i.e. every claim this axis is actually used for"),
                **window_row,
            },
            {
                "source": "MASKING draw at fixed model and fixed windows",
                "sd": round(mask_sd, 6) if mask_sd else None,
                "n_replicates": len(mask_aggs),
                "values": [round(v, 6) for v in mask_aggs],
                "licenses_ONLY": ("the reproducibility of re-scoring THE SAME model on THE SAME "
                                  "windows. It says nothing about a different set of windows, so it "
                                  "must not be used as the axis's resolution for any comparison."),
                "my_error_this_corrects": (
                    "I read this standard deviation against the 0.0233-nat margin, got a factor of "
                    "14, and called the axis adequate. That is the wrong-noise-source error that "
                    "scripts/glm_axis_resolution.py exists to prevent, committed one level down in "
                    "the same session. The refutation was already in this project's ledger: "
                    "Evidence row 7 called -0.0097 nats at 22/55 a TIE, and that margin is about "
                    "six times this standard deviation."),
            },
        ],
        "standard_error_ratio_window_over_mask": round(ratio, 2) if ratio else None,
        "honest_limits": [
            "A window bootstrap treats windows as independent draws. They are 150bp windows from 18 "
            "lineages of one corpus, so they are NOT independent -- correlated windows make the "
            "interval too TIGHT, which cuts against the model, so the reported interval is "
            "optimistic rather than conservative in that respect.",
            "The sign test discards magnitudes and is anti-conservative under dependence, for the "
            "same reason; it is reported beside the bootstrap, never instead of it.",
            "The per-window bound weights each window by its OWN masked positions while the "
            "aggregate weights by total masked positions per rung. The reconcile gate checks the "
            "aggregate; the per-window weighting is the one a window bootstrap requires.",
            "One checkpoint, one corpus, one t-grid. This measures the axis as this runner "
            "configures it, not the density bound in general.",
        ],
    }
    dest = out_path(len(heldout))
    dest.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nVERDICT: {out['verdict']}")
    print(f"  window-choice standard error {window_row['standard_error_of_mean']} vs mask-draw sd "
          f"{round(mask_sd, 6) if mask_sd else None} -> ratio {out['standard_error_ratio_window_over_mask']}")
    print(f"wrote {dest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
