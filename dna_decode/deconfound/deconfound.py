"""De-confounding primitives — measure within-group signal after population/lineage structure is removed.

Canonical, data-independent implementations promoted from the 2026-07-02 research scripts. The recurring
pattern: center BOTH the phenotype and the feature by group (clade / cell-line lineage) mean so the
between-group offset (population structure) cancels, then measure the residual association. A within-group
permutation null bounds the false-positive rate.
"""
from __future__ import annotations

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.model_selection import KFold


def r2(y_true, y_pred) -> float:
    ss_res = float(np.sum((y_true - y_pred) ** 2))
    ss_tot = float(np.sum((y_true - np.mean(y_true)) ** 2))
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0


def cv_r2(X, y, groups=None, alpha=10.0, seed=0) -> float:
    """5-fold CV r2. If groups given, leave-one-group-out; pooled out-of-fold r2."""
    pred = np.full(len(y), np.nan)
    if groups is not None:
        for g in np.unique(groups):
            te = groups == g; tr = ~te
            if tr.sum() < 5 or te.sum() < 1:
                continue
            m = Ridge(alpha=alpha).fit(X[tr], y[tr])
            pred[te] = m.predict(X[te])
    else:
        kf = KFold(n_splits=5, shuffle=True, random_state=seed)
        for tr, te in kf.split(X):
            m = Ridge(alpha=alpha).fit(X[tr], y[tr])
            pred[te] = m.predict(X[te])
    ok = ~np.isnan(pred)
    return r2(y[ok], pred[ok]) if ok.sum() > 10 else float("nan")


def within_group_r2(X, y, groups, min_n=30, alpha=10.0) -> tuple[float, int]:
    """Pooled out-of-fold r2 computed INSIDE each group (>=min_n), scored on GROUP-CENTERED RESIDUALS so the
    between-group mean (population structure) cancels from BOTH truth and prediction. Measures ONLY
    within-group explained variance — structure can't inflate it (the honest de-confounded metric)."""
    yr = np.full(len(y), np.nan)                       # group-centered truth
    pr = np.full(len(y), np.nan)                       # residual prediction
    used = 0
    for g in np.unique(groups):
        idx = np.where(groups == g)[0]
        if len(idx) < min_n:
            continue
        used += 1
        Xg, yg = X[idx], y[idx]
        kf = KFold(n_splits=5, shuffle=True, random_state=0)
        for tr, te in kf.split(Xg):
            mu = yg[tr].mean()
            m = Ridge(alpha=alpha).fit(Xg[tr], yg[tr] - mu)   # predict within-group residual
            pr[idx[te]] = m.predict(Xg[te])
            yr[idx[te]] = yg[te] - mu                          # center test truth by TRAIN mean
    ok = ~np.isnan(pr)
    if ok.sum() <= 10:
        return float("nan"), used
    ss_res = float(np.sum((yr[ok] - pr[ok]) ** 2))
    ss_tot = float(np.sum(yr[ok] ** 2))                # residual variance (already ~zero-mean)
    return (1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0), used


def cluster_from_distance(dist, k: int) -> np.ndarray:
    """Average-linkage hierarchical clusters (K groups) from a square distance matrix (e.g. SNP distances)."""
    D = np.asarray(dist.values if hasattr(dist, "values") else dist, dtype=float)
    D = (D + D.T) / 2.0
    np.fill_diagonal(D, 0.0)
    Z = linkage(squareform(D, checks=False), method="average")
    return fcluster(Z, t=k, criterion="maxclust")


def group_centered_spearman(y, x, groups):
    """De-confounded CONTINUOUS association: residualize both y and x by group mean, then Spearman.
    Returns (rho, y_resid, x_resid)."""
    yr, xr = y.copy(), x.copy()
    for g in np.unique(groups):
        m = groups == g
        if m.sum() > 1:
            yr[m] = y[m] - np.nanmean(y[m]); xr[m] = x[m] - np.nanmean(x[m])
    return spearmanr(xr, yr)[0], yr, xr


def group_centered_association(y, x, groups):
    """NaN-aware de-confounded association. Returns (global_rho, within_group_rho, n_used)."""
    ok = ~np.isnan(y) & ~np.isnan(x)
    y, x, grp = y[ok], x[ok], groups[ok]
    yr, xr = y.copy(), x.copy()
    for g in np.unique(grp):
        m = grp == g
        if m.sum() > 1:
            yr[m] = y[m] - np.nanmean(y[m]); xr[m] = x[m] - np.nanmean(x[m])
    gl = spearmanr(x, y)[0]
    return (float(gl) if not np.isnan(gl) else 0.0), \
           (float(spearmanr(xr, yr)[0]) if ok.sum() > 20 else float("nan")), int(ok.sum())


def group_centered_biomarker_t(y, g, groups, min_both=4) -> dict:
    """De-confounded SINGLE-GENE (binary carrier) attribution: does the biomarker separate the phenotype
    WITHIN groups (not just because the carrier concentrates in a phenotype-extreme group)? Center y by group,
    compare carrier vs non-carrier. Returns within_group t + per-group carrier-minus-noncarrier delta."""
    yr = y.copy()
    for g_ in np.unique(groups):
        m = groups == g_
        if m.sum() > 1:
            yr[m] = y[m] - np.nanmean(y[m])
    mr, wr = yr[g == 1], yr[g == 0]
    se = np.sqrt(mr.std() ** 2 / max(len(mr), 1) + wr.std() ** 2 / max(len(wr), 1))
    t_within = float((mr.mean() - wr.mean()) / se) if se > 0 else 0.0
    per = {}
    for g_ in np.unique(groups):
        m = groups == g_; gm = g[m]; ym = y[m]
        if (gm == 1).sum() >= min_both and (gm == 0).sum() >= min_both:
            per[str(g_)] = round(float(ym[gm == 1].mean() - ym[gm == 0].mean()), 2)
    return {"within_lineage_t": round(t_within, 2), "per_lineage_delta_lfc": per}


def univariate_top(y, G, genes, n=12):
    """Top |t| binary features (mutant vs WT) associated with a continuous phenotype. G = units x features."""
    ts = np.zeros(G.shape[1])
    for j in range(G.shape[1]):
        g = G[:, j]
        mut, wt = y[g == 1], y[g == 0]
        if len(mut) < 5 or len(wt) < 5:
            continue
        se = np.sqrt(mut.std() ** 2 / len(mut) + wt.std() ** 2 / len(wt))
        ts[j] = (mut.mean() - wt.mean()) / se if se > 0 else 0
    order = np.argsort(np.abs(ts))[::-1][:n]
    return [(genes[j], round(float(ts[j]), 2)) for j in order]


def permutation_null(y, x_resid, groups, n=200):
    """Within-group label-permutation null for a group-centered Spearman: shuffle y INSIDE each group,
    re-center, correlate against the fixed residualized feature x_resid. Returns the array of null rhos."""
    out = []
    for s in range(n):
        yp = y.copy(); rng = np.random.default_rng(s)
        for g in np.unique(groups):
            i = np.where(groups == g)[0]; v = yp[i].copy(); rng.shuffle(v); yp[i] = v
        ypr = yp.copy()
        for g in np.unique(groups):
            m = groups == g
            if m.sum() > 1:
                ypr[m] = yp[m] - np.nanmean(yp[m])
        out.append(spearmanr(x_resid, ypr)[0])
    return np.array(out)

def covariate_adjusted_spearman(y, x, z) -> dict:
    """Partial Spearman of x against y, ADJUSTED FOR A CONTINUOUS COVARIATE z.

    Every other de-confounder in this module centers by a CATEGORICAL `groups` mean (clade /
    lineage). That cannot adjust for a graded covariate such as GC content, which is the standing
    confound on this project's regulatory-activity readouts: a predictor can track GC, GC can track
    activity, and the raw correlation then reports the confound rather than the predictor. So this
    is the continuous sibling, kept in the same module so there is ONE owner of "residualize, then
    correlate" rather than a second implementation that can drift from it.

    Method: rank-transform y, x and z, least-squares-remove rank(z) from BOTH rank(y) and rank(x),
    then Pearson-correlate the residuals -- the standard partial Spearman. Removing z from only one
    side would leave the covariate's variance in the other and understate the adjustment.

    **NEVER report `partial` alone, which is why this returns a dict and not a float.** A partial
    that collapses is uninterpretable without knowing how strong the confound was: `raw` near
    `partial` means z explained nothing, while a large `y_vs_z` with `partial` near zero means the
    raw number WAS the confound. A bare scalar hides which of those happened -- the same failure
    this repo's own F8 rule names for a pooled aggregate quoted without its spread.

    Degenerate inputs REFUSE rather than return a plausible number: fewer than 3 finite triples, or
    a constant x, y or residual, yields nan with `status` naming the cause. A constant z is NOT
    degenerate -- it carries no information, so the adjustment is correctly the identity and
    `partial` equals `raw`.
    """
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    z = np.asarray(z, dtype=float)
    if z.ndim == 1:
        z = z.reshape(-1, 1)
    if z.ndim != 2:
        raise ValueError("covariate_adjusted_spearman: z must be 1-D or 2-D, got ndim=%d" % z.ndim)
    if not (len(y) == len(x) == len(z)):
        raise ValueError("covariate_adjusted_spearman: y, x, z must be the same length, got %d/%d/%d"
                         % (len(y), len(x), len(z)))
    # `.all(axis=1)` is load-bearing: once z is 2-D, a bare `& np.isfinite(z)` BROADCASTS
    # (n,) against (n,1) into an (n,n) mask, so `n = ok.sum()` would silently become n squared.
    ok = np.isfinite(y) & np.isfinite(x) & np.isfinite(z).all(axis=1)
    n = int(ok.sum())
    out = {"n": n, "n_covariates": int(z.shape[1]), "raw": float("nan"), "partial": float("nan"),
           "y_vs_z": None, "x_vs_z": None,
           "y_vs_z_multiple_r": float("nan"), "x_vs_z_multiple_r": float("nan"), "status": "ok"}
    if n < 3:
        out["status"] = "refused:too-few-finite-triples"
        return out
    y, x, z = y[ok], x[ok], z[ok, :]
    for name, v in (("y", y), ("x", x)):
        if np.ptp(v) == 0:
            out["status"] = "refused:constant-%s" % name
            return out

    def _ranks(v):
        order = np.argsort(np.argsort(v, kind="mergesort"), kind="mergesort").astype(float)
        # average ties so a heavily-tied covariate cannot get an arbitrary ordering imposed on it
        _, inv, counts = np.unique(v, return_inverse=True, return_counts=True)
        if counts.max() > 1:
            sums = np.zeros(len(counts))
            np.add.at(sums, inv, order)
            order = (sums / counts)[inv]
        return order

    ry, rx = _ranks(y), _ranks(x)
    out["raw"] = float(np.corrcoef(ry, rx)[0, 1])
    live = [j for j in range(z.shape[1]) if np.ptp(z[:, j]) > 0]
    if not live:
        # every covariate is constant: no information, so the adjustment is the identity.
        out["partial"] = out["raw"]
        out["status"] = "ok:constant-covariate-adjustment-is-identity"
        return out
    rz = np.column_stack([_ranks(z[:, j]) for j in live])
    A = np.column_stack([rz, np.ones(len(rz))])

    def _resid(v):
        beta, *_ = np.linalg.lstsq(A, v, rcond=None)
        return v - A @ beta

    ey, ex = _resid(ry), _resid(rx)
    # MULTIPLE R, not a signed correlation: a block has no sign. For a single covariate the signed
    # value is also reported, because there it is meaningful and the sign carries the direction.
    def _mult_r(v, e):
        vt = float(np.sum((v - v.mean()) ** 2))
        return float(np.sqrt(max(0.0, 1.0 - float(np.sum(e ** 2)) / vt))) if vt > 0 else float("nan")

    out["y_vs_z_multiple_r"] = _mult_r(ry, ey)
    out["x_vs_z_multiple_r"] = _mult_r(rx, ex)
    if z.shape[1] == 1:
        out["y_vs_z"] = float(np.corrcoef(ry, rz[:, 0])[0, 1])
        out["x_vs_z"] = float(np.corrcoef(rx, rz[:, 0])[0, 1])
    if np.ptp(ey) == 0 or np.ptp(ex) == 0:
        out["status"] = "refused:covariate-explains-a-side-completely"
        return out
    out["partial"] = float(np.corrcoef(ey, ex)[0, 1])
    return out
