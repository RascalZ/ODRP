import numpy as np
from scipy.stats import rankdata

NEAR = 0.05


def design(depth, detected, cycle, finite):
    covs = {"off_depth": depth, "off_detected": detected, "cycle": cycle}
    eligible, reasons = [], []
    observed = {}
    for name, values in covs.items():
        present = (values != "") if name == "cycle" else np.isfinite(values)
        observed[name] = present
        if np.unique(values[finite & present]).size < 2:
            reasons.append(name + ("_missing" if not (finite & present).any() else "_constant"))
        else:
            eligible.append(name)
    keep = finite.copy()
    for name in eligible:
        keep &= observed[name]
    accepted = []
    cols = [np.ones(keep.sum())]
    for name in eligible:
        v = covs[name][keep]
        if len(np.unique(v)) < 2:
            reasons.append(name + "_constant_in_complete_cases")
            continue
        candidates = ([(v == c).astype(float) for c in sorted(set(v))[1:]] if name == "cycle" else [rankdata(v)])
        added = False
        for col in candidates:
            trial = np.column_stack([*cols, col])
            if np.linalg.matrix_rank(trial) == trial.shape[1]:
                cols.append(col)
                added = True
            else:
                reasons.append(name + "_collinear")
        if added:
            accepted.append(name)
    return keep, np.column_stack(cols), accepted, ",".join(reasons)


def corr_matrix(x, y):
    x0 = x - x.mean()
    y0 = y - y.mean(axis=0)
    denom = np.linalg.norm(x0) * np.linalg.norm(y0, axis=0)
    out = np.full(y.shape[1], np.nan)
    np.divide(x0 @ y0, denom, out=out, where=denom > 0)
    return np.clip(out, -1., 1.)


def correlations(score, pathway, depth, detected, cycle, links, library_allowed):
    """Finite pathway support is identical across retained terms for this matrix."""
    finite_y = np.isfinite(pathway)
    good = np.array([row["remaining"] >= 15 for row in links])
    complete_expr = finite_y[:, good].all(axis=1) if good.any() else np.zeros(len(score), bool)
    if good.any():
        assert np.all(finite_y[:, good] == complete_expr[:, None])
    finite = np.isfinite(score) & complete_expr
    n = int(finite.sum())
    raw, adj = np.full(len(links), np.nan), np.full(len(links), np.nan)
    keep, C, terms, reasons = design(depth, detected, cycle, finite)
    eligible_adj = terms and len(C) - C.shape[1] >= 2
    if n >= 3 and good.any() and np.ptp(score[finite]) > 0:
        raw[good] = corr_matrix(rankdata(score[finite]), rankdata(pathway[finite][:, good], axis=0))
        if eligible_adj:
            z = rankdata(np.column_stack((score[keep], pathway[keep][:, good])), axis=0)
            res = z - C @ np.linalg.lstsq(C, z, rcond=None)[0]
            if res[:, 0].std() > 1e-10:
                adj[good] = np.where(res[:, 1:].std(axis=0) > 1e-10, corr_matrix(res[:, 0], res[:, 1:]), np.nan)
    for j, link in enumerate(links):
        raw_reason = ("library_drug_not_released" if not library_allowed else "fewer_than_15_genes" if not good[j]
                      else "fewer_than_3_pairs" if n < 3 else "constant_score_or_pathway" if not np.isfinite(raw[j]) else "estimated")
        status = (raw_reason if raw_reason != "estimated" else "no_variable_covariates" if not terms
                  else "insufficient_residual_df" if not eligible_adj else "constant_residual" if not np.isfinite(adj[j])
                  else "full" if len(terms) == 3 else "partial")
        yield {k: link[k] for k in ("drug", "pathway", "mapped", "removed", "remaining")} | dict(
            n_total=len(score), n_score=int(np.isfinite(score).sum()), n_raw=n if good[j] else 0,
            n_adjusted=int(keep.sum()) if terms and good[j] else 0, rho=raw[j], partial_rank_r=adj[j],
            raw_status=raw_reason, adjusted_status=status, covariates=",".join(terms),
            covariate_limitations=reasons, design_rank=C.shape[1] if terms else 0)


def covariate_info(name, x, finite, fitted, limitations):
    available = (x != "") if name == "cycle" else np.isfinite(x)
    n = int((available & finite).sum())
    levels = len(np.unique(x[available & finite]))
    reasons = [r.removeprefix(name+"_") for r in limitations.split(",") if r.startswith(name+"_")]
    state = "used" if name in fitted else "not_used"
    return {name+"_n_present":n, name+"_n_distinct":levels, name+"_status":";".join([state,*reasons])}


def estimate(score, paths, depth, detected, cycle, links, allowed):
    # Batch only pathways with identical finite masks. The estimator and average-rank convention
    # are the frozen implementation. Compare common-support and adjusted ranks on the same cells.
    groups = {}
    for j, link in enumerate(links):
        valid = np.isfinite(paths[:, j]) & (link["remaining"] >= 15)
        groups.setdefault((link["remaining"] >= 15, valid.tobytes()), []).append(j)
    rows = [None] * len(links)
    for (mapped, _), cols in groups.items():
        y = paths[:, cols]
        links_group = [links[i] for i in cols]
        stats = correlations(score, y, depth, detected, cycle, links_group, allowed)
        finite = np.isfinite(score) & np.isfinite(y[:, 0]) & mapped
        keep, C, terms, reasons = design(depth, detected, cycle, finite)
        comparable = bool(terms) and keep.sum() >= 3 and keep.sum() - C.shape[1] >= 2
        common = (corr_matrix(rankdata(score[keep]), rankdata(y[keep], axis=0))
                  if comparable else np.full(len(cols), np.nan))
        covariates = {}
        for name, x in (("off_depth", depth), ("off_detected", detected), ("cycle", cycle)):
            covariates.update(covariate_info(name, x, finite, terms, reasons))
        for i, j, row in zip(cols, range(len(cols)), stats, strict=True):
            raw = common[j]
            adj = row["partial_rank_r"]
            both = bool(np.isfinite(raw) and np.isfinite(adj))
            status = row["adjusted_status"]
            rows[i] = row | covariates | dict(
                frozen_adjusted_status=status,
                adjusted_status="partial" if status == "full" and "_collinear" in reasons else status,
                gmt_members=links[i]["gmt_members"], n_common_support=int(keep.sum()) if comparable else 0,
                rho_raw_common=raw, rho_adjusted_common=adj, comparable_coefficients=both,
                adjustment_delta=adj-raw if both else np.nan,
                sign_flip=bool(raw*adj < 0) if both else None,
                near_zero_raw=bool(abs(raw) <= NEAR) if both else None,
                near_zero_adjusted=bool(abs(adj) <= NEAR) if both else None,
                moved_to_near_zero=bool(abs(raw) > NEAR and abs(adj) <= NEAR) if both else None,
                near_zero_band=NEAR, residual_df=int(keep.sum()-C.shape[1]) if terms else None)
    return rows
