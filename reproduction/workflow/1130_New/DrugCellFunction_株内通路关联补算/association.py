"""Drug-specific Hallmark means and within-stratum rank residual correlations."""
from collections import Counter
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata

from inputs import DRUGS, GMT, MARKERS, map_gene, signatures


@lru_cache(maxsize=1)
def gene_sets():
    terms = [line.split("\t") for line in GMT.read_text(encoding="utf-8-sig").splitlines() if line]
    assert len(terms) == len(set(x[0] for x in terms)) == 50
    return {name: list(dict.fromkeys(ids)) for name, _, *ids in terms}, signatures()


def mapping(features, symbols, *, baseline_axis=False):
    terms, sigs = gene_sets()
    # NCBI's frozen source ID mapping takes priority over symbol fallback.
    ids = [map_gene(str(f))[0] or ("" if baseline_axis else map_gene(str(s))[0])
           for f, s in zip(features, symbols, strict=True)]
    count = Counter(ids)
    pos = {g: i for i, g in enumerate(ids) if g and count[g] == 1}
    hits = {t: [pos[g] for g in members if g in pos] for t, members in terms.items()}
    masks, records, rr, cc = [], [], [], []
    denominators = []
    for drug_i, (drug, sides) in enumerate(sigs.items()):
        symbol_set = sides["Sensitivity"] | sides["Resistance"]
        id_set = {g for s in symbol_set if (g := map_gene(s)[0])}
        mask = np.asarray([s in symbol_set or g in id_set
                           for s, g in zip(symbols, ids, strict=True)])
        masks.append(mask)
        for j, (term, mapped) in enumerate(hits.items()):
            removed = [i for i in mapped if mask[i]]
            kept = [i for i in mapped if not mask[i]]
            if len(kept) >= 15:
                cc.extend([drug_i * len(terms) + j] * len(kept))
                rr.extend(kept)
            denominators.append(len(kept))
            records.append(dict(drug=drug, pathway=term, gmt_members=len(terms[term]),
                                mapped=len(mapped), removed=len(removed), remaining=len(kept),
                                removed_symbols="|".join(str(symbols[i]) for i in removed),
                                removed_entrez="|".join(ids[i] for i in removed),
                                retained_entrez="|".join(ids[i] for i in kept)))
    assignment = sparse.csr_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(ids), len(denominators)))
    return masks, records, np.array(denominators), assignment


def transformed(block, totals, scale):
    """Change only a temporary count chunk, using the operation order of the baseline."""
    if scale != "counts":
        return block
    x = block.astype(np.float64)
    depth = np.repeat(totals, np.diff(x.indptr))
    x.data = np.log1p(x.data * 10000 / depth)
    return x


def cycle_weights(symbols, gene_means, masks):
    """Scanpy 1.x score_genes_cell_cycle control-bin sampling, using sparse chunk means."""
    markers = MARKERS.read_text(encoding="utf-8-sig").split()
    freq = Counter(symbols)
    valid = {g: i for i, g in enumerate(symbols) if g and freq[g] == 1 and not any(m[i] for m in masks)}
    pool = sorted(valid)
    marker_sets = [[g for g in part if g in valid] for part in (markers[:43], markers[43:])]
    ctrl_size = min(map(len, marker_sets))
    if ctrl_size < 10:
        return None, f"周期标记映射不足 S={len(marker_sets[0])},G2M={len(marker_sets[1])}"
    means = pd.Series([gene_means[valid[g]] for g in pool], index=pool)
    bins = means.rank(method="min") // int(np.round(len(pool) / 24))
    weights = np.zeros((len(symbols), 2))
    for j, markers in enumerate(marker_sets):
        rng = np.random.RandomState(0)
        control = set()
        for b in np.unique(bins.loc[markers]):
            candidates = bins.index[bins == b]
            draw = candidates if len(candidates) <= ctrl_size else candidates.to_series().sample(ctrl_size, random_state=rng).index
            control.update(set(draw) - set(markers))
        if not control:
            return None, "周期参照基因缺失"
        weights[[valid[g] for g in markers], j] = 1 / len(markers)
        weights[[valid[g] for g in control], j] = -1 / len(control)
    return weights, f"文库内Tirosh/Scanpy分箱及随机种子0，排除八药签名 S={len(marker_sets[0])},G2M={len(marker_sets[1])}"


def normalized_rows(x, total, scale, n_chunk=256):
    for begin in range(0, x.shape[0], n_chunk):
        rows = slice(begin, min(begin + n_chunk, x.shape[0]))
        yield rows, transformed(x[rows], total[rows], scale)


def matrices(lib):
    x = lib["matrix"].tocsr(copy=False)
    x.sum_duplicates()
    x.eliminate_zeros()
    x.sort_indices()
    n, p = x.shape
    assert p == len(lib["features"]) == len(lib["symbols"]) and n == len(lib["barcodes"])
    assert lib["scale"] in {"counts", "log", "linear"}
    for i in range(0, x.nnz, 1_000_000):
        z = x.data[i:i+1_000_000]
        assert np.isfinite(z).all() and (z > 0).all()
    total = np.asarray(x.sum(axis=1, dtype=np.float64)).ravel()
    detect = np.diff(x.indptr)
    masks, links, denominators, assignment = mapping(lib["features"], lib["symbols"],
                                                     baseline_axis=lib["study"] == "GSE303732")
    counts = lib.get("count_matrix", x if lib["scale"] == "counts" else None)
    count_totals = np.asarray(counts.sum(axis=1, dtype=np.float64)).ravel() if counts is not None else None
    off_depth = np.full((n, len(DRUGS)), np.nan)
    off_detected = np.empty((n, len(DRUGS)), dtype=np.int32)
    for j, mask in enumerate(masks):
        off_detected[:, j] = detect - x[:, mask].getnnz(axis=1)
        if counts is not None:
            off_depth[:, j] = count_totals - np.asarray(counts[:, mask].sum(axis=1, dtype=np.float64)).ravel()
    if "off_depth" in lib:
        off_depth = np.asarray(lib["off_depth"], dtype=np.float64)
        off_detected = np.asarray(lib["off_detected"], dtype=np.int32)
        assert off_depth.shape == off_detected.shape == (n, len(DRUGS))
    path_mean = np.full((n, len(denominators)), np.nan)
    valid = denominators >= 15
    need_cycle = lib.get("state") is None
    gene_sum = np.zeros(p) if need_cycle else None
    for rows, block in normalized_rows(x, total, lib["scale"]):
        a = (block @ assignment).toarray()
        path_mean[rows, valid] = a[:, valid] / denominators[valid]
        if need_cycle:
            gene_sum += np.bincount(block.indices, weights=block.data, minlength=p)
    if need_cycle:
        weights, origin = cycle_weights(lib["symbols"], gene_sum / n, masks)
        state = np.full(n, "", dtype=object)
        if weights is not None:
            for rows, block in normalized_rows(x, total, lib["scale"]):
                s, g = (block @ weights).T
                state[rows] = np.where((s < 0) & (g < 0), "G1样", np.where(g > s, "G2/M", "S"))
            state[detect == 0] = ""
    else:
        state, origin = np.asarray(lib["state"]), lib.get("state_source", "作者周期标签")
    # Empty count libraries have undefined per-cell normalized means.
    if lib["scale"] == "counts":
        path_mean[total == 0] = np.nan
    assert (off_detected >= 0).all() and (np.isnan(off_depth) | (off_depth >= 0)).all()
    return path_mean.reshape(n, len(DRUGS), -1), off_depth, off_detected, state, origin, links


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

