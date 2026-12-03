"""Audit published within-group associations independently of associate.py."""
import os
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import csv
import gzip
import hashlib
import itertools
import json
import re
import sqlite3
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, rankdata, spearmanr

OUT = Path(__file__).resolve().parent
PROJECT = OUT.parents[2]
NEW = PROJECT / "1130_New"
GROUP_KEY = ["study", "drug", "arm", "rna_condition"]


def read(path):
    return pd.read_csv(path, keep_default_na=False, dtype={"hours": str})


def conn(path):
    return sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)


def gene_groups(path):
    """A group's complete adjustment family can span several gzip chunks."""
    carry = None
    for part in pd.read_csv(path, chunksize=55_000, keep_default_na=False,
                            dtype={"feature": str, "symbol": str}):
        combined = pd.concat([carry, part], ignore_index=True) if carry is not None else part
        last = combined.group_id.iat[-1]
        for key, group in combined[combined.group_id != last].groupby("group_id", sort=False):
            yield key, group.reset_index(drop=True)
        carry = combined[combined.group_id == last]
    if carry is not None:
        yield carry.group_id.iat[0], carry.reset_index(drop=True)


def symbol_dictionary():
    path = next(NEW.glob("09*/来源/*gene_info.gz"))
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return {r["Symbol"]: r["GeneID"] for r in csv.DictReader(f, delimiter="\t")}


def id_map(db, study, dictionary):
    """Exact source Entrez first, then exact reference symbol; keep ambiguous IDs visible."""
    ids = {}
    for feature, symbol, entrez in db.execute(
        "select feature,symbol,entrez from gene where study=?", (study,)
    ):
        if study == "GSE103990" and re.fullmatch(r"ENSG\d+_.+", feature):
            symbol = feature.partition("_")[-1]
        assigned = str(entrez or dictionary.get(symbol, ""))
        if assigned.isdigit():
            ids[feature] = assigned
    return ids


def independent_hallmarks(db, study, mapping, gmt):
    # Match the published summation order: a roundoff-level change can split
    # exactly tied pathway scores and alter donor Spearman ranks.
    records = db.execute("select feature,display_values from gene where study=? order by feature", (study,))
    by_id = {}
    for feature, data in records:
        if feature in mapping:
            by_id.setdefault(mapping[feature], []).append(np.frombuffer(data, "<f8"))
    rank_frame = pd.DataFrame.from_dict(
        {gene: np.median(vectors, axis=0) if len(vectors) > 1 else vectors[0]
         for gene, vectors in by_id.items()}, orient="index"
    ).rank(axis=0, method="average", na_option="keep")
    pct = (rank_frame - 1).divide(rank_frame.count() - 1, axis=1)
    scores = {}
    for name, genes in gmt.items():
        sub = pct.loc[pct.index.intersection(genes)]
        arr = np.ascontiguousarray(sub.to_numpy())
        vals = np.nansum(arr, axis=0) / np.isfinite(arr).sum(axis=0)
        vals[np.isfinite(arr).sum(axis=0)<10] = np.nan
        scores[name] = vals
    return scores


@lru_cache(maxsize=1024)
def null_distribution(x_pattern, y_pattern):
    n = len(x_pattern)
    y = np.asarray(y_pattern)
    if n <= 8:
        matrix = np.asarray(list(itertools.permutations(y)))
    else:
        matrix = y[np.argsort(np.random.default_rng(20360719+n).random((49999, n)), axis=1)]
    x = np.asarray(x_pattern) - np.mean(x_pattern)
    matrix = matrix - y.mean()
    return np.sort(np.abs((matrix @ x) / np.sqrt(np.sum(x*x) * np.sum(matrix[0]**2))))


def source_correlation(vec, slots, donors, y):
    by_model = np.asarray([np.median(vec[ix]) for ix in slots])
    x = np.asarray([np.median(by_model[ix]) for ix in donors])
    result = spearmanr(x, y)
    rho = float(result.statistic)
    if len(y) > 11:
        return rho, float(result.pvalue)
    null = null_distribution(tuple(np.sort(rankdata(x))), tuple(np.sort(rankdata(y))))
    pad = int(len(y) > 8)
    return rho, (len(null) - null.searchsorted(abs(rho)-1e-12) + pad)/(len(null)+pad)


def check_family(group, original, field):
    assert group.feature.is_unique, (original.name, field)
    assert len(group) == original[field+"_tested"]
    expected = false_discovery_control(group.p.to_numpy(), method="bh")
    assert int((group.q_BH < .05).sum()) == original[field+"_q05"]
    diff = float(np.max(np.abs(expected-group.q_BH)))
    assert diff < 2e-9, (original.name, field, diff)
    return diff


def main():
    groups = read(OUT/"groups.csv").set_index("group_id", verify_integrity=True)
    assert not groups.duplicated(GROUP_KEY).any()
    models = read(OUT/"model-endpoints.csv")
    assert not models.duplicated(GROUP_KEY + ["model"]).any()
    qs = read(OUT/"hallmark-associations.csv")
    gates = read(PROJECT / "05_论文与图表/05_P0修订候选稿/offline/download/timing-arms.csv")
    timing = {(r.source_pair, r.arm, r.rna_record_id): (r.timing_level, r.admitted_timing_and_protocol)
              for r in gates.itertuples() if r.precision_bulk_protocol_pass == 1}
    arms = read(PROJECT/"02_数据质控与准入/v1.1执行/04/02逐臂与矩阵实连.csv")
    arm_lookup = {}
    for r in arms[arms.protocol_precheck == 1].itertuples():
        study, drug = json.loads(r.source_drug_key)
        key = (study, drug, r.arm, r.RNA_condition, r.model)
        arm_lookup.setdefault(key, []).append(r)
    raw_path = next(NEW.glob("26*/*.sqlite"))
    expr_path = next(NEW.glob("31*/03*/*.sqlite"))
    rawdb = conn(raw_path)
    db = conn(expr_path)
    original = {i:(source, val, endpoint) for i,source,val,endpoint in rawdb.execute(
        "select 原记录行,来源株药键,实测数值,终点 from 实测原始记录")}
    independent_samples = {(study, gsm, model, condition):idx for study,gsm,model,condition,idx
                           in db.execute("select study,gsm,model,condition,sample_index from sample")}
    with next(NEW.glob("28*/sources/*.gmt")).open(encoding="utf-8") as handle:
        gmt = {r[0]:set(r[2:]) for r in csv.reader(handle, delimiter="\t")}
    assert len(gmt) == 50
    dictionary = symbol_dictionary()
    audits, used_rows, used_rna = [], set(), set()
    all_groups = set()
    by_key = models.groupby(GROUP_KEY, sort=False)
    for study in groups.study.unique():
        hall = independent_hallmarks(db, study, id_map(db, study, dictionary), gmt)
        for gid, genes in gene_groups(OUT/(study.replace(" ","_")+"-genes.csv.gz")):
            assert gid not in all_groups
            all_groups.add(gid)
            g = groups.loc[gid]
            assert g.study == study
            model = by_key.get_group(tuple(g[k] for k in GROUP_KEY)).sort_values("model")
            paths = qs[qs.group_id == gid]
            max_bh = max(check_family(genes, g, "gene"), check_family(paths, g, "hallmark"))
            slots, y_model, donor_ids, gate_flags, levels = [], [], [], [], set()
            for r in model.itertuples():
                rows = arm_lookup[tuple(getattr(r,k) for k in GROUP_KEY+["model"])]
                rna_ids = r.rna_ids.split(";")
                source_rows = [int(i) for i in str(r.source_rows).split("|")]
                assert set(source_rows) == {int(i) for arm in rows for i in str(arm.source_rows).split("|")}
                assert {arm.RNA_ID for arm in rows} == set(rna_ids)
                assert {arm.known_donor for arm in rows} == {r.donor}
                assert {(str(arm.hours), arm.dose_scope, arm.material, arm.endpoint)
                        for arm in rows} == {(str(g.hours),g.dose_scope,g.material,g.endpoint)}
                assert all("低" in arm.direction and "敏感" in arm.direction for arm in rows)
                for arm in rows:
                    lev, flag = timing[(arm.source_pair, arm.arm, arm.RNA_ID)]
                    levels.add(lev)
                    gate_flags.append(flag)
                vals = [original[row] for row in source_rows]
                assert {tuple(json.loads(v[0])) for v in vals} == {(study, r.model, g.drug)}
                assert {v[2] for v in vals} == {g.endpoint}
                response = -float(np.median([v[1] for v in vals]))
                assert np.isclose(response, r.negative_median_endpoint, rtol=1e-12, atol=1e-12)
                used_rows.update(source_rows)
                used_rna.update((study,id,r.model,g.rna_condition) for id in rna_ids)
                slots.append([independent_samples[(study,id,r.model,g.rna_condition)] for id in rna_ids])
                y_model.append(response)
                donor_ids.append(r.donor)
            donors = [np.flatnonzero(np.asarray(donor_ids) == d) for d in sorted(set(donor_ids))]
            y = np.array([np.median(np.asarray(y_model)[ix]) for ix in donors])
            assert len(donors) == g.donors and len(model) == g.models
            assert "|".join(sorted(levels)) == g.timing
            # Include a leading and two fixed nonleading genes, and every pathway.
            picked = sorted(set([int(genes.p.idxmin()), len(genes)//2, len(genes)-1]))
            checking = []
            for row in genes.iloc[picked].itertuples():
                blob = db.execute("select display_values from gene where study=? and feature=?",
                                  (study,row.feature)).fetchone()[0]
                checking.append((row,np.frombuffer(blob, "<f8")))
            checking.extend((row,hall[row.feature]) for row in paths.itertuples())
            rho_delta, p_delta = [], []
            for row, vec in checking:
                rho, p = source_correlation(vec,slots,donors,y)
                rho_delta.append(abs(rho-row.rho_sensitivity))
                p_delta.append(abs(p-row.p))
            if max(rho_delta) >= 2e-9 or max(p_delta) >= 2e-9:
                raise AssertionError((gid,[(r.feature,rd,pd) for (r,_),rd,pd in
                    zip(checking,rho_delta,p_delta) if rd>=2e-9 or pd>=2e-9]))
            audits.append(dict(group_id=gid,study=study,material=g.material,models=len(model),
                donors=len(donors),gene_BH=len(genes),hallmark_BH=len(paths),source_tested_genes=len(picked),
                source_tested_hallmarks=len(paths),max_abs_BH_error=max_bh,max_abs_rho_error=max(rho_delta),
                max_abs_p_error=max(p_delta),admitted_timing_arms=sum(gate_flags)))
        print("checked",study,flush=True)
    assert all_groups == set(groups.index)
    detail = pd.DataFrame(audits)
    detail.to_csv(OUT/"native-verification-groups.csv",index=False,encoding="utf-8-sig")
    result = dict(status="pass",groups=len(detail),model_group_memberships=int(detail.models.sum()),
        unique_raw_record_integers=len(used_rows),unique_expression_sample_keys=len(used_rna),
        groups_below_8_donors=int((detail.donors<8).sum()),timing_eligible_arms=int(detail.admitted_timing_arms.sum()),
        gene_q_values_checked=int(detail.gene_BH.sum()),hallmark_q_values_checked=int(detail.hallmark_BH.sum()),
        genes_recomputed_from_source=int(detail.source_tested_genes.sum()),
        hallmarks_recomputed_from_source=int(detail.source_tested_hallmarks.sum()),
        max_abs_BH_error=float(detail.max_abs_BH_error.max()),max_abs_p_error=float(detail.max_abs_p_error.max()),
        max_abs_rho_error=float(detail.max_abs_rho_error.max()),source_databases=[
            str(raw_path.relative_to(PROJECT)),str(expr_path.relative_to(PROJECT))],
        methods="独立连接整数原记录、研究/药物/株、实验臂、RNA ID、条件和已知供者；每组完整基因/Hallmark家族用SciPy重新BH。每组选择最小p基因、中位序位和末位基因，由SQLite重取表达；50个Hallmark在各研究中从映射后全背景排序重新构建。")
    (OUT/"native-verification.json").write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(result,ensure_ascii=False),flush=True)


if __name__ == "__main__":
    main()
