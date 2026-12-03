"""Frozen release, library gates and cell-level data sources."""
import json
import sys
from functools import lru_cache
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem

OUT = Path(__file__).resolve().parent
NEW = OUT.parent
ROOT = NEW.parent
sys.path.insert(0, str(next(NEW.glob("31_*"))))
from common import DRUGS, GATE, NCBI, SIG, batch, current_file, fingerprint, get_json, rel
from genes import map_gene, signatures

GMT = batch(28) / "sources/h.all.v2025.1.Hs.entrez.gmt"
MARKERS = batch(19) / "来源/Tirosh_细胞周期基因.txt"


def table(p, **kwargs):
    return pd.read_csv(p, encoding="utf-8-sig", keep_default_na=False, **kwargs)


@lru_cache(maxsize=1)
def releases():
    current = get_json(NEW / "current_singscore_release.json")
    repair_dir = ROOT / "ODRP修正_20261104"
    repair = get_json(repair_dir / "current_repair_release.json")
    errata = get_json(repair_dir / repair["active_eligibility_errata"])
    assert "GSE131640" in errata["overrides"] and current["method_gate"] == repair["scientific_method_gate"] == GATE
    assert not repair["allow_production_website_import"] and not current["allow_production_website_import"]
    assert all(current["files"][k]["path"].startswith(batch(32).name + "/")
               for k in ("现行表达及评分白名单.csv", "现行合格singscore.csv"))
    w = table(current_file(current, "现行表达及评分白名单.csv"))
    q = table(current_file(current, "现行合格singscore.csv"))
    w = w[w.技术.isin(["scRNA-seq", "snRNA-seq"])]
    q = q[q.技术.isin(["scRNA-seq", "snRNA-seq"])]
    assert len(w) == 94 and w.表达测量ID.is_unique and w.当前singscore资格.eq("included").all()
    assert not q.duplicated(["研究", "表达测量ID", "药物"]).any() and len(q) == 730
    counts = q.groupby(["研究","表达测量ID"]).size()
    assert all(int(row.合格评分数) == counts.loc[row.研究,row.表达测量ID] for row in w.itertuples())
    assert set(q.药物) == set(DRUGS) and np.isfinite(pd.to_numeric(q.Score)).all()
    return current, w.set_index("表达测量ID", drop=False), q


@lru_cache(maxsize=1)
def catalogue():
    return table(next(batch(31).glob("05*/其余来源/现行文库覆盖.csv"))).set_index("library")


@lru_cache(maxsize=1)
def score_table(study):
    if study == "GSE303732":
        p = batch(30) / "逐细胞药物签名.csv.gz"
        rename = {"GEX_GSM": "表达测量ID", "细胞条码": "barcode"}
    else:
        p = (current_file(releases()[0], "GSE217956逐细胞singscore.csv.gz") if study == "GSE217956"
             else ROOT / catalogue().query("study == @study").score_file.unique().item())
        rename = {}
    columns = ["研究", "药物", "Score", *list(rename or ["表达测量ID", "barcode"])]
    data = pd.read_csv(p, usecols=columns, dtype={c: "string" for c in columns if c != "Score"},
                       na_values={"Score": [""]}, keep_default_na=False, encoding="utf-8-sig").rename(columns=rename)
    assert data.研究.eq(study).all() and set(data.药物) == set(DRUGS)
    assert not data.duplicated(["表达测量ID", "barcode", "药物"]).any()
    assert not data.barcode.eq("").any() and not np.isinf(data.Score).any()
    keys = ["表达测量ID", "barcode"]
    assert data.groupby(keys, sort=False).size().eq(len(DRUGS)).all()
    return p, data.pivot(index=keys, columns="药物", values="Score").reindex(columns=list(DRUGS))


def priority(study):
    current, white, _ = releases()
    if study == "GSE217956":
        import anndata as ad
        p = current_file(current, "GSE217956_3株_来源LogNormalized.h5ad")
        state = table(next(batch(31).glob("05*/GSE217956/细胞坐标状态.csv.gz"))).set_index(["library", "barcode"])
        a = ad.read_h5ad(p)
        assert a.raw is None and not a.layers and a.uns["expression_scale"] == "GEO_provided_Seurat_LogNormalized"
        for lib, obs in a.obs.groupby("gsm_accession", observed=True):
            ix = a.obs_names.get_indexer(obs.index)
            labels = state.loc[lib].loc[obs.index]
            assert np.array_equal(ix, labels.matrix_row_0based) and labels.model.eq(obs.model_key).all()
            yield dict(study=study, library=lib, matrix=a.X[ix].tocsr(), source=rel(p), layer="X",
                       unit="作者 Seurat LogNormalized", scale="log", features=a.var_names.tolist(),
                       symbols=a.var.feature_name.tolist(), barcodes=obs.index.tolist(), model=obs.model_key.tolist(),
                       donor=labels.donor.tolist(), condition=white.loc[lib,"体外处理"], state=labels.state.tolist(),
                       state_source="第31批逐文库Scanpy Tirosh，排除八药签名", source_position_0based=ix,
                       evidence="第23批SRA独占条码/两个run核对GSM；第31批病例及周期标签核对")
        return
    from sc_priority import donor_expression
    p = batch(29) / "图谱数据/GSE303732.h5ad"
    with h5py.File(p) as f:
        obs = read_elem(f["obs"])
        var = read_elem(f["var"])
        for lib, frame in obs.groupby("gex_gsm", sort=True, observed=True):
            ix = obs.index.get_indexer(frame.index)
            x = donor_expression(f["X"], ix, int(frame.detected_features.sum()))
            assert np.array_equal(np.asarray(x.sum(axis=1)).ravel(), frame.total_corrected_umi)
            yield dict(study=study, library=lib, matrix=x, source=rel(p), layer="X",
                       unit="CellBender校正UMI", scale="counts", features=var.index.tolist(),
                       symbols=var.gene_symbol.tolist(), barcodes=frame.raw_barcode.tolist(), model=frame.model_key.tolist(),
                       donor=frame.donor_id.tolist(), condition=frame.expression_timing.tolist(),
                       state=frame.cell_cycle_state.tolist(), state_source="第20、29批冻结周期（排除奥沙利铂和紫杉醇）",
                       source_position_0based=ix, evidence="第29批GEX＋作者HTO拆分配对，逐条码定位同一供者的两株")


def libraries(study):
    if study in ("GSE217956", "GSE303732"):
        return priority(study)
    if study in ("GSE202051", "HCMI-CMDC"):
        from adapters_nuclei import iter_libraries
    else:
        from adapters_sc import iter_libraries
    return iter_libraries(study)

