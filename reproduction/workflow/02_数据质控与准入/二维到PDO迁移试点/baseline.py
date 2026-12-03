"""Compare the frozen GDSC2 models with one untreated-expression proliferation baseline."""
from pathlib import Path
import sys
import hashlib
import json

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

OUT = Path(__file__).resolve().parent
QC = OUT.parent
P1 = QC / "P1修订" / "02_机制与外推"
P2 = QC / "P2修订" / "06_审稿核对"
sys.path.insert(0,str(P1))
import analyse as original


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def paired_interval(response, model, baseline, clusters):
    y = -np.asarray(response)
    i,j = np.triu_indices(len(y),1)
    take = y[i] != y[j]
    i,j = i[take],j[take]
    direction = np.sign(y[i]-y[j])
    def credit(score):
        return .5*(1+direction*np.sign(score[i]-score[j]))
    scores = np.column_stack((credit(model),credit(baseline)))
    units,codes = np.unique(clusters,return_inverse=True)
    rng = np.random.default_rng(original.SEED)
    out = []
    for sample in rng.integers(len(units),size=(original.DRAWS,len(units))):
        counts = np.bincount(sample,minlength=len(units))[codes]
        weights = counts[i]*counts[j]
        if weights.sum():
            out.append(np.average(scores,axis=0,weights=weights))
    sampled = np.asarray(out)
    delta_draws = sampled[:,0]-sampled[:,1]
    point = scores.mean(axis=0)
    lo,hi = np.quantile(delta_draws,[.025,.975])
    return dict(stocks=len(y),donors=len(units),informative_pairs=len(i),
                model_concordance=point[0],baseline_concordance=point[1],delta=point[0]-point[1],
                delta_lo95=lo,delta_hi95=hi,valid_bootstrap=len(out))


def main():
    phenofile = P1 / "逐株_亚型周期签名与药敏.csv"
    sigfile = P2 / "ranked-signatures.csv"
    reffile = P2 / "external-concordance.csv"
    timingfile = next(original.NEW.glob("07_*/82株_表达样本与取样时序.csv"))
    gmt = original.ARCH / "4_Functions/4_Fuji/h.all.v2025.1.Hs.symbols.gmt"
    lines = [l.split("\t") for l in gmt.read_text(encoding="utf-8-sig").splitlines()
             if l.startswith("HALLMARK_E2F_TARGETS\t")]
    assert len(lines)==1 and len(set(lines[0][2:])) == 200
    genes = set(lines[0][2:])
    pheno = pd.read_csv(phenofile,float_precision="round_trip")
    sig = pd.read_csv(sigfile)
    ref = pd.read_csv(reffile).set_index(["study","drug","training_set"])
    mats = original.expression(pd.read_csv(timingfile))
    results, score_rows = [], []
    for cohort,mat in mats.items():
        ranks = mat.rank(axis=0,method="average",pct=True)
        baseline_genes = ranks.index.intersection(genes)
        proliferation = ranks.loc[baseline_genes].mean(axis=0)
        for drug,group in pheno.loc[pheno.cohort.eq(cohort)].groupby("drug"):
            assert not group.stock.duplicated().any()
            group = group.copy()
            base_score = group.stock.map(proliferation)
            assert base_score.notna().all()
            # P1 used the entire E2F set for paclitaxel; independent numeric cross-check.
            if drug=="Paclitaxel":
                np.testing.assert_allclose(base_score,group.E2F,rtol=0,atol=1e-12)
            for train,sg in sig[sig.drug==drug].groupby("training_set"):
                matched = {k:ranks.index.intersection(v.gene) for k,v in sg.groupby("arm")}
                arms = {k:ranks.loc[idx,group.stock].mean(axis=0) for k,idx in matched.items()}
                score = arms["sensitive"]-arms["resistant"]
                rec = paired_interval(group.auc,score.to_numpy(),base_score.to_numpy(),
                                      group.bootstrap_id.astype(str).to_numpy())
                frozen = ref.loc[(cohort,drug,train)]
                np.testing.assert_allclose(rec["model_concordance"],frozen.concordance,rtol=0,atol=1e-12)
                eligible = min(len(s) for s in matched.values()) >=20
                assert eligible == frozen.passes_coverage
                results.append(dict(study=cohort,drug=drug,training=train,
                       eligible=eligible,baseline_mapped=len(baseline_genes),
                       mapped_sensitive=len(matched["sensitive"]),mapped_resistant=len(matched["resistant"]),**rec))
                score_rows.append(group[["cohort","drug","stock","donor_key","auc"]].assign(
                       training=train,eligible=eligible,gdsc_score=score.to_numpy(),E2F_full=base_score.to_numpy()))
    summary=pd.DataFrame(results)
    assert len(summary)==8 and summary[summary.training.eq("solid")].eligible.all()
    summary.to_csv(OUT/"迁移与增殖基线_配对差值.csv",index=False,encoding="utf-8-sig",float_format="%.12g")
    pd.concat(score_rows).to_csv(OUT/"逐株外测得分.csv",index=False,encoding="utf-8-sig",float_format="%.12g")
    paths={phenofile,sigfile,reffile,timingfile,gmt,Path(original.__file__),*original.USED}
    meta=dict(date="2026-12-03",skill="statistical-analysis",scope="探索性外测，使用冻结签名",
              baseline="MSigDB v2025.1 HALLMARK_E2F_TARGETS，未调参，高分预设为高敏",
              bootstrap=original.DRAWS,seed=original.SEED,inputs={str(p):digest(p) for p in sorted(paths)})
    (OUT/"输入指纹.json").write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding="utf-8")
    print(summary.to_string(index=False))


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()

