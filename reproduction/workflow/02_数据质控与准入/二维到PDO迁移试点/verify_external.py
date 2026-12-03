"""Reconstruct every published regression prediction from exported genes and coefficients."""
import json
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
import benchmark as b


def main():
    result=b.RESULT
    pts=pd.read_csv(result/"逐株预测与实测.csv",float_precision="round_trip")
    coef=pd.read_csv(result/"正则化系数.csv")
    fits=pd.read_csv(result/"正则化训练与内部选参.csv").set_index(["cid","training","method"])
    arms=pd.read_csv(result/"签名基因.csv")
    frozen=pd.read_csv(b.P2/"ranked-signatures.csv")
    labels=pd.read_csv(result/"GDSC2筛选编号与身份.csv").set_index("gdsc_id").gdsc_name
    controls=arms[arms.gdsc_id.map(labels).isin(frozen.drug.unique())].copy()
    controls["drug"]=controls.gdsc_id.map(labels)
    aligned=frozen.merge(controls,left_on=["drug","training_set","arm","gene"],
                         right_on=["drug","training","arm","gene"],validate="one_to_one")
    assert len(aligned)==len(frozen)==len(controls)==200
    np.testing.assert_allclose(aligned.train_rho,aligned.r,atol=1e-10,rtol=0)
    e=pd.read_csv(b.ca.NATIVE/"model-endpoints.csv",keep_default_na=False)
    mat,_=b.test_matrices(e)
    # Recover the GDSC gene symbol universe without loading training response values.
    sym=pd.read_csv(b.ca.SOURCE/"GDSC_passports_tpm.csv.gz",skiprows=[1,2,3,4],usecols=["Unnamed: 1"])
    sym=sym["Unnamed: 1"].dropna().str.upper()
    common=set(sym[~sym.duplicated(keep=False)])
    for m in mat.values():
        common.intersection_update(m.index)
    # Mirrored measured-feature check, including genes wholly missing across GDSC.
    score_meta=pd.read_csv(result/"2D细胞系增殖分数.csv")
    missing=set()
    use=["Unnamed: 1",*score_meta.model_id]
    for part in pd.read_csv(b.ca.SOURCE/"GDSC_passports_tpm.csv.gz",skiprows=[1,2,3,4],usecols=use,chunksize=500):
        missing.update(part.loc[part[use[1:]].isna().all(axis=1),"Unnamed: 1"].dropna().str.upper())
    common=sorted(common-missing)
    assert len(common)==fits.common_universe.iloc[0]
    ranks={k:m.loc[common].rank(axis=0,pct=True) for k,m in mat.items()}
    maximum=0.; num=0
    for key,records in coef.groupby(["cid","training","method"]):
        p=pts[(pts.cid==key[0])&(pts.training==key[1])&(pts.method==key[2])]
        f=fits.loc[key]
        for study,g in p.groupby("study"):
            x=ranks[study].loc[records.gene,g.model].to_numpy().T
            z=(x.astype(float)-records.feature_mean.to_numpy())/records.feature_scale.to_numpy()
            pred=(z@records.coef.to_numpy()+f.intercept)*f.target_sd+f.target_mean
            maximum=max(maximum,float(np.max(np.abs(pred-g.prediction.to_numpy()))))
            num+=len(g)
    assert maximum<1e-7 and num==len(pts[pts.method.ne("Rank50")])
    out=dict(frozen_signature_gene_rows=len(aligned),all_exported_scores=len(pts),
             independently_reconstructed_regression_scores=num,max_absolute_score_error=maximum,
             common_expression_genes=len(common),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (result/"逐株预测独立复核.json").write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding="utf-8")
    print(out)


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()

