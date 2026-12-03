"""Sensitivity check: orient the same E2F score using GDSC2 training labels only."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr
from threadpoolctl import threadpool_limits

import benchmark as b


def cell_scores():
    screen=pd.read_csv(b.ca.SCREEN)
    bridge=pd.read_csv(b.RESULT/"GDSC2筛选编号与身份.csv")
    mat=b.training_matrix(screen[screen.DRUG_ID.isin(bridge.gdsc_id)])
    gmt=b.baseline.original.ARCH/"4_Functions/4_Fuji/h.all.v2025.1.Hs.symbols.gmt"
    genes=next(line.split("\t")[2:] for line in gmt.read_text(encoding="utf-8-sig").splitlines()
               if line.startswith("HALLMARK_E2F_TARGETS\t"))
    members=np.flatnonzero(mat.index.isin(genes))
    assert len(members)>=190
    values=mat.to_numpy()
    scores=[rankdata(values[:,j])[members].mean()/len(mat) for j in range(values.shape[1])]
    b.write(pd.DataFrame({"model_id":mat.columns,"E2F":scores,"mapped":len(members),
                          "background":len(mat)}),"2D细胞系增殖分数.csv")


def compare():
    cells=pd.read_csv(b.RESULT/"2D细胞系增殖分数.csv")
    members=pd.read_csv(b.RESULT/"训练细胞系及谱系.csv").merge(cells,on="model_id",validate="many_to_one")
    observations=pd.read_csv(b.RESULT/"逐株预测与实测.csv")
    primary=observations[(observations.method=="Ridge") & (observations.training=="solid")]
    summary=[]
    for cid,records in members[members.included_solid].groupby("cid"):
        r=spearmanr(records.E2F,-records.ln_ic50).statistic
        assert np.isfinite(r) and r!=0
        direction=np.sign(r)
        for gid,g in primary[primary.cid==cid].groupby("group_id"):
            g=g.copy()
            g.E2F*=direction
            est=b.estimate(g)
            summary.append(dict(cid=cid,drug=g.gdsc_drug.iloc[0],study=g.study.iloc[0],group_id=gid,
                           training_E2F_rho=r,baseline_direction=int(direction),**est))
    frame=pd.DataFrame(summary)
    assert len(frame)==len(primary.group_id.unique())
    b.write(frame,"主要模型_对照2D学习方向的E2F.csv")
    print("2D-trained E2F direction negative:",frame.loc[frame.baseline_direction<0,"cid"].nunique())


if __name__=="__main__":
    with threadpool_limits(limits=1):
        if "--use-scores" not in sys.argv:
            cell_scores()
        if "--scores-only" not in sys.argv:
            compare()

