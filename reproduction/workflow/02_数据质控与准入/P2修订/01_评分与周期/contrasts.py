"""Compute per-stock cycle contrasts and verify comparisons against archived paclitaxel CS."""
import itertools
from pathlib import Path
import numpy as np
import pandas as pd

from scores import OUT,ROOT,DRUGS,write


def pairs(data,state,score,col,group):
    sub=data.loc[data[col].isin([state,"G1样"]),[col,score,*group]].copy()
    if not group:
        sub["stratum"]=0
    else:
        sub["stratum"]=sub.groupby(group,sort=False).ngroup()
    sub["case"]=sub[col].eq(state)
    strata=sub.groupby("stratum",sort=False)
    counts=pd.crosstab(sub.stratum,sub.case).reindex(columns=[True,False],fill_value=0)
    counts=counts.loc[counts.min(axis=1)>0]
    if not len(counts):
        return dict(n_state=0,n_G1=0,common_strata=0,pairs=0,win=0,tie=0,loss=0,p_higher=np.nan)
    sub["rank"]=strata[score].rank(method="average")
    wins_tie_half=(sub.loc[sub.case].groupby("stratum")["rank"].sum().reindex(counts.index)
                   -counts[True]*(counts[True]+1)/2).sum()
    value_counts=sub.groupby(["stratum",score,"case"]).size().unstack(fill_value=0).reindex(columns=[True,False],fill_value=0)
    tied=int((value_counts[True]*value_counts[False]).sum())
    total=int((counts[True]*counts[False]).sum())
    higher=int(wins_tie_half-tied/2)
    return dict(n_state=int(counts[True].sum()),n_G1=int(counts[False].sum()),
        common_strata=len(counts),strata_with_5_each=int((counts.min(axis=1)>=5).sum()),pairs=total,
        win=higher,tie=tied,loss=total-higher-tied,p_higher=wins_tie_half/total)


def main():
    d=pd.read_csv(OUT/"same-barcode-scores.csv.gz",float_precision="round_trip")
    key=["library","barcode"]
    ref=d.loc[d.drug.eq("Paclitaxel"),key+["bidetected","sensitive_hits","resistant_hits"]].rename(
        columns={"bidetected":"pac_ok","sensitive_hits":"p_s","resistant_hits":"p_r"})
    ox=d.loc[d.drug.eq("Oxaliplatin"),key+["bidetected","sensitive_hits","resistant_hits"]].rename(
        columns={"bidetected":"ox_ok","sensitive_hits":"o_s","resistant_hits":"o_r"})
    d=d.merge(ref,on=key,validate="many_to_one").merge(ox,on=key,validate="many_to_one")
    out=[]
    for (drug,stock),part in d.groupby(["drug","stock"],sort=False):
        part=part.assign(q_gene=pd.qcut(part.n_genes,4,labels=False,duplicates="drop"))
        shared=part.loc[part.pac_ok & part.ox_ok]
        for phase_label,scheme,state,method in itertools.product(
                ["phase","phase_excluding_both_signatures"],
                ["drug_specific","identical_cells_and_strata","identical_cells_depth_only"],
                ["S","G2/M"],["CS","singscore"]):
            eligible=part.loc[part.bidetected] if scheme=="drug_specific" else shared
            bins={"drug_specific":["q_gene","sensitive_hits","resistant_hits"],
                 "identical_cells_and_strata":["q_gene","p_s","p_r","o_s","o_r"],
                 "identical_cells_depth_only":["q_gene"]}[scheme]
            for label,frame,group in [("all",part,[]),("bidetected",eligible,[]),("matched",eligible,bins)]:
                result=pairs(frame,state,method,phase_label,group)
                out.append(dict(drug=drug,donor=part.donor.iloc[0],stock=stock,state=state,
                    score=method,phase_labels=phase_label,scheme=scheme,stage=label,
                    total_state=int((part[phase_label]==state).sum()),total_G1=int((part[phase_label]=="G1样").sum()),
                    **result))
    c=pd.DataFrame(out)
    write(c,"stock-cycle-contrasts.csv")
    pac=c.loc[c.drug.eq("Paclitaxel")&c.score.eq("CS")&c.phase_labels.eq("phase")&
              c.scheme.eq("drug_specific")].copy()
    old=pd.read_csv(ROOT/"02_数据质控与准入/P1修订/02_机制与外推/4C_GSE303732_逐株S_G2M.csv")
    old["stage"]=old.method.map({"原算法":"all","双侧检出":"bidetected","双侧检出并匹配":"matched"})
    verify=pac.merge(old,on=["stock","state","stage"],validate="one_to_one")
    for source,previous in [("win","higher_pairs"),("tie","tied_pairs"),("loss","lower_pairs"),
                            ("n_state_x","n_state_y"),("n_G1","n_ref")]:
        assert np.array_equal(verify[source],verify[previous])
    assert len(verify)==36 and np.allclose(verify.p_higher_x,verify.p_higher_y,rtol=0,atol=1e-14)
    common=c.loc[c.scheme.eq("identical_cells_and_strata")].groupby(["donor","stock","state","phase_labels","stage"])
    assert common[["n_state","n_G1","pairs","common_strata"]].nunique().to_numpy().max()==1
    agg=c.groupby(["scheme","phase_labels","score","drug","stage"]).agg(
        contrasts=("p_higher","count"),above_half=("p_higher",lambda x:int((x>.5).sum())),
        low=("p_higher","min"),median=("p_higher","median"),high=("p_higher","max"),
        smallest_n_state=("n_state","min"),smallest_n_G1=("n_G1","min"),
        smallest_pairs=("pairs","min"),smallest_5_each=("strata_with_5_each","min")).reset_index()
    write(agg,"contrast-summary.csv")
    zero=d.groupby("drug").agg(cells=("CS","size"),cs_zero=("CS",lambda s:int((s==0).sum())),
       singscore_zero=("singscore",lambda s:int((s==0).sum())),bidetected=("bidetected","sum"),
       publishable_singscore=("publishable_singscore","sum"),
       sensitive_detected_min=("sensitive_hits","min"),resistant_detected_min=("resistant_hits","min")).reset_index()
    write(zero,"zero-and-coverage-audit.csv")


if __name__=="__main__":
    main()
