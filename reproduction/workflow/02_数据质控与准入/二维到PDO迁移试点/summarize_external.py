"""Summarize the external benchmarks, preserving assay, donor, and compound denominators."""
from pathlib import Path
from itertools import permutations, islice

from figure_external import draw as plot_figure
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from statsmodels.stats.multitest import multipletests

OUT=Path(__file__).resolve().parent/"多药外测"
PRIMARY="Ridge"


def save(df,name):
    df.to_csv(OUT/name,index=False,float_format="%.12g",encoding="utf-8-sig")


def summarize_group(g):
    return dict(groups=len(g),drugs=g.cid.nunique(),median_c=g.concordance.median(),
                median_base=g.baseline.median(),median_delta=g.delta.median(),
                drug_equal_median_delta=g.groupby("cid").delta.median().median(),
                n_delta_positive=(g.delta>1e-10).sum(),n_both=((g.delta>1e-10)&(g.concordance>.5+1e-10)).sum(),
                n_delta_ci_lo_positive=(g.delta_lo>1e-10).sum(),
                n_delta_ci_hi_negative=(g.delta_hi< -1e-10).sum())


def summarize_by(df,keys):
    return pd.DataFrame([dict(zip(keys, key if isinstance(key,tuple) else [key]))|summarize_group(g)
                   for key,g in df.groupby(keys)])


def concordance(y,score):
    i,j=np.triu_indices(len(y),1)
    keep=y[i]!=y[j]
    i,j=i[keep],j[keep]
    return .5*(1+np.mean(np.sign(y[i]-y[j])*np.sign(score[i]-score[j])))


def discrimination_p(g):
    # Exchange independent donor outcomes. This tests non-random ranking, not E2F superiority.
    d=g.groupby("donor")[["prediction","measured_sensitivity"]].median()
    y=d.measured_sensitivity.to_numpy()
    x=d.prediction.to_numpy()
    n=len(d)
    i,j=np.triu_indices(n,1)
    signs=np.sign(x[i]-x[j])
    observed=np.dot(np.sign(y[i]-y[j]),signs)
    exact=n<=8
    if exact:
        it=permutations(range(n))
    else:
        rng=np.random.default_rng(20261203)
        it=(rng.permutation(n) for _ in range(19999))
    tail=total=0
    while batch:=list(islice(it,250)):
        shuffled=y[np.asarray(batch)]
        stat=np.sign(shuffled[:,i]-shuffled[:,j])@signs
        tail+=int(np.sum(stat>=observed))
        total+=len(batch)
    p=(tail+int(not exact))/(total+int(not exact))
    return p,total


def main():
    tab=pd.read_csv(OUT/"逐药逐队列外测.csv")
    pts=pd.read_csv(OUT/"逐株预测与实测.csv")
    audit=pd.read_csv(OUT/"147组药物纳排.csv")
    tab=tab.merge(audit[["group_id","药理类别"]],on="group_id",validate="many_to_one")
    # Verify the stock estimate independently and additionally give each donor equal weight.
    drows=[]
    for key,g in pts.groupby(["group_id","training","method"]):
        r=tab[(tab.group_id==key[0])&(tab.training==key[1])&(tab.method==key[2])].iloc[0]
        def cidx(t,col):
            return concordance(t.measured_sensitivity.to_numpy(),t[col].to_numpy())
        assert abs(cidx(g,"prediction")-r.concordance)<1e-10 and abs(cidx(g,"E2F")-r.baseline)<1e-10
        d=g.groupby("donor")[["prediction","measured_sensitivity","E2F"]].median()
        dc,db=cidx(d,"prediction"),cidx(d,"E2F")
        drows.append(dict(group_id=key[0],training=key[1],method=key[2],donor_c=dc,donor_base=db,donor_delta=dc-db))
    tab=tab.merge(pd.DataFrame(drows),on=["group_id","training","method"],validate="one_to_one")
    save(tab,"外测与供者等权复核.csv")
    ok=tab[tab.eligible]
    # Compare training lineages on exactly the same stocks with paired cluster draws.
    population_rows=[]
    for (gid,method),g in pts.groupby(["group_id","method"]):
        ix=["model","donor","measured_sensitivity"]
        pop=g.pivot(index=ix,columns="training",values="prediction").reset_index()
        i,j=np.triu_indices(len(pop),1)
        y=pop.measured_sensitivity.to_numpy()
        i,j=i[y[i]!=y[j]],j[y[i]!=y[j]]
        xs,xa=pop.solid.to_numpy(),pop["all"].to_numpy()
        difference=.5*np.sign(y[i]-y[j])*(np.sign(xs[i]-xs[j])-np.sign(xa[i]-xa[j]))
        units,codes=np.unique(pop.donor,return_inverse=True)
        draws=np.random.default_rng(20261203).integers(len(units),size=(2000,len(units)))
        w=np.stack([np.bincount(s,minlength=len(units)) for s in draws])[:,codes]
        w=w[:,i]*w[:,j]
        valid=w.sum(axis=1)>0
        lo,hi=np.quantile((w[valid]@difference)/w[valid].sum(axis=1),[.025,.975])
        row=tab[(tab.group_id==gid)&(tab.method==method)].set_index("training")
        np.testing.assert_allclose(difference.mean(),row.at["solid","concordance"]-row.at["all","concordance"],atol=1e-10)
        population_rows.append(dict(group_id=gid,drug=row.at["solid","drug"],study=row.at["solid","study"],
                                    method=method,both_eligible=g.eligible.all(),solid_minus_all=difference.mean(),
                                    lo=lo,hi=hi))
    save(pd.DataFrame(population_rows),"同株配对_实体瘤训练减全谱系.csv")
    arms=pd.read_csv(OUT/"签名基因.csv")
    overlap=[]
    for cid,g in arms.groupby("cid"):
        first=g[g.training=="all"]
        other=g[g.training=="solid"]
        same=len(first.merge(other,on=["gene","arm"],validate="one_to_one"))
        any_side=len(set(first.gene)&set(other.gene))
        overlap.append(dict(cid=cid,drug=tab[tab.cid==cid].drug.iloc[0],same_arm=same,
                            shared_either_arm=any_side,switched_arm=any_side-same,replaced_fraction=1-same/50))
    save(pd.DataFrame(overlap),"训练谱系变化_签名重叠.csv")
    save(summarize_by(ok,["training","method"]),"模型与训练谱系汇总.csv")
    same=tab.groupby("group_id").eligible.all()
    save(summarize_by(ok[ok.group_id.isin(same[same].index)],["training","method"]),"六模型共同合格组比较.csv")
    primary=ok[(ok.method==PRIMARY)&(ok.training=="solid")]
    save(summarize_by(primary,["药理类别"]),"主要模型_按药理类别.csv")
    save(summarize_by(primary,["study","material","药理类别"]),"主要模型_研究内药理类别.csv")
    save(summarize_by(primary,["study","material"]),"主要模型_逐队列.csv")
    rows=[]
    for (cid,name),g in primary.groupby(["cid","drug"]):
        rows.append(dict(cid=cid,drug=name,pharm_class=g["药理类别"].iloc[0],studies=len(g),
                         min_c=g.concordance.min(),min_delta=g.delta.min(),median_delta=g.delta.median(),
                         studies_above_baseline=(g.delta>1e-10).sum(),
                         studies_above_chance_and_baseline=((g.delta>1e-10)&(g.concordance>.5+1e-10)).sum(),
                         studies_interval_above_baseline=(g.delta_lo>1e-10).sum(),
                         min_donor_delta=g.donor_delta.min(),cohorts=" | ".join(g.study)))
    rep=pd.DataFrame(rows).sort_values(["studies","min_delta"],ascending=False)
    save(rep,"主要模型_跨研究重复情况.csv")
    repeat_ids=rep.loc[rep.studies.ge(2),"cid"]
    repeat_pts=pts[(pts.method==PRIMARY)&(pts.training=="solid")&pts.cid.isin(repeat_ids)]
    tests=[]
    for (cid,drug,study),g in repeat_pts.groupby(["cid","gdsc_drug","study"]):
        p,count=discrimination_p(g)
        tests.append(dict(cid=cid,drug=drug,study=study,p=p,permutations=count))
    tests=pd.DataFrame(tests)
    repeat_p=tests.groupby(["cid","drug"]).p.apply(lambda s:min(1.,(len(s)-1)*s.nsmallest(2).iloc[-1]))
    repeat_p=repeat_p.rename("p_at_least_two").reset_index()
    repeat_p["p_holm_drugs"]=multipletests(repeat_p.p_at_least_two,method="holm")[1]
    save(tests.merge(repeat_p,on=["cid","drug"]),"主要模型_跨研究随机排序检验.csv")
    plot_figure()
    print(summarize_by(ok,["training","method"]).to_string(index=False))
    print(rep[rep.studies>=2].to_string(index=False))
    print(summarize_by(primary,["药理类别"]).to_string(index=False))


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()

