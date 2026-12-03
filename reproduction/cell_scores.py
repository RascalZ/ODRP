import numpy as np
import pandas as pd


def es(ranks2,n):
    v=np.sort(ranks2)
    m=len(v)
    j=np.arange(1,m+1)
    positive=(2*n*j-m*v).max()
    negative=(m*v-2*n*(j-1)).max()
    return (positive if positive>negative else -negative)/(2*m*n)


def single(ascending_min,n):
    m=len(ascending_min)
    return (2*ascending_min.sum()-m*(m+1))/(2*m*(n-m))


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
