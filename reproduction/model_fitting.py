"""Frozen GDSC2 estimator and external evaluation routines."""
import warnings
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import ElasticNet, Ridge
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

SEED = 20261203
NFEATURES = 512
MODELS = {"Ridge": (.1,1.,10.), "ElasticNet": (.015,.05,.15)}
BOOT = 2000


def select_features(x, count=NFEATURES):
    if count == x.shape[1]:
        return np.arange(count)
    variance=x.var(axis=0,dtype=np.float64)
    top=np.argsort(-variance,kind="stable")[:count]
    assert variance[top[-1]]>0
    return top


def fit_scaled(method, penalty, x, y):
    if method=="Ridge":
        model=Ridge(alpha=penalty*len(y),solver="cholesky")
    else:
        model=ElasticNet(alpha=penalty,l1_ratio=.5,max_iter=10000,tol=1e-4)
    with warnings.catch_warnings():
        warnings.simplefilter("error",ConvergenceWarning)
        model.fit(x,y)
    return model


def regularized(x,y,patients,feature_count=NFEATURES,methods=MODELS):
    # Every learned transform is fit afresh inside the training fold.
    weights={method:np.zeros(len(grid)) for method,grid in methods.items()}
    folds=GroupKFold(n_splits=5,shuffle=True,random_state=SEED)
    for train,valid in folds.split(x,y,groups=patients):
        xt=x[train]
        top=select_features(xt,feature_count)
        scale=StandardScaler().fit(xt[:,top])
        xt=scale.transform(xt[:,top]).astype(float)
        xv=scale.transform(x[valid][:,top]).astype(float)
        mean,sd=y[train].mean(),y[train].std()
        z=(y[train]-mean)/sd
        for method,grid in methods.items():
            for i,a in enumerate(grid):
                pred=fit_scaled(method,a,xt,z).predict(xv)*sd+mean
                weights[method][i]+=np.sum((pred-y[valid])**2)
    top=select_features(x,feature_count)
    scale=StandardScaler().fit(x[:,top])
    xt=scale.transform(x[:,top]).astype(float)
    mean,sd=y.mean(),y.std()
    models={}
    for method,grid in methods.items():
        best=int(np.argmin(weights[method]))
        fit=fit_scaled(method,grid[best],xt,(y-mean)/sd)
        models[method]=(fit,grid[best],float(np.sqrt(weights[method][best]/len(y))))
    return top,scale,models,mean,sd


def signature(raw,y):
    yrank=rankdata(y)
    yrank-=yrank.mean()
    norm=np.linalg.norm(yrank)
    correlations=[]
    for start in range(0,len(raw),500):
        b=raw.iloc[start:start+500]
        v=b.to_numpy(dtype=float)
        valid=(v>0).sum(axis=1)>=len(y)/2
        ranks=rankdata(v[valid],axis=1)
        ranks-=ranks.mean(axis=1,keepdims=True)
        den=np.linalg.norm(ranks,axis=1)*norm
        r=np.divide(ranks@yrank,den,out=np.full(len(den),np.nan),where=den>0)
        correlations.append(pd.Series(r,index=b.index[valid]))
    all_r=pd.concat(correlations).dropna().rename("r").rename_axis("gene").reset_index().sort_values(["r","gene"])
    arms=pd.concat([all_r.head(25).assign(arm="resistant"),all_r.tail(25).assign(arm="sensitive")])
    assert len(arms)==50 and (arms.r.gt(0)==arms.arm.eq("sensitive")).all()
    return arms


def estimate(scores):
    y=scores.measured_sensitivity.to_numpy()
    a,b=np.triu_indices(len(y),1)
    use=y[a]!=y[b]
    a,b=a[use],b[use]
    direction=np.sign(y[a]-y[b])
    def credit(s):
        v=s.to_numpy()
        return .5*(1+np.sign(v[a]-v[b])*direction)
    model,base=credit(scores.prediction),credit(scores.E2F)
    ids,codes=np.unique(scores.donor.to_numpy(),return_inverse=True)
    rng=np.random.default_rng(SEED)
    draws=rng.integers(len(ids),size=(BOOT,len(ids)))
    counts=np.stack([np.bincount(row,minlength=len(ids)) for row in draws])[:,codes]
    weights=counts[:,a]*counts[:,b]
    den=weights.sum(axis=1)
    ok=den>0
    w=weights[ok]/den[ok,None]
    conf=np.quantile(w@model,[.025,.975])
    diff=np.quantile(w@(model-base),[.025,.975])
    return dict(stocks=len(y),donors=len(ids),pairs=len(a),concordance=model.mean(),
                c_lo=conf[0],c_hi=conf[1],baseline=base.mean(),delta=(model-base).mean(),
                delta_lo=diff[0],delta_hi=diff[1],valid_draws=int(ok.sum()),unique_scores=scores.prediction.nunique())
