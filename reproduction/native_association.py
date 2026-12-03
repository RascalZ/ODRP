import itertools
import numpy as np
from scipy.stats import rankdata, t as student_t, spearmanr

nulls={}
bases={}


def unit(x):
    z=x-x.mean(axis=-1,keepdims=True)
    return z/np.maximum(np.sqrt((z*z).sum(axis=-1,keepdims=True)),1e-15)


def bh(x):
    order=x.argsort(); y=np.minimum.accumulate((x[order]*len(x)/np.arange(1,len(x)+1))[::-1])[::-1]
    out=np.empty(len(x));out[order]=np.minimum(y,1);return out


def null_p(ranks,yr,rho):
    """Enumerate all assignments through eight donors. Monte Carlo conditional on ties at 9–11."""
    n=len(yr); yp=tuple(sorted(yr))
    if yp not in bases:
        if n<=8: a=np.asarray(list(itertools.permutations(yp)),dtype=float)
        else:
            rng=np.random.default_rng(20360719+n)
            a=np.asarray(yp)[rng.random((49999,n)).argsort(axis=1)]
        bases[yp]=unit(a)
    # Half-integer average ranks allow finite, exact tie-pattern cache keys.
    pats,inverse=np.unique(np.sort(ranks,axis=1),axis=0,return_inverse=True)
    out=np.empty(len(rho))
    for i,pat in enumerate(pats):
        sel=np.flatnonzero(inverse==i);key=(yp,tuple(pat))
        if key not in nulls:nulls[key]=np.sort(np.abs(bases[yp]@unit(pat)))
        dist=nulls[key];k=len(dist)-np.searchsorted(dist,np.abs(rho[sel])-1.e-12)
        pad=int(n>8);out[sel]=(k+pad)/(len(dist)+pad)
    return out


def evaluate(x,y):
    valid=np.isfinite(x).all(axis=1)&(np.ptp(x,axis=1)>0)
    ix=np.flatnonzero(valid)
    ranks=rankdata(x[ix],axis=1);yr=rankdata(y)
    rs=np.clip(unit(ranks)@unit(yr),-1,1)
    if len(y)<=11: p=null_p(ranks,yr,rs)
    else:
        t=rs*np.sqrt((len(y)-2)/np.maximum(1-rs*rs,1e-30))
        p=2*student_t.sf(np.abs(t),len(y)-2)
    assert abs(rs[0]-spearmanr(x[ix[0]],y).statistic)<1e-10
    return ix,rs,p,bh(p)
