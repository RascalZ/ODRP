"""Offline GDSC2 to PDO retrospective external benchmark, four protocol-defined studies."""
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import sys
import warnings

for variable in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"]:
    os.environ[variable] = "1"

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy.stats import rankdata
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import ElasticNet, Ridge
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

import baseline
import compound_audit as ca

OUT, QC = ca.OUT, ca.QC
RESULT = OUT/"多药外测"
RESULT.mkdir(exist_ok=True)
P2 = QC/"P2修订/06_审稿核对"
SEED = 20261203
NFEATURES = 512
MODELS = {"Ridge": (.1,1.,10.), "ElasticNet": (.015,.05,.15)}
BOOT = 2000


def write(df, name):
    dest = RESULT/name
    tmp = dest.with_suffix(".tmp")
    df.to_csv(tmp,index=False,encoding="utf-8-sig",float_format="%.13g")
    tmp.replace(dest)


def training_matrix(screen):
    path = ca.SOURCE/"GDSC_passports_tpm.csv.gz"
    with gzip.open(path,"rt") as f:
        r=csv.reader(f)
        ids=next(r)[2:]
        next(r)
        sources=next(r)[2:]
    sids={s for s,label in zip(ids,sources,strict=True) if label=="Sanger & Broad Cell Lines RNASeq"}
    cols=sorted(set(screen.SANGER_MODEL_ID.dropna()) & sids)
    mat=pd.read_csv(path,skiprows=[1,2,3,4],usecols=["Unnamed: 1",*cols],
                    dtype={s:"float32" for s in cols}).rename(columns={"Unnamed: 1":"gene"})
    mat=mat.dropna(subset=["gene"])
    mat.gene=mat.gene.str.upper()
    mat=mat[~mat.gene.duplicated(keep=False)].set_index("gene").dropna(how="all")
    assert mat.columns.is_unique and np.isfinite(mat.to_numpy()).all()
    return mat


def test_matrices(endpoints):
    original=baseline.original
    timing=next(original.NEW.glob("07_*/82株_表达样本与取样时序.csv"))
    primary=original.expression(pd.read_csv(timing))
    mats={}
    for key,label,prefix in [("HRA002013","长海医院","HRA002013/"),("Tiriac 2018","Tiriac","Tiriac-PDO/")]:
        m=primary[label]
        m.columns=prefix+m.columns
        mats[key]=m
    dbpath=next(original.NEW.glob("31*/03*/*.sqlite"))
    with sqlite3.connect(dbpath.resolve().as_uri()+"?mode=ro",uri=True) as db:
        for study in ["GSE103990","GSE280749"]:
            rows=db.execute("SELECT feature,symbol,display_values FROM gene WHERE study=? ORDER BY feature",(study,)).fetchall()
            v=np.stack([np.frombuffer(r[2],dtype="<f8") for r in rows])
            syms=[r[0].split("_",1)[1] if study=="GSE103990" and r[0].startswith("ENSG") and "_" in r[0]
                  else r[1] or "" for r in rows]
            mapped=[s.strip().upper() for s in syms]
            m=pd.DataFrame(v,index=mapped)
            # Use available named genes; multiple features for a symbol are collapsed by median.
            m=m.loc[(m.index!="") & ~m.index.str.startswith("ENSG")].groupby(level=0).median()
            samples=pd.read_sql_query("SELECT sample_index,gsm,model,condition FROM sample WHERE study=?",db,params=(study,))
            by_id=samples.set_index(["model","condition","gsm"]).sample_index
            roster=endpoints[endpoints.study==study][["model","rna_condition","rna_ids"]].drop_duplicates()
            assert roster.model.is_unique
            mats[study]=pd.DataFrame({r.model:m[[by_id.at[(r.model,r.rna_condition,g)]
                                                   for g in r.rna_ids.split(";")]].median(axis=1)
                                     for r in roster.itertuples()})
    for study,m in mats.items():
        assert m.index.is_unique and m.columns.is_unique and np.isfinite(m.to_numpy()).all()
        assert set(endpoints.loc[endpoints.study==study,"model"]) <= set(m.columns)
    return mats,dbpath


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


def main():
    groups,bridge,screen=ca.candidates()
    assert not bridge.gdsc_id.duplicated().any()
    # All automated matches use the registered main name, not solely a formulation synonym.
    for r in bridge.itertuples():
        assert ca.norm(r.gdsc_name) in {ca.norm(s) for s in r.matched_alias.split(" | ")}
    expr=training_matrix(screen[screen.DRUG_ID.isin(bridge.gdsc_id)])
    relevant=screen.dropna(subset=["SANGER_MODEL_ID","LN_IC50"])
    relevant=relevant[relevant.SANGER_MODEL_ID.isin(expr.columns)]
    counts=relevant.groupby("DRUG_ID").SANGER_MODEL_ID.nunique()
    bridge["paired_lines"]=bridge.gdsc_id.map(counts)
    bridge=bridge.sort_values(["cid","paired_lines","gdsc_id"],ascending=[True,False,True])
    bridge["selected"]=~bridge.cid.duplicated()
    write(bridge,"GDSC2筛选编号与身份.csv")
    chosen=bridge[bridge.selected]
    groups=groups.merge(chosen[["cid","gdsc_id","gdsc_name"]],left_on="精确PubChemCID",right_on="cid",how="left",validate="many_to_one")
    groups["decision"]=np.select([groups["可跨研究合并键"].eq(""),groups.cid.isna()],
                    ["PDO 化合物身份待核","未匹配 GDSC2 确切命名实体"],default="纳入外测")
    audit=["group_id","study","drug","arm","material","endpoint","hours","dose_scope","rna_condition",
           "models","donors","可跨研究合并键","InChIKey","药理类别","gdsc_id","gdsc_name","decision"]
    write(groups[audit],"147组药物纳排.csv")
    included=groups[groups.decision.eq("纳入外测")]
    endpoints=pd.read_csv(ca.NATIVE/"model-endpoints.csv",keep_default_na=False)
    end=included[["group_id","study","drug","arm","rna_condition"]].merge(endpoints,on=["study","drug","arm","rna_condition"],validate="one_to_many")
    mats,dbpath=test_matrices(end)
    native={k:m.rank(axis=0,pct=True) for k,m in mats.items()}
    common=expr.index
    for m in mats.values():
        common=common.intersection(m.index)
    common=common.sort_values()
    assert len(common)>5000
    # The shared gene universe depends only on platform feature identifiers.
    linear_train=expr.loc[common].rank(axis=0,pct=True).to_numpy(dtype="float32").T
    linear_test={k:m.loc[common].rank(axis=0,pct=True).T for k,m in mats.items()}
    gmt=baseline.original.ARCH/"4_Functions/4_Fuji/h.all.v2025.1.Hs.symbols.gmt"
    e2f=next(s.split("\t")[2:] for s in gmt.read_text(encoding="utf-8-sig").splitlines() if s.startswith("HALLMARK_E2F_TARGETS\t"))
    e2fs={k:r.loc[r.index.intersection(e2f)].mean() for k,r in native.items()}
    meta=pd.read_csv(P2/"model_list_snapshot.csv",keep_default_na=False).set_index("model_id")
    assert meta.index.is_unique
    all_results=[]; stocks=[]; arms_log=[]; fits=[]; assignments=[]; weights_log=[]
    for step,item in enumerate(chosen.itertuples(),1):
        cid=item.cid
        rec=relevant[relevant.DRUG_ID.eq(item.gdsc_id)]
        response=rec.groupby("SANGER_MODEL_ID").LN_IC50.median().sort_index()
        ann=meta.loc[response.index]
        assert ann.model_type.eq("Cell Line").all()
        known=~ann.tissue.isin(["","Unknown","Other/Unknown"]) & ~ann.cancer_type.isin(["","Unknown","Other/Unknown"])
        solid=known & ann.tissue.ne("Haematopoietic and Lymphoid") & ann.cancer_type.ne("Non-Cancerous") & ann.tissue_status.ne("Normal")
        donor=ann.patient_id.where(~ann.patient_id.isin(["","Unknown"]),ann.index.to_series())
        assignments.append(pd.DataFrame(dict(cid=cid,gdsc_id=item.gdsc_id,model_id=response.index,cv_group=donor.to_numpy(),
                                  ln_ic50=response.to_numpy(),included_solid=solid.to_numpy())))
        for population,ids in [("all",response.index),("solid",response.index[solid])]:
            assert len(ids)>=100 and expr.columns.get_indexer(ids).min()>=0
            y=-response.loc[ids].to_numpy()
            sig=signature(expr[ids],y)
            arms_log.append(sig.assign(cid=cid,gdsc_id=item.gdsc_id,training=population))
            xx=linear_train[expr.columns.get_indexer(ids)]
            top,scale,models,mean,sd=regularized(xx,y,donor.loc[ids].to_numpy())
            for method,(fit,pen,rmse) in models.items():
                fits.append(dict(cid=cid,gdsc_id=item.gdsc_id,drug=item.gdsc_name,training=population,method=method,
                                 lines=len(ids),cv_patients=donor.loc[ids].nunique(),penalty=pen,cv_rmse=rmse,
                                 model_nonzero=np.count_nonzero(fit.coef_),features=len(top),common_universe=len(common),
                                 intercept=float(fit.intercept_),target_mean=mean,target_sd=sd))
                weights_log.append(pd.DataFrame(dict(cid=cid,training=population,method=method,gene=common[top],
                                         coef=fit.coef_,feature_mean=scale.mean_,feature_scale=scale.scale_)))
            for group in included[included.cid.eq(cid)].itertuples():
                study=group.study
                r=native[study]
                arm={a:r.index.intersection(part.gene) for a,part in sig.groupby("arm")}
                n_s,n_r=len(arm["sensitive"]),len(arm["resistant"])
                mapped_e2f=len(r.index.intersection(e2f))
                data=end[end.group_id.eq(group.group_id)][["model","donor","negative_median_endpoint"]].rename(columns={"negative_median_endpoint":"measured_sensitivity"}).copy()
                assert len(data)==group.models and data.donor.nunique()==group.donors
                data["E2F"]=data.model.map(e2fs[study])
                input_x=scale.transform(linear_test[study].loc[data.model].to_numpy()[:,top])
                predictions={m:fit.predict(input_x)*sd+mean for m,(fit,_,_) in models.items()}
                s=r.loc[arm["sensitive"]].mean()-r.loc[arm["resistant"]].mean()
                predictions["Rank50"]=data.model.map(s).to_numpy()
                for method,pred in predictions.items():
                    eligible=method!="Rank50" or min(n_s,n_r)>=20
                    obs=data.assign(prediction=pred,group_id=group.group_id,cid=cid,gdsc_drug=item.gdsc_name,study=study,
                                    method=method,training=population,eligible=eligible)
                    assert np.isfinite(obs[["E2F","prediction","measured_sensitivity"]]).all().all()
                    stats=estimate(obs)
                    all_results.append(dict(group_id=group.group_id,study=study,material=group.material,endpoint=group.endpoint,
                                      drug=item.gdsc_name,cid=cid,training=population,method=method,eligible=eligible,
                                      mapped_e2f=mapped_e2f,rank_sensitive=n_s,rank_resistant=n_r,**stats))
                    stocks.append(obs)
        print(f"{step}/{len(chosen)}  {item.gdsc_name}",flush=True)
    tab=pd.DataFrame(all_results)
    assert len(tab)==len(included)*6 and not tab.duplicated(["group_id","training","method"]).any()
    write(tab,"逐药逐队列外测.csv")
    write(pd.concat(stocks),"逐株预测与实测.csv")
    write(pd.concat(arms_log),"签名基因.csv")
    write(pd.DataFrame(fits),"正则化训练与内部选参.csv")
    write(pd.concat(weights_log),"正则化系数.csv")
    write(pd.concat(assignments),"训练细胞系及谱系.csv")
    reference=pd.read_csv(P2/"external-concordance.csv")
    known=tab[tab.method.eq("Rank50") & tab.study.isin(["HRA002013","Tiriac 2018"])].copy()
    known["study"]=known.study.map({"HRA002013":"长海医院","Tiriac 2018":"Tiriac"})
    check=reference.merge(known,on=["study","drug"],suffixes=("_old","_new"))
    check=check[check.training_set.eq(check.training)]
    assert len(check)==8 and (check.eligible==check.passes_coverage).all()
    np.testing.assert_allclose(check.concordance_new,check.concordance_old,atol=1e-11,rtol=0)
    files=[ca.SCREEN,ca.CAT,ca.SOURCE/"gdsc2_screen.xlsx",ca.SOURCE/"GDSC_passports_tpm.csv.gz",ca.NATIVE/"groups.csv",
           ca.NATIVE/"model-endpoints.csv",ca.IDENT/"source_drug_evidence.csv",dbpath,gmt,P2/"model_list_snapshot.csv",
           *sorted((ca.IDENT/"database_records").glob("synonyms-*.json")),*baseline.original.USED]
    def digest(path):
        with path.open("rb") as handle:
            return hashlib.file_digest(handle,"sha256").hexdigest()
    info=dict(date="2026-12-03",training_source="GDSC2 release 8.5",
              groups=len(included),drugs=len(chosen),common_features=len(common),legacy_checks=len(check),
              versions=dict(python=sys.version,numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__),
              seed=SEED,inputs={str(p):digest(p) for p in files},
              skills=["statistical-analysis","scikit-learn","pubchem-database (frozen CID records)"])
    (RESULT/"核验与输入指纹.json").write_text(json.dumps(info,ensure_ascii=False,indent=2),encoding="utf-8")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()

