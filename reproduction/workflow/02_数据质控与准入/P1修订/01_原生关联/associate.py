"""Frozen same-arm, within-study retrospective associations on independent donors."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):os.environ[k]="1"
import csv,gzip,hashlib,itertools,json,re,sqlite3,warnings
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata,t as student_t,spearmanr
OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[2]; NEW=ROOT/"1130_New"; V=ROOT/"02_数据质控与准入/v1.1执行"
DL=ROOT/"05_论文与图表/05_P0修订候选稿/offline/download"
def ro(p):return sqlite3.connect(p.resolve().as_uri()+"?mode=ro",uri=True)
def read(p):return pd.read_csv(p,keep_default_na=False)
def save(rows,name):pd.DataFrame(rows).to_csv(OUT/name,index=False,encoding="utf-8-sig")
def unit(x):
    z=x-x.mean(axis=-1,keepdims=True)
    return z/np.maximum(np.sqrt((z*z).sum(axis=-1,keepdims=True)),1e-15)
def bh(x):
    order=x.argsort(); y=np.minimum.accumulate((x[order]*len(x)/np.arange(1,len(x)+1))[::-1])[::-1]
    out=np.empty(len(x));out[order]=np.minimum(y,1);return out
nulls={};bases={}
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
def membership():
    gmt=next(NEW.glob("28*/sources/*.gmt"))
    sets={r[0]:set(r[2:]) for r in [l.split("\t") for l in gmt.read_text().splitlines()]}
    assert len(sets)==50
    with gzip.open(next(NEW.glob("09*/来源/*gene_info.gz")),"rt",encoding="utf-8") as f:
        syms={r["Symbol"]:r["GeneID"] for r in csv.DictReader(f,delimiter="\t")}
    return sets,syms
def matrix(db,study,sets,syms,mapping):
    rows=db.execute("select feature,symbol,entrez,display_values from gene where study=? order by feature",(study,)).fetchall()
    x=np.stack([np.frombuffer(r[3],dtype="<f8") for r in rows]); features=[r[0] for r in rows]
    symbols=[r[1] or "" for r in rows]
    if study=="GSE103990":
        symbols=[f.split("_",1)[1] if re.match(r"^ENSG[0-9]+_",f) else s for f,s in zip(features,symbols)]
    by_id=defaultdict(list)
    for i,(r,s) in enumerate(zip(rows,symbols)):
        e=r[2] or syms.get(s)
        if e and str(e).isdigit():by_id[str(e)].append(i)
    # Unique mapped Entrez units; median source expression where features share an ID.
    ids=list(by_id)
    grouped=np.stack([x[by_id[e][0]] if len(by_id[e])==1 else np.median(x[by_id[e]],axis=0) for e in ids])
    # Rank on finite mapped gene expression separately in each sample; score in [0,1].
    rr=rankdata(grouped,axis=0,method="average",nan_policy="omit")
    rr=(rr-1)/(np.isfinite(rr).sum(axis=0)-1)
    allh=[]; axis=np.asarray(ids)
    for path,members in sets.items():
        selected=np.isin(axis,list(members));mapped=int(selected.sum())
        a=np.nanmean(rr[selected],axis=0) if mapped>=10 else np.full(x.shape[1],np.nan)
        a[np.isfinite(rr[selected]).sum(axis=0)<10]=np.nan
        allh.append(a);mapping.append(dict(study=study,pathway=path,members=len(members),mapped=mapped,background=len(ids)))
    return x,np.stack(allh),np.array(features),np.array(symbols)
def main():
    groups=read(V/"04/供者口径勘误/逐药可用性.csv"); cand=groups[groups.ge8==1].copy();assert len(cand)==155
    arms=read(V/"04/02逐臂与矩阵实连.csv");arms=arms[arms.protocol_precheck==1].copy()
    timing=read(DL/"timing-arms.csv");timing=timing[timing.precision_bulk_protocol_pass==1]
    tags={(r.source_pair,r.arm,r.rna_record_id):(r.timing_level,r.admitted_timing_and_protocol) for r in timing.itertuples()}
    arms["study"]=arms.source_pair.map(lambda j:json.loads(j)[0])
    assert all((r.source_pair,r.arm,r.RNA_ID) in tags for r in arms.itertuples())
    # The separate batch-27 ovary matrix has three eligible lines; no group approaches eight.
    adb=ro(next(NEW.glob("26*/*.sqlite")));db=ro(next(NEW.glob("31*/03*/*.sqlite")))
    raw=pd.read_sql_query("select 原记录行,来源株药键,实测数值,终点 from 实测原始记录",adb).set_index("原记录行")
    sets,syms=membership();plans=[];allh=[];top=[];mapping=[];members=[];checks=[]
    status=[]; family_counts=defaultdict(int)
    for study,section in cand.groupby("study"):
        live=arms[arms.study==study]
        if not len(live):
            status.extend(dict(study=study,drug=r.drug,n_matrix=r.exact_bulk_lines,status="endpoint_unit_conflict") for r in section.itertuples());continue
        x,h,features,symbols=matrix(db,study,sets,syms,mapping)
        samples={(g,m,c):i for i,g,m,c in db.execute("select sample_index,gsm,model,condition from sample where study=?",(study,))}
        outfile=OUT/(study.replace(" ","_")+"-genes.csv.gz")
        with gzip.open(outfile,"wt",encoding="utf-8",newline="",compresslevel=1) as out:
            for src in section.itertuples():
                sel=live[live.source_drug_key==src.source_drug_key];groups_done=0
                for protocol,rows in sel.groupby(["arm","material","endpoint","hours","dose_scope","RNA_condition"],sort=True):
                    stock=[];end=[];don=[];stock_ids=[];timinglevels=set()
                    for model,sub in rows.groupby("model",sort=True):
                        assert len(set(sub.known_donor))==1 and sub.iloc[0].known_donor
                        sample=sorted({samples[(r.RNA_ID,model,r.RNA_condition)] for r in sub.itertuples()})
                        origin=sorted({int(i) for v in sub.source_rows for i in str(v).split("|")})
                        nums=raw.loc[origin];assert set(nums["来源株药键"])==set(sub.source_pair) and set(nums["终点"])=={protocol[2]} and np.isfinite(nums["实测数值"]).all()
                        assert all("低" in s and "敏感" in s for s in sub.direction)
                        score=-float(np.median(nums["实测数值"]))
                        stock.append(sample);end.append(score);don.append(sub.iloc[0].known_donor);stock_ids.append(model)
                        timinglevels.update(tags[(r.source_pair,r.arm,r.RNA_ID)][0] for r in sub.itertuples())
                        members.append(dict(study=study,drug=src.drug,arm=protocol[0],rna_condition=protocol[-1],model=model,donor=don[-1],rna_ids=";".join(sorted(set(sub.RNA_ID))),source_rows="|".join(map(str,origin)),negative_median_endpoint=score))
                    if len(stock)<8:continue
                    donors=sorted(set(don));di=[np.flatnonzero(np.asarray(don)==d) for d in donors]
                    y=np.asarray([np.median(np.asarray(end)[i]) for i in di])
                    if np.ptp(y)==0:continue
                    def collapse(arr):
                        stk=np.column_stack([np.median(arr[:,ss],axis=1) for ss in stock])
                        return np.column_stack([np.median(stk[:,ii],axis=1) for ii in di])
                    gid=f"G{len(plans)+1:03d}"
                    rec=dict(group_id=gid,study=study,drug=src.drug,arm=protocol[0],material=protocol[1],endpoint=protocol[2],hours=protocol[3],dose_scope=protocol[4],rna_condition=protocol[5],models=len(stock),donors=len(donors),timing="|".join(sorted(timinglevels)),test="exact donor permutation" if len(donors)<=8 else "49999 donor permutations" if len(donors)<=11 else "Spearman t approximation")
                    for family,arr,axis,sym in [("gene",x,features,symbols),("hallmark",h,np.array(list(sets)),np.array(list(sets)))]:
                        independent=collapse(arr);ix,r,p,q=evaluate(independent,y)
                        results=pd.DataFrame(dict(group_id=gid,feature=axis[ix],symbol=sym[ix],rho_sensitivity=r,p=p,q_BH=q))
                        rec[family+"_tested"]=len(ix);rec[family+"_unestimated"]=len(axis)-len(ix);rec[family+"_q05"]=int((q<.05).sum());family_counts[family]+=len(ix)
                        if family=="gene":
                            results.to_csv(out,index=False,header=groups_done==0 and gid==first_by_study.setdefault(study,gid),float_format="%.10g")
                            tt=results.sort_values(["q_BH","p","feature"]).head(10)
                            top.extend(dict(group_id=gid,study=study,drug=src.drug,**r) for r in tt.drop(columns="group_id").to_dict("records"))
                        else:allh.extend(results.to_dict("records"))
                        # Resample independent donor units for the strongest estimated feature only.
                        best=p.argmin(); xx=independent[ix[best]]; rng=np.random.default_rng(20361203)
                        draw=rng.integers(len(y),size=(1000,len(y)))
                        a,b=rankdata(xx[draw],axis=1),rankdata(y[draw],axis=1)
                        ok=(np.ptp(a,axis=1)>0)&(np.ptp(b,axis=1)>0)
                        boot=(unit(a[ok])*unit(b[ok])).sum(axis=1)
                        lo,hi=np.quantile(boot,[.025,.975])
                        checks.append(dict(group_id=gid,family=family,feature=axis[ix[best]],rho=r[best],q=q[best],donor_boot_lo=lo,donor_boot_hi=hi,successful=len(boot)))
                    plans.append(rec);groups_done+=1
                status.append(dict(study=study,drug=src.drug,n_matrix=src.exact_bulk_lines,status="estimated" if groups_done else "insufficient within protocol"))
        print(study,len(plans),flush=True)
    save(plans,"groups.csv");save(allh,"hallmark-associations.csv");save(top,"top-genes.csv");save(members,"model-endpoints.csv");save(mapping,"hallmark-mapping.csv");save(checks,"leading-feature-bootstrap.csv");save(status,"155-group-audit.csv")
    assert len(status)==155
    s=dict(candidates=155,tested_groups=len(plans),organoid_groups=sum(r["material"]=="organoid" for r in plans),derived_groups=sum(r["material"]!="organoid" for r in plans),tested_genes=family_counts["gene"],tested_hallmarks=family_counts["hallmark"],gene_q05=sum(r["gene_q05"] for r in plans),hallmark_q05=sum(r["hallmark_q05"] for r in plans),groups_with_gene_q05=sum(r["gene_q05"]>0 for r in plans),groups_with_hallmark_q05=sum(r["hallmark_q05"]>0 for r in plans),study_counts=pd.DataFrame(plans).study.value_counts().to_dict())
    (OUT/"summary.json").write_text(json.dumps(s,ensure_ascii=False,indent=2),encoding="utf-8")
first_by_study={}
if __name__=="__main__":main()

