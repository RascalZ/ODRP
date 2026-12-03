"""Recompute both frozen scores for two drugs on identical author-QC UMI profiles."""
import gzip
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import rankdata
from threadpoolctl import threadpool_limits

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[2]
NEW=ROOT/"1130_New"
B19=next(NEW.glob("19_*"))
B20=next(NEW.glob("20_*"))
MEX=B19/"来源"
LABELS=next(NEW.glob("18_*/geo/GSE303732_标签"))
DRUGS=["Paclitaxel","Oxaliplatin"]
SIG=ROOT/"scDrugAct/sens_resi_druginfo.zip"


def write(frame,name):
    frame.to_csv(OUT/name,index=False,encoding="utf-8-sig",
                 compression={"method":"gzip","mtime":0} if name.endswith(".gz") else None)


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


def load_definitions():
    with ZipFile(SIG) as z:
        arms=[]
        for arm in ["Sensitivity","Resistance"]:
            with z.open(f"sens_resi_druginfo/{arm} gene.csv") as f:
                tab=pd.read_csv(f,usecols=DRUGS)
            arms.append({d:set(tab[d].dropna().str.strip())-{""} for d in DRUGS})
    return {d:[arm[d] for arm in arms] for d in DRUGS}


def independent_dense(values,ids):
    n=len(values)
    avg=rankdata(-values,method="average")
    low=rankdata(values,method="min")
    e=[];u=[]
    for arm in ids:
        hits,counts=np.unique(avg[arm],return_counts=True)
        m=len(arm)
        right=np.cumsum(counts)
        # Evaluate the ECDF immediately before and after each distinct hit.
        plus=(2*n*right-m*(2*hits).astype(int)).max()
        minus=(m*(2*hits).astype(int)-2*n*(right-counts)).max()
        e.append((plus if plus>minus else -minus)/(2*m*n))
        u.append((low[arm].mean()-(m+1)/2)/(n-m))
    return *e,(e[0]-e[1])/2 if e[0]*e[1]<0 else 0.,u[0]-u[1]


def main():
    old=pd.read_csv(B19/"逐细胞CS与状态.csv",float_precision="round_trip")
    ref=pd.read_csv(B20/"逐细胞singscore.csv.gz",float_precision="round_trip")
    definitions=load_definitions()
    records=[]; checks=[]; coverage=[]; used=[SIG,B19/"逐细胞CS与状态.csv",B20/"逐细胞singscore.csv.gz",
        ROOT/"02_数据质控与准入/scripts/scoring/ks_core.py",next(NEW.glob("22_*/批量评分.py")),
        next(NEW.glob("09_卵*/来源/rankAndScoring.R")),ROOT/"scDrugAct/gkae994_supplemental_file.pdf"]
    for f in sorted(MEX.glob("*_matrix.mtx.gz")):
        pre=f.name.removesuffix("matrix.mtx.gz")
        lib=pre.split("_")[0]
        feature_file=MEX/(pre+"features.tsv.gz");barcode_file=LABELS/(pre+"barcodes.tsv.gz")
        used.extend([f,feature_file,barcode_file])
        axis=pd.read_csv(feature_file,sep="\t",header=None)
        assert axis[1].is_unique and axis[2].eq("Gene Expression").all()
        genes=pd.Index(axis[1])
        n=len(genes)
        ids={d:[genes.get_indexer(sorted(arm.intersection(genes))) for arm in definitions[d]] for d in DRUGS}
        for d in DRUGS:
            for k,arm in enumerate(["sensitive","resistant"]):
                coverage.append(dict(library=lib,drug=d,arm=arm,total=len(definitions[d][k]),mapped=len(ids[d][k]),
                    missing="|".join(sorted(definitions[d][k]-set(genes))),used="|".join(genes[ids[d][k]])))
        barcodes=pd.read_csv(barcode_file,header=None)[0]
        obs=old.loc[old.GEX_GSM.eq(lib)].set_index("细胞条码").loc[barcodes]
        assert len(obs)==len(barcodes)==len(set(barcodes))
        with gzip.open(f,"rb") as stream,threadpool_limits(limits=4):
            matrix=mmread(stream).T.tocsr()
        matrix.sum_duplicates(); matrix.eliminate_zeros()
        assert matrix.shape==(len(obs),n) and matrix.data.min()>0 and matrix.data.dtype.kind in "iu"
        columns=["sensitive_es","resistant_es","CS","singscore","sensitive_hits","resistant_hits"]
        results={d:np.zeros((len(obs),len(columns))) for d in DRUGS}
        chosen=set(np.linspace(0,len(obs)-1,18,dtype=int))
        dense=np.zeros(n,dtype=np.int32)
        for i in range(len(obs)):
            begin,end=matrix.indptr[i:i+2]
            idx=matrix.indices[begin:end]
            val=matrix.data[begin:end]
            dense.fill(0); dense[idx]=val
            hist=np.bincount(val)
            hist[0]=n-len(val)
            cum=np.cumsum(hist)
            ascending_min=1+cum-hist
            desc2=2*(n+1)-(ascending_min+cum)
            for d,arms in ids.items():
                left,right=[dense[arm] for arm in arms]
                a,b=es(desc2[left],n),es(desc2[right],n)
                cs=(a-b)/2 if a*b<0 else 0.
                ss=single(ascending_min[left],n)-single(ascending_min[right],n)
                results[d][i]=[a,b,cs,ss,np.count_nonzero(left),np.count_nonzero(right)]
                if i in chosen:
                    oracle=independent_dense(dense,arms)
                    differences=np.abs(np.array(oracle)-results[d][i,:4])
                    assert differences.max()<1e-12
                    checks.append(dict(library=lib,barcode=barcodes.iloc[i],drug=d,
                                       **dict(zip(columns[:4],differences))))
        del matrix
        for d,vals in results.items():
            block=obs.reset_index()[["GEX_GSM","细胞条码","供者","作者模型","细胞状态","全基因检出数","总UMI"]].copy()
            block.columns=["library","barcode","donor","stock","phase","n_genes","UMI"]
            block["drug"]=d
            block[columns]=vals
            for k in ["sensitive_hits","resistant_hits"]:
                block[k]=block[k].astype(int)
            block["bidetected"]=(block.sensitive_hits>0)&(block.resistant_hits>0)
            block["publishable_singscore"]=block.bidetected & (min(map(len,ids[d]))>=5)
            frozen=ref.loc[ref.GEX_GSM.eq(lib)&ref.药物.eq(d)].set_index("细胞条码").loc[barcodes]
            assert (frozen["原CS小试状态"].to_numpy()==block.phase).all()
            for new,previous in [("singscore","singscore"),("sensitive_hits","敏感检出数"),("resistant_hits","耐药检出数")]:
                assert np.allclose(block[new],frozen[previous],rtol=0,atol=1e-14)
            block["phase_excluding_both_signatures"]=frozen["细胞状态"].to_numpy()
            if d=="Paclitaxel":
                assert np.allclose(block.CS,obs["原CS"],rtol=0,atol=1e-14)
            records.append(block)
        print(lib,len(obs),"x",n,flush=True)
    allrows=pd.concat(records,ignore_index=True)
    assert len(allrows)==50206 and not allrows.duplicated(["library","barcode","drug"]).any()
    write(allrows,"same-barcode-scores.csv.gz")
    write(pd.DataFrame(coverage),"signature-coverage.csv")
    write(pd.DataFrame(checks),"independent-dense-checks.csv")
    hashes={}
    for p in used:
        with p.open("rb") as f:
            hashes[p.relative_to(ROOT).as_posix()]=hashlib.file_digest(f,"sha256").hexdigest()
    (OUT/"input-sha256.json").write_text(json.dumps(hashes,ensure_ascii=False,indent=2),encoding="utf8")


if __name__=="__main__":
    main()
