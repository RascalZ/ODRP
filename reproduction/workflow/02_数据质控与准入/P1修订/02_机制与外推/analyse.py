"""Reanalyse frozen PDO drug responses within studies and keep the external score independent."""
import csv
import gzip
import hashlib
import json
import os
from collections import defaultdict
from pathlib import Path

for name in ["OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"]:
    os.environ[name]="1"

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import rankdata, spearmanr

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[2]
NEW=ROOT/"1130_New"
OLD=ROOT/"02_数据质控与准入/v1.1执行/06"
ARCH=ROOT.parent/"本地归档/ODRP老/20261203_项目整理/确定的数据"
GDSC=OUT/"GDSC2_冻结签名.csv"
SEED=20261203
DRAWS=2000
DRUGS=("Paclitaxel","Oxaliplatin")
COHORTS=("Tiriac","长海医院")
CYCLES=["G2M","E2F","S"]
USED=set()


def get(path, **kwargs):
    USED.add(path)
    return pd.read_csv(path,encoding="utf-8-sig",**kwargs)


def csvout(name, data):
    pd.DataFrame(data).to_csv(OUT/(name+".csv"),index=False,encoding="utf-8-sig")


def sym(x):
    return x.astype(str).str.upper().replace({"CTSL2":"CTSV"})


def expression(timing):
    output={}
    raw={}
    b07=next(NEW.glob("07_*"))
    for row in timing.loc[timing["表达与株号对应"].eq("唯一对应") & timing["研究"].eq("Tiriac")].to_dict("records"):
        p=b07/"来源/Tiriac_GDC_STAR"/(row["表达文件"]+".tsv")
        frame=get(p,skiprows=1,sep="\t",usecols=["gene_name","tpm_unstranded"]).dropna()
        frame["gene"]=sym(frame.gene_name)
        raw[row["模型"]]=frame.groupby("gene").tpm_unstranded.sum()
    output["Tiriac"]=pd.DataFrame(raw)
    compact=get(b07/"长海医院_39株_作者FPKM.tsv.gz",sep="\t")
    ch=get(b07/"来源/GSE194249_PDPCOs_FPKM.txt.gz",sep="\t")
    assert compact.GeneSymbol.equals(ch.GeneSymbol)
    assert np.allclose(compact.iloc[:,1:],ch[compact.columns[1:]],equal_nan=True)
    ch=ch[compact.columns].copy()
    ch["gene"]=sym(ch["GeneSymbol"])
    output["长海医院"]=ch.drop(columns="GeneSymbol").groupby("gene").sum()
    for mat in output.values():
        assert mat.index.is_unique and np.isfinite(mat).all().all() and mat.min().min()>=0
    return output


def definitions():
    m1=get(OLD/"4B_PurIST固定定义.csv")
    m2=get(OLD/"4B_Moffitt固定定义.csv")
    classifiers={"PurIST":(float(m1.beta.iloc[0]), list(zip(sym(m1.A[1:]),sym(m1.B[1:]),m1.beta[1:]))),
                 "Moffitt":(float(m2["系数"].iloc[0]),list(zip(sym(m2["基因A统一名"][1:]),sym(m2["基因B统一名"][1:]),m2["系数"][1:])))}
    signatures=get(next(NEW.glob("12_*/逐基因签名覆盖.csv")))
    genes={k:set(sym(v["基因"])) for k,v in signatures.groupby("签名")}
    sets={}
    gmt=ARCH/"4_Functions/4_Fuji/h.all.v2025.1.Hs.symbols.gmt"
    USED.add(gmt)
    for line in gmt.read_text(encoding="utf-8-sig").splitlines():
        key,_,*m=line.split("\t")
        if key in ["HALLMARK_G2M_CHECKPOINT","HALLMARK_E2F_TARGETS"]:
            sets["G2M" if "G2M" in key else "E2F"]=set(x.upper() for x in m)
    p=next(NEW.glob("19_*/来源/Tirosh_细胞周期基因.txt"))
    USED.add(p)
    sets["S"]=set(p.read_text(encoding="utf-8-sig").upper().split()[:43])
    ox=set()
    for side in ["Sensitivity gene.csv","Resistance gene.csv"]:
        fn=ARCH/"2-药物数据/sens_resi_druginfo/sens_resi_druginfo"/side
        ox.update(sym(get(fn)["Oxaliplatin"].dropna()))
    genes["Oxaliplatin"]=ox
    return classifiers,genes,sets


def correlation(x,y):
    x=x-x.mean(axis=-1,keepdims=True)
    y=y-y.mean(axis=-1,keepdims=True)
    den=np.linalg.norm(x,axis=-1)*np.linalg.norm(y,axis=-1)
    return np.divide((x*y).sum(axis=-1),den,out=np.full(den.shape,np.nan),where=den>1e-10)


def ranked_effect(x,y,z=None):
    rx=rankdata(x,axis=-1)
    ry=rankdata(y,axis=-1)
    a=correlation(rx,ry)
    if z is None:
        return a
    rz=rankdata(z,axis=-1)
    b,c=correlation(rx,rz),correlation(ry,rz)
    d=np.sqrt(np.clip((1-b*b)*(1-c*c),0,None))
    return np.divide(a-b*c,d,out=np.full(np.asarray(d).shape,np.nan),where=d>1e-10)


def intervals(arr):
    v=np.asarray(arr)
    v=v[np.isfinite(v)]
    if len(v)<DRAWS*.8:
        return np.nan,np.nan
    return np.quantile(v,[.025,.975])


def statistics(frame,xkey,controls=()):
    x=frame[xkey].to_numpy(float)
    y=-frame.auc.to_numpy(float)
    repeated=frame.bootstrap_id.astype(str)
    units=sorted(set(repeated))
    groups=[np.flatnonzero((repeated==u).to_numpy()) for u in units]
    n=len(x)
    if n<2 or np.ptp(x)==0 or np.ptp(y)==0:
        return {field:np.nan for field in ["rho","rho_lo","rho_hi","concordance","conc_lo","conc_hi","pairs"]} | {"units":len(units)}
    i,j=np.triu_indices(n,1)
    mask=y[i]!=y[j]
    i,j=i[mask],j[mask]
    credit=(np.sign(x[i]-x[j])*np.sign(y[i]-y[j])+1)/2
    result=dict(rho=float(ranked_effect(x,y)),concordance=credit.mean(),pairs=len(credit),units=len(units))
    for c in controls:
        result[c+"_rho"]=float(ranked_effect(x,y,frame[c].to_numpy(float)))
    if len(units)<4:
        return result|dict(rho_lo=np.nan,rho_hi=np.nan,conc_lo=np.nan,conc_hi=np.nan)
    rng=np.random.default_rng(SEED)
    sampled=rng.integers(len(groups),size=(DRAWS,len(groups)))
    batches=defaultdict(list)
    for row in sampled:
        ids=np.concatenate([groups[k] for k in row])
        batches[len(ids)].append(ids)
    bootstrap=defaultdict(list)
    for chunk in batches.values():
        idx=np.array(chunk)
        xx,yy=x[idx],y[idx]
        bootstrap["rho"].extend(ranked_effect(xx,yy))
        for c in controls:
            bootstrap[c+"_rho"].extend(ranked_effect(xx,yy,frame[c].to_numpy(float)[idx]))
        weights=np.array([np.bincount(z,minlength=n) for z in idx])
        for w in np.array_split(weights,max(1,len(weights)//250)):
            product=w[:,i]*w[:,j]
            denomin=product.sum(axis=1)
            bootstrap["conc"].extend(np.divide(product@credit,denomin,out=np.full(len(w),np.nan),where=denomin>0))
    for key,vals in bootstrap.items():
        result[key+"_lo"],result[key+"_hi"]=intervals(vals)
    return result


def prepare():
    timing=get(next(NEW.glob("07_*/82株_表达样本与取样时序.csv")))
    matrices=expression(timing)
    classifiers,genes,sets=definitions()
    extended=get(GDSC)
    original=get(OLD/"图4A_逐株核验.csv")
    assays=get(next(NEW.glob("25_*/同株实测配对.csv")))
    identity=get(ROOT/"02_数据质控与准入/v1.1执行/01/供者与元数据叠加/药筛株与供者索引_修订.csv")
    rows=[]; coverage=[]; indiv=[]; by_cohort={}
    for cohort, source in zip(COHORTS,["Tiriac 2018","HRA002013"]):
        m=matrices[cohort]
        stocks=list(original.loc[original["队列"].eq(cohort),"来源株号"])
        m=m[stocks]
        by_cohort[cohort]=m
        # Percentile ranks computed within each sample, on its source matrix.
        pct=m.rank(axis=0,method="average",pct=True)
        special=original.loc[original["队列"].eq(cohort)].set_index("来源株号")
        roster=identity.loc[identity.study.eq(source)].set_index("model").loc[stocks]
        assert roster.index.is_unique and roster.effective_donor_group_key.notna().all()
        old_unit=special.loc[stocks,"重抽键"].to_numpy()
        new_unit=roster.effective_donor_group_key.to_numpy()
        assert np.array_equal(old_unit[:,None]==old_unit,new_unit[:,None]==new_unit)
        meta=timing.loc[timing["研究"].eq(cohort)].set_index("模型")
        subtypes={}
        tied={}
        for method,(intercept,members) in classifiers.items():
            prob=np.full(len(stocks),intercept)
            ties=np.zeros(len(stocks),dtype=int)
            for a,b,coef in members:
                assert a in m.index and b in m.index
                prob += coef*(m.loc[a].to_numpy()>m.loc[b].to_numpy())
                ties += m.loc[a].to_numpy()==m.loc[b].to_numpy()
            subtypes[method]=pd.Series(expit(prob),index=stocks)
            tied[method]=pd.Series(ties,index=stocks)
        for method,ref,field in [("PurIST","4B_两份输入的数值小试.csv","作者实现输出"),("Moffitt","4B_Moffitt两份输入覆盖.csv","发表系数数值试算")]:
            pilot=get(OLD/ref)
            first="hT1" if cohort=="Tiriac" else "CAS-DAC-1"
            assert np.isclose(subtypes[method][first],pilot.loc[pilot.iloc[:,1 if method=="PurIST" else 0].eq(first),field].iloc[0],atol=1e-10)
        for drug in DRUGS:
            if drug=="Paclitaxel":
                base=pd.DataFrame({"score":special["株级分数"],"auc":special["实测AUC"]})
                sig="RNAactDrug" if cohort=="Tiriac" else "Tiriac"
            else:
                selected=assays.loc[assays["研究"].eq(source)&assays["签名"].eq(drug)&assays["药筛条件"].eq("全队列")&assays["可用于Score对照"].eq(True)].set_index("来源株号")
                assert selected.index.is_unique
                base=pd.DataFrame({"score":selected["Score"].astype(float),"auc":selected["实测汇总"].astype(float)})
                sig=drug
            base.index.name="stock"
            base=base.copy()
            base["cohort"]=cohort
            base["drug"]=drug
            base["signature"]={"RNAactDrug":"RNAactDrug 2D","Tiriac":"Tiriac S5B","Oxaliplatin":"RNAactDrug 2D"}[sig]
            base["bootstrap_id"]=special["重抽键"]
            base["donor_key"]=roster.effective_donor_group_key
            base["histology"]=roster.pathology
            base["subtype_eligible"]=base.histology.str.contains("PDAC cohort|Pancreatic Ductal Adenocarcinoma",regex=True)
            base["sampling_timing_vs_drug"]=meta["体外时序依据"]
            base["L1a_L1b"]=False
            for method,prob in subtypes.items():
                base[method+"_p"]=prob
                base[method+"_gene_pair_ties"]=tied[method]
                base[method]=np.where(base[method+"_p"]>.5,"Basal-like","Classical" if method=="PurIST" else "Non-basal-like")
                base.loc[~base.subtype_eligible,method]="Out-of-domain (IPMN)"
            for name,members in sets.items():
                clean=members-genes[sig]
                in_matrix=sorted(clean.intersection(m.index))
                base[name]=pct.loc[in_matrix].mean()
                coverage.append(dict(cohort=cohort,drug=drug,signature=base.signature.iloc[0],set=name,total=len(members),
                    excluded=len(members-clean),removed="|".join(sorted(members-clean)),measured=len(in_matrix),
                    retained="|".join(in_matrix),method="sample-wise mean percentile rank"))
            for gene in sorted(genes[sig].intersection(m.index)):
                value=m.loc[gene,base.index].to_numpy()
                rho=np.nan if np.ptp(value)==0 else spearmanr(value,-base.auc).statistic
                indiv.append(dict(cohort=cohort,drug=drug,signature=base.signature.iloc[0],gene=gene,n=len(base),rho_to_minus_AUC=rho))
            train=extended.loc[extended.drug.eq(drug)]
            score=0.
            eligible=True
            for arm,part in train.groupby("arm"):
                matched=sorted(set(part.gene).intersection(m.index))
                coverage.append(dict(cohort=cohort,drug=drug,signature="GDSC2",set=arm,total=len(part),excluded=len(part)-len(matched),
                    removed="|".join(sorted(set(part.gene)-set(matched))),measured=len(matched),retained="|".join(matched),method="sample-wise mean percentile rank"))
                # Eligibility prespecified at 80% per arm; incomplete assays stay visible.
                if len(matched)<.8*len(part):
                    eligible=False
                score=score+(1 if arm=="sensitive" else -1)*pct.loc[matched].mean()
            base["gdsc_available_score"]=score
            base["gdsc_score"]=score if eligible else np.nan
            rows.extend(base.reset_index().to_dict("records"))
    table=pd.DataFrame(rows)
    csvout("逐株_亚型周期签名与药敏",table)
    csvout("特征覆盖与去共享",coverage)
    csvout("原签名逐基因关联",indiv)
    return table


def single_cell():
    original=next(NEW.glob("19_*/逐细胞CS与状态.csv"))
    cells=get(original,float_precision="round_trip")
    recorded=get(next(NEW.glob("19_*/株内状态对照.csv")))
    results=[]
    for r in recorded.to_dict("records"):
        arm=r["口径"]
        subset=cells.loc[cells["作者模型"].eq(r["作者模型"])]
        out=dict(donor=r["供者"],stock=r["作者模型"],state=r["比较状态"],reference="G1样",method=arm,
                 n_state=r["比较状态细胞数"],n_ref=r["G1样细胞数"],higher_pairs=r["比较状态CS更高对"],
                 tied_pairs=r["同分对"],lower_pairs=r["比较状态CS更低对"],p_higher=r["比较状态CS更高的概率"])
        assert np.isclose(out["p_higher"],(out["higher_pairs"]+.5*out["tied_pairs"])/(out["higher_pairs"]+out["tied_pairs"]+out["lower_pairs"]))
        if arm in ["原算法","双侧检出"]:
            val="原CS" if arm=="原算法" else "双侧检出CS"
            x=subset.loc[subset["细胞状态"].eq(out["state"]),val].dropna().to_numpy()
            y=subset.loc[subset["细胞状态"].eq("G1样"),val].dropna().to_numpy()
            assert (len(x),len(y))==(out["n_state"],out["n_ref"])
            u=rankdata(np.r_[x,y])[:len(x)].sum()-len(x)*(len(x)+1)/2
            assert np.isclose(u/(len(x)*len(y)),out["p_higher"])
        else:
            subset=subset.assign(depth_quartile=pd.qcut(subset["全基因检出数"],4,labels=False,duplicates="drop"))
            eligible=subset.loc[subset["细胞状态"].isin(["G1样",out["state"]]) & subset["双侧检出CS"].notna()]
            higher=ties=lower=n_state=n_ref=0
            for _,block in eligible.groupby(["depth_quartile","敏感检出数","耐药检出数"]):
                x=block.loc[block["细胞状态"].eq(out["state"]),"双侧检出CS"].to_numpy()
                y=np.sort(block.loc[block["细胞状态"].eq("G1样"),"双侧检出CS"].to_numpy())
                if len(x) and len(y):
                    left,right=y.searchsorted(x,side="left"),y.searchsorted(x,side="right")
                    higher+=int(left.sum())
                    ties+=int((right-left).sum())
                    lower+=int((len(y)-right).sum())
                    n_state+=len(x)
                    n_ref+=len(y)
            assert (higher,ties,lower,n_state,n_ref)==tuple(out[key] for key in ["higher_pairs","tied_pairs","lower_pairs","n_state","n_ref"])
        results.append(out)
    assert len(cells)==25103 and len(results)==36 and cells["作者模型"].nunique()==6
    csvout("4C_GSE303732_逐株S_G2M",results)
    return cells,results


def analyse():
    table=prepare()
    summary=[]; subgroup=[];cycle=[]; external=[]
    for (cohort,drug),data in table.groupby(["cohort","drug"],sort=False):
        base=statistics(data,"score",CYCLES)
        summary.append(dict(cohort=cohort,drug=drug,n=len(data),method=data.signature.iloc[0],**{k:v for k,v in base.items() if not any(k.startswith(c+"_") for c in CYCLES)}))
        raw=base["rho"]
        for c in CYCLES:
            cycle.append(dict(cohort=cohort,drug=drug,n=len(data),control=c,raw_rho=raw,
                partial_rho=base[c+"_rho"],lo=base[c+"_rho_lo"],hi=base[c+"_rho_hi"],delta=base[c+"_rho"]-raw))
        for method in ["PurIST","Moffitt"]:
            for label,part in data.loc[data.subtype_eligible].groupby(method):
                subgroup.append(dict(cohort=cohort,drug=drug,subtype=label,method=method,n=len(part),
                    median_auc=part.auc.median(),q1_auc=part.auc.quantile(.25),q3_auc=part.auc.quantile(.75),
                    median_score=part.score.median(),q1_score=part.score.quantile(.25),q3_score=part.score.quantile(.75),
                    **statistics(part,"score")))
        complete=data.dropna(subset=["gdsc_score"])
        if len(complete):
            external.append(dict(held_out_study=cohort,drug=drug,n=len(complete),
                coverage_primary=True,method="GDSC2 drug-specific 25+25 ranked signature",**statistics(complete,"gdsc_score")))
        else:
            external.append(dict(held_out_study=cohort,drug=drug,n=len(data),coverage_primary=False,method="available measured genes only; sensitivity analysis after coverage audit",**statistics(data,"gdsc_available_score")))
    csvout("4A_整体排序",summary);csvout("4B_按亚型分层",subgroup);csvout("4C_bulk周期偏秩相关",cycle)
    csvout("4D_二维训练整研究测试",external)
    cells,sc=single_cell()
    overall=dict(effect_scope="回顾性同株比较；胰腺队列药前时序未确证",n_models={c:int(g.stock.nunique()) for c,g in table.groupby("cohort")},
        n_by_cohort_drug={c+"/"+d:len(g) for (c,d),g in table.groupby(["cohort","drug"])},bootstrap_seed=SEED,
        bootstrap_draws=DRAWS,subtype_PurIST=table.drop_duplicates(["cohort","stock"]).groupby(["cohort","PurIST"]).size().unstack(fill_value=0).to_dict("index"),
        sc_dataset="GSE303732",sc_cells=len(cells),sc_models=int(cells["作者模型"].nunique()), sc_donors=int(cells["供者"].nunique()),
        sc_by_method={k:[g.p_higher.min(),g.p_higher.max()] for k,g in pd.DataFrame(sc).groupby("method")},
        external=external,cycle=cycle,formal_preexposure_external_tests=0,
        subtype_Moffitt=table.drop_duplicates(["cohort","stock"]).groupby(["cohort","Moffitt"]).size().unstack(fill_value=0).to_dict("index"),
        timing_design="Tiriac 与长海株级 RNA 相对体外药筛的时序缺少确证。",figure="figure4.png",
        paragraph_B="Tiriac 的 37 株和长海 39 株中的 38 株与胰腺导管腺癌分类器的病理适用范围相符。长海另 1 株 CAS-IPMN-1 为伴浸润的导管内乳头状黏液性肿瘤，保留技术评分并排除出亚型比较。对这两个导管腺癌组，PurIST 分别将 2 株和 2 株判为基底样，Moffitt 补表 3 的另一套判别规则分别判出 10 株和 1 株。按 PurIST 分层，基底样组的紫杉醇 AUC 中位数均略低于经典型组，奥沙利铂则均较高。采用 Moffitt 分类后，两队列基底样组的奥沙利铂 AUC 中位数均略低于其余组。亚型定义改变可改变观察方向，且最小亚组仅 1–2 株，故仅报告回顾性分布。",
        paragraph_C="剔除各药物签名与周期基因集的共享基因后，分别调整 G2/M、E2F 或 S 期分数。Tiriac 的紫杉醇分数与敏感性（−AUC）的 Spearman 相关由 −0.48 变为 −0.50 至 −0.51，长海由 0.02 变为 −0.04 至 −0.15。奥沙利铂在 Tiriac 由 0.26 变为 0.21 至 0.24，在长海由 −0.21 变为 −0.06 至 −0.11。阑尾癌 GSE303732 的 3 位供者、6 株、25,103 个细胞中，12 个株内 S 或 G2/M 对 G1 样对照的原始紫杉醇 CS 较高概率为 55.4%–65.8%，限制签名双侧检出并匹配检测深度后收窄至 48.8%–54.2%。此概率衡量细胞状态相关的 CS 差异。",
        paragraph_D="仅用 GDSC2 的二维细胞系表达与药敏训练药物特异签名，紫杉醇和奥沙利铂分别纳入 952 和 961 个细胞系。将两个胰腺类器官研究各自作为完整的外部测试集，紫杉醇在 Tiriac 的排序一致率为 56.6%（95% 区间 42.5%–69.2%）。长海紫杉醇敏感臂仅检出 19/25 个基因，按可测基因计算的敏感性结果为 52.5%（41.1%–64.6%）。奥沙利铂在 Tiriac 和长海分别为 47.0%（34.9%–59.2%）和 52.6%（40.6%–65.0%）。两个 PDO 队列均未参与建模，三个主要测试和一个覆盖敏感性测试的区间均包含 50%。",
        methods="在病理适用的 75 株胰腺导管腺癌中，用固定 PurIST 8 对、Moffitt 14 对基因的样本内表达比较及发表系数判别基底样（概率 >0.5）。用同源表达矩阵逐株计算去除各药物签名共享基因后的 Hallmark G2M、E2F 和 Tirosh S 期平均百分秩，逐项求签名与 −AUC 的偏 Spearman 相关。GSE303732 按原研究内株号复核 S 和 G2/M 相对 G1 样细胞紫杉醇 CS 胜出概率，平分计半。GDSC2 中每种药选与 Cell Model Passports 二维细胞系表达成功配对数最多的筛选编号，以 −ln(IC50) 为敏感方向，在至少半数训练细胞系表达的唯一符号基因中分别冻结关联最强的正向、负向基因各 25 个。对整研究留出的 PDO 独立给分，取可测敏感与耐药基因的株内平均百分秩之差，每侧至少 20/25 可测进入主分析；低于该条件时另报覆盖敏感性分析。排序一致率按可比较株对计算，AUC 相同者排除，药物分数平分计半。95% 区间为 2,000 次百分位 bootstrap，Tiriac 按供者键整簇抽样，长海依据作者补表 1 核准 39 株各来自不同研究内供者，按株与按研究内供者重抽等价。",
        caption="图 4　紫杉醇与奥沙利铂的同株、同研究回顾性分析。A，原签名分数对实测单药敏感性（−AUC）的株对排序一致率，点和线为点估计与 95% 重抽区间。B，在 Tiriac 37 株和长海 38 株导管腺癌中，按 PurIST 或 Moffitt 分层展示原始药敏 AUC。长海另 1 株为伴浸润的 IPMN，进入其余 bulk 分析。彩色小点为各基底样株，菱形为相应参照组中位数。C 左，药物分数与 −AUC 的原始 Spearman 相关及分别调整一项去共享周期分数后的偏相关。C 右，GSE303732 六株各连一条 S 期和一条 G2/M 期轨迹，纵轴为同株比较状态的紫杉醇 CS 高于 G1 样细胞的概率，平分计半。D，GDSC2 两个独立训练签名在各整项 PDO 研究中的外部排序一致率和 95% 重抽区间；空心点表示覆盖不足的长海紫杉醇敏感性分析。Tiriac 有紫杉醇终点 37 株、奥沙利铂终点 36 株，长海两药各 39 株。两研究的 RNA 相对药筛时序均未确证。")
    (OUT/"summary.json").write_text(json.dumps(overall,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf8")
    fingerprint={}
    for path in sorted(USED | {OUT/"train_gdsc.py",OUT/"来源/gdsc2_screen.xlsx",OUT/"来源/GDSC_passports_tpm.csv.gz",Path(__file__).resolve()}):
        with path.open("rb") as stream:
            fingerprint[os.path.relpath(path,ROOT).replace("\\","/")]=hashlib.file_digest(stream,"sha256").hexdigest()
    (OUT/"输入SHA256.json").write_text(json.dumps(fingerprint,ensure_ascii=False,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    analyse()

