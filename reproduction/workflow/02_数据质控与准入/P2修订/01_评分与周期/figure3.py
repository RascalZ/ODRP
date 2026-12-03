"""Figure 3. Retain P1 source values and show the complete observed median-shift range."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[2]
P1=ROOT/"02_数据质控与准入/P1修订/04_单细胞评测"
DL=ROOT/"05_论文与图表/05_P0修订候选稿/offline/download"


def appearance():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.5,"axes.spines.top":False,
        "axes.spines.right":False,"axes.edgecolor":"#829499","axes.labelcolor":"#263e48",
        "axes.titlecolor":"#173942","xtick.color":"#314851","ytick.color":"#314851",
        "axes.linewidth":.7,"axes.titlepad":8,"axes.titlesize":10.2,"svg.fonttype":"path"})


def short(s):
    return "Bladder PDO" if s.startswith("Bladder PDO") else s


def main():
    appearance()
    lib=pd.read_csv(DL/"library-denominators.csv").sort_values(["study","library"])
    studies=pd.read_csv(P1/"study-barcode-flow.csv")
    raw=pd.read_csv(DL/"qc-hallmark.csv.gz",usecols=["study","library","drug","adjustment_delta"])
    hm=pd.read_csv(P1/"library-hallmark-adjustment.csv")
    w=hm.pivot(index="drug",columns=["study","library"],values="delta")
    w=w.reindex(columns=pd.MultiIndex.from_frame(lib[["study","library"]]))
    recalc=raw.groupby(["study","library","drug"]).adjustment_delta.median().rename("raw_source")
    checked=hm.set_index(["study","library","drug"]).join(recalc)
    assert len(w.columns)==94 and np.allclose(checked.delta,checked.raw_source,equal_nan=True)
    covs=pd.read_csv(DL/"eight-drug-coverage-pilot.csv")
    cov=covs.pivot(index="drug",columns="model",values="qualified")/covs.pivot(index="drug",columns="model",values="cells")
    pair=pd.read_csv(P1/"paired-comparisons.csv")
    fig=plt.figure(figsize=(12,10.2),layout="constrained")
    gs=fig.add_gridspec(3,2,height_ratios=[.99,1.00,1.07])
    ax=fig.add_subplot(gs[0,:])
    pos=np.arange(len(studies))
    ax.bar(pos,studies.post_qc,width=.65,color="#247681",label="Retained after QC")
    ax.bar(pos,studies.excluded,bottom=studies.post_qc,width=.65,color="#d4a16d",label="Excluded by QC")
    for i,v in enumerate(studies.itertuples()):
        ax.text(i,v.pre_qc+max(studies.pre_qc)*.017,f"{v.post_qc:,}",ha="center",fontsize=7.3)
    ax.set_xticks(pos,[short(s) for s in studies.study],rotation=32,ha="right",fontsize=8)
    ax.set_ylim(0,studies.pre_qc.max()*1.21)
    ax.set_ylabel("Cell or nucleus barcodes")
    ax.legend(frameon=False,ncol=2,loc="upper right")
    ax.set_title("A    Barcode flow across 15 studies: 373,819 input, 333,386 retained",loc="left",fontweight="bold")
    ax=fig.add_subplot(gs[1,:])
    cmap=plt.get_cmap("RdBu_r").copy();cmap.set_bad("#bfc5c8")
    # Show the entire range of the *plotted medians* with symmetric scale and zero at the centre.
    limit=np.ceil(np.nanmax(np.abs(w.to_numpy()))*10)/10
    im=ax.imshow(w,aspect="auto",interpolation="nearest",vmin=-limit,vmax=limit,cmap=cmap)
    ax.set_yticks(np.arange(len(w)),w.index)
    ends=0; centers=[]
    for study,group in lib.groupby("study",sort=False):
        centers.append(ends+(len(group)-1)/2)
        ends+=len(group);ax.axvline(ends-.5,color="white",lw=.8)
    ax.set_xticks(centers,[short(s) for s in studies.study],rotation=34,ha="right",fontsize=7.6)
    ax.set_xlabel("Each column is a library. Grey denotes no comparable coefficient.")
    ax.set_title("B    Hallmark correlations: median adjustment shift by drug and library",loc="left",fontweight="bold")
    cb=fig.colorbar(im,ax=ax,shrink=.85,pad=.012,ticks=np.linspace(-limit,limit,5))
    cb.set_label("Adjusted minus raw Spearman ρ")
    ax=fig.add_subplot(gs[2,0])
    ax.imshow(cov,cmap="GnBu",vmin=0,vmax=1,aspect="auto",interpolation="none")
    for i in range(len(cov)):
        for j in range(len(cov.columns)):
            num=cov.iloc[i,j]
            ax.text(j,i,f"{num:.0%}",va="center",ha="center",color="white" if num>.62 else "#153f4c",fontsize=8)
    ax.set_yticks(range(len(cov)),cov.index);ax.set_xticks(range(len(cov.columns)),cov.columns,rotation=32,ha="right")
    ax.set_title("C    Cells meeting the two-arm scoring criteria",loc="left",fontweight="bold")
    ax.set_xlabel("GSE303732 organoid line")
    ax=fig.add_subplot(gs[2,1])
    labels=["Half-depth 1","Half-depth 2","UCell","AUCell","Li signature"]
    for i,(library,donor,color) in enumerate(zip(sorted(pair.library.unique()),["KG208","KG215","KG236"],["#176d78","#ae642f","#7b5c93"])):
        sub=pair.loc[pair.library.eq(library)]
        a=sub.loc[sub.measure.eq("RNAactDrug_Oxaliplatin depth paired singscore")].set_index("comparison")
        b=sub.loc[sub.measure.eq("Oxaliplatin same signature")].set_index("comparison")
        e=sub.loc[sub.measure.eq("Oxaliplatin fixed method")]
        vals=[a.loc["half1"].rho,a.loc["half2"].rho,b.loc["UCell"].rho,b.loc["AUCell"].rho,e.rho.item()]
        ax.scatter(np.arange(5)+(i-1)*.13,vals,color=color,label=donor,s=34,zorder=3)
    ax.axhline(0,color="#89979c",lw=.75)
    ax.set_ylim(-.25,1.06);ax.set_yticks([0,.25,.5,.75,1])
    ax.grid(axis="y",color="#e4e8e9",lw=.7)
    ax.set_xticks(range(5),labels,rotation=26,ha="right")
    ax.set_ylabel("Spearman ρ vs full-depth singscore")
    ax.legend(frameon=False,ncol=3,fontsize=8,loc="lower center")
    ax.set_title("D    Oxaliplatin rank stability on matched barcodes",loc="left",fontweight="bold")
    ax.set_xlabel("72 barcodes sampled per donor library")
    fig.savefig(OUT/"figure3.png",dpi=350);fig.savefig(OUT/"figure3.svg");plt.close(fig)
    return dict(heatmap_min=float(np.nanmin(w)),heatmap_max=float(np.nanmax(w)),
                colour_min=-float(limit),colour_max=float(limit),finite_tiles=int(w.notna().sum().sum()),all_tiles=w.size,
                individual_min=float(raw.adjustment_delta.min()),individual_max=float(raw.adjustment_delta.max()))


if __name__=="__main__":
    print(main())
