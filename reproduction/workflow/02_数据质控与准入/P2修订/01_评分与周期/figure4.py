"""Figure 4. Pancreatic PDO endpoints, fixed subtypes, cell cycle and 2D-to-PDO transport."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from figure3 import appearance

OUT=Path(__file__).resolve().parent
P1=OUT.parents[2]/"02_数据质控与准入/P1修订/02_机制与外推"
BLUE="#126e79"; AMBER="#b1632e"; TEXT="#233f49"; GREY="#64777f"
STUDY={"Tiriac":"Tiriac","长海医院":"Changhai"}
ORDER=[("Tiriac","Paclitaxel"),("长海医院","Paclitaxel"),("Tiriac","Oxaliplatin"),("长海医院","Oxaliplatin")]


def read(name):
    return pd.read_csv(P1/(name+".csv"))


def plot_forest(ax,data,keys,ys):
    for (study,drug),y in zip(keys,ys):
        r=data.loc[(study,drug)]
        colour=BLUE if drug=="Paclitaxel" else AMBER
        ax.plot([r.conc_lo,r.conc_hi],[y,y],c=colour,lw=1.8)
        ax.plot(r.concordance,y,"o",mec=colour,mew=1.6,mfc=colour if r.get("coverage_primary",True) else "white")
        ax.text(.994,y,f"{r.concordance:.1%}",ha="right",va="center",color=colour,transform=ax.get_yaxis_transform(),fontsize=9)
    ax.axvline(.5,color=GREY,lw=.8,ls="--")
    ax.set(xlim=(.18,.83),xticks=[.2,.35,.5,.65,.8])
    ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    ax.grid(axis="x",lw=.6,color="#e1e7e8")
    ax.set_xlabel("Concordance of line-pair sensitivity ranking")
    ax.spines["left"].set_visible(False);ax.tick_params(axis="y",length=0)


def main():
    appearance()
    a=read("4A_整体排序").set_index(["cohort","drug"])
    b=read("逐株_亚型周期签名与药敏")
    c=read("4C_bulk周期偏秩相关").set_index(["cohort","drug","control"])
    review=OUT.parent/"06_审稿核对"
    training=pd.read_csv(review/"external-concordance.csv").set_index(["study","drug","training_set"],verify_integrity=True)
    matching=pd.read_csv(review/"oxaliplatin-cycle-matching.csv").set_index(["stock","state","score","match"],verify_integrity=True)
    sc=pd.read_csv(OUT/"stock-cycle-contrasts.csv")
    sc=sc.loc[sc.scheme.eq("drug_specific")&sc.phase_labels.eq("phase")]
    fig=plt.figure(figsize=(12.6,10.3),layout="constrained")
    outer=fig.add_gridspec(4,1,height_ratios=[1.42,.99,1.08,1.16],hspace=.12)
    gs=outer[0].subgridspec(1,2,width_ratios=[1,1.1],wspace=.11)
    ax=fig.add_subplot(gs[0,0])
    ax.set_title("A    Retrospective sensitivity ranking within each study",loc="left",fontweight="bold")
    ys=[3.5,2.5,1,0]
    plot_forest(ax,a,ORDER,ys)
    ax.set_ylim(-.62,4.2)
    ax.set_yticks(ys,[f"{STUDY[s]} · {drug}\n{a.loc[s,drug].method}, n = {a.loc[s,drug].n}" for s,drug in ORDER],fontsize=8)
    ax=fig.add_subplot(gs[0,1])
    ax.set_title("B    Drug-response AUC by PDAC subtype classifier",loc="left",fontweight="bold")
    ys=[8,7,5.7,4.7,3.4,2.4,1.1,.1];labels=[]
    for i,(s,drug) in enumerate(ORDER):
        g=b.loc[b.cohort.eq(s)&b.drug.eq(drug)&b.subtype_eligible]
        for j,method in enumerate(["PurIST","Moffitt"]):
            y=ys[i*2+j];vals=np.sort(g.loc[g[method].eq("Basal-like"),"auc"].to_numpy())
            ref=g.loc[~g[method].eq("Basal-like"),"auc"].median()
            ax.scatter(vals,y+np.resize([0,-.11,.11,-.04,.06],len(vals)),s=20,lw=.3,ec="white",
                       fc=BLUE if drug=="Paclitaxel" else AMBER)
            ax.scatter(ref,y,marker="D",s=28,ec=TEXT,fc="white",lw=1.1)
            ax.text(.995,y,f"{len(vals)}",ha="right",va="center",fontsize=8,color=GREY,transform=ax.get_yaxis_transform())
            labels.append(f"{STUDY[s]} · {drug}  {method}" if j==0 else method)
    for y in [6.4,4,1.8]:
        ax.axhline(y,color="#e1e7e8",lw=.6)
    ax.set(xlim=(.335,1.06),xticks=[.4,.6,.8,1],ylim=(-.6,9.4),xlabel="Drug-response AUC (lower = more sensitive)")
    ax.set_yticks(ys,labels,fontsize=7.7)
    ax.spines["left"].set_visible(False);ax.tick_params(axis="y",length=0)
    ax.text(.995,.99,"Basal-like n",transform=ax.transAxes,va="top",ha="right",fontsize=7.6,color=GREY)
    ax.legend([Line2D([],[],marker="o",ls="",color=GREY,ms=4),Line2D([],[],marker="D",ls="",mec=TEXT,mfc="white",ms=4)],
              ["Basal-like line","Reference-group median"],loc="upper left",ncol=2,fontsize=7.2,frameon=False,
              handletextpad=.2,columnspacing=.6,borderaxespad=0)

    mid=outer[1].subgridspec(1,2,width_ratios=[1,1.06],wspace=.12)
    ax=fig.add_subplot(mid[0,0])
    ax.set_title("C    Bulk sensitivity ranking after cell-cycle adjustment",loc="left",fontweight="bold")
    matrix=np.array([[c.loc[(s,drug,"G2M")].raw_rho]+[c.loc[(s,drug,k)].partial_rho for k in ["G2M","E2F","S"]] for s,drug in ORDER])
    cmap=LinearSegmentedColormap.from_list("rho",["#ac582e","#faf9f5","#167b83"])
    ax.imshow(matrix,vmin=-.55,vmax=.55,aspect="auto",cmap=cmap,interpolation="none")
    for i,j in np.ndindex(matrix.shape):
        v=matrix[i,j];ax.text(j,i,f"{v:+.2f}",ha="center",va="center",fontsize=9,color="white" if abs(v)>.37 else TEXT)
    ax.set_yticks(range(4),[f"{STUDY[s]} · {drug}" for s,drug in ORDER],fontsize=8)
    ax.set_xticks(range(4),["Raw","G2/M","E2F","S phase"])
    ax.set_xlabel("Spearman ρ with −AUC (one covariate at a time)")
    ax.spines["bottom"].set_visible(False);ax.spines["left"].set_visible(False);ax.tick_params(length=0)
    for sep in [.5,1.5,2.5]:
        ax.axhline(sep,lw=.8,c="white");ax.axvline(sep,lw=.8,c="white")
    ax=fig.add_subplot(mid[0,1]);ax.set_axis_off()
    ax.text(0,.97,"Within-line cell-state contrasts",ha="left",va="top",transform=ax.transAxes,color=TEXT,fontweight="bold",fontsize=11.5)
    ax.text(0,.72,"GSE303732 appendiceal cancer  ·  3 donors, 6 lines, 25,103 cells",
            transform=ax.transAxes,va="top",color=TEXT,fontsize=9)
    ax.text(0,.48,"Each trajectory compares S or G2/M with G1-like cells in one line.\n"
            "Paired scores use the same barcodes and phase labels within drug.\n"
            "The dotted 50% reference gives half credit for tied scores.",transform=ax.transAxes,va="top",fontsize=8.4,color=GREY,linespacing=1.48)

    row=outer[2].subgridspec(1,3,wspace=.055)
    for j,(drug,score) in enumerate([("Paclitaxel","CS"),("Oxaliplatin","CS"),("Oxaliplatin","singscore")]):
        ax=fig.add_subplot(row[0,j])
        t=sc.loc[sc.drug.eq(drug)&sc.score.eq(score)]
        stages=["All","Both arms\ndetected","Exact match"]
        if drug=="Oxaliplatin":
            stages.append("Binned\nmatch")
        for (stock,state),g in t.groupby(["stock","state"]):
            vals=g.set_index("stage").loc[["all","bidetected","matched"],"p_higher"].to_list()
            if drug=="Oxaliplatin":
                assert np.isclose(vals[-1],matching.loc[(stock,state,score,"exact"),"p_higher"])
                vals.append(matching.loc[(stock,state,score,"quartile"),"p_higher"])
            colour,off=(BLUE,-.025) if state=="S" else (AMBER,.025)
            ax.plot(np.arange(len(stages))+off,vals,color=colour,lw=.9,marker="o" if state=="S" else "^",ms=3,alpha=.75)
        ax.axhline(.5,lw=1,c=GREY,ls=":",zorder=0)
        ax.set(xlim=(-.16,len(stages)-.84),xticks=range(len(stages)),xticklabels=stages,ylim=(.44,.795),yticks=[.45,.5,.6,.7,.75])
        ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        ax.set_title(f"{drug} · {score}",fontsize=9.8,loc="left",fontweight="bold")
        if j==0:
            ax.set_ylabel("P(state score > G1-like score)\nwith half credit for ties",fontsize=8.2)
        if j==1:
            ax.legend([Line2D([],[],color=BLUE,marker="o",ms=3),Line2D([],[],color=AMBER,marker="^",ms=3)],
                      ["S phase","G2/M"],frameon=False,loc="upper right",fontsize=8)
    row=outer[3].subgridspec(1,2,wspace=.07)
    for j,drug in enumerate(["Paclitaxel","Oxaliplatin"]):
        ax=fig.add_subplot(row[0,j])
        labels=[]
        for i,(study,cohort) in enumerate(STUDY.items()):
            for order,(subset,description,marker,color) in enumerate([("all","All","o",GREY),("solid","Solid","D",BLUE)]):
                result=training.loc[(study,drug,subset)]
                y=3-i*2-order
                ax.plot([result.conc_lo,result.conc_hi],[y,y],color=color,lw=1.7)
                ax.plot(result.concordance,y,marker=marker,mec=color,mfc=color if result.passes_coverage else "white",ms=6)
                ax.text(.99,y,f"{result.concordance:.1%}",transform=ax.get_yaxis_transform(),ha="right",va="center",fontsize=9)
                labels.append(f"{cohort} · {description} ({result.training_lines})")
        ax.set_yticks([3,2,1,0],labels,fontsize=8.4)
        ax.axvline(.5,color=GREY,ls="--",lw=.9)
        ax.axhline(1.5,color="#d6dfe0",lw=.7)
        ax.set(xlim=(.30,.82),ylim=(-.55,3.6),xticks=[.3,.4,.5,.6,.7],xlabel="Held-out line-pair concordance (95% interval)")
        ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        ax.tick_params(axis="y",length=0)
        ax.spines["left"].set_visible(False)
        ax.set_title(("D    " if j==0 else "")+f"GDSC2 training population · {drug.lower()}",loc="left",fontweight="bold",fontsize=10)
    fig.savefig(OUT/"figure4.png",dpi=350);fig.savefig(OUT/"figure4.svg");plt.close(fig)


if __name__=="__main__":
    main()
