"""Manuscript figure for the frozen GDSC2-to-PDO benchmark."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent / "多药外测"
METHODS = {"Ridge": "Ridge", "ElasticNet": "Elastic net", "Rank50": "Rank50"}
COHORTS = [
    ("GSE103990", "GSE103990", "Bladder · intact organoids"),
    ("GSE280749", "GSE280749", "Urinary tract · dissociated cells"),
    ("Tiriac 2018", "Tiriac", "Pancreas · intact organoids"),
    ("HRA002013", "Changhai", "Pancreas · dissociated cells"),
]
INK, MUTED, RULE, BLUE, AMBER = "#152c39", "#465963", "#c6d1d4", "#126872", "#965026"


def signed(value):
    return "0.0" if abs(value) < .05 else f"{value:+.1f}".replace("-", "−")


def label(fig, x, y, text, size=10, **kwargs):
    return fig.text(x, y, text, fontsize=size, va="center", **kwargs)


def panel(fig, x, y, letter, title):
    label(fig, x, y, letter, 14, weight="bold", color=BLUE)
    label(fig, x+.024, y, title, 13, weight="bold")


def hline(fig, x1, x2, y, color=RULE):
    fig.add_artist(Line2D([x1,x2],[y,y],transform=fig.transFigure,color=color,lw=.7))


def draw():
    scores = pd.read_csv(OUT/"逐药逐队列外测.csv")
    solid = scores.loc[scores.training.eq("solid") & scores.eligible].copy()
    ridge = solid.loc[solid.method.eq("Ridge")]
    overlap = pd.read_csv(OUT/"训练谱系变化_签名重叠.csv")
    shifts = pd.read_csv(OUT/"同株配对_实体瘤训练减全谱系.csv")
    repeated = ridge[ridge.groupby("cid").study.transform("nunique").ge(2)]
    assert ridge.group_id.nunique()==len(ridge)==66 and ridge.cid.nunique()==51
    assert len(overlap)==overlap.cid.nunique()==51
    assert not repeated.duplicated(["study","cid"]).any()
    assert repeated.cid.nunique()==11 and len(repeated)==26
    assert np.allclose(solid.concordance-solid.baseline, solid.delta, atol=1e-9)
    mins, maxes = repeated.delta_lo*100, repeated.delta_hi*100
    assert mins.min()>=-80 and maxes.max()<=60, (mins.min(),maxes.max())
    drugs = sorted(repeated.drug.unique(),key=str.casefold)
    style={"font.family":"Arial","font.size":10,"text.color":INK,"axes.labelcolor":INK,
           "xtick.color":MUTED,"ytick.color":INK,"pdf.fonttype":42,"axes.unicode_minus":True}
    with plt.rc_context(style):
        fig=plt.figure(figsize=(13.6,8.65),facecolor="white")
        panel(fig,.026,.955,"A","Performance against a fixed E2F baseline")
        label(fig,.026,.913,"Solid-tumour training · 51 drugs across 66 eligible protocol groups",10,color=MUTED)
        columns=[.026,.143,.212,.277,.357,.458]
        headers=["Method","Groups","Model","E2F","Paired Δ","Above E2F"]
        for j,(x,h) in enumerate(zip(columns,headers)):
            label(fig,x,.851,h,10,weight="bold",ha="left" if j==0 else "center")
        hline(fig,.026,.503,.830)
        for i,(method,name) in enumerate(METHODS.items()):
            g=solid[solid.method.eq(method)]
            values=[name,str(len(g)),f"{g.concordance.median():.1%}",f"{g.baseline.median():.1%}",
                    signed(100*g.delta.median())+" pp",str((g.delta>1e-10).sum())+"/"+str(len(g))]
            for j,(x,value) in enumerate(zip(columns,values)):
                label(fig,x,.798-i*.044,value,11,ha="left" if j==0 else "center",weight="bold" if i==0 else "normal")
        hline(fig,.026,.503,.686)
        label(fig,.026,.662,"Model and E2F columns show medians over each model’s eligible groups.",9,color=MUTED)
        label(fig,.026,.638,"Paired Δ is the median within-group difference in percentage points (pp).",9,color=MUTED)

        label(fig,.026,.614,"Rank50 uses 25 sensitivity-associated and 25 resistance-associated genes.",9,color=MUTED)

        panel(fig,.535,.955,"B","Effect of restricting the training population")
        q1,med,q3=np.quantile(100*overlap.replaced_fraction,[.25,.5,.75])
        label(fig,.535,.908,f"Rank50 genes replaced: median {med:.0f}% (IQR {q1:.0f}–{q3:.0f}%, 51 drugs)",10.4)
        label(fig,.535,.853,"Change in concordance: solid tumour minus all cell lines (pp)",10,weight="bold")
        ax=fig.add_axes([.662,.702,.233,.112])
        ax.axvline(0,color=MUTED,lw=.8,ls="--")
        for i,(method,name) in enumerate(METHODS.items()):
            v=100*shifts.loc[shifts.method.eq(method)&shifts.both_eligible,"solid_minus_all"]
            lo,m,hi=v.quantile([.25,.5,.75])
            ax.plot([lo,hi],[i,i],color=BLUE,lw=2.3,solid_capstyle="butt")
            ax.plot(m,i,"D",ms=5,color=BLUE,zorder=3)
            ax.text(-.04,i,f"{name}  (n={len(v)})",transform=ax.get_yaxis_transform(),ha="right",va="center",fontsize=9.5)
            ax.text(1.045,i,signed(m),transform=ax.get_yaxis_transform(),va="center",fontsize=10,weight="bold")
        ax.set(xlim=(-10,10),ylim=(2.5,-.5),yticks=[],xticks=[-10,-5,0,5,10])
        ax.tick_params(axis="x",length=2,labelsize=9,pad=3)
        ax.spines[["left","top","right"]].set_visible(False)
        ax.spines["bottom"].set_color(RULE)
        label(fig,.535,.638,"Diamonds show medians and lines span the interquartile range across groups.",9,color=MUTED)

        panel(fig,.026,.573,"C","Ridge versus E2F for the 11 drugs tested in multiple studies")
        label(fig,.026,.536,"Difference in line-pair concordance (pp), with paired 95% donor-bootstrap intervals",10,color=MUTED)
        positions=[.132,.345,.558,.771]
        for j,((study,title,material),x) in enumerate(zip(COHORTS,positions)):
            sub=repeated[repeated.study.eq(study)].set_index("drug")
            assert not sub.empty
            nmin,nmax=sub.donors.min(),sub.donors.max()
            count=str(nmin) if nmin==nmax else f"{nmin}–{nmax}"
            width=.183
            label(fig,x+width/2,.481,title,11.5,weight="bold",ha="center")
            label(fig,x+width/2,.453,material,9.3,ha="center")
            label(fig,x+width/2,.427,count+" donors",9.3,color=MUTED,ha="center")
            ax=fig.add_axes([x,.112,width,.293])
            for i,drug in enumerate(drugs):
                if i%2==0: ax.axhspan(i-.5,i+.5,color="#eef3f3",lw=0,zorder=-2)
                if drug not in sub.index:continue
                r=sub.loc[drug]
                gain=r.delta>1e-10
                color=BLUE if gain else AMBER
                ax.hlines(i,100*r.delta_lo,100*r.delta_hi,color=color,lw=1.4)
                ax.plot([100*r.delta_lo,100*r.delta_hi],[i,i],ls="none",marker="|",ms=4.3,mew=1,color=color)
                ax.plot(100*r.delta,i,marker="o" if gain else "s",ms=5.5,color=color,ls="none",zorder=3)
            ax.axvline(0,color="#4c5d66",ls=(0,(3,3)),lw=.85,zorder=0)
            ax.set(xlim=(-80,60),ylim=(len(drugs)-.5,-.5))
            ax.xaxis.set_major_locator(FixedLocator([-80,-40,0,40,60]))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos: str(int(v)).replace("-","−") if v<=0 else f"+{v:.0f}"))
            ax.set_yticks(np.arange(len(drugs)),drugs if j==0 else [""]*len(drugs))
            ax.tick_params(axis="y",length=0,pad=7,labelsize=10)
            ax.tick_params(axis="x",length=3,labelsize=9,pad=4)
            ax.spines[["top","left","right"]].set_visible(False)
            ax.spines["bottom"].set_color(RULE)
        handles=[Line2D([],[],ls="none",marker=m,color=c,ms=6,label=t)
                 for m,c,t in [("o",BLUE,"Ridge above E2F"),("s",AMBER,"Ridge at or below E2F")]]
        fig.legend(handles=handles,loc="center left",bbox_to_anchor=(.022,.047),ncol=2,frameon=False,fontsize=9.5,
                   handletextpad=.35,columnspacing=1.2)
        label(fig,.419,.047,"Blank cells indicate no eligible same-drug test in that study.",9.5,color=MUTED)
        for suffix in ("pdf","png"):
            fig.savefig(OUT/("跨队列药物对比."+suffix),dpi=340,facecolor="white")
        plt.close(fig)


if __name__=="__main__":
    draw()
