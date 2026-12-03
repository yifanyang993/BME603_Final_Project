"""Generate publication-size figures from the exported tables."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import ticker
from matplotlib.colors import Normalize
from scipy.stats import spearmanr
from expression import DATA, TAB, FIG

BLUE, ORANGE, GRAY = "#17658A", "#BA581E", "#56636B"
WIDTH = 6.65


def tab(name):
    return pd.read_csv(TAB / (name + ".tsv"), sep="\t")


def write(fig, name):
    FIG.mkdir(exist_ok=True, parents=True)
    fig.savefig(FIG / (name + ".png"), dpi=320)
    plt.close(fig)


def title(ax, text):
    ax.set_title(text, loc="left", pad=7, fontsize=10, fontweight="bold")


def sampling():
    g = pd.read_csv(DATA / "day0_clones.tsv", sep="\t")
    de = tab("clone_expression_screen")
    focal = de.iloc[0].feature
    ex = pd.read_csv(DATA / "clone_mean_log_expression.tsv.gz", sep="\t", index_col=0)
    fig, (a,b) = plt.subplots(1,2, figsize=(WIDTH, 2.58), layout="constrained",
                              gridspec_kw={"width_ratios":[1.1,1]})
    title(a, "A   Cells sampled per clone")
    kept = g.loc[g.in_primary, "cells"]
    a.axvspan(kept.min(), kept.max(), color="#E9EFF1", zorder=0)
    for fate, color, ls in [("Persister", ORANGE, "-"), ("Sensitive", BLUE, "--")]:
        x,count = np.unique(g.loc[g.fate==fate, "cells"], return_counts=True)
        a.step(np.r_[x[0],x],np.r_[0,np.cumsum(count)/sum(count)],where="post",
               label=f"{fate}  (n = {sum(count)})", color=color,ls=ls,lw=1.7)
    a.set(xscale="log", xlabel="Day-0 cells per clone", ylabel="Cumulative fraction of clones",
          ylim=(-.025,1.035),xlim=(.86,210),xticks=[1,2,4,16,64,177])
    a.xaxis.set_major_formatter(ticker.ScalarFormatter())
    a.xaxis.set_minor_locator(ticker.NullLocator())
    a.legend(loc="lower right", fontsize=7.5)
    title(b, f"B   {focal} at day 0")
    rng=np.random.default_rng(1)
    for i,(fate,color) in enumerate([("Sensitive",BLUE),("Persister",ORANGE)]):
        subset=g[g.in_primary & g.fate.eq(fate)]
        vals=ex.loc[focal,subset.clone].to_numpy(dtype=float)
        b.scatter(i+rng.uniform(-.22,.22,len(vals)),vals,color=color,s=10,
                  alpha=.48 if i==0 else .85,linewidth=0,rasterized=True)
        b.plot([i-.24,i+.24], [np.median(vals)]*2, color="black",lw=1.7)
    b.set(xticks=[0,1],xticklabels=["Sensitive\n(n = 365)","Persister\n(n = 17)"],
          xlim=(-.55,1.55), ylabel="Mean log-normalized expression")
    write(fig,"figure1_clone_expression")


def ranking():
    c=tab("candidate_summary").head(10).set_index("gene")
    scores=tab("all_network_rankings")
    fig,(a,b)=plt.subplots(1,2,figsize=(WIDTH,3.02),layout="constrained",
                           gridspec_kw={"width_ratios":[1,1.16]})
    title(a,"A   Rank across 32 settings")
    ys=np.arange(len(c))
    a.hlines(ys,c.best_rank,c.worst_rank,color="#81939C",lw=1.7)
    a.scatter(c.ppr_rank,ys,color=BLUE,s=28,zorder=3,label="Reference PPR")
    a.set(yticks=ys,yticklabels=c.index,ylim=(9.55,-.55),xlabel="Candidate rank (1 = highest)",
          xticks=[1,10,20,30],xlim=(-.5,max(32,c.worst_rank.max()+1)))
    a.xaxis.grid(True,color="#DDE3E5",lw=.55)
    a.set_axisbelow(True)
    title(b,"B   Seed choice at restart 0.30")
    seeds=["BRAF","MEK","Targets","MAPK core"]
    ranks=scores.query("method=='PPR' and restart==.3").pivot(index="gene",columns="seed",values="rank")
    grid=ranks.loc[c.index,seeds].values
    im=b.imshow(grid,aspect="auto",cmap="Blues_r",norm=Normalize(vmin=1,vmax=grid.max()),
                interpolation="nearest")
    for i,j in np.ndindex(grid.shape):
        b.text(j,i,str(grid[i,j]),ha="center",va="center",
               color="white" if im.norm(grid[i,j])<.49 else "#16242B",fontsize=8)
    b.set(xticks=range(4),xticklabels=["BRAF","MEK","Targets","MAPK\ncore"],yticks=[])
    b.tick_params(axis="x",length=0)
    for sp in b.spines.values(): sp.set_visible(False)
    # Each tile carries its exact rank. The color scale is also labeled.
    cb=fig.colorbar(im,ax=b,shrink=.78,aspect=23,pad=.035)
    cb.set_label("Rank",fontsize=8)
    cb.set_ticks([1,10,grid.max()] if grid.max()>10 else [1,grid.max()])
    write(fig,"figure2_candidate_ranks")


def stability():
    g=tab("pairwise_stability")
    ctrl=tab("degree_matched_control").set_index("gene")
    fig,(a,b)=plt.subplots(1,2,figsize=(WIDTH,2.64),layout="constrained",
                           gridspec_kw={"width_ratios":[1,1.17]})
    title(a,"A   Change one model setting")
    rng=np.random.default_rng(1)
    queries=["seed_a == seed_b and restart_a == restart_b",
             "seed_a == seed_b and method_a == method_b",
             "restart_a == restart_b and method_a == method_b"]
    for i,query in enumerate(queries):
        v=g.query(query).spearman.to_numpy()
        a.scatter(v,i+rng.uniform(-.17,.17,len(v)),s=11,alpha=.55,color=BLUE,linewidth=0)
        a.plot([np.median(v)]*2,[i-.22,i+.22],color="black",lw=1.8)
    a.set(yticks=range(3),yticklabels=["Walk rule","Restart","Seeds"],ylim=(2.55,-.55),
          xlim=(.75,1.015),xlabel="Spearman rank correlation",xticks=[.8,.9,1.])
    title(b,"B   Connectivity and PPR")
    b.scatter(ctrl.strength,ctrl.target_ppr,s=13,color="#748B96",alpha=.68,linewidths=0)
    for gene,xy in [("POLA1",(-2,-12)),("TOR1AIP1",(4,4)),("NPM1",(-1,6))]:
        row=ctrl.loc[gene]
        b.scatter(row.strength,row.target_ppr,s=22,color=ORANGE,zorder=3)
        b.annotate(gene,(row.strength,row.target_ppr),xy, textcoords="offset points",
                   ha="right" if gene=="NPM1" else "left",fontsize=7.3)
    b.set(xscale="log",yscale="log",xlabel="Weighted degree",ylabel="Reference PPR probability")
    b.set_ylim(top=ctrl.target_ppr.max()*2.05)
    write(fig,"figure3_stability_degree")


if __name__ == "__main__":
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.4,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.edgecolor":"#69767D","axes.linewidth":.65,
                         "axes.labelcolor":"#263A44","xtick.color":"#344852","ytick.color":"#344852",
                         "legend.frameon":False,"figure.constrained_layout.w_pad":.055,
                         "figure.constrained_layout.h_pad":.045})
    sampling()
    ranking()
    stability()
