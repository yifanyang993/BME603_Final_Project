from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import ticker
from matplotlib.colors import Normalize
from matplotlib.patches import Patch
from genetrank_figures import model_figures

BLUE, ORANGE = "#17658A", "#BA581E"
WIDTH = 6.65
FATES = ("Sensitive", "Persister")
SET2 = ("#66c2a5", "#fc8d62")
DE_BLUE, DE_RED = "#1f77b4", "#d62728"


def expression_volcano(ax, screen, q_cutoff):
    evidence = -np.log10(screen.q_bh)
    significant = screen.q_bh.lt(q_cutoff)
    ax.scatter(screen.loc[~significant, "delta"], evidence.loc[~significant],
               s=6, color="#c8c8c8", alpha=.6, linewidths=0)
    ax.axhline(-np.log10(q_cutoff), color="grey", ls="--", lw=.8)
    ax.axvline(0, color="grey", ls="--", lw=.7)
    styles = {
        -1: ("Lower in persister", DE_BLUE, (7, 8), "left"),
        1: ("Higher in persister", DE_RED, (-7, 8), "right"),
        0: ("Zero mean difference", "#777777", (7, 8), "left"),
    }
    discoveries = screen.loc[significant]
    for direction, group in discoveries.groupby(np.sign(discoveries.delta), sort=True):
        label, color, offset, align = styles[direction]
        ax.scatter(group.delta, evidence.loc[group.index], color=color, s=21,
                   linewidths=0, label=f"{label} ({len(group)})")
        index = group.stratified_z.abs().idxmax()
        ax.annotate(
            group.at[index, "feature"], (group.at[index, "delta"], evidence.at[index]),
            xytext=offset, textcoords="offset points", ha=align, va="bottom",
            arrowprops={"arrowstyle": "-", "color": color, "lw": .6, "shrinkB": 3},
            color=color, fontsize=9, fontstyle="italic",
        )
    ax.set(xlabel="Stratified mean difference (persister − sensitive)",
           ylabel=r"$-\log_{10}$(BH q)")
    ax.set_ylim(bottom=0, top=max(1.65, evidence.max() * 1.20))
    if significant.any():
        ax.legend(loc="upper center", ncols=2, fontsize=8)


def clone_heatmap(fig, ax, expression, clones):
    centered = expression.sub(expression.mean(axis=1), axis=0)
    sd = expression.std(axis=1, ddof=0)
    standardized = centered.div(sd.where(sd > 0), axis=0).fillna(0)
    labels = []
    for i, fate in enumerate(FATES):
        ids = clones.loc[clones.fate.eq(fate)].sort_values(["cells", "clone"]).clone
        image = ax.imshow(standardized.loc[:, ids], aspect="auto", interpolation="nearest",
                          cmap="RdBu_r", vmin=-2, vmax=2,
                          extent=(i, i + 1, len(expression) - .5, -.5))
        labels.append(f"{fate} ({len(ids)} clones)")
    ax.axvline(1, color="white", lw=1.8)
    ax.grid(False)
    ax.set(xlim=(0, 2), xticks=[.5, 1.5], xticklabels=labels,
           yticks=np.arange(len(expression)), yticklabels=expression.index)
    fig.colorbar(image, ax=ax, pad=.025, label="Within-feature z score",
                 ticks=[-2, -1, 0, 1, 2], extend="both")


def expression_dotplot(fig, ax, discoveries):
    groups = [fate.lower() for fate in FATES]
    mean = discoveries[[f"{group}_mean" for group in groups]].to_numpy()
    fraction = discoveries[[f"{group}_detected_clone_fraction" for group in groups]].to_numpy()
    y, x = np.indices(mean.shape)
    area = 175
    dots = ax.scatter(x.ravel(), y.ravel(), c=mean.ravel(), s=area * fraction.ravel(),
                      cmap="Reds", vmin=0, edgecolors="#a5a5a5", linewidths=.55, zorder=3)
    ax.set(xlim=(-.42, 1.42), ylim=(len(discoveries) - .5, -.5),
           xticks=[0, 1], xticklabels=FATES, yticks=np.arange(len(discoveries)),
           yticklabels=discoveries.feature)
    fig.colorbar(dots, ax=ax, pad=.025, label="Mean expression")
    sizes = (.25, .50, 1.)
    keys = [ax.scatter([], [], s=area * f, color="#e3e3e3", edgecolors="#a5a5a5",
                       linewidths=.55, label=f"{f:.0%}") for f in sizes]
    ax.legend(handles=keys, title="Clones with detectable expression", ncols=3,
              loc="upper center", bbox_to_anchor=(.5, -.10), fontsize=8, title_fontsize=8)


def violin_points(ax, values, position, color, width, rng):
    if len(values) > 1 and np.ptp(values) > 0:
        violin = ax.violinplot(values, positions=[position], widths=width, showextrema=False)
        violin["bodies"][0].set(facecolor=color, edgecolor="#494949", alpha=.78, linewidth=.75)
    jitter = rng.uniform(-width / 5, width / 5, len(values))
    ax.scatter(position + jitter, values, color="black", s=4, alpha=.25, linewidths=0, zorder=3)
    ax.hlines(np.median(values), position - width / 5, position + width / 5,
              color="#292929", lw=1.4, zorder=4)


def example_violins(ax, screen, expression, clones, rng):
    nonzero = screen.loc[screen.delta.ne(0)]
    examples = nonzero.groupby(np.sign(nonzero.delta), sort=False).head(1).feature
    if examples.empty:
        examples = screen.feature.head(1)
    for i, feature in enumerate(examples):
        for offset, fate, color in zip((-.20, .20), FATES, SET2):
            ids = clones.loc[clones.fate.eq(fate), "clone"]
            violin_points(ax, expression.loc[feature, ids].to_numpy(), i + offset, color, .37, rng)
    ax.set(xlim=(-.55, len(examples) - .45), xticks=np.arange(len(examples)), xticklabels=examples,
           ylabel="Mean log-normalized expression")
    ax.set_ylim(bottom=0)
    ax.legend(handles=[Patch(facecolor=color, label=fate) for fate, color in zip(FATES, SET2)],
              loc="upper right", fontsize=8)


def resampled_effects(ax, discoveries):
    y = np.arange(len(discoveries))
    colors = np.select([discoveries.delta.lt(0), discoveries.delta.gt(0)],
                       [DE_BLUE, DE_RED], default="#777777")
    ax.axvline(0, color="grey", linestyle="--", lw=.8)
    ax.hlines(y, discoveries.one_cell_delta_q025, discoveries.one_cell_delta_q975,
              color=colors, alpha=.65, lw=2.4)
    ax.scatter(discoveries.delta, y, color=colors, s=21, zorder=3)
    ax.set(ylim=(len(discoveries) - .5, -.5), yticks=y, yticklabels=discoveries.feature,
           xlabel="Stratified mean difference")


def sampling_balance(ax, clones):
    bins = ["2-4", "5-16", "17+", "Outside"]
    size = clones.size_bin.where(clones.in_primary, "Outside")
    proportions = pd.crosstab(clones.fate, size, normalize="index").reindex(
        index=FATES, columns=bins, fill_value=0)
    base = np.zeros(len(FATES))
    for name, label, color in zip(bins, ("2–4", "5–16", "17+", "Outside range"),
                                  ("#1f77b4", "#ff7f0e", "#2ca02c", "#c7c7c7")):
        ax.bar(FATES, proportions[name], bottom=base, color=color, label=label, width=.65)
        base += proportions[name]
    ax.set(ylim=(0, 1), ylabel="Fraction of clones")
    ax.legend(ncols=2, fontsize=7.5, loc="upper center", bbox_to_anchor=(.5, -.12))


def sampling(data, tables, figures, q_cutoff):
    clones = pd.read_csv(data / "day0_clones.tsv", sep="\t")
    primary = clones.loc[clones.in_primary]
    screen = pd.read_csv(tables / "clone_expression_screen.tsv", sep="\t")
    discoveries = screen.loc[screen.q_bh.lt(q_cutoff)].join(
        pd.read_csv(tables / "pretreatment_figure_data.tsv", sep="\t").set_index("feature"),
        on="feature", validate="one_to_one")
    expression = pd.read_csv(data / "clone_mean_log_expression.tsv.gz", sep="\t", index_col=0)
    rng = np.random.default_rng(603)
    with plt.rc_context({
        "font.size": 10, "axes.labelcolor": "black", "axes.edgecolor": "#888888",
        "axes.linewidth": .7, "xtick.color": "#333333", "ytick.color": "#333333",
        "axes.grid": True, "axes.grid.axis": "y", "grid.color": "#dddddd", "grid.linewidth": .6,
        "axes.axisbelow": True, "figure.constrained_layout.w_pad": .10,
        "figure.constrained_layout.h_pad": .09, "axes.titlelocation": "left", "axes.titlesize": 11,
        "axes.titlepad": 8, "axes.titleweight": "normal",
    }):
        fig = plt.figure(figsize=(15.5, 11.2), layout="constrained")
        rows = fig.add_gridspec(3, 1, height_ratios=[1.16, 1.2, 1])
        top = rows[0].subgridspec(1, 2, width_ratios=[1, 1.10])
        middle = rows[1].subgridspec(1, 3, width_ratios=[1, .90, 1.10])
        bottom = rows[2].subgridspec(1, 4)
        panels = [fig.add_subplot(slot) for row in (top, middle, bottom) for slot in row]
        labels = (
            "Differential expression", "Significant genes across clones",
            "Expression and detection", "Examples in each direction", "One cell per clone",
            "Clone-size composition", "Library size", "Detected RNA features", "Mitochondrial QC",
        )
        for letter, ax, label in zip("ABCDEFGHI", panels, labels):
            ax.set_title(f"{letter}  {label}")

        expression_volcano(panels[0], screen, q_cutoff)
        example_violins(panels[3], screen, expression, primary, rng)
        sampling_balance(panels[5], clones)
        metrics = (("median_umi", "Median UMIs per cell"),
                   ("median_detected_features", "Median features per cell"),
                   ("median_pct_mito", "Median mitochondrial UMIs (%)"))
        for ax, (column, ylabel) in zip(panels[6:], metrics):
            for i, (fate, color) in enumerate(zip(FATES, SET2)):
                violin_points(ax, primary.loc[primary.fate.eq(fate), column].to_numpy(), i, color, .68, rng)
            ax.set(xlim=(-.6, 1.6), xticks=[0, 1], xticklabels=FATES, ylabel=ylabel)
            ax.yaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,g}"))

        if discoveries.empty:
            for ax in (panels[1], panels[2], panels[4]):
                ax.text(.5, .5, f"No features passed BH q < {q_cutoff:g}", transform=ax.transAxes,
                        ha="center", va="center")
                ax.set_axis_off()
        else:
            clone_heatmap(fig, panels[1], expression.loc[discoveries.feature, primary.clone], primary)
            expression_dotplot(fig, panels[2], discoveries)
            resampled_effects(panels[4], discoveries)
        fig.savefig(figures / "figure1_clone_expression.png", dpi=320)
        plt.close(fig)


def ranking(tables, figures):
    c=pd.read_csv(tables / "candidate_summary.tsv", sep="\t").head(10).set_index("gene")
    scores=pd.read_csv(tables / "all_network_rankings.tsv", sep="\t")
    fig,(a,b)=plt.subplots(1,2,figsize=(WIDTH,3.02),layout="constrained",
                           gridspec_kw={"width_ratios":[1,1.16]})
    a.set_title("A   Rank across 32 settings")
    ys=np.arange(len(c))
    a.hlines(ys,c.best_rank,c.worst_rank,color="#81939C",lw=1.7)
    a.scatter(c.ppr_rank,ys,color=BLUE,s=28,zorder=3,label="Reference PPR")
    a.set(yticks=ys,yticklabels=c.index,ylim=(9.55,-.55),xlabel="Candidate rank (1 = highest)",
          xticks=[1,10,20,30],xlim=(-.5,max(32,c.worst_rank.max()+1)))
    a.xaxis.grid(True,color="#DDE3E5",lw=.55)
    a.set_axisbelow(True)
    b.set_title("B   Seed choice at restart 0.30")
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
    cb=fig.colorbar(im,ax=b,shrink=.78,aspect=23,pad=.035)
    cb.set_label("Rank",fontsize=8)
    cb.set_ticks([1,10,grid.max()] if grid.max()>10 else [1,grid.max()])
    fig.savefig(figures / "figure2_candidate_ranks.png", dpi=320)
    plt.close(fig)


def stability(tables, figures):
    g=pd.read_csv(tables / "pairwise_stability.tsv", sep="\t")
    ctrl=pd.read_csv(tables / "degree_matched_control.tsv", sep="\t").set_index("gene")
    fig,(a,b)=plt.subplots(1,2,figsize=(WIDTH,2.64),layout="constrained",
                           gridspec_kw={"width_ratios":[1,1.17]})
    a.set_title("A   Change one model setting")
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
    b.set_title("B   Connectivity and PPR")
    b.scatter(ctrl.strength,ctrl.target_ppr,s=13,color="#748B96",alpha=.68,linewidths=0)
    for gene,xy in [("POLA1",(-2,-12)),("TOR1AIP1",(4,4)),("NPM1",(-1,6))]:
        row=ctrl.loc[gene]
        b.scatter(row.strength,row.target_ppr,s=22,color=ORANGE,zorder=3)
        b.annotate(gene,(row.strength,row.target_ppr),xy, textcoords="offset points",
                   ha="right" if gene=="NPM1" else "left",fontsize=7.3)
    b.set(xscale="log",yscale="log",xlabel="Weighted degree",ylabel="Reference PPR probability")
    b.set_ylim(top=ctrl.target_ppr.max()*2.05)
    fig.savefig(figures / "figure3_stability_degree.png", dpi=320)
    plt.close(fig)


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    data, tables, figures = root / "data/processed", root / "results/tables", root / "results/figures"
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.4,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.edgecolor":"#69767D","axes.linewidth":.65,
                         "axes.labelcolor":"#263A44","xtick.color":"#344852","ytick.color":"#344852",
                         "legend.frameon":False,"figure.constrained_layout.w_pad":.055,
                         "figure.constrained_layout.h_pad":.045,"axes.titlelocation":"left",
                         "axes.titlesize":10,"axes.titleweight":"bold","axes.titlepad":7})
    sampling(data, tables, figures, q_cutoff=0.05)
    ranking(tables, figures)
    stability(tables, figures)
    model_figures(tables, figures, reference_r=.30, reference_pool=100, targets=["BRAF", "MAP2K1", "MAP2K2"])
