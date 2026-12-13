from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, spearmanr

BLUE, RED, TEAL, PURPLE = "#256c96", "#be4437", "#148675", "#7a5596"
GRAY = "#788592"


def parameter_map(fig, ax, table, metric, cmap, reference_r):
    matrix = table.pivot(index="k", columns="restart", values=metric)
    surface = ax.pcolormesh(matrix.columns, matrix.index, matrix, cmap=cmap, shading="nearest",
                            rasterized=True)
    ax.axvline(reference_r, color="white", ls="--", lw=1.1, alpha=.9)
    ax.set(xlim=(.8, 0), yticks=matrix.index[::2].tolist() + [50],
           xlabel="Restart cutoff r  (sweep from 0.80)", ylabel="Shortlist size k")
    bar = fig.colorbar(surface, ax=ax, pad=.022)
    bar.ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0 if metric == "saturation" else 1))


def saturation_figure(table, reference_r, path):
    table = table.loc[table.method.eq("Genetrank") & table.tau.eq(3) & table.direction.eq("decreasing")]
    fig = plt.figure(figsize=(13.2, 7.4), layout="constrained")
    fig.suptitle("How restart probability and shortlist size change Genetrank coverage",
                 fontsize=15, fontweight="bold")
    layout = fig.add_gridspec(2, 4, height_ratios=(1.25, 1))
    axes = [fig.add_subplot(layout[0, :2]), fig.add_subplot(layout[0, 2:])]
    axes += [fig.add_subplot(layout[1, i]) for i in range(4)]

    axes[0].set_title("A  Saturation across the parameter grid")
    parameter_map(fig, axes[0], table, "saturation", "viridis", reference_r)
    axes[1].set_title("B  Relative saturation across the parameter grid")
    parameter_map(fig, axes[1], table, "relative_saturation", "magma", reference_r)

    for ax, letter, metric, label in [
        (axes[2], "C", "saturation", "Saturation"),
        (axes[3], "D", "relative_saturation", "Relative saturation"),
    ]:
        ax.set_title(f"{letter}  Vary k at fixed r")
        for rate, color in zip((.80, .30, .00), (PURPLE, TEAL, RED)):
            values = table.loc[table.restart.eq(rate)].sort_values("k")
            ax.plot(values.k, values[metric], color=color, lw=1.7, marker="o", ms=3,
                    label=f"r cutoff {rate:.2f}")
        ax.set(xlabel="Shortlist size k", ylabel=label, xticks=[5, 20, 35, 50], axisbelow=True)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        if letter == "C":
            ax.legend(fontsize=7, loc="upper left", frameon=False)
        ax.grid(axis="y")

    for ax, letter, metric, label in [
        (axes[4], "E", "saturation", "Saturation"),
        (axes[5], "F", "relative_saturation", "Relative saturation"),
    ]:
        ax.set_title(f"{letter}  Vary r at fixed k")
        for k, color in zip((5, 10, 20, 50), (BLUE, TEAL, RED, PURPLE)):
            values = table.loc[table.k.eq(k)].sort_values("restart", ascending=False)
            ax.step(values.restart, values[metric], where="post", color=color, lw=1.55, label=f"k = {k}")
        ax.axvline(reference_r, color=GRAY, lw=.8, ls="--", zorder=0)
        ax.set(xlim=(.80, 0), xlabel="Restart cutoff r", ylabel=label, xticks=[.8, .6, .4, .2, 0],
               axisbelow=True)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        if letter == "E":
            ax.legend(fontsize=7, loc="upper left", ncols=2, frameon=False)
        ax.grid(axis="y")
    fig.savefig(path, dpi=320, facecolor="white")
    plt.close(fig)


def pool_matrix(ax, report):
    methods = ["Expression |Z|", "PPR", "First hit", "Genetrank-AS", "Genetrank"]
    table = report.pivot(index="method", columns="candidate_pool", values="top10_overlap").loc[methods]
    im = ax.imshow(table, cmap="Blues", vmin=0, vmax=10, aspect="auto")
    for row, col in np.ndindex(table.shape):
        value = int(table.iloc[row, col])
        ax.text(col, row, f"{value}/10", ha="center", va="center",
                color="white" if im.norm(value) >= .67 else "#203448", fontweight="bold")
    ax.set(xticks=[0, 1], xticklabels=["100 vs 50", "100 vs 200"],
           yticks=range(len(table)), yticklabels=table.index, xlabel="Candidate pool comparison")
    ax.tick_params(length=0)


def rank_scatter(ax, table, x, y, xlabel, ylabel, labels):
    n = len(table)
    ax.plot([1, n], [1, n], color="#a5b1bb", ls="--", lw=1)
    ax.scatter(table[x], table[y], color="#788c9c", alpha=.62, s=15, linewidth=0)
    for gene, offset, color in labels:
        coordinate = table.loc[gene, [x, y]].to_numpy(dtype=float)
        ax.scatter(*coordinate, s=32, color=color, zorder=3)
        ax.annotate(gene, coordinate, xytext=offset, textcoords="offset points",
                    color=color, fontsize=8, ha="right" if offset[0] < 0 else "left", va="center",
                    arrowprops={"arrowstyle": "-", "color": color, "lw": .7, "shrinkB": 3})
    ticks = [1, 25, 50, 75, n]
    ax.set(xlim=(-3, n + 4), ylim=(n + 4, -3), xticks=ticks, yticks=ticks,
           xlabel=xlabel, ylabel=ylabel, axisbelow=True)
    ax.grid(axis="y")


def pair_heatmap(fig, ax, pairs, genes, reference_pool, reference_r, targets):
    selected = pairs.loc[pairs.pool_size.eq(reference_pool) & pairs.restart.eq(reference_r)]
    layers = [selected.pivot(index="gene", columns="target", values=label).loc[genes, targets]
              for label in ("ratio_xp", "ratio_px")]
    ratios = np.concatenate(layers, axis=1)
    with np.errstate(divide="ignore"):
        values = np.log(ratios)
    limit = np.ceil(np.abs(values[np.isfinite(values)]).max() * 2) / 2
    image = ax.imshow(np.clip(values, -limit, limit), cmap="RdBu_r", vmin=-limit, vmax=limit,
                      aspect="auto", interpolation="nearest")
    for i, j in np.ndindex(values.shape):
        val = values[i, j]
        label = f"{val:+.1f}" if np.isfinite(val) else "−∞"
        if label in {"-0.0", "+0.0"}:
            label = "0.0"
        ax.text(j, i, label, ha="center", va="center",
                fontsize=7.5, color="white" if abs(val) >= .61 * limit else "#243343")
    ax.axvline(2.5, color="white", lw=2.5)
    ax.set(xticks=np.arange(6), xticklabels=["BRAF", "MEK1", "MEK2"] * 2,
           yticks=np.arange(len(genes)), yticklabels=genes)
    ax.tick_params(axis="x", labelsize=8, length=0)
    ax.tick_params(axis="y", length=0)
    ax.text(.25, -.14, "Candidate → target", transform=ax.transAxes, ha="center", fontsize=8)
    ax.text(.75, -.14, "Target → candidate", transform=ax.transAxes, ha="center", fontsize=8)
    fig.colorbar(image, ax=ax, pad=.025, label="Log normalized hit ratio")


def edge_removal(ax, stress):
    names, before, after = [], [], []
    baseline = stress.loc[stress.experiment.str.startswith("reference_")].set_index("gene")
    cases = stress.loc[stress.removed_gene.notna(), ["removed_gene", "removed_target"]].drop_duplicates()
    for gene, target in cases.itertuples(index=False):
        selected = stress.loc[stress.removed_gene.eq(gene) & stress.removed_target.eq(target)].set_index("gene")
        names.append(f"{gene} – {target}")
        before.append(int(baseline.loc[gene, "rank"]))
        after.append(int(selected.loc[gene, "rank"]))
    y = np.arange(len(names))
    ax.hlines(y, before, after, color="#b7c1ca", lw=3, zorder=1)
    ax.scatter(before, y, color=BLUE, s=45, label="Reference", zorder=2)
    ax.scatter(after, y, color=RED, s=45, label="Edge removed", zorder=2)
    for i, values in enumerate(zip(before, after)):
        for x, color, offset in zip(values, (BLUE, RED), (7, -10)):
            ax.annotate(str(x), (x, i), xytext=(0, offset), textcoords="offset points",
                        color=color, fontsize=8, ha="center", va="center")
    ax.set(xlim=(min(before) - 3, max(after + before) + 5), ylim=(len(names) - .4, -.6),
           yticks=y, yticklabels=names, xlabel="Genetrank rank in the fixed pool of 100")
    ax.legend(loc="upper right", frameon=False, fontsize=8)


def endpoint_recovery(ax, summary):
    n = len(summary)
    marker_count = int(summary.endpoint_marker.sum())
    k = np.arange(n + 1)
    lower, upper = hypergeom.ppf(.025, n, marker_count, k), hypergeom.ppf(.975, n, marker_count, k)
    ax.fill_between(k, lower, upper, color="#dce3eb", alpha=.9, step="post",
                    label="95% pointwise random range")
    for column, name, color in [("expression_rank", "Expression |Z|", TEAL),
                                 ("genetrank_rank", "Genetrank", RED), ("ppr_rank", "PPR", BLUE)]:
        markers = summary.sort_values(column).endpoint_marker.to_numpy(dtype=int)
        ax.step(k, np.r_[0, markers.cumsum()], where="post", label=name, color=color, lw=1.75)
    ax.axvline(10, color=GRAY, ls="--", lw=.8)
    ax.set(xlim=(0, n), ylim=(0, marker_count + .35), yticks=np.arange(marker_count + 1),
           xlabel="Top k candidates", ylabel=f"Endpoint markers recovered (of {marker_count})",
           axisbelow=True)
    ax.legend(loc="lower right", frameon=False, fontsize=7)
    ax.grid(axis="y")


def diagnostics_figure(summary, report, pairs, stress, reference_pool, reference_r, targets, path):
    fig, axes = plt.subplots(2, 3, figsize=(14.6, 8.8), layout="constrained")
    fig.suptitle("What changes Genetrank rankings and what the shortlist recovers",
                 fontsize=15, fontweight="bold")
    a, b, c, d, e, f = axes.ravel()
    a.set_title("A  Candidate pool changes")
    pool_matrix(a, report)
    b.set_title("B  Effect of zero-restart normalization")
    rank_scatter(b, summary, "genetrank_as_rank", "genetrank_rank",
                 "Genetrank-AS rank", "Genetrank rank",
                 [("POLA1", (-24, -8), RED), ("TOR1AIP1", (-44, -27), BLUE),
                  ("RPS24", (9, -7), TEAL)])
    c.set_title("C  Bidirectional scores for selected genes")
    genes = list(dict.fromkeys(summary.nsmallest(4, "genetrank_rank").index.tolist() + ["IL1RAPL1", "RPS24"]))
    pair_heatmap(fig, c, pairs, genes, reference_pool, reference_r, targets)

    d.set_title("D  Raise HIPPIE cutoff from 0.72 to 0.73")
    thresholds = stress.loc[stress.experiment.str.endswith("_shared")].pivot(
        index="gene", columns="experiment", values="rank")
    rank_scatter(d, thresholds, "cutoff_0.72_shared", "cutoff_0.73_shared",
                 f"Rank at 0.72 ({len(thresholds)} shared genes)", "Rank at 0.73",
                 [("POLA1", (15, 9), RED), ("TOR1AIP1", (15, -8), BLUE)])
    rho = spearmanr(thresholds.iloc[:, 0], thresholds.iloc[:, 1]).statistic
    d.text(.95, .95, f"Spearman ρ = {rho:.2f}", transform=d.transAxes, ha="right", va="top",
           fontsize=8, bbox={"facecolor": "white", "edgecolor": "none", "alpha": .9})
    e.set_title("E  Remove one direct interaction")
    edge_removal(e, stress)
    f.set_title("F  Same-study endpoint marker recovery")
    endpoint_recovery(f, summary)
    fig.savefig(path, dpi=320, facecolor="white")
    plt.close(fig)


def model_figures(tables, figures, reference_r, reference_pool, targets):
    with plt.rc_context({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
        "axes.spines.right": False, "axes.edgecolor": "#8292a0", "axes.linewidth": .8,
        "axes.labelcolor": "#273b4a", "xtick.color": "#334c5e", "ytick.color": "#334c5e",
        "figure.constrained_layout.w_pad": .12, "figure.constrained_layout.h_pad": .10,
        "axes.titlelocation": "left", "axes.titlesize": 11, "axes.titleweight": "bold",
        "axes.titlepad": 8, "grid.color": "#e4eaf0", "grid.linewidth": .75,
    }):
        saturation_figure(pd.read_csv(tables / "genetrank_saturation.tsv", sep="\t"), reference_r,
                          figures / "figure4_genetrank_saturation.png")
        diagnostics_figure(pd.read_csv(tables / "genetrank_candidate_summary.tsv", sep="\t").set_index("gene"),
                           pd.read_csv(tables / "candidate_pool_stability.tsv", sep="\t"),
                           pd.read_csv(tables / "genetrank_pair_scores.tsv.gz", sep="\t"),
                           pd.read_csv(tables / "genetrank_edge_stress.tsv", sep="\t"),
                           reference_pool, reference_r, targets, figures / "figure5_genetrank_diagnostics.png")


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    model_figures(root / "results/tables", root / "results/figures", reference_r=.30, reference_pool=100,
                  targets=["BRAF", "MAP2K1", "MAP2K2"])
