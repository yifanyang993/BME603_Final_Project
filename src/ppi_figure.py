from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TARGETS = ("BRAF", "MAP2K1", "MAP2K2")


def parse_args():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(
        description="Plot drug targets, leading candidates, and selected BRAF bridge proteins."
    )
    parser.add_argument("--candidates", type=Path,
                        default=root / "results/tables/candidate_summary.tsv",
                        help="Candidate summary produced by network.py")
    parser.add_argument("--edges", type=Path,
                        default=root / "data/processed/hippie_edges.tsv.gz",
                        help="Filtered HIPPIE edge table produced by network.py")
    parser.add_argument("--n-candidates", type=int, default=10,
                        help="Number of leading reference PPR candidates to include")
    parser.add_argument("--cutoff", type=float, default=0.72,
                        help="Minimum HIPPIE confidence for displayed edges")
    parser.add_argument("--output-stem", type=Path,
                        default=root / "results/figures/ppi_targets_candidates",
                        help="Output path without extension; PNG and PDF are written")
    parser.add_argument("--table-dir", type=Path, default=root / "results/tables",
                        help="Directory for the displayed node and edge TSV files")
    return parser.parse_args()


def load_graph_inputs(candidate_path, edge_path, n_candidates, cutoff):
    candidates = pd.read_csv(candidate_path, sep="\t")
    required_candidates = {"gene", "ppr_rank"}
    if not required_candidates.issubset(candidates.columns):
        raise ValueError(f"Candidate table must contain columns: {sorted(required_candidates)}")
    candidates = candidates.sort_values(["ppr_rank", "gene"]).head(n_candidates).copy()
    candidates = candidates[~candidates.gene.isin(TARGETS)]
    if candidates.empty:
        raise ValueError("No candidate genes remain after excluding target proteins.")

    edges = pd.read_csv(edge_path, sep="\t")
    required_edges = {"a", "b", "weight"}
    if not required_edges.issubset(edges.columns):
        raise ValueError(f"Edge table must contain columns: {sorted(required_edges)}")
    edges = edges.loc[edges.weight >= cutoff, ["a", "b", "weight"]].copy()
    # Keep one undirected record per pair, even if the input format changes later.
    edges[["a", "b"]] = np.sort(edges[["a", "b"]].to_numpy(dtype=str), axis=1)
    edges = edges.groupby(["a", "b"], as_index=False).weight.max()

    candidate_genes = set(candidates.gene)
    target_genes = set(TARGETS)
    core_genes = candidate_genes | target_genes
    neighbors = {}
    confidence = {}
    for edge in edges.itertuples(index=False):
        neighbors.setdefault(edge.a, set()).add(edge.b)
        neighbors.setdefault(edge.b, set()).add(edge.a)
        confidence[(edge.a, edge.b)] = edge.weight

    # Keep one strongest two-edge BRAF path per candidate to limit clutter.
    bridge_pairs = set()
    for gene in candidates.gene:
        shared = (neighbors.get("BRAF", set()) & neighbors.get(gene, set())) - core_genes
        if not shared:
            continue
        def path_score(connector):
            pair1 = tuple(sorted(("BRAF", connector)))
            pair2 = tuple(sorted((connector, gene)))
            return confidence[pair1] * confidence[pair2]
        connector = max(sorted(shared), key=path_score)
        bridge_pairs.add(("BRAF", connector))
        bridge_pairs.add((connector, gene))

    connector_genes = {gene for pair in bridge_pairs for gene in pair} - core_genes
    graph_genes = core_genes | connector_genes
    direct_edges = edges.loc[edges.a.isin(core_genes) & edges.b.isin(core_genes)]
    bridge_edges = pd.DataFrame(
        [(a, b, confidence[tuple(sorted((a, b)))]) for a, b in sorted(bridge_pairs)],
        columns=["a", "b", "weight"],
    )
    displayed_edges = pd.concat([direct_edges, bridge_edges], ignore_index=True)
    displayed_edges = displayed_edges.drop_duplicates(["a", "b"], keep="first")

    candidate_info = candidates.set_index("gene")
    rows = []
    for gene in sorted(graph_genes):
        if gene in target_genes:
            role = "Drug target"
            rank = np.nan
            delta = np.nan
        elif gene in candidate_genes:
            role = "Candidate"
            rank = candidate_info.at[gene, "ppr_rank"]
            delta = candidate_info.at[gene, "delta"] if "delta" in candidate_info else np.nan
        else:
            role = "BRAF bridge"
            rank = np.nan
            delta = np.nan
        rows.append((gene, role, rank, delta))
    node_table = pd.DataFrame(rows, columns=["gene", "role", "ppr_rank", "expression_delta"])

    def edge_role(row):
        a_role = node_table.set_index("gene").at[row.a, "role"]
        b_role = node_table.set_index("gene").at[row.b, "role"]
        return "—".join(sorted((a_role, b_role)))

    displayed_edges["edge_type"] = displayed_edges.apply(edge_role, axis=1)
    return node_table, displayed_edges


def column_positions(genes, count):
    """Place labels evenly in a vertical column with a little padding at both ends."""
    if count == 1:
        return {genes[0]: 0.0}
    # Preserve the displayed order from top to bottom (rank 1 first).
    ys = (count - 1) / 2 - np.arange(count, dtype=float)
    return dict(zip(genes, ys))


def draw_graph(nodes, edges, output_stem, cutoff):
    targets = nodes.loc[nodes.role.eq("Drug target"), "gene"].tolist()
    candidates = (nodes.loc[nodes.role.eq("Candidate")]
                  .sort_values(["ppr_rank", "gene"]).gene.tolist())
    connectors = sorted(nodes.loc[nodes.role.eq("BRAF bridge"), "gene"].tolist())
    # Three columns show the selected indirect BRAF paths explicitly.
    positions = {}
    for x, genes in ((0.0, targets), (1.8, connectors), (3.6, candidates)):
        y_map = column_positions(genes, len(genes))
        positions.update({gene: (x, y) for gene, y in y_map.items()})

    max_column = max(len(targets), len(candidates))
    height = max(4.0, 0.36 * max_column)
    fig, ax = plt.subplots(figsize=(10.5, height + 1.0))
    fig.subplots_adjust(left=0.09, right=0.91, top=0.82, bottom=0.20)
    fig.text(0.08, 0.965, "Protein–protein interaction graph", ha="left", va="top",
             fontsize=13, weight="bold", color="#263A44")
    fig.text(0.08, 0.915,
             f"Targets and top {len(candidates)} PPR candidates · HIPPIE confidence ≥ {cutoff:g} · "
             "direct edges plus one selected BRAF bridge per candidate",
             ha="left", va="top", fontsize=8.7, color="#53636B")

    for edge in edges.itertuples(index=False):
        x1, y1 = positions[edge.a]
        x2, y2 = positions[edge.b]
        ax.plot([x1, x2], [y1, y2], color="#9AA9AF", alpha=0.55,
                linewidth=1.0, zorder=1)

    styles = {
        "Drug target": dict(marker="s", color="#D97924", size=115),
        "Candidate": dict(marker="o", color="#287A9B", size=86),
        "BRAF bridge": dict(marker="D", color="#C6CDD0", size=56),
    }
    for role, style in styles.items():
        group = nodes.loc[nodes.role.eq(role)]
        if group.empty:
            continue
        xy = np.array([positions[g] for g in group.gene])
        ax.scatter(xy[:, 0], xy[:, 1], marker=style["marker"], c=style["color"],
                   s=style["size"], edgecolors="white", linewidths=0.8, zorder=3,
                   label=f"{role} (n={len(group)})")
        for gene, (x, y) in zip(group.gene, xy):
            if role == "Candidate":
                label = gene
            else:
                label = gene
            dx = -0.13 if role == "Drug target" else 0.13
            ha = "right" if role == "Drug target" else "left"
            ax.annotate(label, (x, y), xytext=(dx * 72, 0), textcoords="offset points",
                        ha=ha, va="center", fontsize=8.2, color="#263A44", zorder=4)

    ax.set_xlim(-0.65, 4.25)
    y_extent = max(1.0, max_column / 2 + 0.8)
    ax.set_ylim(-y_extent, y_extent)
    ax.axis("off")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.17), ncol=3,
              frameon=False, fontsize=8)
    output_stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_stem.with_suffix(".png"), dpi=320, bbox_inches="tight")
    fig.savefig(output_stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def main():
    args = parse_args()
    if args.n_candidates < 1:
        raise ValueError("--n-candidates must be at least 1")
    nodes, edges = load_graph_inputs(args.candidates, args.edges, args.n_candidates, args.cutoff)
    args.table_dir.mkdir(parents=True, exist_ok=True)
    nodes.to_csv(args.table_dir / "ppi_figure_nodes.tsv", sep="\t", index=False)
    edges.to_csv(args.table_dir / "ppi_figure_edges.tsv", sep="\t", index=False)
    draw_graph(nodes, edges, args.output_stem, args.cutoff)
    print(f"Saved graph with {len(nodes)} proteins and {len(edges)} interactions.")
    print(f"Figure: {args.output_stem.with_suffix('.png')} and {args.output_stem.with_suffix('.pdf')}")
    print(f"Tables: {args.table_dir / 'ppi_figure_nodes.tsv'} and {args.table_dir / 'ppi_figure_edges.tsv'}")


if __name__ == "__main__":
    main()



