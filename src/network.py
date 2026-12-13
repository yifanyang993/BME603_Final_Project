from itertools import combinations
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.sparse import csgraph
from openpyxl import load_workbook


def load_inputs(raw, data, min_cutoff):
    hgnc = pd.read_csv(raw / "hgnc_complete_set_2026-10-06.tsv", sep="\t", dtype=str,
                       keep_default_na=False, usecols=["symbol", "status", "prev_symbol", "entrez_id", "ensembl_gene_id"])
    hgnc = hgnc[hgnc.status.eq("Approved")]
    by_id = hgnc[hgnc.entrez_id.ne("")].set_index("entrez_id").symbol
    by_id = by_id[~by_id.index.duplicated(keep=False)]
    # Map names to current symbols, else to a unique previous symbol or Ensembl ID.
    prev = hgnc[["symbol", "prev_symbol"]].copy()
    prev["prev_symbol"] = prev.prev_symbol.str.split("|", regex=False)
    prev = prev.explode("prev_symbol")
    prev = prev[prev.prev_symbol.ne("") & ~prev.prev_symbol.duplicated(keep=False)]
    ensembl = hgnc[hgnc.ensembl_gene_id.ne("") & ~hgnc.ensembl_gene_id.duplicated(keep=False)]
    lookup = dict(zip(ensembl.ensembl_gene_id, ensembl.symbol))
    lookup.update(zip(prev.prev_symbol, prev.symbol))
    lookup.update({s: s for s in hgnc.symbol})
    edges = pd.read_csv(raw / "hippie_v2_4.txt.gz", sep="\t", header=None, usecols=[1, 3, 4],
                        dtype={1: str, 3: str, 4: float}, keep_default_na=False)
    edges.columns = ["a", "b", "weight"]
    n_raw = len(edges)
    edges["a"] = edges.a.map(by_id)
    edges["b"] = edges.b.map(by_id)
    edges = edges.dropna()
    edges = edges[(edges.a != edges.b) & (edges.weight >= min_cutoff)].copy()
    edges[["a", "b"]] = np.sort(edges[["a", "b"]].values, axis=1)
    edges = edges.groupby(["a", "b"], as_index=False).weight.max()
    # Published persister endpoint markers (column F), used only for context.
    sheet = load_workbook(raw / "Li2026_supplement2.xlsx", read_only=True, data_only=True)["Supplementary Table 8"]
    endpoint = [r[0] for r in sheet.iter_rows(min_row=7, min_col=6, max_col=6, values_only=True) if r[0]]
    endpoint_table = pd.DataFrame({"published_symbol": endpoint, "gene": [lookup.get(g) for g in endpoint]})
    endpoint_table.to_csv(data / "endpoint_persister_markers.tsv", sep="\t", index=False)
    return edges, lookup, set(endpoint_table.gene.dropna()), n_raw


def make_graph(edges, cutoff):
    # Largest connected component (the one containing BRAF) above the confidence cutoff.
    edges = edges.loc[edges.weight >= cutoff]
    names = pd.Index(sorted(set(edges.a) | set(edges.b)))
    a, b = names.get_indexer(edges.a), names.get_indexer(edges.b)
    upper = sparse.csr_matrix((edges.weight, (a, b)), shape=(len(names), len(names)))
    adj = (upper + upper.T).tocsr()
    _, labels = csgraph.connected_components(adj, directed=False)
    keep = labels == labels[names.get_loc("BRAF")]
    return names[keep], adj[keep][:, keep].tocsr()


def transition(adj):
    # Column j holds the step probabilities out of node j.
    return (adj @ sparse.diags(1 / np.asarray(adj.sum(axis=1)).ravel())).tocsr()


def walk(P, seed, candidates, restart):
    # x: visits per restart excursion (PPR); y: the same, but a walk stops at its first candidate.
    v = np.zeros(P.shape[0])
    v[seed] = 1 / len(seed)
    x, y = v.copy(), v.copy()
    for iteration in range(1, 2001):
        nx = v + (1 - restart) * (P @ x)
        ny = v + (1 - restart) * (P @ y)
        ny[candidates] = 0
        residual = max(np.abs(nx-x).sum(), np.abs(ny-y).sum())
        x, y = nx, ny
        if residual < 1e-12:
            break
    hit = (1 - restart) * (P[candidates] @ y)
    return restart * x[candidates], hit / hit.sum(), iteration, residual, hit.sum()


def score_grid(names, adj, genes, seed_sets, restarts):
    P = transition(adj)
    ci = names.get_indexer(genes)
    rows, checks = [], []
    for label, symbols in seed_sets.items():
        for r in restarts:
            ppr, hit, it, res, hit_mass = walk(P, names.get_indexer(symbols), ci, r)
            checks.append((label, r, it, res, hit_mass, hit.sum()))
            for method, scores in [("PPR", ppr), ("First hit", hit)]:
                table = pd.DataFrame({"gene": genes, "score": scores})
                table = table.sort_values(["score", "gene"], ascending=[False, True])
                rows.append(table.assign(seed=label, restart=r, method=method,
                                         rank=np.arange(1, len(genes)+1)))
    checks = pd.DataFrame(checks, columns=["seed", "restart", "iterations", "l1_step",
                                           "hit_before_restart", "absorption_sum"])
    return pd.concat(rows, ignore_index=True), checks


def compare(x, y):
    x, y = x.align(y, join="inner")
    return (len(x), stats.spearmanr(x, y).statistic, len(set(x.nsmallest(10).index) & set(y.nsmallest(10).index)))


def main(raw, data, tables, seeds, restarts, cutoff, alt_cutoffs, n_candidates, alt_pools,
         ref_restart, q_cutoff):
    all_seeds = set().union(*seeds.values())
    edges, lookup, endpoint, n_raw = load_inputs(raw, data, min(cutoff, *alt_cutoffs))
    names, adj = make_graph(edges, cutoff)
    degree = np.diff(adj.indptr)
    strength = np.asarray(adj.sum(axis=1)).ravel()
    graph_nodes = pd.DataFrame(dict(gene=names, degree=degree, strength=strength))
    graph_nodes.to_csv(data / "hippie_nodes.tsv", sep="\t", index=False)
    high = edges[(edges.weight >= cutoff) & edges.a.isin(names) & edges.b.isin(names)]
    high.to_csv(data / "hippie_edges.tsv.gz", sep="\t", index=False)
    de = pd.read_csv(tables / "clone_expression_screen.tsv", sep="\t")
    de["gene"] = de.feature.map(lookup)
    de["network_eligible"] = de.gene.isin(names) & ~de.gene.isin(all_seeds)
    de["endpoint_marker"] = de.gene.isin(endpoint)
    # The screen is sorted by |Z|, so the first eligible genes are the candidates.
    candidates = de[de.network_eligible].drop_duplicates("gene").head(n_candidates).copy()
    candidates["expression_rank"] = np.arange(1, len(candidates)+1)
    de["selected"] = de.feature.isin(candidates.feature)
    de.to_csv(tables / "expression_mapping.tsv", index=False, sep="\t")
    genes = candidates.gene.to_numpy()
    scores, checks = score_grid(names, adj, genes, seeds, restarts)
    scores.to_csv(tables / "all_network_rankings.tsv", index=False, sep="\t")
    checks.to_csv(tables / "convergence.tsv", index=False, sep="\t")
    ranks = scores.pivot(index="gene", columns=["seed", "restart", "method"], values="rank")
    pairs = []
    for a, b in combinations(ranks.columns, 2):
        pairs.append((*a, *b, *compare(ranks[a], ranks[b])))
    cols = ["seed_a", "restart_a", "method_a", "seed_b", "restart_b", "method_b",
            "n_common", "spearman", "shared_top10"]
    pd.DataFrame(pairs, columns=cols).to_csv(tables / "pairwise_stability.tsv", sep="\t", index=False)
    ref = ranks[("Targets", ref_restart, "PPR")]
    summary = candidates.set_index("gene").join(graph_nodes.set_index("gene")).join(ref.rename("ppr_rank"))
    summary["first_hit_rank"] = ranks[("Targets", ref_restart, "First hit")]
    summary["top10_of_32"] = (ranks <= 10).sum(axis=1)
    summary["best_rank"] = ranks.min(axis=1)
    summary["worst_rank"] = ranks.max(axis=1)
    summary.sort_values("ppr_rank").to_csv(tables / "candidate_summary.tsv", sep="\t")
    # Sensitivity: change the edge cutoff or the candidate pool, one at a time.
    sensitivity, alternative_ranks = [], []
    (low, high), (small, large) = alt_cutoffs, alt_pools
    names2, adj2 = make_graph(edges, low)
    names3, adj3 = make_graph(edges, high)
    large_pool = de[de.network_eligible].drop_duplicates("gene").head(large).gene.to_numpy()
    for label, node, net, use in [(f"cutoff_{low}", names2, adj2, genes),
                                  (f"cutoff_{high}", names3, adj3, genes[np.isin(genes, names3)]),
                                  (f"pool_{small}", names, adj, genes[:small]),
                                  (f"pool_{large}", names, adj, large_pool)]:
        output, _ = score_grid(node, net, use, {"Targets": seeds["Targets"]}, [ref_restart])
        alternative_ranks.append(output.assign(variant=label))
        for method, g in output.groupby("method"):
            y = g.set_index("gene")["rank"]
            common = ranks[("Targets", ref_restart, method)].index.intersection(y.index)
            sensitivity.append((label, method, *compare(ranks.loc[common, ("Targets", ref_restart, method)],
                                                        y[common])))
    pd.DataFrame(sensitivity, columns=["variant", "method", "n_common", "spearman", "shared_top10"]).to_csv(
        tables / "network_sensitivity.tsv", sep="\t", index=False)
    pd.concat(alternative_ranks).to_csv(tables / "sensitivity_rankings.tsv", sep="\t", index=False)
    stats_out = dict(hippie_raw_rows=n_raw, nodes=len(names), edges=adj.nnz//2,
                     low_cutoff_nodes=len(names2), low_cutoff_edges=adj2.nnz//2,
                     tested=len(de), q05=int((de.q_bh < q_cutoff).sum()),
                     eligible=int(de.loc[de.network_eligible, "gene"].nunique()),
                     endpoint_mapped=len(endpoint), n_candidates=len(genes))
    (tables / "network_summary.json").write_text(json.dumps(stats_out, indent=2) + "\n")


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    main(raw=root / "data/raw", data=root / "data/processed", tables=root / "results/tables",
         seeds={"BRAF": ["BRAF"], "MEK": ["MAP2K1", "MAP2K2"], "Targets": ["BRAF", "MAP2K1", "MAP2K2"],
                "MAPK core": ["RAF1", "BRAF", "MAP2K1", "MAP2K2", "MAPK1", "MAPK3"]},
         restarts=(.1, .3, .5, .7), cutoff=.72, alt_cutoffs=(.63, .73), n_candidates=100,
         alt_pools=(50, 200), ref_restart=.3, q_cutoff=.05)
