"""Prepare a symbol-resolved HIPPIE graph and compare seeded random walks."""
from itertools import combinations
import json
import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.sparse import csgraph
from openpyxl import load_workbook
from expression import RAW, DATA, TAB

SEEDS = {"BRAF": ["BRAF"], "MEK": ["MAP2K1", "MAP2K2"],
         "Targets": ["BRAF", "MAP2K1", "MAP2K2"],
         "MAPK core": ["RAF1", "BRAF", "MAP2K1", "MAP2K2", "MAPK1", "MAPK3"]}
RESTARTS = (.1, .3, .5, .7)
ALL_SEEDS = set(SEEDS["MAPK core"])


def load_inputs():
    hgnc = pd.read_csv(RAW / "hgnc_complete_set_2026-10-06.tsv", sep="\t", dtype=str,
                       keep_default_na=False, usecols=["symbol", "status", "prev_symbol", "entrez_id", "ensembl_gene_id"])
    hgnc = hgnc[hgnc.status.eq("Approved")]
    by_id = hgnc[hgnc.entrez_id.ne("")].set_index("entrez_id").symbol
    by_id = by_id[~by_id.index.duplicated(keep=False)]
    # Prefer current symbols, then unique previous names. Ambiguous names remain unmapped.
    prev = hgnc[["symbol", "prev_symbol"]].copy()
    prev["prev_symbol"] = prev.prev_symbol.str.split("|", regex=False)
    prev = prev.explode("prev_symbol")
    prev = prev[prev.prev_symbol.ne("") & ~prev.prev_symbol.duplicated(keep=False)]
    ensembl = hgnc[hgnc.ensembl_gene_id.ne("") & ~hgnc.ensembl_gene_id.duplicated(keep=False)]
    lookup = dict(zip(ensembl.ensembl_gene_id, ensembl.symbol))
    lookup.update(zip(prev.prev_symbol, prev.symbol))
    lookup.update({s: s for s in hgnc.symbol})
    edges = pd.read_csv(RAW / "hippie_v2_4.txt.gz", sep="\t", header=None, usecols=[1, 3, 4],
                        dtype={1: str, 3: str, 4: float}, keep_default_na=False)
    edges.columns = ["a", "b", "weight"]
    n_raw = len(edges)
    edges["a"] = edges.a.map(by_id)
    edges["b"] = edges.b.map(by_id)
    edges = edges.dropna()
    edges = edges[(edges.a != edges.b) & (edges.weight >= .63)].copy()
    edges[["a", "b"]] = np.sort(edges[["a", "b"]].values, axis=1)
    edges = edges.groupby(["a", "b"], as_index=False).weight.max()
    # Endpoint column F is the combined group 1–4 list, only used for descriptive context.
    sheet = load_workbook(RAW / "Li2026_supplement2.xlsx", read_only=True, data_only=True)["Supplementary Table 8"]
    assert "persisters" in sheet["F6"].value.lower()
    endpoint = [r[0] for r in sheet.iter_rows(min_row=7, min_col=6, max_col=6, values_only=True) if r[0]]
    endpoint_table = pd.DataFrame({"published_symbol": endpoint, "gene": [lookup.get(g) for g in endpoint]})
    endpoint_table.to_csv(DATA / "endpoint_persister_markers.tsv", sep="\t", index=False)
    return edges, lookup, set(endpoint_table.gene.dropna()), n_raw


def make_graph(edges, cutoff):
    edges = edges.loc[edges.weight >= cutoff]
    names = pd.Index(sorted(set(edges.a) | set(edges.b)))
    a, b = names.get_indexer(edges.a), names.get_indexer(edges.b)
    upper = sparse.csr_matrix((edges.weight, (a, b)), shape=(len(names), len(names)))
    adj = (upper + upper.T).tocsr()
    _, labels = csgraph.connected_components(adj, directed=False)
    keep = labels == labels[names.get_loc("BRAF")]
    assert keep.sum() == np.bincount(labels).max()
    return names[keep], adj[keep][:, keep].tocsr()


def transition(adj):
    # Column j gives probabilities of a step out of node j.
    return (adj @ sparse.diags(1 / np.asarray(adj.sum(axis=1)).ravel())).tocsr()


def walk(P, seed, candidates, restart):
    # Occupancies per restart excursion. Dropping candidate mass kills a walk on first entry.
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
    else:
        raise RuntimeError("Random walk failed to converge")
    ppr = restart * x
    hit = (1 - restart) * (P[candidates] @ y)
    assert np.isclose(ppr.sum(), 1, atol=1e-10) and 0 < hit.sum() <= 1 + 1e-10
    return ppr[candidates], hit / hit.sum(), iteration, residual, hit.sum()


def verify_walk():
    # Compare with direct solutions on a weighted path with two competing absorbers.
    adj = sparse.csr_matrix([[0., 3, 0, 0], [3, 0, 1, 0], [0, 1, 0, 2], [0, 0, 2, 0]])
    P = transition(adj)
    k = np.array([0, 3])
    seed = np.array([1])
    r = .3
    p, h, *_ = walk(P, seed, k, r)
    dense = P.toarray()
    v = np.array([0., 1., 0., 0.])
    exact = np.linalg.solve(np.eye(4) - (1-r)*dense, r*v)
    t = [1, 2]
    # Direct absorbing chain including restart transitions, independent of excursion formula.
    trans = (1-r)*dense + r*v[:, None]
    visits = np.linalg.solve(np.eye(2)-trans[np.ix_(t, t)], v[t])
    hit = trans[np.ix_(k, t)] @ visits
    np.testing.assert_allclose(p, exact[k], atol=1e-10)
    np.testing.assert_allclose(h, hit, atol=1e-10)


def score_grid(names, adj, genes, seed_sets, restarts):
    P = transition(adj)
    ci = names.get_indexer(genes)
    assert min(ci) >= 0 and not set(genes) & ALL_SEEDS
    rows, checks = [], []
    for label, symbols in seed_sets.items():
        si = names.get_indexer(symbols)
        assert min(si) >= 0
        for r in restarts:
            ppr, hit, it, res, hit_mass = walk(P, si, ci, r)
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


def main():
    verify_walk()
    edges, lookup, endpoint, n_raw = load_inputs()
    names, adj = make_graph(edges, .72)
    degree = np.diff(adj.indptr)
    strength = np.asarray(adj.sum(axis=1)).ravel()
    graph_nodes = pd.DataFrame(dict(gene=names, degree=degree, strength=strength))
    graph_nodes.to_csv(DATA / "hippie_nodes.tsv", sep="\t", index=False)
    high = edges[(edges.weight >= .72) & edges.a.isin(names) & edges.b.isin(names)]
    high.to_csv(DATA / "hippie_edges.tsv.gz", sep="\t", index=False)
    de = pd.read_csv(TAB / "clone_expression_screen.tsv", sep="\t")
    de["gene"] = de.feature.map(lookup)
    de["network_eligible"] = de.gene.isin(names) & ~de.gene.isin(ALL_SEEDS)
    de["endpoint_marker"] = de.gene.isin(endpoint)
    # Screen is sorted by absolute stratified Z, then by symbol to break ties.
    candidates = de[de.network_eligible].drop_duplicates("gene").head(100).copy()
    candidates["expression_rank"] = np.arange(1, len(candidates)+1)
    de["selected"] = de.feature.isin(candidates.feature)
    de.to_csv(TAB / "expression_mapping.tsv", index=False, sep="\t")
    genes = candidates.gene.to_numpy()
    assert len(genes) == 100
    scores, checks = score_grid(names, adj, genes, SEEDS, RESTARTS)
    scores.to_csv(TAB / "all_network_rankings.tsv", index=False, sep="\t")
    checks.to_csv(TAB / "convergence.tsv", index=False, sep="\t")
    ranks = scores.pivot(index="gene", columns=["seed", "restart", "method"], values="rank")
    pairs = []
    for a, b in combinations(ranks.columns, 2):
        pairs.append((*a, *b, *compare(ranks[a], ranks[b])))
    cols = ["seed_a", "restart_a", "method_a", "seed_b", "restart_b", "method_b",
            "n_common", "spearman", "shared_top10"]
    pd.DataFrame(pairs, columns=cols).to_csv(TAB / "pairwise_stability.tsv", sep="\t", index=False)
    ref = ranks[("Targets", .3, "PPR")]
    summary = candidates.set_index("gene").join(graph_nodes.set_index("gene")).join(ref.rename("ppr_rank"))
    summary["first_hit_rank"] = ranks[("Targets", .3, "First hit")]
    summary["top10_of_32"] = (ranks <= 10).sum(axis=1)
    summary["best_rank"] = ranks.min(axis=1)
    summary["worst_rank"] = ranks.max(axis=1)
    summary.sort_values("ppr_rank").to_csv(TAB / "candidate_summary.tsv", sep="\t")
    # Isolated effects of an edge cutoff change and absorbing-boundary size change.
    sensitivity, alternative_ranks = [], []
    names2, adj2 = make_graph(edges, .63)
    names3, adj3 = make_graph(edges, .73)
    large = de[de.network_eligible].drop_duplicates("gene").head(200).gene.to_numpy()
    for label, node, net, use in [("cutoff_0.63", names2, adj2, genes),
                                  ("cutoff_0.73", names3, adj3, genes[np.isin(genes, names3)]),
                                  ("pool_50", names, adj, genes[:50]), ("pool_200", names, adj, large)]:
        output, _ = score_grid(node, net, use, {"Targets": SEEDS["Targets"]}, [.3])
        alternative_ranks.append(output.assign(variant=label))
        for method, g in output.groupby("method"):
            y = g.set_index("gene")["rank"]
            common = ranks[("Targets", .3, method)].index.intersection(y.index)
            # Top ten is evaluated within the shared universe for a like-for-like comparison.
            sensitivity.append((label, method, *compare(ranks.loc[common, ("Targets", .3, method)], y[common])))
    pd.DataFrame(sensitivity, columns=["variant", "method", "n_common", "spearman", "shared_top10"]).to_csv(
        TAB / "network_sensitivity.tsv", sep="\t", index=False)
    pd.concat(alternative_ranks).to_csv(TAB / "sensitivity_rankings.tsv", sep="\t", index=False)
    stats_out = dict(hippie_raw_rows=n_raw, nodes=len(names), edges=adj.nnz//2,
                     low_cutoff_nodes=len(names2), low_cutoff_edges=adj2.nnz//2,
                     tested=len(de), q05=int((de.q_bh < .05).sum()),
                     eligible=int(de.loc[de.network_eligible, "gene"].nunique()),
                     endpoint_mapped=len(endpoint), n_candidates=len(genes))
    (TAB / "network_summary.json").write_text(json.dumps(stats_out, indent=2) + "\n")
    print(stats_out)


if __name__ == "__main__":
    main()
