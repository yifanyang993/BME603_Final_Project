from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.sparse.linalg import LinearOperator, cg

from network import make_graph, score_grid


class AbsorbingWalk:
    # First-hit probabilities from sources to absorbing targets on a weighted undirected graph.

    def __init__(self, adjacency, targets):
        self.targets = np.asarray(targets)
        transient = np.setdiff1d(np.arange(adjacency.shape[0]), self.targets)
        self.transient_index = np.full(adjacency.shape[0], -1)
        self.transient_index[transient] = np.arange(len(transient))
        self.scale = np.asarray(adjacency.sum(axis=1)).ravel()[transient] ** -.5
        scaling = sparse.diags(self.scale)
        self.within = (scaling @ adjacency[transient][:, transient] @ scaling).tocsr()
        self.exit = (scaling @ adjacency[transient][:, self.targets]).tocsr()

    def probabilities(self, sources, rates):
        # One solve per member of the smaller boundary, warm-started across rates.
        sources = self.transient_index[sources]
        solve_from_sources = len(sources) < len(self.targets)
        if solve_from_sources:
            rhs = np.zeros((len(self.scale), len(sources)))
            rhs[sources, np.arange(len(sources))] = 1
        else:
            rhs = self.exit.toarray()
        solutions = np.zeros_like(rhs)
        hits = []
        for r in rates:
            continuation = 1 - r
            system = LinearOperator(self.within.shape, dtype=np.float64,
                                    matvec=lambda x: x - continuation * (self.within @ x))
            for i, column in enumerate(rhs.T):
                solutions[:, i], _ = cg(system, column, x0=solutions[:, i], rtol=1e-12, maxiter=4000)
            excursion = (self.exit.T @ solutions).T if solve_from_sources else solutions[sources]
            # An excursion that restarts before hitting a target is repeated from the same source.
            excursion = np.maximum(continuation * self.scale[sources, None] * excursion, 0)
            hits.append(excursion / excursion.sum(axis=1, keepdims=True))
        return np.stack(hits)


def rank_pairs(genes, targets, rates, xp, px):
    # xp, px: hit probabilities indexed by (restart, candidate, drug target).
    # Genetrank divides by the zero-restart baseline; Genetrank-AS does not.
    xp_zero = xp[0].mean(axis=0)[None, :]
    px_zero = px[0].mean(axis=1)[:, None]
    q_xp = np.divide(xp, xp_zero, where=xp_zero > 0, out=np.zeros_like(xp))
    q_px = np.divide(px, px_zero, where=px_zero > 0, out=np.zeros_like(px))
    ir, ix, ip = np.indices(xp.shape)
    ir, ix, ip = ir.ravel(), ix.ravel(), ip.ravel()
    pool_size = len(genes)
    pairs = pd.DataFrame({
        "pool_size": pool_size, "restart": np.asarray(rates)[ir],
        "gene": genes[ix], "target": targets[ip],
        "hit_xp": xp.ravel(), "hit_px": px.ravel(),
        "zero_restart_xp": xp_zero[0, ip], "zero_restart_px": px_zero[ix, 0],
        "ratio_xp": q_xp.ravel(), "ratio_px": q_px.ravel(),
    })
    tables = []
    for method, forward, reverse in [("Genetrank", q_xp, q_px), ("Genetrank-AS", xp, px)]:
        best = np.maximum(*(np.log(h, out=np.full_like(h, -np.inf), where=h > 0) for h in (forward, reverse)))
        best = np.sort(best, axis=2)[:, :, ::-1]
        for i, r in enumerate(rates):
            for tau in range(1, len(targets) + 1):
                ranks = pd.DataFrame({"gene": genes, "score": best[i, :, :tau].mean(axis=1)})
                ranks = ranks.sort_values(["score", "gene"], ascending=[False, True])
                tables.append(ranks.assign(pool_size=pool_size, method=method, restart=r,
                                           tau=tau, rank=np.arange(1, pool_size + 1)))
    return pairs, pd.concat(tables, ignore_index=True)


def saturation(rankings, rates, shortlist_sizes, pool_size):
    # Cumulative number of distinct top-k genes as the restart rate rises or falls.
    rows = []
    for (method, tau), table in rankings.groupby(["method", "tau"]):
        by_rate = {r: group.sort_values("rank").gene.to_list() for r, group in table.groupby("restart")}
        for k in shortlist_sizes:
            for direction, order in (("increasing", rates), ("decreasing", rates[::-1])):
                seen = set()
                for r in order:
                    seen.update(by_rate[r][:k])
                    fraction = len(seen) / pool_size
                    rows.append((method, tau, k, direction, r, len(seen), fraction, fraction / k))
    return pd.DataFrame(rows, columns=["method", "tau", "k", "direction", "restart",
                                       "unique_genes", "saturation", "relative_saturation"])


def rank_reference(names, adjacency, genes, targets, restart):
    rates = (0., restart)
    source, target = names.get_indexer(genes), names.get_indexer(targets)
    xp = AbsorbingWalk(adjacency, target).probabilities(source, rates)
    px = AbsorbingWalk(adjacency, source).probabilities(target, rates).transpose(0, 2, 1)
    _, ranks = rank_pairs(genes, targets, rates, xp, px)
    return ranks.loc[ranks.method.eq("Genetrank") & ranks.restart.eq(restart)
                     & ranks.tau.eq(len(targets)), ["gene", "rank", "score", "pool_size"]]


def edge_stress(edges, names, adjacency, genes, targets, primary, restart, cutoff, strict_cutoff,
                edge_cases):
    # Change the graph (stricter cutoff, or one edge removed) with the candidate pool fixed.
    strict_names, strict_graph = make_graph(edges, strict_cutoff)
    shared = genes[np.isin(genes, strict_names)]
    strict = []
    for label, nodes, graph in [(f"cutoff_{cutoff}_shared", names, adjacency),
                                (f"cutoff_{strict_cutoff}_shared", strict_names, strict_graph)]:
        ranks = rank_reference(nodes, graph, shared, targets, restart)
        strict.append(ranks.assign(experiment=label, removed_gene="", removed_target="", removed_weight=np.nan))
    baseline = primary.loc[primary.method.eq("Genetrank") & primary.restart.eq(restart)
                           & primary.tau.eq(len(targets)), ["gene", "rank", "score", "pool_size"]]
    stress = [baseline.assign(experiment=f"reference_{len(genes)}", removed_gene="", removed_target="",
                              removed_weight=np.nan), *strict]
    for gene, target in edge_cases:
        a, b = sorted((gene, target))
        drop = edges.a.eq(a) & edges.b.eq(b)
        weight = edges.loc[drop, "weight"].item()
        nodes, graph = make_graph(edges.loc[~drop], cutoff)
        ranks = rank_reference(nodes, graph, genes, targets, restart)
        stress.append(ranks.assign(experiment=f"remove_{gene}_{target}", removed_gene=gene,
                                   removed_target=target, removed_weight=weight))
    return pd.concat(stress, ignore_index=True)


def pool_stability(ranks, reference_pool, top_k):
    rows = []
    for method, table in ranks.groupby("method"):
        ref = table.loc[table.pool_size.eq(reference_pool)].set_index("gene")["rank"]
        ref_top = set(ref.nsmallest(top_k).index)
        for size in sorted(set(table.pool_size) - {reference_pool}):
            alt = table.loc[table.pool_size.eq(size)].set_index("gene")["rank"]
            alt_top = set(alt.nsmallest(top_k).index)
            common_ref, common_alt = ref.align(alt, join="inner")
            overlap = len(ref_top & alt_top)
            rows.append({
                "method": method, "reference_pool": reference_pool, "candidate_pool": size,
                "n_common": len(common_ref),
                "spearman_common": stats.spearmanr(common_ref, common_alt).statistic,
                "top10_common_universe": len(set(common_ref.nsmallest(top_k).index)
                                             & set(common_alt.nsmallest(top_k).index)),
                "top10_overlap": overlap, "top10_jaccard": overlap / len(ref_top | alt_top),
                "top10_entered": ",".join(sorted(alt_top - ref_top)),
                "top10_exited": ",".join(sorted(ref_top - alt_top)),
            })
    return pd.DataFrame(rows)


def write(table, path):
    compression = {"method": "gzip", "mtime": 0} if path.suffix == ".gz" else None
    table.to_csv(path, sep="\t", index=False, compression=compression)


def main(data, tables, targets, rates, reference_r, pool_sizes, reference_pool, top_k, shortlist_sizes,
         edge_cases, cutoff, strict_cutoff):
    edges = pd.read_csv(data / "hippie_edges.tsv.gz", sep="\t")
    names, adjacency = make_graph(edges, cutoff)
    mapping = pd.read_csv(tables / "expression_mapping.tsv", sep="\t")
    genes = mapping.loc[mapping.network_eligible, "gene"].drop_duplicates().head(max(pool_sizes)).to_numpy()
    reference = pd.read_csv(tables / "candidate_summary.tsv", sep="\t")
    targets = np.asarray(targets)
    target_idx, candidate_idx = names.get_indexer(targets), names.get_indexer(genes)
    xp = AbsorbingWalk(adjacency, target_idx).probabilities(candidate_idx, rates)

    all_pairs, all_rankings, comparison = [], [], []
    for size in pool_sizes:
        pool = genes[:size]
        size_rates = rates if size == reference_pool else (0., reference_r)
        px = AbsorbingWalk(adjacency, candidate_idx[:size]).probabilities(target_idx, size_rates).transpose(0, 2, 1)
        pair_scores, ranked = rank_pairs(pool, targets, size_rates,
                                         xp[[rates.index(r) for r in size_rates], :size], px)
        all_pairs.append(pair_scores)
        all_rankings.append(ranked)
        comparison.append(ranked.loc[ranked.restart.eq(reference_r) & ranked.tau.eq(len(targets)),
                                     ["gene", "rank", "method", "pool_size"]])
        legacy, _ = score_grid(names, adjacency, pool, {"Targets": list(targets)}, [reference_r])
        comparison.append(legacy[["gene", "rank", "method"]].assign(pool_size=size))
        comparison.append(pd.DataFrame({"gene": pool, "rank": np.arange(1, size + 1),
                                        "method": "Expression |Z|", "pool_size": size}))

    pair_scores = pd.concat(all_pairs, ignore_index=True)
    rankings = pd.concat(all_rankings, ignore_index=True)
    primary = rankings.loc[rankings.pool_size.eq(reference_pool)]
    compared = pd.concat(comparison, ignore_index=True)
    rank_summary = compared.loc[compared.pool_size.eq(reference_pool)].pivot(
        index="gene", columns="method", values="rank").rename(columns={
            "Genetrank": "genetrank_rank", "Genetrank-AS": "genetrank_as_rank",
            "Expression |Z|": "expression_rank", "PPR": "ppr_rank", "First hit": "first_hit_rank",
        })
    stable = primary.loc[primary.method.eq("Genetrank") & primary.tau.eq(len(targets))]
    frequency = stable.loc[stable["rank"].le(top_k)].groupby("gene").size()
    rank_summary["genetrank_top10_of_81"] = frequency.reindex(rank_summary.index, fill_value=0)
    summary = rank_summary.join(reference.set_index("gene")[["delta", "q_bh", "endpoint_marker"]])
    write(pair_scores, tables / "genetrank_pair_scores.tsv.gz")
    write(rankings, tables / "genetrank_rankings.tsv.gz")
    write(saturation(primary, rates, shortlist_sizes, reference_pool), tables / "genetrank_saturation.tsv")
    write(edge_stress(edges, names, adjacency, genes[:reference_pool], targets, primary, reference_r,
                      cutoff, strict_cutoff, edge_cases), tables / "genetrank_edge_stress.tsv")
    write(summary.sort_values("genetrank_rank").reset_index(), tables / "genetrank_candidate_summary.tsv")
    write(pool_stability(compared, reference_pool, top_k), tables / "candidate_pool_stability.tsv")


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    main(data=root / "data/processed", tables=root / "results/tables",
         targets=["BRAF", "MAP2K1", "MAP2K2"], rates=tuple(i / 100 for i in range(81)), reference_r=.30,
         pool_sizes=(50, 100, 200), reference_pool=100, top_k=10, shortlist_sizes=tuple(range(5, 51, 5)),
         edge_cases=(("POLA1", "MAP2K2"), ("TOR1AIP1", "MAP2K1")), cutoff=.72, strict_cutoff=.73)
