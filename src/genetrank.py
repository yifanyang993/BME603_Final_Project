"""Run the bidirectional Genetrank model on the exported HIPPIE graph."""
from time import perf_counter

import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.sparse.linalg import LinearOperator, cg

from expression import DATA, TAB
from network import SEEDS, make_graph, score_grid

RATES = tuple(i / 100 for i in range(81))
REFERENCE_R = .30
POOL_SIZES = (50, 100, 200)
REFERENCE_POOL = 100
TOP_K = 10
SHORTLIST_SIZES = tuple(range(5, 51, 5))
METHODS = ("Genetrank", "Genetrank-AS")
EDGE_CASES = (("POLA1", "MAP2K2"), ("TOR1AIP1", "MAP2K1"))


class AbsorbingWalk:
    """First-hit probabilities on a weighted undirected graph."""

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
        """Solve once per member of the smaller boundary, with warm starts across rates."""
        sources = self.transient_index[sources]
        if np.any(sources < 0):
            raise ValueError("A source is also an absorbing target")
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
                solution, status = cg(system, column, x0=solutions[:, i], rtol=1e-12,
                                      maxiter=4000)
                if status != 0:
                    raise RuntimeError(f"Absorption solve failed at restart {r:g}, status {status}")
                solutions[:, i] = solution

            if solve_from_sources:
                excursion = (self.exit.T @ solutions).T
            else:
                excursion = solutions[sources]
            # Excursions that hit no target before restarting are repeated from the same source.
            excursion = continuation * self.scale[sources, None] * excursion
            if excursion.min() < -1e-10:
                raise RuntimeError("Absorption solver produced a negative hit probability")
            excursion = np.maximum(excursion, 0)
            mass = excursion.sum(axis=1, keepdims=True)
            if np.any(mass <= 0) or np.any(mass > 1 + 1e-9):
                raise RuntimeError("Invalid excursion absorption mass")
            if r == 0:
                np.testing.assert_allclose(mass, 1, rtol=0, atol=1e-9)
            hits.append(excursion / mass)
        return np.stack(hits)


def normalized_hits(hits, baseline):
    """Divide by zero-restart absorption mass for a uniform draw from the source set."""
    if np.any((baseline == 0) & (hits > 1e-10)):
        raise RuntimeError("A positive hit has no zero-restart support")
    return np.divide(hits, baseline, where=baseline > 0, out=np.zeros_like(hits))


def log_hit(hits):
    result = np.full_like(hits, -np.inf)
    return np.log(hits, out=result, where=hits > 0)


def rank_pairs(genes, targets, rates, xp, px):
    """Apply Eq. 3 and Definition 4, with and without normalization as a control."""
    # xp and px are both indexed by (restart, candidate, drug target).
    xp_zero = xp[0].mean(axis=0)[None, :]
    px_zero = px[0].mean(axis=1)[:, None]
    q_xp, q_px = normalized_hits(xp, xp_zero), normalized_hits(px, px_zero)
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
    for method, forward, reverse in [(METHODS[0], q_xp, q_px), (METHODS[1], xp, px)]:
        best = np.sort(np.maximum(log_hit(forward), log_hit(reverse)), axis=2)[:, :, ::-1]
        for i, r in enumerate(rates):
            for tau in range(1, len(targets) + 1):
                ranks = pd.DataFrame({"gene": genes, "score": best[i, :, :tau].mean(axis=1)})
                ranks = ranks.sort_values(["score", "gene"], ascending=[False, True])
                tables.append(ranks.assign(pool_size=pool_size, method=method, restart=r,
                                           tau=tau, rank=np.arange(1, pool_size + 1)))
    return pairs, pd.concat(tables, ignore_index=True)


def saturation(rankings):
    """Track cumulative discovery across increasing and decreasing restart rates."""
    rows = []
    for (method, tau), table in rankings.groupby(["method", "tau"]):
        by_rate = {r: group.sort_values("rank").gene.to_list() for r, group in table.groupby("restart")}
        for k in SHORTLIST_SIZES:
            for direction, rates in (("increasing", RATES), ("decreasing", RATES[::-1])):
                seen = set()
                for r in rates:
                    seen.update(by_rate[r][:k])
                    fraction = len(seen) / REFERENCE_POOL
                    rows.append((method, tau, k, direction, r, len(seen), fraction, fraction / k))
    return pd.DataFrame(rows, columns=["method", "tau", "k", "direction", "restart",
                                       "unique_genes", "saturation", "relative_saturation"])


def rank_reference(names, adjacency, genes, targets):
    rates = (0., REFERENCE_R)
    source, target = names.get_indexer(genes), names.get_indexer(targets)
    if min(source.min(), target.min()) < 0:
        raise ValueError("An edge stress test lost a candidate or drug target")
    xp = AbsorbingWalk(adjacency, target).probabilities(source, rates)
    px = AbsorbingWalk(adjacency, source).probabilities(target, rates).transpose(0, 2, 1)
    _, ranks = rank_pairs(genes, targets, rates, xp, px)
    return ranks.loc[ranks.method.eq("Genetrank") & ranks.restart.eq(REFERENCE_R)
                     & ranks.tau.eq(len(targets)), ["gene", "rank", "score", "pool_size"]]


def edge_stress(edges, names, adjacency, genes, targets, primary):
    """Vary graph edges while holding the candidate pool fixed within each test."""
    strict_names, strict_graph = make_graph(edges, .73)
    shared = genes[np.isin(genes, strict_names)]
    strict = []
    for label, nodes, graph in [("cutoff_0.72_shared", names, adjacency),
                                ("cutoff_0.73_shared", strict_names, strict_graph)]:
        ranks = rank_reference(nodes, graph, shared, targets)
        strict.append(ranks.assign(experiment=label, removed_gene="", removed_target="", removed_weight=np.nan))
    baseline = primary.loc[primary.method.eq("Genetrank") & primary.restart.eq(REFERENCE_R)
                           & primary.tau.eq(len(targets)), ["gene", "rank", "score", "pool_size"]]
    stress = [baseline.assign(experiment="reference_100", removed_gene="", removed_target="",
                              removed_weight=np.nan), *strict]
    for gene, target in EDGE_CASES:
        a, b = sorted((gene, target))
        drop = edges.a.eq(a) & edges.b.eq(b)
        weight = edges.loc[drop, "weight"].item()
        nodes, graph = make_graph(edges.loc[~drop], .72)
        ranks = rank_reference(nodes, graph, genes, targets)
        stress.append(ranks.assign(experiment=f"remove_{gene}_{target}", removed_gene=gene,
                                   removed_target=target, removed_weight=weight))
    return pd.concat(stress, ignore_index=True)


def pool_stability(ranks):
    """Measure both overlapping-universe order and the actual shortlisted genes."""
    rows = []
    for method, table in ranks.groupby("method"):
        ref = table.loc[table.pool_size.eq(REFERENCE_POOL)].set_index("gene")["rank"]
        ref_top = set(ref.nsmallest(TOP_K).index)
        for size in (50, 200):
            alt = table.loc[table.pool_size.eq(size)].set_index("gene")["rank"]
            alt_top = set(alt.nsmallest(TOP_K).index)
            common_ref, common_alt = ref.align(alt, join="inner")
            overlap = len(ref_top & alt_top)
            rows.append({
                "method": method, "reference_pool": REFERENCE_POOL, "candidate_pool": size,
                "n_common": len(common_ref),
                "spearman_common": stats.spearmanr(common_ref, common_alt).statistic,
                "top10_common_universe": len(set(common_ref.nsmallest(TOP_K).index)
                                             & set(common_alt.nsmallest(TOP_K).index)),
                "top10_overlap": overlap, "top10_jaccard": overlap / len(ref_top | alt_top),
                "top10_entered": ",".join(sorted(alt_top - ref_top)),
                "top10_exited": ",".join(sorted(ref_top - alt_top)),
            })
    return pd.DataFrame(rows)


def write(table, filename):
    compression = {"method": "gzip", "mtime": 0} if filename.endswith(".gz") else None
    table.to_csv(TAB / filename, sep="\t", index=False, compression=compression)


def main():
    started = perf_counter()
    edges = pd.read_csv(DATA / "hippie_edges.tsv.gz", sep="\t")
    names, adjacency = make_graph(edges, .72)
    mapping = pd.read_csv(TAB / "expression_mapping.tsv", sep="\t")
    genes = mapping.loc[mapping.network_eligible, "gene"].drop_duplicates().head(max(POOL_SIZES)).to_numpy()
    reference = pd.read_csv(TAB / "candidate_summary.tsv", sep="\t")
    np.testing.assert_array_equal(genes[:REFERENCE_POOL], reference.sort_values("expression_rank").gene)
    targets = np.asarray(SEEDS["Targets"])
    target_idx, candidate_idx = names.get_indexer(targets), names.get_indexer(genes)
    if len(genes) != max(POOL_SIZES) or min(target_idx.min(), candidate_idx.min()) < 0:
        raise ValueError("The exported graph and expression mapping must cover all candidates and targets")
    xp = AbsorbingWalk(adjacency, target_idx).probabilities(candidate_idx, RATES)

    all_pairs, all_rankings, comparison = [], [], []
    for size in POOL_SIZES:
        pool = genes[:size]
        rates = RATES if size == REFERENCE_POOL else (0., REFERENCE_R)
        px = AbsorbingWalk(adjacency, candidate_idx[:size]).probabilities(target_idx, rates).transpose(0, 2, 1)
        pair_scores, ranked = rank_pairs(pool, targets, rates, xp[[RATES.index(r) for r in rates], :size], px)
        all_pairs.append(pair_scores)
        all_rankings.append(ranked)
        comparison.append(ranked.loc[ranked.restart.eq(REFERENCE_R) & ranked.tau.eq(len(targets)),
                                     ["gene", "rank", "method", "pool_size"]])
        legacy, _ = score_grid(names, adjacency, pool, {"Targets": list(targets)}, [REFERENCE_R])
        comparison.append(legacy[["gene", "rank", "method"]].assign(pool_size=size))
        comparison.append(pd.DataFrame({"gene": pool, "rank": np.arange(1, size + 1),
                                        "method": "Expression |Z|", "pool_size": size}))

    pair_scores = pd.concat(all_pairs, ignore_index=True)
    rankings = pd.concat(all_rankings, ignore_index=True)
    primary = rankings.loc[rankings.pool_size.eq(REFERENCE_POOL)]
    compared = pd.concat(comparison, ignore_index=True)
    rank_summary = compared.loc[compared.pool_size.eq(REFERENCE_POOL)].pivot(
        index="gene", columns="method", values="rank").rename(columns={
            "Genetrank": "genetrank_rank", "Genetrank-AS": "genetrank_as_rank",
            "Expression |Z|": "expression_rank", "PPR": "ppr_rank", "First hit": "first_hit_rank",
        })
    stable = primary.loc[primary.method.eq("Genetrank") & primary.tau.eq(len(targets))]
    frequency = stable.loc[stable["rank"].le(TOP_K)].groupby("gene").size()
    rank_summary["genetrank_top10_of_81"] = frequency.reindex(rank_summary.index, fill_value=0)
    summary = rank_summary.join(reference.set_index("gene")[["delta", "q_bh", "endpoint_marker"]])
    stability = pool_stability(compared)
    write(pair_scores, "genetrank_pair_scores.tsv.gz")
    write(rankings, "genetrank_rankings.tsv.gz")
    write(saturation(primary), "genetrank_saturation.tsv")
    write(edge_stress(edges, names, adjacency, genes[:REFERENCE_POOL], targets, primary),
          "genetrank_edge_stress.tsv")
    write(summary.sort_values("genetrank_rank").reset_index(), "genetrank_candidate_summary.tsv")
    write(stability, "candidate_pool_stability.tsv")
    print(f"Ranked {len(POOL_SIZES)} pools with bidirectional Genetrank in {perf_counter() - started:.1f} s.")


if __name__ == "__main__":
    main()
