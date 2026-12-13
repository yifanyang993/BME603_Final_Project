from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse, stats
from network import transition


def main(data, tables, targets, all_seeds, n_controls, n_nearby, restart, seed):
    nodes = pd.read_csv(data / "hippie_nodes.tsv", sep="\t").set_index("gene")
    names = nodes.index
    edges = pd.read_csv(data / "hippie_edges.tsv.gz", sep="\t")
    a, b = names.get_indexer(edges.a), names.get_indexer(edges.b)
    upper = sparse.csr_matrix((edges.weight, (a, b)), shape=(len(names), len(names)))
    P = transition(upper + upper.T)
    candidates = pd.read_csv(tables / "candidate_summary.tsv", sep="\t").set_index("gene")
    ci = names.get_indexer(candidates.index)
    si = names.get_indexer(targets)
    degree = nodes.degree.to_numpy()
    strength = nodes.strength.to_numpy()
    # Control seeds: for each target, the non-candidate proteins closest in degree.
    allowed = np.flatnonzero(~names.isin(set(candidates.index) | set(all_seeds)))
    nearby = [allowed[np.lexsort((allowed, np.abs(degree[allowed]-degree[i])))[:n_nearby]] for i in si]
    rng = np.random.default_rng(seed)
    random_seeds = []
    while len(random_seeds) < n_controls:
        triplet = [rng.choice(pool) for pool in nearby]
        if len(set(triplet)) == len(targets):
            random_seeds.append(triplet)
    seeds = np.vstack([si, random_seeds])
    scores = np.empty((len(seeds), len(ci)))
    for offset in range(0, len(ci), 20):
        c = ci[offset:offset+20]
        # Reversibility: score(target | seed) = score(seed | target) * d_target / d_seed.
        base = np.zeros((len(names), len(c)))
        base[c, np.arange(len(c))] = restart
        x = base.copy()
        for _ in range(1000):
            nxt = base + (1-restart) * (P @ x)
            if np.max(np.abs(nxt-x).sum(axis=0)) < 1e-12:
                break
            x = nxt
        scores[:, offset:offset+len(c)] = (nxt[seeds] * strength[c] / strength[seeds, None]).mean(axis=1)
    result = candidates[["ppr_rank", "degree", "strength"]].copy()
    result["target_ppr"] = scores[0]
    result["stationary_degree_mass"] = result.strength / strength.sum()
    result["target_over_degree"] = result.target_ppr / result.stationary_degree_mass
    result["matched_seed_median"] = np.median(scores[1:], axis=0)
    result["target_over_matched_median"] = scores[0] / result.matched_seed_median
    result["empirical_p"] = (1+(scores[1:] >= scores[0]).sum(axis=0))/len(scores)
    result["empirical_q"] = stats.false_discovery_control(result.empirical_p.to_numpy())
    result.to_csv(tables / "degree_matched_control.tsv", sep="\t")
    pd.DataFrame({f"matched_to_{s}": names[seeds[1:, i]] for i, s in enumerate(targets)}).to_csv(
        tables / "control_seed_triplets.tsv", sep="\t", index=False)


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    main(data=root / "data/processed", tables=root / "results/tables",
         targets=["BRAF", "MAP2K1", "MAP2K2"],
         all_seeds=["RAF1", "BRAF", "MAP2K1", "MAP2K2", "MAPK1", "MAPK3"],
         n_controls=9999, n_nearby=100, restart=.3, seed=2603)
