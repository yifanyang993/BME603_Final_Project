"""Compare target-seeded PPR with equally connected, noncandidate seed triplets."""
import numpy as np
import pandas as pd
from scipy import sparse, stats
from network import SEEDS, ALL_SEEDS, transition
from expression import DATA, TAB


def main():
    nodes = pd.read_csv(DATA / "hippie_nodes.tsv", sep="\t").set_index("gene")
    names = nodes.index
    edges = pd.read_csv(DATA / "hippie_edges.tsv.gz", sep="\t")
    a, b = names.get_indexer(edges.a), names.get_indexer(edges.b)
    upper = sparse.csr_matrix((edges.weight, (a, b)), shape=(len(names), len(names)))
    P = transition(upper + upper.T)
    candidates = pd.read_csv(TAB / "candidate_summary.tsv", sep="\t").set_index("gene")
    ci = names.get_indexer(candidates.index)
    si = names.get_indexer(SEEDS["Targets"])
    degree = nodes.degree.to_numpy()
    strength = nodes.strength.to_numpy()
    allowed = np.flatnonzero(~names.isin(set(candidates.index) | ALL_SEEDS))
    nearby = [allowed[np.lexsort((allowed, np.abs(degree[allowed]-degree[i])))[:100]] for i in si]
    rng = np.random.default_rng(2603)
    random_seeds = []
    while len(random_seeds) < 9999:
        triplet = [rng.choice(pool) for pool in nearby]
        if len(set(triplet)) == 3:
            random_seeds.append(triplet)
    seeds = np.vstack([si, random_seeds])
    scores = np.empty((len(seeds), len(ci)))
    r = .3
    for offset in range(0, len(ci), 20):
        c = ci[offset:offset+20]
        # Reversibility: score(target | seed) = score(seed | target) * d_target / d_seed.
        base = np.zeros((len(names), len(c)))
        base[c, np.arange(len(c))] = r
        x = base.copy()
        for _ in range(1000):
            nxt = base + (1-r) * (P @ x)
            if np.max(np.abs(nxt-x).sum(axis=0)) < 1e-12:
                break
            x = nxt
        else:
            raise RuntimeError("Reverse PPR failed to converge")
        scores[:, offset:offset+len(c)] = (nxt[seeds] * strength[c] / strength[seeds, None]).mean(axis=1)
    observed = pd.read_csv(TAB / "all_network_rankings.tsv", sep="\t")
    observed = observed.query("seed == 'Targets' and restart == .3 and method == 'PPR'").set_index("gene")
    np.testing.assert_allclose(scores[0], observed.loc[candidates.index, "score"], rtol=1e-8)
    result = candidates[["ppr_rank", "degree", "strength"]].copy()
    result["target_ppr"] = scores[0]
    result["stationary_degree_mass"] = result.strength / strength.sum()
    result["target_over_degree"] = result.target_ppr / result.stationary_degree_mass
    result["matched_seed_median"] = np.median(scores[1:], axis=0)
    result["target_over_matched_median"] = scores[0] / result.matched_seed_median
    result["empirical_p"] = (1+(scores[1:] >= scores[0]).sum(axis=0))/len(scores)
    result["empirical_q"] = stats.false_discovery_control(result.empirical_p.to_numpy())
    result.to_csv(TAB / "degree_matched_control.tsv", sep="\t")
    pd.DataFrame({f"matched_to_{s}": names[seeds[1:, i]] for i, s in enumerate(SEEDS["Targets"])}).to_csv(
        TAB / "control_seed_triplets.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
