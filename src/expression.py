"""Clone-level expression screen on the authors' pretreatment fate labels."""
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from scipy import io, sparse, stats

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
DATA = ROOT / "data/processed"
TAB = ROOT / "results/tables"
FIG = ROOT / "results/figures"


def main():
    cells = pd.read_csv(DATA / "day0_cells.tsv", sep="\t", keep_default_na=False)
    cells = cells.loc[cells.retained.eq(True)].reset_index(drop=True)
    features = pd.Index((DATA / "rna_features.txt").read_text().splitlines(), name="feature")
    with gzip.open(DATA / "day0_counts.mtx.gz", "rb") as file:
        counts = io.mmread(file).tocsr()
    library = counts.sum(axis=0).A1
    assert counts.shape == (len(features), len(cells)) and np.array_equal(library, cells.library_umi)
    clones = cells.groupby("clone", sort=True).agg(fate=("fate", "first"), cells=("cell", "size"),
                                                  median_umi=("library_umi", "median"))
    assert cells.groupby("clone").fate.nunique().max() == 1
    ranges = clones.groupby("fate").cells.agg(["min", "max"])
    lower, upper = ranges["min"].max(), ranges["max"].min()
    clones["in_primary"] = clones.cells.between(lower, upper)
    clones["size_bin"] = pd.cut(clones.cells, [1, 4, 16, np.inf], labels=["2-4", "5-16", "17+"])
    clones.to_csv(DATA / "day0_clones.tsv", sep="\t")
    ids = clones.index.get_indexer(cells.clone)
    pooling = sparse.csr_matrix((1 / clones.cells.to_numpy()[ids], (np.arange(len(ids)), ids)),
                                shape=(len(ids), len(clones)))
    # Group-blind detection filter uses the pooled cells. Normalization uses all RNA features.
    in_primary = clones.in_primary.to_numpy()
    primary_cells = in_primary[ids]
    detect = counts[:, primary_cells].getnnz(axis=1) / primary_cells.sum()
    passed = detect >= 0.10
    exp = counts[passed].multiply(10000 / library).tocsr()
    exp.data = np.log1p(exp.data)
    means = (exp @ pooling).toarray()
    p = clones.fate.eq("Persister").to_numpy()
    a, b = means[:, p], means[:, ~p]
    test = stats.mannwhitneyu(a, b, axis=1, method="asymptotic", alternative="two-sided",
                              use_continuity=True)
    # Stratified Wilcoxon score. Ranks are centered and divided by stratum size + 1.
    # A single pseudo-label assignment is used for all genes within each permutation.
    supported = clones.loc[in_primary]
    outcome = supported.fate.eq("Persister").to_numpy()
    scaled_ranks = np.empty((len(a), len(supported)))
    strata = []
    score_variance = np.zeros(len(a))
    weighted_delta = np.zeros(len(a))
    pair_weight = 0.
    for label in supported.size_bin.unique():
        idx = np.flatnonzero(supported.size_bin.eq(label).to_numpy())
        strata.append(idx)
        expr = means[:, in_primary][:, idx]
        n = len(idx)
        pos = outcome[idx]
        n1, n0 = pos.sum(), (~pos).sum()
        assert n1 and n0
        ranks = (stats.rankdata(expr, axis=1) - (n+1)/2) / (n+1)
        scaled_ranks[:, idx] = ranks
        score_variance += n1*n0/(n*(n-1)) * np.square(ranks).sum(axis=1)
        w = n1*n0/(n+1)
        pair_weight += w
        weighted_delta += w * (expr[:, pos].mean(axis=1)-expr[:, ~pos].mean(axis=1))
    observed = scaled_ranks @ outcome.astype(float)
    z = np.divide(observed, np.sqrt(score_variance), out=np.zeros_like(observed), where=score_variance>0)
    rng = np.random.default_rng(603)
    nperm = 999999
    exceed = np.zeros(len(a), dtype=int)
    for offset in range(0, nperm, 250):
        batch = min(250, nperm-offset)
        shuffled = np.zeros((len(supported), batch))
        for idx in strata:
            # Choose a fixed number of persister labels uniformly within each size stratum.
            npos = outcome[idx].sum()
            order = rng.random((batch, len(idx))).argsort(axis=1)[:, :npos]
            shuffled[idx[order], np.arange(batch)[:, None]] = 1
        exceed += (np.abs(scaled_ranks @ shuffled) >= np.abs(observed[:, None])-1e-10).sum(axis=1)
    p_perm = (1+exceed)/(nperm+1)
    screen = pd.DataFrame(dict(feature=features[passed], detected_fraction=detect[passed],
                               persister_mean=means[:, p & in_primary].mean(axis=1),
                               sensitive_mean=means[:, ~p & in_primary].mean(axis=1),
                               delta=weighted_delta / pair_weight,
                               rank_biserial=2*observed/pair_weight, stratified_z=z,
                               p_value=p_perm, q_bh=stats.false_discovery_control(p_perm),
                               all_clone_delta=a.mean(axis=1)-b.mean(axis=1),
                               all_clone_p=test.pvalue,
                               all_clone_q=stats.false_discovery_control(test.pvalue)))
    # One random cell per clone (100 draws) probes unequal sampling depth per lineage.
    # The fractions below describe resampling stability, not inferential probabilities.
    rng = np.random.default_rng(603)
    positions = [np.flatnonzero(ids == i) for i in range(len(clones))]
    diffs = []
    for _ in range(100):
        cols = [rng.choice(group) for group in positions]
        one = exp[:, cols]
        sample = one[:, in_primary]
        diff = np.zeros(len(a))
        for idx in strata:
            pos = outcome[idx]
            w = pos.sum()*(~pos).sum()/(len(idx)+1)
            diff += w * np.asarray(sample[:, idx[pos]].mean(axis=1) -
                                   sample[:, idx[~pos]].mean(axis=1)).ravel()
        diffs.append(diff/pair_weight)
    diffs = np.array(diffs)
    screen["one_cell_same_sign_fraction"] = (np.sign(diffs) == np.sign(screen.delta.to_numpy())).mean(axis=0)
    screen = (screen.assign(abs_z=screen.stratified_z.abs())
              .sort_values(["abs_z", "feature"], ascending=[False, True]).drop(columns="abs_z"))
    screen.to_csv(TAB / "clone_expression_screen.tsv", index=False, sep="\t")
    screen.loc[screen.q_bh < .05].to_csv(TAB / "fate_associated_features.tsv", sep="\t", index=False)
    pd.DataFrame(means, index=features[passed], columns=clones.index).to_csv(
        DATA / "clone_mean_log_expression.tsv.gz", sep="\t", float_format="%.8g")
    print(f"{len(screen)} genes tested, {(screen.q_bh < .05).sum()} at BH q < .05")


if __name__ == "__main__":
    main()
