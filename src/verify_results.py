"""Check expression, exported network scores, analyses and figures for consistency."""
import numpy as np
import pandas as pd
from scipy import sparse
from expression import DATA, FIG, TAB
from genetrank import AbsorbingWalk, EDGE_CASES, METHODS, POOL_SIZES, RATES, REFERENCE_R, SHORTLIST_SIZES
from network import verify_walk

def read(name):
    return pd.read_csv(TAB / (name+".tsv"), sep="\t")


def verify_genetrank():
    # Compare both sparse solve paths against the explicit Markov chain with restart.
    weights = np.array([[0, 3, 0, 0, 0, 1], [3, 0, 2, 0, 0, 0], [0, 2, 0, 4, 0, 0],
                        [0, 0, 4, 0, 1, 0], [0, 0, 0, 1, 0, 2], [1, 0, 0, 0, 2, 0]], dtype=float)
    steps = weights / weights.sum(axis=1, keepdims=True)
    for sources, targets in [([0, 3], [1, 2, 4]), ([1, 2, 4], [0, 3])]:
        rates = (0., .03, .3, .8)
        solved = AbsorbingWalk(sparse.csr_matrix(weights), targets).probabilities(sources, rates)
        transient = np.setdiff1d(np.arange(len(weights)), targets)
        for i, rate in enumerate(rates):
            for j, source in enumerate(sources):
                source_row = np.flatnonzero(transient == source).item()
                kernel = (1 - rate) * steps[np.ix_(transient, transient)]
                kernel[:, source_row] += rate
                exits = (1 - rate) * steps[np.ix_(transient, targets)]
                expected = np.linalg.solve(np.eye(len(transient)) - kernel, exits)[source_row]
                np.testing.assert_allclose(solved[i, j], expected, atol=1e-10)

    pairs = pd.read_csv(TAB / "genetrank_pair_scores.tsv.gz", sep="\t")
    rankings = pd.read_csv(TAB / "genetrank_rankings.tsv.gz", sep="\t")
    for size in POOL_SIZES:
        selected = pairs.loc[pairs.pool_size.eq(size)]
        count = len(RATES) if size == 100 else 2
        assert len(selected) == size * 3 * count
        for label, groupby in [("xp", "gene"), ("px", "target")]:
            np.testing.assert_allclose(
                selected.groupby(["restart", groupby])[f"hit_{label}"].sum(), 1, atol=1e-10)
            np.testing.assert_allclose(
                selected[f"ratio_{label}"] * selected[f"zero_restart_{label}"],
                selected[f"hit_{label}"], atol=1e-10)
        zero = selected.loc[selected.restart.eq(0)]
        np.testing.assert_allclose(zero.groupby("target").ratio_xp.mean(), 1)
        np.testing.assert_allclose(zero.groupby("gene").ratio_px.mean(), 1)
        tab = rankings.loc[rankings.pool_size.eq(size)]
        assert set(tab.method) == set(METHODS)
        assert set(tab.tau) == {1, 2, 3}
        ranks_by_setting = tab.groupby(["method", "restart", "tau"])["rank"]
        assert len(ranks_by_setting) == 6 * count
        assert all(np.array_equal(np.sort(group), np.arange(1, size + 1)) for _, group in ranks_by_setting)

    summary = read("genetrank_candidate_summary").set_index("gene")
    assert len(summary) == 100 and summary.genetrank_top10_of_81.sum() == 810
    reference = pairs.query("pool_size == 100 and restart == @REFERENCE_R")
    best = np.maximum(reference.ratio_xp, reference.ratio_px)
    expected = reference.assign(score=np.log(best)).groupby("gene").score.mean()
    observed = rankings.query(
        "pool_size == 100 and restart == @REFERENCE_R and tau == 3 and method == 'Genetrank'"
    ).set_index("gene")
    np.testing.assert_allclose(expected.reindex(observed.index), observed.score, atol=1e-12)
    assert observed["rank"].equals(summary.genetrank_rank.reindex(observed.index))

    report = read("candidate_pool_stability")
    assert len(report) == 10 and report.top10_overlap.between(0, 10).all()
    assert report.top10_common_universe.between(0, 10).all()
    np.testing.assert_allclose(report.top10_jaccard, report.top10_overlap / (20 - report.top10_overlap))
    for row in report.loc[report.method.isin(METHODS)].itertuples():
        top = rankings.query("restart == @REFERENCE_R and tau == 3 and rank <= 10").loc[
            lambda table: table.method.eq(row.method)]
        ref = set(top.loc[top.pool_size.eq(row.reference_pool), "gene"])
        alt = set(top.loc[top.pool_size.eq(row.candidate_pool), "gene"])
        assert len(ref & alt) == row.top10_overlap

    sweep = read("genetrank_saturation")
    assert set(sweep.k) == set(SHORTLIST_SIZES)
    for (_, _, k, _), series in sweep.groupby(["method", "tau", "k", "direction"]):
        assert len(series) == len(RATES) and series.unique_genes.is_monotonic_increasing
        assert series.unique_genes.iloc[0] == k
        np.testing.assert_allclose(series.saturation, series.unique_genes / 100)
        np.testing.assert_allclose(series.relative_saturation, series.saturation / k)

    stress = read("genetrank_edge_stress")
    base = stress.loc[stress.experiment.eq("reference_100")].set_index("gene")["rank"]
    assert base.equals(summary.genetrank_rank.reindex(base.index))
    shared = stress.loc[stress.experiment.str.endswith("_shared")].pivot(
        index="gene", columns="experiment", values="rank")
    assert len(shared) == int(read("network_sensitivity").query(
        "variant == 'cutoff_0.73' and method == 'PPR'").n_common.item())
    assert not shared.isna().any().any()
    edges = pd.read_csv(DATA / "hippie_edges.tsv.gz", sep="\t")
    for gene, target in EDGE_CASES:
        removed = stress.loc[stress.removed_gene.eq(gene) & stress.removed_target.eq(target)]
        assert set(removed.gene) == set(base.index)
        a, b = sorted((gene, target))
        weight = edges.loc[edges.a.eq(a) & edges.b.eq(b), "weight"].item()
        np.testing.assert_allclose(removed.removed_weight, weight)
    for _, group in stress.groupby("experiment"):
        np.testing.assert_array_equal(np.sort(group["rank"]), np.arange(1, len(group) + 1))


def main():
    verify_walk()
    verify_genetrank()
    cells = pd.read_csv(DATA / "day0_cells.tsv", sep="\t")
    clones = pd.read_csv(DATA / "day0_clones.tsv", sep="\t")
    assert clones.cells.sum() == cells.retained.sum()
    assert clones.query("in_primary").groupby("fate").size().to_dict() == {"Persister": 17, "Sensitive": 365}
    d = read("clone_expression_screen")
    assert d.feature.is_unique and d.q_bh.between(d.p_value-1e-12, 1+1e-12).all()
    assert set(read("fate_associated_features").feature) == set(d.loc[d.q_bh < .05, "feature"])
    c = read("candidate_summary").set_index("gene")
    tab = read("all_network_rankings")
    groups = tab.groupby(["method","seed","restart"])
    assert len(groups) == 32 and groups.size().eq(100).all() and c.index.is_unique
    assert all(np.array_equal(np.sort(group["rank"]), np.arange(1,101)) for _,group in groups)
    np.testing.assert_allclose(tab[tab.method.eq("First hit")].groupby(["seed","restart"]).score.sum(), 1)
    assert np.isclose(c.top10_of_32.sum(), 32*10)
    assert len(read("pairwise_stability")) == 496
    assert (read("convergence").l1_step < 1e-12).all()
    ppr = tab.query("seed=='Targets' and restart==.3 and method=='PPR'").set_index("gene")
    control = read("degree_matched_control").set_index("gene").loc[c.index]
    np.testing.assert_allclose(ppr.loc[c.index,"score"], control.target_ppr)
    assert len(read("control_seed_triplets"))==9999
    for variant, g in read("network_sensitivity").groupby("variant"):
        assert (g.shared_top10 <= 10).all() and len(g)==2
    for key in ["figure1_clone_expression", "figure2_candidate_ranks", "figure3_stability_degree",
                "figure4_genetrank_saturation", "figure5_genetrank_diagnostics"]:
        png = FIG / f"{key}.png"
        with png.open("rb") as image:
            assert image.read(8) == b"\x89PNG\r\n\x1a\n", png
    print("Verified expression, random walks, Genetrank normalization, ranks, pool stability, controls and figures.")

if __name__ == "__main__":
    main()
