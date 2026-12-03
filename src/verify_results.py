"""Check expression, exported network scores, analyses and figures for consistency."""
import numpy as np
import pandas as pd
from expression import DATA, FIG, TAB
from network import verify_walk

def read(name):
    return pd.read_csv(TAB / (name+".tsv"), sep="\t")

def main():
    verify_walk()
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
    for key in ["figure1_clone_expression","figure2_candidate_ranks","figure3_stability_degree"]:
        png = FIG / f"{key}.png"
        with png.open("rb") as image:
            assert image.read(8) == b"\x89PNG\r\n\x1a\n", png
    print("Verified clone counts, expression probabilities, model solutions, ranks, controls and all figures.")

if __name__ == "__main__":
    main()
