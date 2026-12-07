"""Render the course manuscript as Markdown using the exported result tables."""
from pathlib import Path
import json

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"


def read_table(name):
    return pd.read_csv(TABLES / f"{name}.tsv", sep="\t")


def main():
    graph = json.loads((TABLES / "network_summary.json").read_text())
    candidates = read_table("candidate_summary").set_index("gene")
    controls = read_table("degree_matched_control").set_index("gene")
    pairs = read_table("pairwise_stability")
    strict = read_table("sensitivity_rankings").query(
        "method == 'PPR' and variant == 'cutoff_0.73'"
    ).set_index("gene")
    cells = pd.read_csv(ROOT / "data/processed/day0_cells.tsv", sep="\t")
    clones = pd.read_csv(ROOT / "data/processed/day0_clones.tsv", sep="\t")
    sample = clones[clones.in_primary].groupby("fate").cells.agg(["count", "sum"])

    sensitivity = read_table("network_sensitivity").set_index(["variant", "method"])
    pool_report = read_table("candidate_pool_stability").set_index(["method", "candidate_pool"])
    genetrank = read_table("genetrank_candidate_summary").set_index("gene")
    gt_top = genetrank.nsmallest(10, "genetrank_rank")
    sweep = read_table("genetrank_saturation").query(
        "method == 'Genetrank' and tau == 3 and direction == 'decreasing'"
    ).set_index(["k", "restart"])
    stress = read_table("genetrank_edge_stress")
    cutoffs = stress.loc[stress.experiment.str.endswith("_shared")].pivot(
        index="gene", columns="experiment", values="rank")
    removed = stress.loc[stress.gene.eq(stress.removed_gene)].set_index("gene")
    by_rule = pairs[(pairs.seed_a == pairs.seed_b) & (pairs.restart_a == pairs.restart_b)]
    by_seed = pairs[(pairs.method_a == pairs.method_b) & (pairs.restart_a == pairs.restart_b)]
    by_restart = pairs[(pairs.method_a == pairs.method_b) & (pairs.seed_a == pairs.seed_b)]
    il = candidates.loc["IL1RAPL1"]
    hps = candidates.loc["HPS1"]
    stable = candidates.index[candidates.top10_of_32 == 32].tolist()
    rows = []
    for gene in ["IL1RAPL1", "RPS24", "NPM1", "POLA1", "TOR1AIP1"]:
        row = candidates.loc[gene]
        rows.append(f"| {gene} | {row.delta:+.3f} | {row.q_bh:.3f} | {row.ppr_rank:d} "
                    f"| {row.first_hit_rank:d} | {controls.at[gene, 'empirical_q']:.3f} |")

    template = Path(__file__).with_name("manuscript_template.md").read_text(encoding="utf-8")
    manuscript = template.format(
        **graph, total_cells=len(cells), multi_cells=cells.fate.eq("Multi-fate").sum(),
        persister_clones=sample.at["Persister", "count"], persister_cells=sample.at["Persister", "sum"],
        sensitive_clones=sample.at["Sensitive", "count"], sensitive_cells=sample.at["Sensitive", "sum"],
        discoveries=graph["q05"], il_z=il.stratified_z, il_delta=il.delta, il_q=il.q_bh,
        hps_delta=hps.delta, hps_q=hps.q_bh, il_ppr=il.ppr_rank,
        rule_min=by_rule.spearman.min(), rule_max=by_rule.spearman.max(),
        identical=by_rule.shared_top10.eq(10).sum(), paired=len(by_rule),
        pool_rho=sensitivity.at[("pool_200", "First hit"), "spearman"],
        pool_gt_50=pool_report.at[("Genetrank", 50), "top10_overlap"],
        pool_gt_200=pool_report.at[("Genetrank", 200), "top10_overlap"],
        pool_ppr_50=pool_report.at[("PPR", 50), "top10_overlap"],
        pool_ppr_200=pool_report.at[("PPR", 200), "top10_overlap"],
        pool_hit_50=pool_report.at[("First hit", 50), "top10_overlap"],
        pool_hit_200=pool_report.at[("First hit", 200), "top10_overlap"],
        gt_top3=", ".join(gt_top.index[:3]),
        gt_q_hits=int(gt_top.q_bh.lt(.05).sum()),
        gt_rps24=genetrank.at["RPS24", "genetrank_rank"],
        sat_10_at_03=sweep.at[(10, .3), "unique_genes"],
        sat_10_at_0=sweep.at[(10, 0.), "unique_genes"],
        sat_50_at_0=sweep.at[(50, 0.), "unique_genes"],
        gt_shared=len(cutoffs), gt_cutoff_rho=cutoffs.corr(method="spearman").iloc[0, 1],
        gt_pola=genetrank.at["POLA1", "genetrank_rank"], gt_pola_removed=removed.at["POLA1", "rank"],
        gt_tor=genetrank.at["TOR1AIP1", "genetrank_rank"], gt_tor_removed=removed.at["TOR1AIP1", "rank"],
        endpoint_in_pool=genetrank.endpoint_marker.sum(),
        gt_endpoint_top10=gt_top.endpoint_marker.sum(),
        de_endpoint_top10=genetrank.nsmallest(10, "expression_rank").endpoint_marker.sum(),
        seed_overlap=by_seed.shared_top10.min(), restart_overlap=by_restart.shared_top10.min(),
        stable_genes=", ".join(stable[:-1]) + ", and " + stable[-1],
        npm_ratio=controls.at["NPM1", "target_over_matched_median"],
        degree_rho=controls.target_ppr.corr(controls.strength, method="spearman"),
        gene_rows="\n".join(rows), pola_ratio=controls.at["POLA1", "target_over_matched_median"],
        pola_seed_q=controls.at["POLA1", "empirical_q"], pola_ppr=candidates.at["POLA1", "ppr_rank"],
        pola_strict=strict.at["POLA1", "rank"], strict_n=len(strict), tor_strict=strict.at["TOR1AIP1", "rank"],
    )
    output = ROOT / "manuscript/melanoma_random_walks.md"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(manuscript, encoding="utf-8")


if __name__ == "__main__":
    main()
