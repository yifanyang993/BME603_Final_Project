# Analysis outputs

## 结果速读

- 在治疗前的 2,638 个细胞中，主要分析比较了 17 个持续存活克隆和 365 个敏感克隆。按克隆采样细胞数分层后，12,536 个表达特征中有 12 个达到 BH q < 0.05。IL1RAPL1 在持续存活克隆中表达较高，HPS1 较低。[12 项差异结果](tables/fate_associated_features.tsv)
- 在 100 个网络候选基因中，NPM1、PTGES3、PDZD8 在全部 32 种设置里都排进前十。参考设置采用三个药物靶点、重启概率 0.30，RPS24 是其前十名中唯一通过表达差异校正的基因。[候选排名](tables/candidate_summary.tsv)
- POLA1 在参考排名中居第二，其 PPR 分数是连接数匹配随机起点中位数的 18.9 倍。将 HIPPIE 置信度门槛从 0.72 提至 0.73 后，POLA1 降至第 14 名。结果来自单一患者来源模型，因果作用和跨患者适用性仍待验证。[随机起点对照](tables/degree_matched_control.tsv) · [敏感性分析](tables/sensitivity_rankings.tsv)

## Figures and tables

The three figures under `figures/` are 320-dpi PNGs. Figure 1 shows sampling depth and clone expression. Figure 2 shows rank variation by seed and across all settings. Figure 3 compares model perturbations and the association of weighted degree with PPR.

| Table in `tables/` | Contents |
|---|---|
| clone_expression_screen.tsv | All detected features, ranked by absolute stratified Z. `p_value` is the two-sided within-size permutation P value, and `q_bh` is adjusted over all tested features. `delta` is the weighted mean of within-stratum differences in log-normalized expression (persister minus sensitive). The two marginal group means are unstratified. `rank_biserial` is the weighted within-stratum effect on a −1 to 1 scale. `all_clone_*` describes the unstratified comparison including unequal-range clones. |
| fate_associated_features.tsv | All primary expression features with BH q < 0.05, including features absent from the protein network. |
| expression_mapping.tsv | All tested features with HGNC mapping, main graph eligibility, endpoint-list membership and candidate inclusion. Empty symbols have no recognized current symbol, unique former symbol or unique Ensembl mapping. |
| candidate_summary.tsv | Every candidate, sorted by the reference PPR rank. `expression_rank` is among eligible genes. `one_cell_same_sign_fraction` is the fraction of 100 one-cell-per-clone draws agreeing with the full stratified expression direction. `top10_of_32`, best and worst rank measure robustness across the full grid. |
| all_network_rankings.tsv | 100 genes × 4 seed sets × 4 restart probabilities × 2 methods. PPR is stationary mass over the full graph. First-hit probabilities sum to 1 over candidates. Rank 1 indicates the largest score. |
| pairwise_stability.tsv | Spearman correlation and number of shared top-ten genes for all 496 pairs of settings. |
| convergence.tsv | Iteration count, final L1 update, probability of a hit before the next restart and eventual absorption mass for each seed/restart pair. |
| network_sensitivity.tsv, sensitivity_rankings.tsv | Alternative confidence cutoffs and 50/200-gene pools, with per-gene ranks. Pairwise correlations and top-ten overlap use only candidates shared with the reference. |
| degree_matched_control.tsv, control_seed_triplets.tsv | Target PPR relative to stationary mass and 9,999 degree-matched sets of random seed proteins. One-sided empirical P values and BH adjustment across 100 candidates apply to the seed null. |
| network_summary.json | Graph size, number of tested/mapped genes and discovery counts. |

All random selections use fixed seeds. The meeting point of multiple filters can make highly ranked candidates differ from genes with the smallest expression P values. The 100-gene network shortlist is an exploratory fixed-size screen.
