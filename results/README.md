# Analysis outputs

## Key results

- Among 2,638 pretreatment cells, the primary analysis compared 17 persister clones with 365 sensitive clones. After stratifying clones by the number of cells sampled, 12 of 12,536 expression features reached BH q < 0.05. IL1RAPL1 was higher in persister clones and HPS1 was lower. [12 fate-associated features](tables/fate_associated_features.tsv)
- Of the 100 network candidates, NPM1, PTGES3 and PDZD8 ranked in the top ten in all 32 settings. In the reference setting (the three drug targets as seeds, restart probability 0.30), RPS24 was the only top-ten gene that passed the expression FDR threshold (BH q < 0.05). [Candidate rankings](tables/candidate_summary.tsv)
- POLA1 ranked second in the reference setting, and its PPR score was 18.9 times the median for degree-matched random seed sets. Raising the HIPPIE confidence cutoff from 0.72 to 0.73 dropped POLA1 to 14th. The results come from a single patient-derived model, so causal roles and generalization across patients remain to be tested. [Degree-matched seed control](tables/degree_matched_control.tsv) · [Sensitivity analysis](tables/sensitivity_rankings.tsv)
- Bidirectional Genetrank placed POLA1, TOR1AIP1 and PAK4 first through third at restart 0.30 with all three target scores averaged. Its top ten retained 4 genes in the 50-candidate pool and 6 genes in the 200-candidate pool. PPR and pooled first hit each retained 7 and 4 genes, respectively. The reference Genetrank top ten contained zero expression discoveries at BH q < 0.05. [Ranking comparison](tables/genetrank_candidate_summary.tsv) · [Pool stability](tables/candidate_pool_stability.tsv)

## Figures and tables

The five figures under `figures/` are 320-dpi PNGs. Figure 1 shows pretreatment expression, one-cell-per-clone resampling, clone-size composition and quality metrics. Figure 2 shows rank variation by seed and across all settings. Figure 3 compares model perturbations and the association of weighted degree with PPR. Figure 4 shows Genetrank saturation and relative saturation across restart rates and shortlist sizes. Figure 5 shows actual top-ten overlap, rank changes after zero-restart normalization, pair-level scores, edge stress tests, and recovery of expression markers at the treatment endpoint from the same study.

Run `python src/genetrank_figures.py` to regenerate Figures 4 and 5 from their result tables. The standard `python src/figures.py` entry point rebuilds all five figures.

| Table in `tables/` | Contents |
|---|---|
| clone_expression_screen.tsv | All detected features, ranked by absolute stratified Z. `p_value` is the two-sided within-size permutation P value, and `q_bh` is adjusted over all tested features. `delta` is the weighted mean of within-stratum differences in log-normalized expression (persister minus sensitive). The two marginal group means are unstratified. `rank_biserial` is the weighted within-stratum effect on a −1 to 1 scale. `all_clone_*` describes the unstratified comparison including unequal-range clones. |
| fate_associated_features.tsv | All primary expression features with BH q < 0.05, including features absent from the protein network. |
| pretreatment_figure_data.tsv | For each significant feature, the fraction of primary clones with detectable expression in each fate and the 2.5th and 97.5th percentiles of the expression difference across 100 single-cell-per-clone draws. A clone has detectable expression if any of its sampled cells has a positive count for that feature. |
| expression_mapping.tsv | All tested features with HGNC mapping, main graph eligibility, endpoint-list membership and candidate inclusion. Empty symbols have no recognized current symbol, unique former symbol or unique Ensembl mapping. |
| candidate_summary.tsv | Every candidate, sorted by the reference PPR rank. `expression_rank` is among eligible genes. `one_cell_same_sign_fraction` is the fraction of 100 one-cell-per-clone draws agreeing with the full stratified expression direction. `top10_of_32`, best and worst rank measure robustness across the full grid. |
| all_network_rankings.tsv | 100 genes × 4 seed sets × 4 restart probabilities × 2 methods. PPR is stationary mass over the full graph. First-hit probabilities sum to 1 over candidates. Rank 1 indicates the largest score. |
| pairwise_stability.tsv | Spearman correlation and number of shared top-ten genes for all 496 pairs of settings. |
| convergence.tsv | Iteration count, final L1 update, probability of a hit before the next restart and eventual absorption mass for each seed/restart pair. |
| network_sensitivity.tsv, sensitivity_rankings.tsv | Alternative confidence cutoffs and 50/200-gene pools, with per-gene ranks. Pairwise correlations and top-ten overlap use only candidates shared with the reference. |
| candidate_pool_stability.tsv | Reference pool of 100 compared to 50 and 200 with expression-only ranking, PPR, pooled first hit, Genetrank and Genetrank-AS. `spearman_common` and `top10_common_universe` use shared genes. `top10_overlap`, `top10_jaccard`, and the entered and exited gene lists use each pool's actual top ten. |
| genetrank_candidate_summary.tsv | Reference ranks across all five methods and the frequency of Genetrank top-ten appearances across 81 restart probabilities. |
| genetrank_pair_scores.tsv.gz | Pairwise absorption probabilities in both directions, direction-specific zero-restart baselines and normalized ratios. The denominator averages zero-restart absorption over all eligible source genes in that direction. |
| genetrank_rankings.tsv.gz | Genetrank and Genetrank-AS scores and ranks for each candidate and for each of the three values of τ. The 100-candidate pool uses 81 restart probabilities. The 50- and 200-candidate pools use the zero-restart baseline and the reference restart probability of 0.30. |
| genetrank_saturation.tsv | Cumulative number and proportion of unique genes appearing in top-*k* lists across increasing or decreasing restart rates in the 100-candidate pool, for *k* = 5, 10, …, 50. `relative_saturation` is the cumulative proportion divided by *k*. |
| genetrank_edge_stress.tsv | Genetrank reference ranks and scores, cutoffs 0.72 and 0.73 on their common candidate pool, and two single-edge removals on the full 100-candidate pool. Includes the removed edge's endpoints and HIPPIE confidence where applicable. |
| degree_matched_control.tsv, control_seed_triplets.tsv | Target PPR relative to stationary mass and 9,999 degree-matched sets of random seed proteins. One-sided empirical P values and BH adjustment across 100 candidates apply to the seed null. |
| network_summary.json | Graph size, number of tested/mapped genes and discovery counts. |

All random selections use fixed seeds. The meeting point of multiple filters can make highly ranked candidates differ from genes with the smallest expression P values. The 100-gene network shortlist is an exploratory fixed-size screen.
