# Analysis outputs

## Key results

- Among 2,638 pretreatment cells, the primary analysis compared 17 persister clones with 365 sensitive clones. After stratifying clones by the number of cells sampled, 12 of 12,536 expression features reached BH q < 0.05. IL1RAPL1 was higher in persister clones and HPS1 was lower. [12 fate-associated features](tables/fate_associated_features.tsv)
- Of the 100 network candidates, NPM1, PTGES3 and PDZD8 ranked in the top ten in all 32 settings. In the reference setting (the three drug targets as seeds, restart probability 0.30), RPS24 was the only top-ten gene that passed the expression FDR threshold (BH q < 0.05). [Candidate rankings](tables/candidate_summary.tsv)
- POLA1 ranked second in the reference setting, and its PPR score was 18.9 times the median for degree-matched random seed sets. Raising the HIPPIE confidence cutoff from 0.72 to 0.73 dropped POLA1 to 14th. The results come from a single patient-derived model, so causal roles and generalization across patients remain to be tested. [Degree-matched seed control](tables/degree_matched_control.tsv) · [Sensitivity analysis](tables/sensitivity_rankings.tsv)

## Figures and tables

The three figures under `figures/` are 320-dpi PNGs. Figure 1 shows pretreatment expression, one-cell-per-clone resampling, clone-size composition and quality metrics. Figure 2 shows rank variation by seed and across all settings. Figure 3 compares model perturbations and the association of weighted degree with PPR.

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
| degree_matched_control.tsv, control_seed_triplets.tsv | Target PPR relative to stationary mass and 9,999 degree-matched sets of random seed proteins. One-sided empirical P values and BH adjustment across 100 candidates apply to the seed null. |
| network_summary.json | Graph size, number of tested/mapped genes and discovery counts. |

All random selections use fixed seeds. The meeting point of multiple filters can make highly ranked candidates differ from genes with the smallest expression P values. The 100-gene network shortlist is an exploratory fixed-size screen.
