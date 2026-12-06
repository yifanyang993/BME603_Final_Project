# Prioritizing Pretreatment Melanoma Genes with Personalized PageRank

Yifan Yang, Yuqing Lu, and Dominique Gooden  
University of Wisconsin–Madison · BME 603 Final Project · Fall 2026

## Introduction
Melanoma is a skin cancer arising from melanocytes, cells that give skin its pigmentation. BRAF and MEK are key proteins in the MAPK pathway that regulate cell growth and signaling. In over 50 percent of melanoma cases, BRAF is often mutated. MEK is not as frequently mutated but is overactive because BRAF signals it. Advanced stage melanoma cases are often treated with combination BRAF and MEK inhibitors. While 5 year prognoses are often favorable, melanoma recurrences may occur and are more likely for advanced cases.

When a melanoma recurs after BRAF and MEK inhibition, a gene that is abundant in the surviving tumor could have been active before treatment or could have changed during therapy. Lineage tracing helps separate these possibilities. Li and colleagues tagged melanoma cells with heritable barcodes and followed their descendants during treatment with dabrafenib and trametinib. Cells sampled before treatment could therefore be grouped by what later happened to their clone. We used those measurements to ask whether the clones that persisted already differed in expression from the clones that declined. [Li et al., 2026](https://doi.org/10.1186/s12943-026-02622-9)

A baseline expression difference tells us little on its own about how a gene relates to the proteins the drugs inhibit. A protein interaction network offers a second line of evidence. Starting a walk at BRAF, MAP2K1 (MEK1), and MAP2K2 (MEK2) lets us ask which candidates are easiest to reach from those targets. A highly connected protein, however, may be easy to reach from almost anywhere. We therefore asked three questions. 
- Which genes showed a pretreatment difference between clonal fates? 
- Which stayed near the top when we changed the walk? 
- Which scored unusually highly when the walk started at the actual drug targets?

## Method

### Compare baseline expression at the clone level

We used the day-0 single-cell RNA counts and the published fate labels for the WM4237-1 patient-derived melanoma xenograft. Three tumors were pooled for sequencing. The original dataset contained {total_cells:,} barcoded cells. We analyzed the two groups with a clear fate assignment, persister and sensitive, and set aside the {multi_cells:,} cells labeled multi-fate. We verified that the retained cells sharing a barcode had the same fate label. We summarized per-cell UMI counts, numbers of detected features, and mitochondrial UMI percentages by their within-clone medians as descriptive quality metrics. For each cell, we scaled gene counts to 10,000 total RNA counts and applied a log(1 + x) transformation. We averaged these values within each clone so a heavily sampled lineage would contribute one expression profile. [GEO sample GSM9044664](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9044664) · [Clone metadata and quality metrics](../data/processed/day0_clones.tsv)

Persister clones included both singletons and lineages with over 100 sampled cells. Sensitive clones spanned 2–87 cells. We restricted the primary comparison to this shared range and grouped clones into three strata by the number of cells sampled (2–4, 5–16, and 17–87). We kept features detected in at least 10% of the included cells. For each feature, we ranked clone expression within each stratum and combined the ranks into a standardized Wilcoxon score, *Z*. We estimated a two-sided *P* value from 999,999 shuffles of the fate labels within strata and applied Benjamini–Hochberg correction across all tested features. An expression *q* below 0.05 defined a discovery. [Expression analysis](../src/expression.py) · [Benjamini and Hochberg, 1995](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

### Rank candidates from the drug targets

We mapped genes to approved HGNC symbols and built an undirected HIPPIE v2.4 network. We removed self-interactions, kept the strongest evidence for each protein pair, and retained interactions with confidence at least 0.72. The connected component containing BRAF had {nodes:,} proteins and {edges:,} edges. After excluding all potential starting genes, {eligible:,} tested genes mapped to this graph. We selected the 100 with the largest absolute *Z* to give both walks the same candidate pool and to include differences in either direction. This fixed-size shortlist also includes genes with expression *q* above 0.05. [HIPPIE](https://doi.org/10.1093/nar/gkw985) · [HGNC archive](https://www.genenames.org/download/archive/)

**Personalized PageRank (PPR)** measures how often the walk visits a protein in the long run. At each step it returns to a uniformly chosen seed with probability *r*. Otherwise it moves to a neighbor with probability proportional to the interaction confidence. Writing *s* for the seed distribution and *P* for the transition matrix, the stationary probabilities solve **π = r s + (1 − r) P π**. We ranked candidates by their entries in π.

**The first-hit walk** uses the same transitions and restarts, but stops as soon as it reaches any of the 100 candidates. Each gene receives the probability that it will be the first candidate encountered. A walk that passes through candidate A on its way to candidate B can give both genes PageRank mass. The first-hit rule credits A for that walk. We adapted the absorbing-state mechanism from Genetrank. The published method combines both directions of travel and uses a zero-restart baseline. Our analysis scores the forward walk from a shared set of drug targets. [Genetrank](https://doi.org/10.1371/journal.pone.0268956) · [Project implementation](../src/network.py)

### Test stability and specificity

We crossed two walk rules with four restart probabilities (0.10, 0.30, 0.50, 0.70) and four seed sets (BRAF alone, both MEKs, the three drug targets, and those targets plus RAF1, MAPK1, and MAPK3). Our reference used the three drug targets and *r* = 0.30. We compared all 100 ranks by Spearman correlation and counted shared top-ten genes. We also varied the interaction-confidence cutoff and candidate pool size. To test whether the seed identities mattered, we compared each candidate’s reference PPR score with its scores from 9,999 random seed triplets matched to the three targets by number of interaction partners. We corrected the resulting one-sided *P* values across the 100 candidates. [Seed control](../src/seed_control.py)

### Algorithm 1. Ranking pretreatment melanoma genes with personalized random walks

| Step | Operation |
|---:|:---|
| **Require** | Day-0 RNA counts, clone barcodes and fate labels, HGNC identifiers, weighted HIPPIE interactions, the four seed sets and four restart probabilities defined above. |
| 1 | **Prepare expression profiles.** Normalize each cell to 10,000 counts, apply log(1 + x), and average within each clone. Keep persister and sensitive clones in the shared size range and features detected in at least 10% of their cells. |
| 2 | **Score expression differences.** Compute a size-stratified Wilcoxon score *Z* per feature. Shuffle fate labels within strata 999,999 times and adjust the two-sided permutation *P* values across features. |
| 3 | **Build the graph.** Retain the BRAF component of HIPPIE at confidence ≥ 0.72. Normalize each column of the weighted adjacency matrix to obtain the transition matrix *P*. |
| 4 | **Select candidates.** Exclude all seed genes. Let *C* contain the 100 eligible genes with the largest absolute *Z*, and let *T* contain all other graph nodes. |
| 5 | **For each** seed set *S* and restart probability *r* **do** |
| 6 | &emsp;Set *s* to a uniform distribution over *S*. Initialize the unrestricted visit vector `x ← s` and the transient visit vector `y ← s[T]`. |
| 7 | &emsp;**Repeat** `x ← s + (1 − r) P x` and `y ← s[T] + (1 − r) P[T,T] y` until both L₁ changes are below 10⁻¹². The second update propagates visits only among transient nodes. |
| 8 | &emsp;**Score and rank.** PPR scores are `r x[C]`. First-entry mass is `h ← (1 − r) P[C,T] y`, giving first-hit probabilities `h / sum(h)`. Rank candidates separately by each score, highest first. |
| 9 | **End for.** Compare the 32 rankings by Spearman correlation and top-ten overlap. Repeat the reference comparison at alternative edge cutoffs and candidate pool sizes. |
| 10 | **Test seed specificity.** At *r* = 0.30, compare each candidate’s three-target PPR score with scores from 9,999 degree-matched random seed triplets. Adjust the one-sided empirical *P* values across candidates. |
| **Output** | For each candidate, report its expression effect and adjusted *P* value, reference PPR and first-hit ranks, frequency in the top ten, and adjusted seed-control *P* value. |

## Results

### Pretreatment expression differed between the two clonal fates

The primary comparison included {persister_clones} persister clones ({persister_cells:,} cells) and {sensitive_clones} sensitive clones ({sensitive_cells:,} cells). Of {tested:,} features tested, {discoveries} reached expression *q* < 0.05. IL1RAPL1 had the largest absolute rank statistic (*Z* = {il_z:.2f}). Its expression was higher in persister clones, with a size-stratified mean difference of {il_delta:+.3f} log-normalized units (*q* = {il_q:.3f}). HPS1 showed the opposite pattern (difference {hps_delta:+.3f}, *q* = {hps_q:.3f}). Individual clone values overlapped even for IL1RAPL1. [All significant features](../results/tables/fate_associated_features.tsv)

![Pretreatment expression differences, clone-level expression profiles, one-cell resampling, and day-0 clone quality metrics](../results/figures/figure1_clone_expression.png)

**Figure 1. Pretreatment expression and clone sampling.** A shows the size-stratified expression difference (persister minus sensitive) and −log₁₀(BH *q*) for all tested features. The horizontal dashed line marks *q* = 0.05. B shows the significant features across individual primary-analysis clones, ordered by cell count within each fate. Heatmap colors show within-feature z scores clipped to ±2 for display, and each fate occupies half the panel. C shows mean log-normalized expression by color and the fraction of clones with detectable expression by dot area. D shows the clone distributions for the feature with the largest absolute test statistic in each direction. E shows the primary estimate (dot) and the middle 95% of the differences from 100 one-cell-per-clone draws (line). F shows clone-size composition among all two-fate clones. G–I show per-clone quality summaries for the samples in the primary analysis. In D and G–I, points represent clones and horizontal bars mark medians.

### Seed choice changed the shortlist more than the stopping rule

At fixed seeds and restart probability, PPR and first-hit ranks correlated at ρ = {rule_min:.5f}–{rule_max:.5f}. The two rules shared all ten leading candidates in {identical} of {paired} comparisons and nine in the other two. Changing only the seeds reduced top-ten overlap to as few as {seed_overlap} genes. Changing only the restart probability reduced it to {restart_overlap}. {stable_genes} remained in the top ten under all 32 settings. Expanding the pool to 200 candidates barely changed the first-hit ordering of the original 100 at the reference settings (ρ = {pool_rho:.4f}). [Pairwise rank comparisons](../results/tables/pairwise_stability.tsv)

![Reference PPR ranks, rank ranges across 32 settings, and ranks under four seed sets](../results/figures/figure2_candidate_ranks.png)

**Figure 2. Sensitivity of the ten leading reference candidates.** Dots show reference PPR rank, and horizontal lines span each gene’s best and worst rank across all settings. The heatmap shows how PPR rank changes with the seed set at *r* = 0.30.

### Expression evidence and target proximity favored different candidates

Table 1 shows why each type of evidence matters. IL1RAPL1 led the expression screen but ranked {il_ppr}th by reference PPR. RPS24 was the only reference top-ten gene that passed the expression screen, and its baseline expression was lower in persister clones. NPM1 ranked highly across every setting, yet its reference score was only {npm_ratio:.2f} times the median obtained from matched random starts. Across all 100 candidates, reference PPR scores correlated strongly with weighted degree (ρ = {degree_rho:.3f}).

**Table 1. Selected candidates under the three-target reference model.** Δ is the size-stratified difference in mean log-normalized expression, persister minus sensitive. Expression *q* tests association with fate. Seed *q* tests whether the reference PPR score is unusually high compared with matched random starts. [All 100 candidates](../results/tables/candidate_summary.tsv) · [Seed controls](../results/tables/degree_matched_control.tsv)

| Gene | Expression Δ | Expression *q* | PPR rank | First-hit rank | Seed *q* |
|---|---:|---:|---:|---:|---:|
{gene_rows}

POLA1 was the only candidate to pass the matched-seed test. Its reference PPR score was {pola_ratio:.1f} times the random-start median (*q* = {pola_seed_q:.3f}). Its rank nevertheless depended on the interaction evidence used to build the graph. Raising the confidence cutoff from 0.72 to 0.73 excluded its direct edge to MAP2K2. POLA1 moved from rank {pola_ppr} of 100 to rank {pola_strict} of {strict_n}. TOR1AIP1 also lost a direct edge, to MAP2K1, and moved from first to rank {tor_strict}. [Rankings at alternative cutoffs](../results/tables/sensitivity_rankings.tsv)

![Rank agreement when one setting changes and the relationship between weighted degree and PPR](../results/figures/figure3_stability_degree.png)

**Figure 3. Rank agreement and network connectivity.** In panel A each point compares two settings that differ in a single factor. Black lines mark median correlations. In panel B each point is one candidate, and both axes use logarithmic scales.

## Conclusion

RPS24 offers a focused hypothesis for follow-up. Clones that later persisted expressed less RPS24 before treatment, and both walks placed it eighth from the drug targets. POLA1 illustrates why network candidates also merit an evidence check. Its score was unusually high for the drug-target seeds, but removing interactions at the confidence boundary moved it out of the top ten. Confirming the MAP2K2–POLA1 interaction in this melanoma model would help interpret that ranking.

For this melanoma model, the two walk rules yielded nearly identical rankings when given the same starting conditions. The choice of starting genes and the confidence assigned to protein interactions had greater consequences for which candidates appeared near the top. The data come from one patient-derived model with three pooled tumors and {persister_clones} persister clones in the primary comparison. Independent lineage-traced tumors would test whether the expression associations recur, and functional perturbation would be needed to establish whether any candidate changes drug response.
