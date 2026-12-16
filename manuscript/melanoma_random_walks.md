# Prioritizing Pretreatment Melanoma Genes with Personalized PageRank

Yifan Yang, Yuqing Lu, and Dominique Gooden  
University of Wisconsin–Madison · BME 603 Final Project · Fall 2026

## Abstract
We used personalized random walks to rank melanoma genes by their proximity to their drug targets -- BRAF, MAP2K1(MEK1), MAP2K2 (MEK2) in a Protein-Protein Interaction network. We first identified genes whose pretreatment expression differed between clones that later persisted or declined under inhibitor therapy. We then ranked those candidates based on the HIPPIE protein network eligibility. IL1RAPL1 and HPS1 were identified as the top two pretreatment genes, and NPM1, PTGES3, and PDZD8 stayed in the top ten when implementing Genetrank. When manipulating seed genes and seed choice restart probabilities, results show that these factors carry a greater impact than rank rules, and highly connected proteins generally had higher ranking scores. Together, these findings highlight key pretreatment gene candidates driving clonal persistence and demonstrate how parameter selection shape biomarker discovery to improve melanoma treatment.


## Introduction
Melanoma is a skin cancer arising from melanocytes, cells that give skin its pigmentation. BRAF and MEK are key proteins in the MAPK pathway that regulate cell growth and signaling.[Cohen & Sullivan, 2019](https://aacrjournals.org/clincancerres/article/25/19/5735/124471/Developments-in-the-Space-of-New-MAPK-Pathway) In over 50 percent of melanoma cases, BRAF is often mutated.[Ottaviano et.al., 2021](https://pubmed.ncbi.nlm.nih.gov/33801689/) MEK is not as frequently mutated but is overactive because BRAF signals it.[Fang et.al., 2026](https://www.scilit.com/publications/4c9af4b827668ce16e6e1d3b5a04c0b4) Advanced stage melanoma cases are often treated with combination BRAF and MEK inhibitors. While 5 year prognoses are often favorable, melanoma recurrences may occur and are more likely for advanced cases.[Ismail et.al., 2022](https://pubmed.ncbi.nlm.nih.gov/31166680/)

Melanoma tumors often contain a heterogeneity of cell types that have varying responses/sensitiviies to its treatment.[Ottaviano et.al., 2021](https://pubmed.ncbi.nlm.nih.gov/33801689/)This heterogeneity can introduce challenges for effectively treating the melanoma cancer.When a melanoma recurs after BRAF and MEK inhibition, a gene that is abundant in the surviving tumor could have been active before treatment or could have changed during therapy. [Li et al., 2026](https://doi.org/10.1186/s12943-026-02622-9) Lineage tracing helps separate these possibilities. Li and colleagues tagged melanoma cells with heritable barcodes and followed their descendants during treatment with dabrafenib and trametinib. Cells sampled before treatment could therefore be grouped by what later happened to their clone. We used those measurements to ask whether the clones that persisted already differed in expression from the clones that declined. [Li et al., 2026](https://doi.org/10.1186/s12943-026-02622-9) 

A baseline expression difference tells us little on its own about how a gene relates to the proteins the drugs inhibit. A protein-protein interaction (PPI) network offers a second line of evidence. Schaefer et.al developed HIPPIE, a human PPI database that displays interactions from various sources and assigns weights of confidence scores. [Schaefer et. al., 2012](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0031826) From this framework, connections between candidate genes and signaling pathways are mapped. This allows researchers to focus on high-confidence gene : pathway interactions with greater precision. Moreover, this framework is directly applicable to visualizing how differentially expressed genes connect to BRAF/MEK1/MEK2.

![Simplified protein–protein interaction subnetwork of drug targets, candidate proteins, and selected BRAF bridge proteins](../results/figures/ppi_targets_candidates.png)

**Figure 0:** Protein–protein interaction subnetwork for the three drug targets and the ten leading candidates. Orange squares mark BRAF, MAP2K1, and MAP2K2; blue circles mark candidates ranked by reference Personalized PageRank; gray diamonds mark selected bridge proteins. Lines show HIPPIE v2.4 interactions with confidence ≥ 0.72. Because no top-ten candidate has a direct HIPPIE edge to BRAF at this cutoff, the graph shows one selected two-edge BRAF path through a shared protein for each candidate where such a path exists. Note: this does not capture all HIPPIE connections see in the data. It is meant to be a simplified visual of interactions among the drug targets and top ten candidates, including selected BRAF bridge proteins. 

Because having networkintractions does not reveal which genes are functionally closer to drug targets, network propagation via Genentrank addresses thisoutcome. Prior work by Sales de Queroz et. al. builds on this framework by incorporating absorbing states into random walks, enabling target-related genes to be ranked based on how strongly signals propogate to them across the network. [Sales de Queroz et. al., 2022](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0268956)

Starting a walk at BRAF, MAP2K1 (MEK1), and MAP2K2 (MEK2) lets us ask which candidates are easiest to reach from those targets. A highly connected protein, however, may be easy to reach from almost anywhere. We therefore asked three questions. 
- Which genes showed a pretreatment difference between clonal fates? 
- Which stayed near the top when we changed the walk? 
- Which scored unusually highly when the walk started at the actual drug targets?


## Method

### Compare baseline expression at the clone level

We used the day-0 single-cell RNA counts and the published fate labels for the WM4237-1 patient-derived melanoma xenograft. Three tumors were pooled for sequencing. The original dataset contained 4,055 barcoded cells. We analyzed the two groups with a clear fate assignment, persister and sensitive, and set aside the 990 cells labeled multi-fate. We verified that the retained cells sharing a barcode had the same fate label. We summarized per-cell UMI counts, numbers of detected features, and mitochondrial UMI percentages by their within-clone medians as descriptive quality metrics. For each cell, we scaled gene counts to 10,000 total RNA counts and applied a log(1 + x) transformation. We averaged these values within each clone so a heavily sampled lineage would contribute one expression profile. [GEO sample GSM9044664](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9044664) · [Clone metadata and quality metrics](../data/processed/day0_clones.tsv)

Persister clones included both singletons and lineages with over 100 sampled cells. Sensitive clones spanned 2–87 cells. We restricted the primary comparison to this shared range and grouped clones into three strata by the number of cells sampled (2–4, 5–16, and 17–87). We kept features detected in at least 10% of the included cells. For each feature, we ranked clone expression within each stratum and combined the ranks into a standardized Wilcoxon score, *Z*. We estimated a two-sided *P* value from 999,999 shuffles of the fate labels within strata and applied Benjamini–Hochberg correction across all tested features. An expression *q* below 0.05 defined a discovery. [Expression analysis](../src/expression.py) · [Benjamini and Hochberg, 1995](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

### Rank candidates from the drug targets

We mapped genes to approved HGNC symbols and built an undirected HIPPIE v2.4 network. We removed self-interactions, kept the strongest evidence for each protein pair, and retained interactions with confidence at least 0.72. The connected component containing BRAF had 17,011 proteins and 372,606 edges. After excluding all potential starting genes, 10,611 tested genes mapped to this graph. We selected the 100 with the largest absolute *Z* to give the ranking methods the same candidate pool and to include differences in either expression direction. This fixed-size shortlist also includes genes with expression *q* above 0.05. [HIPPIE](https://doi.org/10.1093/nar/gkw985) · [HGNC archive](https://www.genenames.org/download/archive/)

**Personalized PageRank (PPR)** measures how often the walk visits a protein in the long run. At each step it returns to a uniformly chosen seed with probability *r*. Otherwise it moves to a neighbor with probability proportional to the interaction confidence. Writing *s* for the seed distribution and *P* for the transition matrix, the stationary probabilities solve **π = r s + (1 − r) P π**. We ranked candidates by their entries in π.

**The pooled first-hit walk** uses the same transitions and restarts and stops at the first candidate it reaches. Each gene receives the probability that it will be that first candidate. The initial state and restarts are drawn from the shared drug-target seed set. [Project implementation](../src/network.py)

**Genetrank** uses the three direct drug targets as the pathway set and computes first-hit probabilities for each candidate–target pair in both directions. Each walk restarts at its individual source and stops at the first member of the opposing set. For each direction, the denominator in the hit ratio is the absorbing chain's destination probability at *r* = 0 when the initial source is drawn uniformly from that direction's source set. We take the larger of the two log ratios for each pair and rank each candidate by the mean of its top *τ* pair scores. We use *r* = 0.30 and *τ* = 3 for the reference, sweep *r* from 0 to 0.80 in steps of 0.01 and *τ* from 1 to 3, and calculate cumulative top-*k* saturation. Genetrank-AS applies the same pair aggregation to the unnormalized hit probabilities. [Genetrank, Eqs. 3 and 5 and Def. 4](https://doi.org/10.1371/journal.pone.0268956) · [Project implementation](../src/genetrank.py)

### Test stability and specificity

We crossed PPR and pooled first hit with four restart probabilities (0.10, 0.30, 0.50, 0.70) and four seed sets (BRAF alone, both MEKs, the three drug targets, and those targets plus RAF1, MAPK1, and MAPK3). Our reference used the three drug targets and *r* = 0.30. We compared all 100 ranks by Spearman correlation and counted shared top-ten genes. For each ranking method, we repeated the reference analysis with 50 and 200 candidates and reported both the rank correlation on shared genes and the overlap between the actual top-ten lists. To test whether the seed identities mattered, we compared each candidate’s reference PPR score with its scores from 9,999 random seed triplets matched to the three targets by number of interaction partners. We corrected the resulting one-sided *P* values across the 100 candidates. [Seed control](../src/seed_control.py)

For Genetrank, we measured saturation over shortlist sizes *k* = 5, 10, …, 50 in decreasing and increasing restart sweeps. We compared HIPPIE cutoffs of 0.72 and 0.73 on the same set of candidates present in both graphs. We also reran the reference model after removing each of two direct drug-target interactions individually. For a same-study expression comparison, we tracked the published endpoint persister markers recovered as each ranked list grew. The random reference uses the hypergeometric distribution for drawing *k* genes from the 100-candidate pool. [Genetrank Fig. 3](https://doi.org/10.1371/journal.pone.0268956) · [MeRLin endpoint markers, Supplementary Table 8](https://doi.org/10.1186/s12943-026-02622-9)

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
| 11 | **Run bidirectional Genetrank.** Solve the absorbing chain for each source in both directions. Divide the pairwise hit probabilities by the zero-restart destination probabilities, combine the two directions by taking the larger log ratio, and average the top *τ* pair scores. |
| **Output** | For each candidate, report its expression effect and adjusted *P* value, reference model ranks, frequency in the top ten, and adjusted seed-control *P* value. Compare the actual top tens across candidate pools. |

## Results

### Pretreatment expression differed between the two clonal fates

The primary comparison included 17 persister clones (314 cells) and 365 sensitive clones (2,324 cells). Of 12,536 features tested, 12 reached expression *q* < 0.05. IL1RAPL1 had the largest absolute rank statistic (*Z* = 4.52). Its expression was higher in persister clones, with a size-stratified mean difference of +0.334 log-normalized units (*q* = 0.013). HPS1 showed the opposite pattern (difference -0.157, *q* = 0.028). Individual clone values overlapped even for IL1RAPL1. [All significant features](../results/tables/fate_associated_features.tsv)

![Pretreatment expression differences, clone-level expression profiles, one-cell resampling, and day-0 clone quality metrics](../results/figures/figure1_clone_expression.png)

**Figure 1. Pretreatment expression and clone sampling.** A shows the size-stratified expression difference (persister minus sensitive) and −log₁₀(BH *q*) for all tested features. The horizontal dashed line marks *q* = 0.05. B shows the significant features across individual primary-analysis clones, ordered by cell count within each fate. Heatmap colors show within-feature z scores clipped to ±2 for display, and each fate occupies half the panel. C shows mean log-normalized expression by color and the fraction of clones with detectable expression by dot area. D shows the clone distributions for the feature with the largest absolute test statistic in each direction. E shows the primary estimate (dot) and the middle 95% of the differences from 100 one-cell-per-clone draws (line). F shows clone-size composition among all two-fate clones. G–I show per-clone quality summaries for the samples in the primary analysis. In D and G–I, points represent clones and horizontal bars mark medians.

### Seed choice changed the shortlist more than the stopping rule

At fixed seeds and restart probability, PPR and first-hit ranks correlated at ρ = 0.99934–0.99996. The two rules shared all ten leading candidates in 14 of 16 comparisons and nine in the other two. Changing only the seeds reduced top-ten overlap to as few as 5 genes. Changing only the restart probability reduced it to 4. NPM1, PTGES3, and PDZD8 remained in the top ten under all 32 settings. Expanding the pool to 200 candidates barely changed the first-hit ordering of the original 100 at the reference settings (ρ = 0.9997). [Pairwise rank comparisons](../results/tables/pairwise_stability.tsv)

![Reference PPR ranks, rank ranges across 32 settings, and ranks under four seed sets](../results/figures/figure2_candidate_ranks.png)

**Figure 2. Sensitivity of the ten leading reference candidates.** Dots show reference PPR rank, and horizontal lines span each gene’s best and worst rank across all settings. The heatmap shows how PPR rank changes with the seed set at *r* = 0.30.

### Expression evidence and target proximity favored different candidates

Table 1 shows why each type of evidence matters. IL1RAPL1 led the expression screen but ranked 84th by reference PPR. RPS24 was the only reference top-ten gene that passed the expression screen, and its baseline expression was lower in persister clones. NPM1 ranked highly across every setting, yet its reference score was only 0.80 times the median obtained from matched random starts. Across all 100 candidates, reference PPR scores correlated strongly with weighted degree (ρ = 0.948).

**Table 1. Selected candidates under the three-target reference model.** Δ is the size-stratified difference in mean log-normalized expression, persister minus sensitive. Expression *q* tests association with fate. Seed *q* tests whether the reference PPR score is unusually high compared with matched random starts. [All 100 candidates](../results/tables/candidate_summary.tsv) · [Seed controls](../results/tables/degree_matched_control.tsv)

| Gene | Expression Δ | Expression *q* | PPR rank | First-hit rank | Seed *q* |
|---|---:|---:|---:|---:|---:|
| IL1RAPL1 | +0.334 | 0.013 | 84 | 83 | 0.827 |
| RPS24 | -0.232 | 0.030 | 8 | 8 | 0.827 |
| NPM1 | +0.154 | 0.138 | 3 | 3 | 0.827 |
| POLA1 | +0.087 | 0.186 | 2 | 2 | 0.010 |
| TOR1AIP1 | -0.092 | 0.131 | 1 | 1 | 0.610 |

POLA1 was the only candidate to pass the matched-seed test. Its reference PPR score was 18.9 times the random-start median (*q* = 0.010). Its rank nevertheless depended on the interaction evidence used to build the graph. Raising the confidence cutoff from 0.72 to 0.73 excluded its direct edge to MAP2K2. POLA1 moved from rank 2 of 100 to rank 14 of 92. TOR1AIP1 also lost a direct edge, to MAP2K1, and moved from first to rank 23. [Rankings at alternative cutoffs](../results/tables/sensitivity_rankings.tsv)

![Rank agreement when one setting changes and the relationship between weighted degree and PPR](../results/figures/figure3_stability_degree.png)

**Figure 3. Rank agreement and network connectivity.** In panel A each point compares two settings that differ in a single factor. Black lines mark median correlations. In panel B each point is one candidate, and both axes use logarithmic scales.

### Genetrank coverage grew as the restart sweep broadened

With *τ* = 3 and a top-ten shortlist, extending the restart sweep from 0.80 down to 0.30 recovered 12 distinct candidates. Extending it down to zero recovered 16. Taking the top 50 at each restart recovered 88 of the 100 candidates over the full sweep. A plateau in the step curves marks restart settings that add no genes to the accumulated shortlist. [Sweep data](../results/tables/genetrank_saturation.tsv)

![Genetrank saturation and relative saturation over restart cutoffs and shortlist sizes](../results/figures/figure4_genetrank_saturation.png)

**Figure 4. Parameter sweep for Genetrank.** The candidate pool contains 100 genes and the score averages all three target contributions (*τ* = 3). A and B show the fraction of distinct candidates accumulated from restart 0.80 down to the indicated cutoff and that fraction divided by *k*, respectively. C and D fix the restart cutoff and vary *k*. E and F fix *k* and show where extending the sweep adds new candidates. The dashed line marks the reference restart cutoff.

### Normalization and interaction evidence changed Genetrank priorities

The first three genes under reference Genetrank were POLA1, TOR1AIP1, PAK4. Its top ten contained 0 genes with expression *q* < 0.05, and RPS24 ranked 84th. When the pool changed from 100 to 50 or 200 candidates, Genetrank retained 4 and 6 of its reference top ten, respectively. PPR retained 7 and 4, and pooled first hit retained 7 and 4. Among the 92 genes present at both HIPPIE cutoffs, ranks at 0.72 and 0.73 had Spearman ρ = 0.40. Removing the direct MAP2K2–POLA1 edge moved POLA1 from rank 1 to 23. Removing the direct MAP2K1–TOR1AIP1 edge moved TOR1AIP1 from rank 2 to 46. [Model ranks](../results/tables/genetrank_candidate_summary.tsv) · [Candidate pool stability](../results/tables/candidate_pool_stability.tsv) · [Graph stress tests](../results/tables/genetrank_edge_stress.tsv)

Of the 100 candidates, 6 appeared in the published endpoint persister marker list. The top ten by baseline expression statistic recovered 3, and the Genetrank top ten recovered 0. The endpoint signature describes a different expression contrast from the D0 fate analysis. Functional perturbation data from an independent model would be needed to evaluate predictive performance. [MeRLin endpoint marker list](../data/processed/endpoint_persister_markers.tsv)

![Genetrank diagnostics for candidate pool size, normalization, interaction evidence, and endpoint markers](../results/figures/figure5_genetrank_diagnostics.png)

**Figure 5. Checks on Genetrank priorities.** A compares the actual top-ten lists after changing the candidate pool. B compares ranks with and without zero-restart normalization. C shows the log hit ratio for each direction and drug target in selected examples. D compares ranks at two HIPPIE confidence cutoffs on the shared candidate set. E removes the indicated edge in each example and keeps all 100 candidates. F counts how many same-study endpoint expression markers each method recovers as the shortlist grows. Shading is the pointwise central 95% range for uniform random draws from the pool.

## Conclusion

RPS24 offers a focused hypothesis for follow-up. Clones that later persisted expressed less RPS24 before treatment, and PPR and pooled first hit placed it eighth from the drug targets. POLA1 illustrates why network candidates also merit an evidence check. Its PPR score was unusually high for the drug-target seeds, and raising the confidence threshold moved it out of the PPR top ten. Confirming the MAP2K2–POLA1 interaction in this melanoma model would help interpret that ranking.

PPR and pooled first hit gave nearly identical rankings under shared starting conditions. Bidirectional Genetrank with zero-restart normalization yielded a different priority list, and the choice of candidate pool affected the actual shortlist for all three methods. The data come from one patient-derived model with three pooled tumors and 17 persister clones in the primary comparison. Independent lineage-traced tumors would test whether the expression associations recur, and functional perturbation would be needed to establish whether any candidate changes drug response.
