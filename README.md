# Prioritizing Pretreatment Melanoma Genes with Personalized PageRank

Dominique Gooden, Yifan Yang, Yuqing Lu\
BME 603/606 Computational Methods for Biological Modeling & Simulation, University of Wisconsin–Madison, Fall 2026

## Motivation

BRAF/MEK inhibitors such as dabrafenib and trametinib shrink many melanomas at first, but some cancer cells tolerate the drugs and the disease relapses. We ask whether these surviving cells already differ before treatment. Using lineage-barcoded single-cell data from Li et al. [1], we compare persister and sensitive clones before treatment, then rank the candidate genes by their closeness to the drug targets BRAF, MEK1 and MEK2 with Personalized PageRank on a protein–protein interaction network.

## Methods and results

For the analysis pipeline and the results, see the presentation: [603 Presentation.pdf](603%20Presentation.pdf).

## Setup and reproduction

Requires Python 3.12 and R 4.4. From the repository root:

```sh
# Setup
python3.12 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
Rscript -e 'install.packages(c("SeuratObject", "Matrix"), repos = "https://cloud.r-project.org")'

# Reproduce all results
bash src/run_analysis.sh
```

The script downloads the input data (1.10 GB), runs the full analysis, and writes the tables and figures to `results/`.

## Reference

1. Li, H., et al. Clonal dynamics shaped by diverse drug-tolerant persister states in melanoma resistance. *Molecular Cancer* 25, 127 (2026). https://doi.org/10.1186/s12943-026-02622-9
