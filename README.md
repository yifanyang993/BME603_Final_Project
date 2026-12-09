# Prioritizing Pretreatment Melanoma Genes with Personalized PageRank

Dominique Gooden, Yifan Yang, Yuqing Lu\
BME 603/606 Computational Methods for Biological Modeling & Simulation, University of Wisconsin–Madison, Fall 2026

## Motivation

Melanoma is a skin cancer that arises from melanocytes. BRAF/MEK inhibitors such as dabrafenib and trametinib shrink many tumors at first, but some cancer cells tolerate the drugs and the disease relapses. Tumor cells are heterogeneous, so they do not all respond to treatment in the same way.

This raises a question: are the cells that survive treatment already different before treatment starts? If they are, their baseline gene expression could give a short list of genes to test experimentally. Li et al. [1] made this question testable. They tagged each cell with a heritable lineage barcode, sequenced the tumors before treatment, and recorded how each clone responded (persister or sensitive). We use their data to compare persister and sensitive clones before treatment.

A list of genes that differ between the two groups does not say how each gene relates to the drugs. We therefore place the candidate genes on a human protein–protein interaction network and rank them with Personalized PageRank, a random walk that keeps returning to the drug targets BRAF, MEK1 and MEK2. The project asks whether genes linked to later clonal fate receive stable, target-specific rankings on this network.

## Methods and results

For the analysis pipeline and the results, see the presentation: [603 Presentation.pdf](603%20Presentation.pdf).

## Reference

1. Li, H., et al. Clonal dynamics shaped by diverse drug-tolerant persister states in melanoma resistance. *Molecular Cancer* 25, 127 (2026). https://doi.org/10.1186/s12943-026-02622-9
