# Data and provenance

The four unmodified inputs go in `raw/`, which is not tracked by git. [sources.tsv](sources.tsv) records the public URL, byte count and SHA-256 used by the downloader. See [Get the input data](../README.md#get-the-input-data) to fetch them. The data were retrieved November 30, 2026.

| Input | Role in this analysis |
|---|---|
| GSM9044664, within GEO series GSE299711 | Li et al.'s processed, day-0 WM4237-1 xenograft Seurat object. RNA counts, cell identity, clone (`Barcode`) and fate (`bc_type`) come from the same object. Three tumors were pooled before sequencing. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9044664) |
| Li et al., Supplementary Material 2 | Table 8, column F, rows 7 onward, lists markers for the combined endpoint persister groups. Used only for comparison after ranking. [Article and supplement](https://doi.org/10.1186/s12943-026-02622-9) |
| HIPPIE release 2.4 | Human protein interactions. Columns 2 and 4 supply Entrez Gene IDs and column 5 gives the confidence weight. [Versioned downloads](https://cbdm-01.zdv.uni-mainz.de/hippie/download/) |
| HGNC complete set, 2026-10-06 | Approved symbols, former symbols and Entrez Gene IDs. Current exact matches take precedence over unique previous symbols. Exact, uniquely mapped Ensembl gene IDs are also recognized. Ambiguous mappings are excluded. [HGNC archive](https://www.genenames.org/download/archive/) |

## Processed files

- `day0_cells.tsv` lists every cell in the deposited filtered object. `retained` identifies the two fates with an assigned clone and positive library size. `day0_counts.mtx.gz` contains RNA features by retained cells in their exact table order. `rna_features.txt` lists matrix row names.
- `day0_clones.tsv` gives cell count, fate and primary-analysis inclusion. Its QC summaries are the within-clone medians of per-cell UMI count (`median_umi`), number of detected RNA features (`median_detected_features`) and percentage of RNA UMIs from features beginning with `MT-` (`median_pct_mito`). These summaries describe the retained day-0 cells. Only clones with 2–87 cells are in the primary test. `size_bin` applies the analysis boundaries before the range restriction.
- `clone_mean_log_expression.tsv.gz` contains genes passing the primary detection filter by all 396 two-fate clones. Values are the arithmetic means of single-cell log1p counts per 10,000 total RNA UMIs.
- `hippie_nodes.tsv` gives unweighted degree and summed incident confidence weights (strength). `hippie_edges.tsv.gz` has one undirected edge (`a`, `b`, `weight`) per pair in the primary BRAF component. Alternate cutoff graphs are rebuilt from the raw file.
- `endpoint_persister_markers.tsv` gives the original and HGNC-mapped names in the 200-marker endpoint list. A listed marker refers to endpoint group expression, a different contrast from the day-0 clonal-fate test.
