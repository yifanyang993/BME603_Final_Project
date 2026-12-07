# Prioritizing Pretreatment Melanoma Genes with Personalized PageRank

BME 603 final project, University of Wisconsin–Madison, Fall 2026. The analysis asks whether baseline genes associated with later clonal fate receive stable, target-specific rankings on a human protein interaction network.

## Read the project

- The [Markdown manuscript](manuscript/melanoma_random_walks.md) presents the motivation, methods, findings and limitations, with three PNG figures.
- [Candidate summary](results/tables/candidate_summary.tsv) combines expression effects, adjusted P values, reference model ranks and stability for all 100 candidates. [Degree-matched controls](results/tables/degree_matched_control.tsv) measure how unusual each score is for the actual drug targets.
- [Raw inputs and checksums](data/sources.tsv), [data dictionary](data/README.md), [output guide](results/README.md), [proposal](proposal/proposal.pdf) and [course instructions](https://bio-modeling-uw-madison-f26.github.io/assignments/project-proposal.html).

## Get the input data

`data/raw/` is not tracked by git. Its four public inputs total 1.10 GB, and [data/sources.tsv](data/sources.tsv) records the URL, byte count and SHA-256 of each. From this directory, fetch every missing file into `data/raw/`:

```sh
python3 src/download.py
```

The script uses only the Python standard library. It checks each file's size and SHA-256, retries a failed download twice, and only verifies files that are already present. To fetch some inputs only, name them:

```sh
python3 src/download.py hippie_v2_4.txt.gz hgnc_complete_set_2026-10-06.tsv Li2026_supplement2.xlsx
```

| File | Size | Source | Read by |
|---|---|---|---|
| [GSM9044664_D0_Clonocluster.rds](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9044nnn/GSM9044664/suppl/GSM9044664_D0_Clonocluster.rds) | 1.06 GB | [GEO sample GSM9044664](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9044664) | `src/extract_counts.R` |
| [hippie_v2_4.txt.gz](https://cbdm-01.zdv.uni-mainz.de/hippie/downloads/hippie_v2_4.txt.gz) | 18.6 MB | [HIPPIE release 2.4](https://cbdm-01.zdv.uni-mainz.de/hippie/download/) | `src/network.py` |
| [hgnc_complete_set_2026-10-06.tsv](https://storage.googleapis.com/public-download-files/hgnc/archive/archive/monthly/tsv/hgnc_complete_set_2026-10-06.tsv) | 17.0 MB | [HGNC monthly archive](https://www.genenames.org/download/archive/) | `src/network.py` |
| [Li2026_supplement2.xlsx](https://static-content.springer.com/esm/art%3A10.1186%2Fs12943-026-02622-9/MediaObjects/12943_2026_2622_MOESM2_ESM.xlsx) | 1.7 MB | [Li et al. 2026, Supplementary Material 2](https://doi.org/10.1186/s12943-026-02622-9) | `src/network.py` |

The counts exported from the GEO object are already in `data/processed/`, so the 1.06 GB file is needed only to rerun `src/extract_counts.R`. To download a file by hand, for example in a browser, save it in `data/raw/` under the name above, then run `python3 src/download.py` to verify it. A file that fails the check is downloaded again and replaced.

## Reproduce the analysis

Run from this directory with Python 3.12, R 4.4, the R packages SeuratObject (tested with 5.0.2) and Matrix (1.7.1), and the gzip executable available. Python packages are pinned in the project. The runner starts with `src/download.py`, so in a fresh checkout it first downloads all four inputs (1.10 GB). Internet access is only needed for missing inputs or packages.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r src/requirements.txt
# If missing in the active R library:
Rscript -e 'install.packages(c("SeuratObject", "Matrix"), repos="https://cloud.r-project.org")'
bash src/run_analysis.sh
```

Set `PYTHON_BIN` to use a specific Python interpreter. The runner verifies input checksums, exports count data, runs the stratified screen (999,999 permutations), solves the random walks, computes the seed controls, draws the figures, and checks the outputs. To rebuild network modeling from the included expression screen, fetch the three `src/network.py` inputs as shown above, then run `python src/network.py`, `python src/genetrank.py`, `python src/seed_control.py`, `python src/figures.py`, and `python src/verify_results.py`. Changing the expression screen requires rerunning every downstream stage.

Run `python src/genetrank.py` to regenerate the bidirectional Genetrank ranks and candidate-pool stability report using the included HIPPIE graph and expression mapping. The reference uses the three drug targets, 100 candidates, restart probability 0.30, and the mean of the three target scores. The report compares the actual top-ten lists across 50-, 100-, and 200-candidate pools. [Output guide](results/README.md)

To rebuild the Markdown manuscript from the result tables, run `python src/make_manuscript.py`. The script fills the [Markdown template](src/manuscript_template.md) and writes `manuscript/melanoma_random_walks.md` with relative links to the PNGs in `results/figures/`. Edit the template to retain wording changes across rebuilds.
