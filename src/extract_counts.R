# Run from the project root: export the authors' filtered day-0 RNA counts.
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))
out <- "data/processed"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS("data/raw/GSM9044664_D0_Clonocluster.rds")
meta <- obj[[]]
counts <- LayerData(obj, assay = "RNA", layer = "counts")
cells <- data.frame(cell = rownames(meta), clone = as.character(meta$Barcode),
                    fate = as.character(meta$bc_type),
                    library_umi = as.numeric(colSums(counts)))
cells$retained <- !is.na(cells$clone) & nzchar(cells$clone) &
                  cells$fate %in% c("Persister", "Sensitive") & cells$library_umi > 0
write.table(cells, file.path(out, "day0_cells.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE, na = "")
writeLines(rownames(counts), file.path(out, "rna_features.txt"))
# Matrix columns follow the retained rows of day0_cells.tsv, in the same order.
mtx <- tempfile(tmpdir = out, fileext = ".mtx")
invisible(writeMM(counts[, cells$retained, drop = FALSE], mtx))
system2("gzip", c("-c", shQuote(mtx)), stdout = file.path(out, "day0_counts.mtx.gz"))
unlink(mtx)
