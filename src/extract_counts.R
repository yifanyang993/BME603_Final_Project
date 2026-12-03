# Run from the project root. Export the authors' filtered, day-0 RNA counts.
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))
out <- "data/processed"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS("data/raw/GSM9044664_D0_Clonocluster.rds")
meta <- obj[[]]
stopifnot(all(c("Barcode", "bc_type") %in% names(meta)))
counts <- LayerData(obj, assay = "RNA", layer = "counts")
stopifnot(identical(colnames(counts), rownames(meta)), !anyDuplicated(rownames(counts)))
cells <- data.frame(cell = rownames(meta), clone = as.character(meta$Barcode),
                    fate = as.character(meta$bc_type),
                    library_umi = as.numeric(colSums(counts)))
cells$retained <- !is.na(cells$clone) & nzchar(cells$clone) &
                  cells$fate %in% c("Persister", "Sensitive") & cells$library_umi > 0
stopifnot(all(tapply(cells$fate[cells$retained], cells$clone[cells$retained],
                     function(x) length(unique(x))) == 1))
write.table(cells, file.path(out, "day0_cells.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE, na = "")
writeLines(rownames(counts), file.path(out, "rna_features.txt"))
# Matrix columns follow the retained rows in day0_cells.tsv, in exactly that order.
mtx <- tempfile(tmpdir = out, fileext = ".mtx")
writeMM(counts[, cells$retained, drop = FALSE], mtx)
stopifnot(system2("gzip", c("-c", shQuote(mtx)),
                  stdout = file.path(out, "day0_counts.mtx.gz")) == 0)
unlink(mtx)
cat("RNA features:", nrow(counts), "\n")
print(table(cells$fate, useNA = "always"))
print(with(unique(cells[cells$retained, c("clone", "fate")]), table(fate)))
