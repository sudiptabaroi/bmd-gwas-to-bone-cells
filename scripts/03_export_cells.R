# Step 3. Copy raw counts and labels out of the Seurat file, in a plain format Python can read.
# Usage: Rscript scripts/03_export_cells.R path/to/seu_mesenchymal_clusters.rds
# The Seurat file itself is not changed.
suppressPackageStartupMessages({ library(SeuratObject); library(Matrix) })
f <- commandArgs(trailingOnly = TRUE)[1]; out <- "work/cells"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
x <- readRDS(f)
m <- tryCatch(LayerData(x, assay = "RNA", layer = "counts"),
              error = function(e) GetAssayData(x, assay = "RNA", slot = "counts"))
m <- as(m, "CsparseMatrix")
md <- x[[]][colnames(m), c("sample", "dataset", "celltype")]
stopifnot(ncol(m) == nrow(md), !anyNA(md), all(m@x >= 0), all(m@x == round(m@x)))  # raw counts are whole numbers
writeMM(m, file.path(out, "counts.mtx"))
writeLines(rownames(m), file.path(out, "genes.txt"))
write.table(cbind(cell = colnames(m), md), file.path(out, "cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("exported", nrow(m), "genes x", ncol(m), "cells\n"); print(table(md$celltype))
