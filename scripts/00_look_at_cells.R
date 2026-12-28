# Look inside saved Seurat files. It only reads: nothing is changed or saved.
# Usage: Rscript scripts/00_look_at_cells.R file1.rds file2.rds
suppressPackageStartupMessages(library(SeuratObject))
for (f in commandArgs(trailingOnly = TRUE)) {
  cat("\n==========", basename(f), "==========\n")
  x <- readRDS(f)
  cat("type:", class(x)[1], "\n")
  if (!inherits(x, "Seurat")) { print(names(x)); str(x, max.level = 1, give.attr = FALSE, list.len = 20); next }
  cat("genes x cells:", dim(x), "\n")
  for (a in Assays(x)) {
    lay <- tryCatch(Layers(x[[a]]), error = function(e) slotNames(x[[a]]))
    cat("assay", a, ":", head(lay, 25), "\n")
  }
  cat("example genes:", head(rownames(x), 6), "\n")
  md <- x[[]]
  cat("metadata columns:", paste(names(md), collapse = ", "), "\n")
  for (n in names(md)) {
    v <- md[[n]]
    if (length(unique(v)) <= 30) { cat("\n--", n, "\n"); print(table(v, useNA = "ifany")) }
  }
  rm(x); invisible(gc())
}
