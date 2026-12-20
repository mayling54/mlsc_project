# Usage: Rscript run_weighted_pca.R SCP2510 output [cohort.csv]
# Reads the published normalized expression directly; no AnnData export needed.
# Does not run Harmony or clustering and does not modify the input files.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(2L, 3L)) stop("Supply SCP2510 directory, output directory, and optional cohort CSV.")
if (!requireNamespace("singlecellmethods", quietly = TRUE)) {
  stop("Run install_pca.R first.")
}
suppressPackageStartupMessages(library(singlecellmethods))
library(rlang)
root <- normalizePath(path.expand(args[1]), mustWork = TRUE)
out <- path.expand(args[2])
if (dir.exists(out) && length(list.files(out, all.files = FALSE))) {
  stop("Output directory must be new or empty, to avoid overwriting results.")
}
expr_dir <- file.path(root, "expression", "65cd23b7771a5b022ef0e0cd",
                      "single_cell_portal", "data")
read_lines_gz <- function(path) {
  con <- gzfile(path, "rt"); on.exit(close(con)); readLines(con)
}
barcodes <- read_lines_gz(file.path(expr_dir, "barcodes.tsv.gz"))
genes <- read_lines_gz(file.path(expr_dir, "features.tsv.gz"))
if (anyDuplicated(barcodes) || anyDuplicated(genes)) stop("Duplicate IDs detected.")
message("Reading normalized expression (genes x cells)...")
con <- gzfile(file.path(expr_dir, "data.mtx.gz"), "rt")
X <- Matrix::readMM(con)
close(con)
X <- as(X, "CsparseMatrix")
stopifnot(nrow(X) == length(genes), ncol(X) == length(barcodes))
dimnames(X) <- list(genes, barcodes)
if (length(args) == 3L) {
  cohort <- read.csv(args[3], colClasses = "character")$NAME
  idx <- match(cohort, barcodes)
  stopifnot(length(cohort) > 0, !anyDuplicated(cohort), !anyNA(idx))
  X <- X[, idx, drop = FALSE]
  barcodes <- cohort
  invisible(gc())
}

# Portal's second line contains column types, not an actual cell.
con <- gzfile(file.path(root, "metadata", "single_cell_portal", "metadata.txt.gz"), "rt")
metadata <- read.delim(con, colClasses = "character", check.names = FALSE,
                       quote = "", comment.char = "")
close(con)
metadata <- metadata[metadata$NAME != "TYPE", , drop = FALSE]
if (anyDuplicated(metadata$NAME)) stop("Duplicate metadata cell IDs.")
idx <- match(barcodes, metadata$NAME)
if (anyNA(idx)) stop("Some matrix cells have no metadata.")
metadata <- metadata[idx, , drop = FALSE]
stopifnot(identical(metadata$NAME, barcodes))
if (!all(c("library", "hubType") %in% names(metadata))) stop("Missing grouping columns.")
if (anyNA(metadata$library) || anyNA(metadata$hubType) ||
    any(metadata$library == "") || any(metadata$hubType == "")) stop("Missing group values.")

# Chen's coarse-cell notebook balances each observed library x hubType group.
# Each group receives total weight N/G; all cell weights sum to N.
group <- interaction(metadata$library, metadata$hubType, drop = TRUE)
sizes <- table(group)
weights <- (ncol(X) / length(sizes)) / as.numeric(sizes[as.character(group)])
totals <- tapply(weights, group, sum)
stopifnot(isTRUE(all.equal(sum(weights), as.numeric(ncol(X)))),
          max(abs(totals - ncol(X) / length(sizes))) < 1e-6)
message("Running authors' weighted_pca with 20 components; this may take time/memory...")
set.seed(439)
result <- singlecellmethods::weighted_pca(X, weights, npc = 20, do_corr = FALSE)
stopifnot(nrow(result$embeddings) == length(barcodes),
          ncol(result$embeddings) == 20L,
          all(is.finite(result$embeddings)))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
saveRDS(result, file.path(out, "weighted_pca.rds"))
scores <- data.frame(NAME = barcodes, result$embeddings, check.names = FALSE)
con <- gzfile(file.path(out, "pca_scores.csv.gz"), "wt")
write.csv(scores, con, row.names = FALSE)
close(con)
write.csv(data.frame(group = names(sizes), n_cells = as.integer(sizes),
                     total_weight = as.numeric(totals[names(sizes)])),
          file.path(out, "group_weights.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
message("Done. Scores: ", file.path(out, "pca_scores.csv.gz"))
