# Install once (historical Harmony API; Chen's exact version is unreported):
# remotes::install_github("immunogenomics/harmony@272fa115bc77d594223fe8e55f1c9fbe7d31dee4", upgrade = "never")
# Usage:
# Rscript run_harmony.R pca_output/weighted_pca.rds metadata.txt.gz harmony_output
# metadata.txt.gz is the original Single Cell Portal metadata file.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Supply PCA RDS, portal metadata file, and output directory.")
library(harmony)
pca_res <- readRDS(args[1])
con <- if (grepl("\\.gz$", args[2])) gzfile(args[2], "rt") else file(args[2], "rt")
meta_data <- read.delim(con, colClasses = "character", check.names = FALSE,
                        quote = "", comment.char = "")
close(con)
meta_data <- meta_data[meta_data$NAME != "TYPE", , drop = FALSE]

# Match metadata to PCA cell order before running Harmony.
cell_ids <- rownames(pca_res$embeddings)
if (is.null(cell_ids) || anyDuplicated(cell_ids) || anyDuplicated(meta_data$NAME))
    stop("PCA and metadata must have unique cell IDs.")
idx <- match(cell_ids, meta_data$NAME)
if (anyNA(idx)) stop("Some PCA cells have no metadata.")
meta_data <- meta_data[idx, , drop = FALSE]
if (!"library" %in% names(meta_data) || anyNA(meta_data$library) ||
    any(meta_data$library == "")) stop("Missing library labels.")
if (dir.exists(args[3]) && length(list.files(args[3], all.files = TRUE, no.. = TRUE)))
    stop("Output directory must be new or empty.")
dir.create(args[3], recursive = TRUE, showWarnings = FALSE)

# Settings copied from Chen/Korsunsky's LungCellsInHubs.ipynb.
set.seed(439) # Our reproducibility seed; not reported in their Harmony cell.
pdf(file.path(args[3], "harmony_convergence.pdf"))
harmony_res <- harmony::HarmonyMatrix(
    pca_res$embeddings,
    meta_data, "library",
    theta = 0.5,
    do_pca = FALSE,
    max.iter.harmony = 5,
    max.iter.cluster = 30,
    epsilon.cluster = -Inf,
    epsilon.harmony = -Inf,
    plot_convergence = TRUE,
    return_object = TRUE
)
dev.off()

# Harmony stores dimensions x cells; export cells x dimensions.
# Chen uses Z_cos for UMAP and saves both Z_corr and Z_cos.
for (name in c("Z_corr", "Z_cos")) {
    embedding <- t(harmony_res[[name]])
    rownames(embedding) <- cell_ids
    saveRDS(embedding, file.path(args[3], paste0(name, "_cells_by_dims.rds")))
    con <- gzfile(file.path(args[3], paste0(name, ".csv.gz")), "wt")
    write.csv(data.frame(NAME = cell_ids, embedding, check.names = FALSE),
              con, row.names = FALSE)
    close(con)
}
capture.output(sessionInfo(), file = file.path(args[3], "sessionInfo.txt"))
