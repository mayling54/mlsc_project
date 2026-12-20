# Install once:
#install.packages(c("uwot", "Seurat", "ggplot2"))

library(uwot)
library(Seurat)
library(ggplot2)

Z <- readRDS("harmony_output/Z_cos_cells_by_dims.rds")
dir.create("clustering_output", showWarnings = FALSE)

# UMAP and fuzzy neighbor graph: Chen's settings.
set.seed(439)
U <- uwot::umap(
  Z,
  min_dist = 0.01,
  spread = 0.22,
  ret_extra = "fgraph",
  approx_pow = TRUE,
  pcg_rand = FALSE,
  n_sgd_threads = 1  # Reproducible; Chen used 20.
)

# Louvain clustering on the UMAP graph.
# Seurat replaces Chen's custom RunModularityClustering helper;
# this is not an exact reproduction of that helper.
graph <- U$fgraph
dimnames(graph) <- list(rownames(Z), rownames(Z))

clusters <- Seurat::FindClusters(
  object = Seurat::as.Graph(graph),
  algorithm = 1,
  resolution = c(0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.2, 1.5, 1.8, 2.1),
  random.seed = 439,
  verbose = FALSE
)

# Save coordinates, cluster assignments, and graph.
coordinates <- data.frame(
  NAME = rownames(Z),
  UMAP_1 = U$embedding[, 1],
  UMAP_2 = U$embedding[, 2]
)
assignments <- data.frame(
  NAME = rownames(Z),
  clusters[rownames(Z), , drop = FALSE],
  check.names = FALSE
)

write.csv(coordinates, "clustering_output/umap.csv", row.names = FALSE)
write.csv(assignments, "clustering_output/clusters.csv", row.names = FALSE)
saveRDS(U, "clustering_output/umap_and_graph.rds")

# Plot each resolution.
pdf("clustering_output/cluster_umaps.pdf", width = 9, height = 7)
for (column in colnames(clusters)) {
  plot_data <- coordinates
  plot_data$cluster <- factor(clusters[rownames(Z), column])

  print(
    ggplot(plot_data, aes(UMAP_1, UMAP_2, color = cluster)) +
      geom_point(size = 0.1, alpha = 0.6, stroke = 0) +
      coord_equal() +
      theme_void() +
      labs(title = column, color = "Cluster") +
      guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))
  )
}
dev.off()