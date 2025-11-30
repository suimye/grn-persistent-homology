# ====================================================================
# Demo: Network Comparison using Persistent Homology
# ====================================================================
# This script demonstrates the complete workflow for comparing networks
# ====================================================================

library(igraph)
library(ggplot2)

source("grn_ph_analysis.R")
source("compare_networks.R")

set.seed(42)

cat("========================================\n")
cat("DEMO: Network Comparison with PH\n")
cat("========================================\n\n")

# ====================================================================
# 1. Generate Example Networks
# ====================================================================

cat("Step 1: Generating 4 different network types...\n\n")

networks <- list(
  "Scale_Free" = sample_pa(100, m = 3, directed = FALSE),
  "Random" = sample_gnp(100, p = 0.05),
  "Small_World" = sample_smallworld(1, 100, 4, 0.05),
  "Modular" = {
    # Create 3 modules
    g1 <- sample_gnp(33, 0.15)
    g2 <- sample_gnp(33, 0.15)
    g3 <- sample_gnp(34, 0.15)
    g <- disjoint_union(list(g1, g2, g3))
    # Connect modules
    g <- add_edges(g, c(1, 34, 1, 67, 34, 67))
    g
  }
)

# Add weights
for (i in seq_along(networks)) {
  E(networks[[i]])$weight <- runif(ecount(networks[[i]]), 0.1, 1.0)
}

# Print network properties
for (name in names(networks)) {
  g <- networks[[name]]
  cat(sprintf("  %s: %d nodes, %d edges, avg degree = %.2f\n",
              name, vcount(g), ecount(g), mean(degree(g))))
}

# ====================================================================
# 2. Run PH Comparison
# ====================================================================

cat("\nStep 2: Computing Persistent Homology...\n")
cat("(This may take 1-2 minutes)\n\n")

comparison <- compare_multiple_networks(
  network_list = networks,
  max_dimension = 1,
  dimensions = c(0, 1)
)

# ====================================================================
# 3. Display Results
# ====================================================================

cat("\n========================================\n")
cat("RESULTS\n")
cat("========================================\n\n")

# Distance matrices
cat("H0 Bottleneck Distance Matrix:\n")
print(round(comparison$distance_matrices$H0$bottleneck, 3))

cat("\nH1 Wasserstein Distance Matrix:\n")
print(round(comparison$distance_matrices$H1$wasserstein, 3))

# Similarity matrices
cat("\n--- Similarity Scores (Exponential Transform) ---\n")
cat("\nH0 Similarity:\n")
h0_sim <- get_similarity_matrix(comparison, dimension = 0,
                                metric = "bottleneck",
                                method = "exponential", scale = 0.5)
print(round(h0_sim, 3))

cat("\nH1 Similarity:\n")
h1_sim <- get_similarity_matrix(comparison, dimension = 1,
                                metric = "wasserstein",
                                method = "exponential", scale = 1.0)
print(round(h1_sim, 3))

# ====================================================================
# 4. Interpretation
# ====================================================================

cat("\n========================================\n")
cat("INTERPRETATION\n")
cat("========================================\n\n")

# Find most similar pair
h1_dist <- comparison$distance_matrices$H1$wasserstein
diag(h1_dist) <- Inf
min_idx <- which(h1_dist == min(h1_dist), arr.ind = TRUE)[1, ]
most_similar <- c(rownames(h1_dist)[min_idx[1]], colnames(h1_dist)[min_idx[2]])

cat(sprintf("Most similar networks (H1): %s <-> %s\n",
            most_similar[1], most_similar[2]))
cat(sprintf("  Wasserstein distance: %.3f\n", min(h1_dist)))
cat(sprintf("  Similarity score: %.3f\n\n",
            exp(-min(h1_dist) / 1.0)))

# Find most different pair
max_idx <- which(h1_dist == max(h1_dist[h1_dist < Inf]), arr.ind = TRUE)[1, ]
most_different <- c(rownames(h1_dist)[max_idx[1]], colnames(h1_dist)[max_idx[2]])

cat(sprintf("Most different networks (H1): %s <-> %s\n",
            most_different[1], most_different[2]))
cat(sprintf("  Wasserstein distance: %.3f\n", max(h1_dist[h1_dist < Inf])))
cat(sprintf("  Similarity score: %.3f\n\n",
            exp(-max(h1_dist[h1_dist < Inf]) / 1.0)))

# ====================================================================
# 5. Create Visualizations
# ====================================================================

cat("\n========================================\n")
cat("Creating Visualizations...\n")
cat("========================================\n\n")

dir.create("demo_results", showWarnings = FALSE)

# Heatmaps
cat("1. Distance heatmaps...\n")
p1 <- plot_distance_heatmap(comparison, dimension = 0, metric = "bottleneck")
ggsave("demo_results/h0_bottleneck_heatmap.png", p1, width = 8, height = 7, dpi = 150)

p2 <- plot_distance_heatmap(comparison, dimension = 1, metric = "wasserstein")
ggsave("demo_results/h1_wasserstein_heatmap.png", p2, width = 8, height = 7, dpi = 150)

# Betti curves
cat("2. Betti curve comparisons...\n")
p3 <- plot_betti_comparison(comparison, dimension = 0) +
  labs(subtitle = "Connected components evolution")
ggsave("demo_results/h0_betti_comparison.png", p3, width = 12, height = 6, dpi = 150)

p4 <- plot_betti_comparison(comparison, dimension = 1) +
  labs(subtitle = "Cycle formation and dissolution")
ggsave("demo_results/h1_betti_comparison.png", p4, width = 12, height = 6, dpi = 150)

# Dendrograms
cat("3. Hierarchical clustering dendrograms...\n")
png("demo_results/h0_clustering.png", width = 1200, height = 800, res = 150)
plot_ph_dendrogram(comparison, dimension = 0, metric = "bottleneck")
dev.off()

png("demo_results/h1_clustering.png", width = 1200, height = 800, res = 150)
plot_ph_dendrogram(comparison, dimension = 1, metric = "wasserstein")
dev.off()

# Individual persistence diagrams
cat("4. Individual persistence diagrams...\n")
for (name in names(comparison$ph_results)) {
  pd <- comparison$ph_results[[name]]$persistence_diagram
  p <- plot_persistence_diagram(pd, title = paste("Persistence Diagram:", name))
  ggsave(paste0("demo_results/pd_", gsub(" ", "_", name), ".png"),
         p, width = 8, height = 8, dpi = 150)
}

# Barcode diagrams
cat("5. Barcode diagrams...\n")
for (name in names(comparison$ph_results)) {
  pd <- comparison$ph_results[[name]]$persistence_diagram
  p <- plot_barcode_diagram(pd, max_features = 40,
                           title = paste("Barcode:", name))
  ggsave(paste0("demo_results/barcode_", gsub(" ", "_", name), ".png"),
         p, width = 12, height = 8, dpi = 150)
}

# ====================================================================
# 6. Summary Statistics
# ====================================================================

cat("\n========================================\n")
cat("SUMMARY STATISTICS\n")
cat("========================================\n\n")

for (name in names(comparison$ph_results)) {
  cat(sprintf("--- %s ---\n", name))

  pd <- comparison$ph_results[[name]]$persistence_diagram
  diag_mat <- pd$diagram

  h0_count <- sum(diag_mat[, "dimension"] == 0)
  h1_count <- sum(diag_mat[, "dimension"] == 1)

  cat(sprintf("  H0 features: %d\n", h0_count))
  cat(sprintf("  H1 features: %d\n", h1_count))

  if (h1_count > 0) {
    diag_df <- data.frame(
      dimension = diag_mat[, "dimension"],
      birth = diag_mat[, "Birth"],
      death = diag_mat[, "Death"]
    )
    diag_df <- diag_df[!is.infinite(diag_df$death), ]
    diag_df$persistence <- diag_df$death - diag_df$birth

    h1_pers <- diag_df$persistence[diag_df$dimension == 1]
    cat(sprintf("  H1 mean persistence: %.3f\n", mean(h1_pers)))
    cat(sprintf("  H1 max persistence: %.3f\n", max(h1_pers)))
  }
  cat("\n")
}

# ====================================================================
# 7. Export Results
# ====================================================================

cat("========================================\n")
cat("Exporting Results...\n")
cat("========================================\n\n")

# Save distance matrices
write.csv(comparison$distance_matrices$H0$bottleneck,
          "demo_results/h0_bottleneck_distances.csv")
write.csv(comparison$distance_matrices$H1$wasserstein,
          "demo_results/h1_wasserstein_distances.csv")

# Save similarity matrices
write.csv(h0_sim, "demo_results/h0_similarity.csv")
write.csv(h1_sim, "demo_results/h1_similarity.csv")

cat("Saved:\n")
cat("  - Distance matrices (CSV)\n")
cat("  - Similarity matrices (CSV)\n")
cat("  - All visualizations (PNG)\n")

# ====================================================================
# Summary
# ====================================================================

cat("\n========================================\n")
cat("DEMO COMPLETED SUCCESSFULLY!\n")
cat("========================================\n\n")

cat("Generated files in 'demo_results/' directory:\n")
cat("  - 2 distance heatmaps\n")
cat("  - 2 Betti curve comparisons\n")
cat("  - 2 clustering dendrograms\n")
cat("  - 4 persistence diagrams\n")
cat("  - 4 barcode diagrams\n")
cat("  - 4 CSV files with distance/similarity data\n\n")

cat("Total:", length(list.files("demo_results")), "files\n\n")

cat("Key findings:\n")
cat(sprintf("  - Most similar: %s <-> %s (similarity = %.3f)\n",
            most_similar[1], most_similar[2],
            exp(-min(h1_dist) / 1.0)))
cat(sprintf("  - Most different: %s <-> %s (similarity = %.3f)\n",
            most_different[1], most_different[2],
            exp(-max(h1_dist[h1_dist < Inf]) / 1.0)))

cat("\nNext steps:\n")
cat("  1. Examine Betti curve plots to understand topological differences\n")
cat("  2. Check dendrograms for network clustering patterns\n")
cat("  3. Review individual barcodes for detailed feature analysis\n")
cat("  4. Use distance matrices for downstream statistical analysis\n\n")
