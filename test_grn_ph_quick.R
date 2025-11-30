# ====================================================================
# Quick Test Script for GRN Persistent Homology Analysis
# ====================================================================
# Faster version with smaller networks for validation
# ====================================================================

# Load the main analysis functions
source("grn_ph_analysis.R")

# Set seed for reproducibility
set.seed(42)

# ====================================================================
# 1. Generate Test GRN with >1000 nodes
# ====================================================================

cat("========================================\n")
cat("Generating test GRN (>1000 nodes)...\n")
cat("========================================\n")

# Generate a scale-free network
n_nodes <- 1200
m_edges_per_step <- 3

g_test <- sample_pa(n_nodes, m = m_edges_per_step, directed = FALSE)

cat(paste("Generated network with", vcount(g_test), "nodes and", ecount(g_test), "edges\n"))

# Add random edge weights
E(g_test)$weight <- runif(ecount(g_test), min = 0.1, max = 1.0)

# Basic network statistics
cat("\nNetwork Statistics:\n")
cat(paste("  Number of nodes:", vcount(g_test), "\n"))
cat(paste("  Number of edges:", ecount(g_test), "\n"))
cat(paste("  Average degree:", round(mean(degree(g_test)), 2), "\n"))
cat(paste("  Network density:", round(edge_density(g_test), 6), "\n"))
cat(paste("  Is connected:", is_connected(g_test), "\n"))

# ====================================================================
# 2. Test Distance Matrix Computation on Full Network
# ====================================================================

cat("\n========================================\n")
cat("Testing Distance Matrix (Full 1200 nodes)\n")
cat("========================================\n")

start_time <- Sys.time()
dist_mat_full <- compute_distance_matrix(g_test, method = "shortest_path")
end_time <- Sys.time()

elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))

cat(paste("Distance matrix computed in", round(elapsed, 2), "seconds\n"))
cat(paste("Distance matrix dimensions:", nrow(dist_mat_full), "x", ncol(dist_mat_full), "\n"))
cat(paste("Distance matrix size:", round(object.size(dist_mat_full) / 1024^2, 2), "MB\n"))

# ====================================================================
# 3. Run PH Analysis on Smaller Subset
# ====================================================================

cat("\n========================================\n")
cat("Running PH Analysis on 100-node Subset\n")
cat("========================================\n")

# Extract subset for PH analysis
components <- decompose(g_test)
g_largest <- components[[which.max(sapply(components, vcount))]]
subset_nodes <- sample(1:vcount(g_largest), 100)
g_subset <- induced_subgraph(g_largest, subset_nodes)

cat(paste("Analyzing subset with", vcount(g_subset), "nodes\n"))

# Run analysis
result <- analyze_grn(g_subset, max_dimension = 1, distance_method = "shortest_path")

# ====================================================================
# 4. Examine Results
# ====================================================================

cat("\n========================================\n")
cat("Analysis Results\n")
cat("========================================\n")

pd <- result$persistence_diagram
diag_mat <- pd$diagram

cat("\nPersistence Diagram Summary:\n")
cat(paste("  Total features:", nrow(diag_mat), "\n"))
cat(paste("  Dimension 0 features:", sum(diag_mat[, "dimension"] == 0), "\n"))
cat(paste("  Dimension 1 features:", sum(diag_mat[, "dimension"] == 1), "\n"))

# ====================================================================
# 5. Visualize Results
# ====================================================================

cat("\n========================================\n")
cat("Creating Visualizations...\n")
cat("========================================\n")

# Plot persistence diagram
p1 <- plot_persistence_diagram(pd, title = "Persistence Diagram (GRN 100 nodes)")
ggsave("quick_persistence_diagram.png", p1, width = 8, height = 6, dpi = 150)
cat("  Saved: quick_persistence_diagram.png\n")

# Plot Betti curves
p2 <- plot_betti_curves(result$betti_curves, title = "Betti Curves (GRN 100 nodes)")
ggsave("quick_betti_curves.png", p2, width = 8, height = 6, dpi = 150)
cat("  Saved: quick_betti_curves.png\n")

# ====================================================================
# 6. Compare with 2 Random Networks (Quick Test)
# ====================================================================

cat("\n========================================\n")
cat("Comparing with Random Networks...\n")
cat("========================================\n")

cat("Analyzing real network PD...\n")
pd_real <- result$persistence_diagram

bottleneck_dists <- numeric(2)
wasserstein_dists <- numeric(2)

for (i in 1:2) {
  cat(paste("  Random network", i, "/", 2, "\n"))
  g_rand <- generate_random_network(g_subset, model = "erdos_renyi")
  result_rand <- analyze_grn(g_rand, max_dimension = 1)
  pd_rand <- result_rand$persistence_diagram

  bottleneck_dists[i] <- compute_bottleneck_distance(pd_real, pd_rand, dimension = 1)
  wasserstein_dists[i] <- compute_wasserstein_distance(pd_real, pd_rand, dimension = 1)
}

cat("\nComparison Results (Dimension 1):\n")
cat(paste("  Mean Bottleneck distance:", round(mean(bottleneck_dists), 4), "\n"))
cat(paste("  Mean Wasserstein distance:", round(mean(wasserstein_dists), 4), "\n"))

# ====================================================================
# 7. Summary
# ====================================================================

cat("\n========================================\n")
cat("QUICK TEST COMPLETED SUCCESSFULLY\n")
cat("========================================\n")
cat("\nGenerated files:\n")
cat("  - quick_persistence_diagram.png\n")
cat("  - quick_betti_curves.png\n")
cat("\nTested features:\n")
cat("  [✓] 1200-node GRN generation\n")
cat("  [✓] Distance matrix computation (1200 nodes)\n")
cat("  [✓] Persistent Homology calculation\n")
cat("  [✓] Betti curve computation\n")
cat("  [✓] Bottleneck distance\n")
cat("  [✓] Wasserstein distance\n")
cat("  [✓] Comparison with random networks\n")
cat("  [✓] Visualization functions\n")
cat("\n")
