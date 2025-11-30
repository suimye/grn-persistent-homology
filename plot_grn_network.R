# ====================================================================
# Plot GRN Network Visualization
# ====================================================================
# Visualize the test GRN network structure
# ====================================================================

library(igraph)
library(ggplot2)

set.seed(42)

# ====================================================================
# Generate the same test GRN as in the tests
# ====================================================================

cat("Generating test GRN (1200 nodes)...\n")

n_nodes <- 1200
m_edges_per_step <- 3

g_test <- sample_pa(n_nodes, m = m_edges_per_step, directed = FALSE)
E(g_test)$weight <- runif(ecount(g_test), min = 0.1, max = 1.0)

cat(paste("Generated network with", vcount(g_test), "nodes and", ecount(g_test), "edges\n"))

# ====================================================================
# Plot 1: Full Network (1200 nodes) - Overview
# ====================================================================

cat("\nPlotting full network (1200 nodes)...\n")

png("grn_network_full.png", width = 2400, height = 2400, res = 150)

# Use Fruchterman-Reingold layout
set.seed(42)
layout_full <- layout_with_fr(g_test)

# Color nodes by degree
node_degree <- degree(g_test)
node_colors <- colorRampPalette(c("lightblue", "darkblue", "red"))(100)
degree_quantiles <- cut(node_degree, breaks = 100, labels = FALSE)
vertex_colors <- node_colors[degree_quantiles]

# Plot
plot(g_test,
     layout = layout_full,
     vertex.size = 2,
     vertex.color = vertex_colors,
     vertex.label = NA,
     vertex.frame.color = NA,
     edge.width = 0.3,
     edge.color = rgb(0.5, 0.5, 0.5, 0.3),
     main = "GRN Network - Full (1200 nodes)\nBarabasi-Albert Scale-Free Model",
     sub = paste("Nodes:", vcount(g_test), "| Edges:", ecount(g_test)))

# Add legend
legend("topright",
       legend = c("Low degree", "High degree"),
       col = c("lightblue", "red"),
       pch = 19,
       pt.cex = 2,
       bty = "n")

dev.off()
cat("Saved: grn_network_full.png\n")

# ====================================================================
# Plot 2: Subset Network (200 nodes) - Detailed view
# ====================================================================

cat("\nPlotting subset network (200 nodes)...\n")

# Extract largest connected component
components <- decompose(g_test)
g_largest <- components[[which.max(sapply(components, vcount))]]

# Take subset
subset_nodes <- sample(1:vcount(g_largest), 200)
g_subset <- induced_subgraph(g_largest, subset_nodes)

png("grn_network_subset_200.png", width = 2400, height = 2400, res = 150)

# Layout
set.seed(42)
layout_subset <- layout_with_fr(g_subset)

# Color by degree
node_degree_sub <- degree(g_subset)
degree_quantiles_sub <- cut(node_degree_sub, breaks = 20, labels = FALSE)
vertex_colors_sub <- colorRampPalette(c("lightblue", "darkblue", "red"))(20)[degree_quantiles_sub]

# Edge colors by weight
edge_weights <- E(g_subset)$weight
edge_colors <- colorRampPalette(c("grey80", "grey20"))(100)
weight_quantiles <- cut(edge_weights, breaks = 100, labels = FALSE)
edge_cols <- edge_colors[weight_quantiles]

plot(g_subset,
     layout = layout_subset,
     vertex.size = 5,
     vertex.color = vertex_colors_sub,
     vertex.label = NA,
     vertex.frame.color = "white",
     edge.width = 0.8,
     edge.color = edge_cols,
     main = "GRN Network - Subset (200 nodes)\nDetailed View",
     sub = paste("Nodes:", vcount(g_subset), "| Edges:", ecount(g_subset)))

legend("topright",
       legend = c("Low degree", "High degree"),
       col = c("lightblue", "red"),
       pch = 19,
       pt.cex = 2,
       bty = "n")

dev.off()
cat("Saved: grn_network_subset_200.png\n")

# ====================================================================
# Plot 3: Small Subset (50 nodes) - With labels
# ====================================================================

cat("\nPlotting small subset network (50 nodes with labels)...\n")

# Take smaller subset for labeled view
subset_nodes_small <- sample(1:vcount(g_largest), 50)
g_small <- induced_subgraph(g_largest, subset_nodes_small)

png("grn_network_subset_50.png", width = 2400, height = 2400, res = 150)

# Layout
set.seed(42)
layout_small <- layout_with_fr(g_small)

# Color by degree
node_degree_small <- degree(g_small)
degree_quantiles_small <- cut(node_degree_small, breaks = 10, labels = FALSE)
vertex_colors_small <- colorRampPalette(c("lightblue", "darkblue", "red"))(10)[degree_quantiles_small]

# Edge colors by weight
edge_weights_small <- E(g_small)$weight
edge_colors_small <- colorRampPalette(c("grey80", "grey20"))(100)
weight_quantiles_small <- cut(edge_weights_small, breaks = 100, labels = FALSE)
edge_cols_small <- edge_colors_small[weight_quantiles_small]

plot(g_small,
     layout = layout_small,
     vertex.size = 10,
     vertex.color = vertex_colors_small,
     vertex.label = paste0("G", 1:vcount(g_small)),
     vertex.label.cex = 0.6,
     vertex.label.color = "black",
     vertex.label.dist = 0,
     vertex.frame.color = "white",
     edge.width = E(g_small)$weight * 2,
     edge.color = edge_cols_small,
     main = "GRN Network - Small Subset (50 nodes)\nWith Gene Labels",
     sub = paste("Nodes:", vcount(g_small), "| Edges:", ecount(g_small)))

legend("topright",
       legend = c("Low degree", "High degree", "Strong weight", "Weak weight"),
       col = c("lightblue", "red", "grey20", "grey80"),
       lty = c(NA, NA, 1, 1),
       pch = c(19, 19, NA, NA),
       lwd = c(NA, NA, 2, 2),
       pt.cex = 2,
       bty = "n")

dev.off()
cat("Saved: grn_network_subset_50.png\n")

# ====================================================================
# Plot 4: Degree Distribution
# ====================================================================

cat("\nPlotting degree distribution...\n")

png("grn_degree_distribution.png", width = 1600, height = 1200, res = 150)

par(mfrow = c(2, 2))

# Histogram
hist(degree(g_test),
     breaks = 50,
     col = "steelblue",
     border = "white",
     main = "Degree Distribution",
     xlab = "Degree",
     ylab = "Frequency")

# Log-log plot (scale-free check)
degree_dist <- degree_distribution(g_test)
degrees <- 1:length(degree_dist) - 1
degree_dist <- degree_dist[degree_dist > 0]
degrees <- degrees[1:length(degree_dist)]

plot(degrees, degree_dist,
     log = "xy",
     pch = 19,
     col = "darkblue",
     main = "Degree Distribution (log-log)",
     xlab = "Degree (log)",
     ylab = "P(degree) (log)")
grid()

# Cumulative degree distribution
cum_dist <- rev(cumsum(rev(degree_distribution(g_test))))
plot(cum_dist,
     log = "xy",
     pch = 19,
     col = "darkgreen",
     main = "Cumulative Degree Distribution",
     xlab = "Degree (log)",
     ylab = "P(X ≥ degree) (log)")
grid()

# Boxplot by quantile
degree_quantile <- cut(degree(g_test), breaks = 10, labels = 1:10)
boxplot(degree(g_test) ~ degree_quantile,
        col = "coral",
        main = "Degree by Quantile",
        xlab = "Quantile",
        ylab = "Degree")

par(mfrow = c(1, 1))
dev.off()
cat("Saved: grn_degree_distribution.png\n")

# ====================================================================
# Plot 5: Hub nodes visualization
# ====================================================================

cat("\nPlotting hub nodes network...\n")

# Identify top hubs
top_k <- 20
hub_indices <- order(degree(g_test), decreasing = TRUE)[1:top_k]

# Extract hub subgraph with 1-hop neighbors
neighbors_list <- lapply(hub_indices, function(v) {
  c(v, neighbors(g_test, v))
})
hub_neighborhood <- unique(unlist(neighbors_list))
g_hubs <- induced_subgraph(g_test, hub_neighborhood)

png("grn_network_hubs.png", width = 2400, height = 2400, res = 150)

# Layout
set.seed(42)
layout_hubs <- layout_with_kk(g_hubs)

# Color hubs differently - use vertex IDs instead of names
# Map back to original indices
original_ids <- as.numeric(V(g_hubs))
is_hub <- original_ids %in% hub_indices
vertex_colors_hubs <- ifelse(is_hub, "red", "lightblue")
vertex_sizes_hubs <- ifelse(is_hub, 8, 3)

plot(g_hubs,
     layout = layout_hubs,
     vertex.size = vertex_sizes_hubs,
     vertex.color = vertex_colors_hubs,
     vertex.label = ifelse(is_hub, paste0("H", which(is_hub)), NA),
     vertex.label.cex = 0.7,
     vertex.label.color = "black",
     vertex.frame.color = "white",
     edge.width = 0.5,
     edge.color = rgb(0.3, 0.3, 0.3, 0.4),
     main = paste("GRN Network - Top", top_k, "Hubs and Neighbors"),
     sub = paste("Nodes:", vcount(g_hubs), "| Edges:", ecount(g_hubs)))

legend("topright",
       legend = c("Hub nodes", "Neighbor nodes"),
       col = c("red", "lightblue"),
       pch = 19,
       pt.cex = 2,
       bty = "n")

dev.off()
cat("Saved: grn_network_hubs.png\n")

# ====================================================================
# Print Statistics
# ====================================================================

cat("\n========================================\n")
cat("Network Statistics Summary\n")
cat("========================================\n")
cat(paste("Total nodes:", vcount(g_test), "\n"))
cat(paste("Total edges:", ecount(g_test), "\n"))
cat(paste("Average degree:", round(mean(degree(g_test)), 2), "\n"))
cat(paste("Max degree:", max(degree(g_test)), "\n"))
cat(paste("Min degree:", min(degree(g_test)), "\n"))
cat(paste("Network density:", round(edge_density(g_test), 6), "\n"))
cat(paste("Is connected:", is_connected(g_test), "\n"))
cat(paste("Average path length:", round(mean_distance(g_test), 2), "\n"))
cat(paste("Clustering coefficient:", round(transitivity(g_test, type = "average"), 4), "\n"))
cat(paste("Number of components:", count_components(g_test), "\n"))

# Hub statistics
cat("\nTop 10 Hub Nodes:\n")
top_hubs <- order(degree(g_test), decreasing = TRUE)[1:10]
for (i in 1:10) {
  cat(paste("  Rank", i, "- Node", top_hubs[i], ": degree =", degree(g_test)[top_hubs[i]], "\n"))
}

cat("\n========================================\n")
cat("All network plots saved successfully!\n")
cat("========================================\n")
cat("\nGenerated files:\n")
cat("  1. grn_network_full.png           - Full network (1200 nodes)\n")
cat("  2. grn_network_subset_200.png     - Subset (200 nodes)\n")
cat("  3. grn_network_subset_50.png      - Small subset with labels (50 nodes)\n")
cat("  4. grn_degree_distribution.png    - Degree distribution analysis\n")
cat("  5. grn_network_hubs.png           - Hub nodes and neighbors\n")
cat("\n")
