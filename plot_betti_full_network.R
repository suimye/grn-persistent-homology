# ====================================================================
# Betti Curves for Full Network (1200 nodes)
# ====================================================================
# Compute and visualize Betti curves for the complete GRN
# ====================================================================

library(igraph)
library(TDA)
library(ggplot2)
library(dplyr)

source("grn_ph_analysis.R")

set.seed(42)

# ====================================================================
# Generate the same 1200-node GRN
# ====================================================================

cat("========================================\n")
cat("Generating Full GRN (1200 nodes)...\n")
cat("========================================\n")

n_nodes <- 1200
m_edges_per_step <- 3

g_full <- sample_pa(n_nodes, m = m_edges_per_step, directed = FALSE)
E(g_full)$weight <- runif(ecount(g_full), min = 0.1, max = 1.0)

cat(paste("Generated network with", vcount(g_full), "nodes and", ecount(g_full), "edges\n"))
cat(paste("Network density:", round(edge_density(g_full), 6), "\n"))
cat(paste("Is connected:", is_connected(g_full), "\n"))

# ====================================================================
# Compute distance matrix for full network
# ====================================================================

cat("\n========================================\n")
cat("Computing Distance Matrix (1200x1200)...\n")
cat("========================================\n")

start_time <- Sys.time()
dist_mat_full <- compute_distance_matrix(g_full, method = "shortest_path")
end_time <- Sys.time()

elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
cat(paste("Distance matrix computed in", round(elapsed, 2), "seconds\n"))
cat(paste("Matrix size:", round(object.size(dist_mat_full) / 1024^2, 2), "MB\n"))

# ====================================================================
# Compute Persistent Homology for full network
# ====================================================================

cat("\n========================================\n")
cat("Computing Persistence Diagram...\n")
cat("========================================\n")
cat("WARNING: This may take several minutes for 1200 nodes!\n\n")

start_time <- Sys.time()

# Compute PH (max_dimension=1 due to GUDHI limitation)
pd_full <- compute_persistence_diagram(
  dist_mat_full,
  max_dimension = 1,
  max_scale = NULL
)

end_time <- Sys.time()
elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))

cat(paste("\nPH computed in", round(elapsed, 2), "seconds\n"))

# ====================================================================
# Compute Betti curves
# ====================================================================

cat("\n========================================\n")
cat("Computing Betti Curves...\n")
cat("========================================\n")

betti_curves_full <- compute_all_betti_curves(pd_full, max_dimension = 1)

# Print statistics
diag_mat <- pd_full$diagram
cat("\nPersistence Diagram Statistics:\n")
cat(paste("  Total features:", nrow(diag_mat), "\n"))
cat(paste("  H0 features:", sum(diag_mat[, "dimension"] == 0), "\n"))
cat(paste("  H1 features:", sum(diag_mat[, "dimension"] == 1), "\n"))

# ====================================================================
# Visualize Betti curves
# ====================================================================

cat("\n========================================\n")
cat("Creating Visualizations...\n")
cat("========================================\n")

# 1. Basic Betti curves
cat("\n1. Betti curves (full network)...\n")
p1 <- plot_betti_curves(
  betti_curves_full,
  title = "Betti Curves - Full GRN (1200 nodes)"
)
ggsave("betti_curves_full_1200.png", p1, width = 12, height = 8, dpi = 150)
cat("   Saved: betti_curves_full_1200.png\n")

# 2. Enhanced Betti curves with annotations
cat("\n2. Enhanced Betti curves with statistics...\n")

# Calculate some statistics
betti_stats <- betti_curves_full %>%
  group_by(dimension) %>%
  summarise(
    max_betti = max(betti),
    mean_betti = mean(betti),
    peak_epsilon = epsilon[which.max(betti)]
  )

p2 <- ggplot(betti_curves_full, aes(x = epsilon, y = betti, color = factor(dimension))) +
  geom_line(linewidth = 1.2) +
  geom_area(aes(fill = factor(dimension)), alpha = 0.2) +
  scale_color_manual(
    values = c("0" = "steelblue", "1" = "coral"),
    labels = c("0" = "H₀ (Components)", "1" = "H₁ (Cycles)"),
    name = "Homology"
  ) +
  scale_fill_manual(
    values = c("0" = "steelblue", "1" = "coral"),
    labels = c("0" = "H₀ (Components)", "1" = "H₁ (Cycles)"),
    name = "Homology"
  ) +
  labs(
    title = "Betti Curves - Full GRN (1200 nodes)",
    subtitle = paste("Network:", vcount(g_full), "nodes,", ecount(g_full), "edges"),
    x = "Filtration parameter ε (distance threshold)",
    y = "Betti number (number of features)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

ggsave("betti_curves_full_enhanced.png", p2, width = 14, height = 8, dpi = 150)
cat("   Saved: betti_curves_full_enhanced.png\n")

# 3. Separate panels for each dimension
cat("\n3. Separate panels for H0 and H1...\n")

p3 <- ggplot(betti_curves_full, aes(x = epsilon, y = betti)) +
  geom_line(aes(color = factor(dimension)), linewidth = 1.2) +
  geom_area(aes(fill = factor(dimension)), alpha = 0.3) +
  facet_wrap(~ dimension, ncol = 1, scales = "free_y",
             labeller = labeller(dimension = c(
               "0" = "H₀: Connected Components",
               "1" = "H₁: Cycles/Loops"
             ))) +
  scale_color_manual(values = c("0" = "steelblue", "1" = "coral"), guide = "none") +
  scale_fill_manual(values = c("0" = "steelblue", "1" = "coral"), guide = "none") +
  labs(
    title = "Betti Curves by Dimension - Full GRN (1200 nodes)",
    x = "Filtration parameter ε",
    y = "Betti number"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
    strip.text = element_text(size = 12, face = "bold", hjust = 0),
    strip.background = element_rect(fill = "gray90", color = NA),
    panel.spacing = unit(1.5, "lines")
  )

ggsave("betti_curves_full_panels.png", p3, width = 12, height = 10, dpi = 150)
cat("   Saved: betti_curves_full_panels.png\n")

# 4. Barcode diagram for full network
cat("\n4. Barcode diagram (top 100 features)...\n")
p4 <- plot_barcode_diagram(
  pd_full,
  max_features = 100,
  title = "Persistence Barcode - Full GRN (1200 nodes)"
)
ggsave("barcode_full_1200.png", p4, width = 14, height = 10, dpi = 150)
cat("   Saved: barcode_full_1200.png\n")

# ====================================================================
# Print detailed statistics
# ====================================================================

cat("\n========================================\n")
cat("Detailed Statistics\n")
cat("========================================\n")

cat("\nBetti Curve Statistics:\n")
print(betti_stats)

# Persistence statistics
diag_df <- data.frame(
  dimension = diag_mat[, "dimension"],
  birth = diag_mat[, "Birth"],
  death = diag_mat[, "Death"]
)
diag_df <- diag_df[!is.infinite(diag_df$death), ]
diag_df$persistence <- diag_df$death - diag_df$birth

persistence_stats <- diag_df %>%
  group_by(dimension) %>%
  summarise(
    count = n(),
    mean_persistence = round(mean(persistence), 3),
    median_persistence = round(median(persistence), 3),
    max_persistence = round(max(persistence), 3)
  )

cat("\nPersistence Statistics:\n")
print(persistence_stats)

# Top persistent features
cat("\nTop 10 Most Persistent Features:\n")
top_features <- diag_df %>%
  arrange(desc(persistence)) %>%
  slice_head(n = 10) %>%
  mutate(across(where(is.numeric), ~round(., 3))) %>%
  select(dimension, birth, death, persistence)
print(top_features)

# H1 specific analysis
h1_features <- diag_df %>% filter(dimension == 1)
if (nrow(h1_features) > 0) {
  cat("\n--- H1 (Cycles) Detailed Analysis ---\n")
  cat(paste("Total number of cycles detected:", nrow(h1_features), "\n"))
  cat(paste("Mean cycle persistence:", round(mean(h1_features$persistence), 3), "\n"))
  cat(paste("Max cycle persistence:", round(max(h1_features$persistence), 3), "\n"))
  cat(paste("Cycles with persistence > 0.5:", sum(h1_features$persistence > 0.5), "\n"))

  cat("\nTop 5 most persistent cycles:\n")
  top_cycles <- h1_features %>%
    arrange(desc(persistence)) %>%
    slice_head(n = 5) %>%
    mutate(across(where(is.numeric), ~round(., 3)))
  print(top_cycles)
} else {
  cat("\nNo H1 features (cycles) detected.\n")
}

# ====================================================================
# Summary
# ====================================================================

cat("\n========================================\n")
cat("ANALYSIS COMPLETED\n")
cat("========================================\n")
cat("\nGenerated files:\n")
cat("  1. betti_curves_full_1200.png      - Basic Betti curves\n")
cat("  2. betti_curves_full_enhanced.png  - Enhanced with area fill\n")
cat("  3. betti_curves_full_panels.png    - Separate H0/H1 panels\n")
cat("  4. barcode_full_1200.png           - Barcode diagram (top 100)\n")
cat("\n")
cat("Network analyzed:\n")
cat(paste("  Nodes:", vcount(g_full), "\n"))
cat(paste("  Edges:", ecount(g_full), "\n"))
cat(paste("  Computation time: ~", round(elapsed, 1), "seconds\n"))
cat("\n")
