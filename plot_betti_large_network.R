# ====================================================================
# Betti Curves for Large Network (500 nodes)
# ====================================================================
# More realistic size for full network analysis
# ====================================================================

library(igraph)
library(TDA)
library(ggplot2)
library(dplyr)

source("grn_ph_analysis.R")

set.seed(42)

# ====================================================================
# Generate larger GRN (500 nodes)
# ====================================================================

cat("========================================\n")
cat("Generating Large GRN (500 nodes)...\n")
cat("========================================\n")

n_nodes <- 500
m_edges_per_step <- 3

g_large <- sample_pa(n_nodes, m = m_edges_per_step, directed = FALSE)
E(g_large)$weight <- runif(ecount(g_large), min = 0.1, max = 1.0)

cat(paste("Generated network with", vcount(g_large), "nodes and", ecount(g_large), "edges\n"))
cat(paste("Average degree:", round(mean(degree(g_large)), 2), "\n"))
cat(paste("Network density:", round(edge_density(g_large), 6), "\n"))
cat(paste("Clustering coefficient:", round(transitivity(g_large, type = "average"), 4), "\n"))

# ====================================================================
# Compute PH for full network
# ====================================================================

cat("\n========================================\n")
cat("Running Complete PH Analysis...\n")
cat("========================================\n")

start_time <- Sys.time()
result_large <- analyze_grn(g_large, max_dimension = 1, distance_method = "shortest_path")
end_time <- Sys.time()

elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
cat(paste("\nTotal analysis time:", round(elapsed, 2), "seconds\n"))

pd_large <- result_large$persistence_diagram
betti_curves_large <- result_large$betti_curves

# ====================================================================
# Print Statistics
# ====================================================================

cat("\n========================================\n")
cat("Persistence Statistics\n")
cat("========================================\n")

diag_mat <- pd_large$diagram
cat(paste("\nTotal features:", nrow(diag_mat), "\n"))
cat(paste("H0 features:", sum(diag_mat[, "dimension"] == 0), "\n"))
cat(paste("H1 features:", sum(diag_mat[, "dimension"] == 1), "\n"))

# Detailed persistence stats
diag_df <- data.frame(
  dimension = diag_mat[, "dimension"],
  birth = diag_mat[, "Birth"],
  death = diag_mat[, "Death"]
)
diag_df <- diag_df[!is.infinite(diag_df$death), ]
diag_df$persistence <- diag_df$death - diag_df$birth

persistence_summary <- diag_df %>%
  group_by(dimension) %>%
  summarise(
    count = n(),
    mean_pers = round(mean(persistence), 3),
    median_pers = round(median(persistence), 3),
    max_pers = round(max(persistence), 3),
    .groups = "drop"
  )

cat("\nPersistence Summary:\n")
print(persistence_summary)

# H1 analysis
h1_features <- diag_df %>% filter(dimension == 1)
if (nrow(h1_features) > 0) {
  cat(paste("\nH1 (Cycles) detected:", nrow(h1_features), "\n"))
  cat(paste("Mean cycle persistence:", round(mean(h1_features$persistence), 3), "\n"))
  cat(paste("Max cycle persistence:", round(max(h1_features$persistence), 3), "\n"))
}

# ====================================================================
# Visualizations
# ====================================================================

cat("\n========================================\n")
cat("Creating Visualizations...\n")
cat("========================================\n")

# 1. Basic Betti curves
cat("1. Basic Betti curves...\n")
p1 <- plot_betti_curves(
  betti_curves_large,
  title = paste("Betti Curves - Large GRN (", vcount(g_large), " nodes)", sep="")
)
ggsave("betti_curves_large_500.png", p1, width = 12, height = 8, dpi = 150)
cat("   Saved: betti_curves_large_500.png\n")

# 2. Enhanced Betti curves with fill
cat("2. Enhanced Betti curves...\n")
p2 <- ggplot(betti_curves_large, aes(x = epsilon, y = betti, color = factor(dimension))) +
  geom_line(linewidth = 1.5) +
  geom_area(aes(fill = factor(dimension)), alpha = 0.25, position = "identity") +
  scale_color_manual(
    values = c("0" = "steelblue", "1" = "coral"),
    labels = c("0" = "H₀ (Connected Components)", "1" = "H₁ (Cycles)"),
    name = "Homology Dimension"
  ) +
  scale_fill_manual(
    values = c("0" = "steelblue", "1" = "coral"),
    labels = c("0" = "H₀ (Connected Components)", "1" = "H₁ (Cycles)"),
    name = "Homology Dimension"
  ) +
  labs(
    title = paste("Betti Curves - GRN Network (", vcount(g_large), " nodes)", sep=""),
    subtitle = paste(ecount(g_large), "edges | Scale-free topology (Barabási-Albert model)"),
    x = "Filtration parameter ε (distance threshold)",
    y = "Betti number β(ε)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 12)
  )

ggsave("betti_curves_large_enhanced.png", p2, width = 14, height = 8, dpi = 150)
cat("   Saved: betti_curves_large_enhanced.png\n")

# 3. Separate panels by dimension
cat("3. Separate panels for each dimension...\n")
p3 <- ggplot(betti_curves_large, aes(x = epsilon, y = betti)) +
  geom_line(aes(color = factor(dimension)), linewidth = 1.3) +
  geom_area(aes(fill = factor(dimension)), alpha = 0.4) +
  geom_vline(data = betti_curves_large %>%
               group_by(dimension) %>%
               filter(betti == max(betti)) %>%
               slice(1),
             aes(xintercept = epsilon),
             linetype = "dashed",
             color = "gray40",
             alpha = 0.5) +
  facet_wrap(~ dimension, ncol = 1, scales = "free_y",
             labeller = labeller(dimension = c(
               "0" = "H₀: Connected Components (クラスター数)",
               "1" = "H₁: Cycles/Loops (サイクル数)"
             ))) +
  scale_color_manual(values = c("0" = "steelblue", "1" = "coral"), guide = "none") +
  scale_fill_manual(values = c("0" = "steelblue", "1" = "coral"), guide = "none") +
  labs(
    title = paste("Betti Curves by Dimension (", vcount(g_large), " nodes)", sep=""),
    x = "Filtration ε",
    y = "Betti number"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
    strip.text = element_text(size = 12, face = "bold", hjust = 0),
    strip.background = element_rect(fill = "gray92", color = NA),
    panel.spacing = unit(2, "lines"),
    panel.border = element_rect(fill = NA, color = "gray80")
  )

ggsave("betti_curves_large_panels.png", p3, width = 12, height = 10, dpi = 150)
cat("   Saved: betti_curves_large_panels.png\n")

# 4. Barcode diagram
cat("4. Barcode diagram...\n")
p4 <- plot_barcode_diagram(
  pd_large,
  max_features = 80,
  title = paste("Persistence Barcode (", vcount(g_large), " nodes)", sep="")
)
ggsave("barcode_large_500.png", p4, width = 14, height = 10, dpi = 150)
cat("   Saved: barcode_large_500.png\n")

# 5. Persistence diagram
cat("5. Persistence diagram...\n")
p5 <- plot_persistence_diagram(pd_large,
                               title = paste("Persistence Diagram (", vcount(g_large), " nodes)", sep=""))
ggsave("persistence_diagram_large_500.png", p5, width = 10, height = 10, dpi = 150)
cat("   Saved: persistence_diagram_large_500.png\n")

# ====================================================================
# Summary
# ====================================================================

cat("\n========================================\n")
cat("ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("========================================\n")

cat("\nNetwork Properties:\n")
cat(paste("  Nodes:", vcount(g_large), "\n"))
cat(paste("  Edges:", ecount(g_large), "\n"))
cat(paste("  Avg degree:", round(mean(degree(g_large)), 2), "\n"))
cat(paste("  Max degree:", max(degree(g_large)), "\n"))
cat(paste("  Computation time:", round(elapsed, 1), "seconds\n"))

cat("\nGenerated files:\n")
cat("  1. betti_curves_large_500.png          - Basic Betti curves\n")
cat("  2. betti_curves_large_enhanced.png     - Enhanced with area fill\n")
cat("  3. betti_curves_large_panels.png       - Separate H0/H1 panels\n")
cat("  4. barcode_large_500.png               - Barcode diagram\n")
cat("  5. persistence_diagram_large_500.png   - Persistence diagram\n")
cat("\n")
