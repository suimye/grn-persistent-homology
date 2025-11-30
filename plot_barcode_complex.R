# ====================================================================
# Barcode Diagram for Complex Network with H1 Features
# ====================================================================
# Generate a network with more complex topology to show H1 features
# ====================================================================

library(igraph)
library(TDA)
library(ggplot2)
library(dplyr)

source("grn_ph_analysis.R")

set.seed(123)

# ====================================================================
# Generate complex network with cycles (to get H1 features)
# ====================================================================

cat("Generating complex GRN with cycles...\n")

# Create a network with community structure (more likely to have cycles)
n_communities <- 5
nodes_per_community <- 40
total_nodes <- n_communities * nodes_per_community

# Generate communities
g_list <- lapply(1:n_communities, function(i) {
  # Each community is a relatively dense subgraph
  erdos.renyi.game <- sample_gnp(nodes_per_community, p = 0.15)
})

# Combine communities
g_test <- disjoint_union(g_list)

# Add inter-community edges to connect components
for (i in 1:(n_communities - 1)) {
  from_community <- (i - 1) * nodes_per_community + 1:nodes_per_community
  to_community <- i * nodes_per_community + 1:nodes_per_community

  # Add some random edges between communities
  n_inter_edges <- 5
  for (j in 1:n_inter_edges) {
    v1 <- sample(from_community, 1)
    v2 <- sample(to_community, 1)
    g_test <- add_edges(g_test, c(v1, v2))
  }
}

# Add edge weights
E(g_test)$weight <- runif(ecount(g_test), min = 0.1, max = 1.0)

cat(paste("Generated network with", vcount(g_test), "nodes and", ecount(g_test), "edges\n"))

# Take a subset that's connected
components <- decompose(g_test)
g_subset <- components[[which.max(sapply(components, vcount))]]

# Further subset for computational efficiency
if (vcount(g_subset) > 100) {
  subset_nodes <- sample(1:vcount(g_subset), 100)
  g_subset <- induced_subgraph(g_subset, subset_nodes)
}

cat(paste("Analyzing subset with", vcount(g_subset), "nodes and", ecount(g_subset), "edges\n"))
cat(paste("Clustering coefficient:", round(transitivity(g_subset, type = "global"), 3), "\n"))

# ====================================================================
# Compute PH
# ====================================================================

cat("\nComputing Persistent Homology...\n")
result <- analyze_grn(g_subset, max_dimension = 1, distance_method = "shortest_path")
pd <- result$persistence_diagram

# ====================================================================
# Enhanced Barcode Visualization
# ====================================================================

#' Plot enhanced barcode with statistics
plot_barcode_enhanced <- function(pd, title = "Persistence Barcode") {

  diag_mat <- pd$diagram
  diag_df <- data.frame(
    dimension = diag_mat[, "dimension"],
    birth = diag_mat[, "Birth"],
    death = diag_mat[, "Death"]
  )

  diag_df <- diag_df[!is.infinite(diag_df$death), ]
  diag_df$persistence <- diag_df$death - diag_df$birth

  # Sort by dimension then persistence
  diag_df <- diag_df %>%
    arrange(dimension, desc(persistence)) %>%
    group_by(dimension) %>%
    mutate(feature_id = row_number()) %>%
    ungroup()

  # Calculate statistics for annotation
  stats_by_dim <- diag_df %>%
    group_by(dimension) %>%
    summarise(
      count = n(),
      max_pers = max(persistence),
      mean_pers = mean(persistence)
    )

  diag_df$dim_label <- paste0("H", diag_df$dimension)

  p <- ggplot(diag_df, aes(y = feature_id)) +
    geom_segment(aes(x = birth, xend = death, yend = feature_id,
                    color = persistence, alpha = persistence),
                 linewidth = 2, lineend = "round") +
    geom_point(aes(x = birth), size = 1.5, color = "green4", alpha = 0.6) +
    geom_point(aes(x = death), size = 1.5, color = "red3", alpha = 0.6) +
    facet_wrap(~ dim_label, ncol = 1, scales = "free_y",
               labeller = label_bquote(.(dim_label))) +
    scale_color_gradient(low = "skyblue", high = "darkred", name = "Persistence") +
    scale_alpha_continuous(range = c(0.3, 1), guide = "none") +
    labs(
      title = title,
      subtitle = "Green points: Birth | Red points: Death",
      x = "Filtration value (ε)",
      y = "Feature ID (sorted by persistence)"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray40"),
      strip.text = element_text(size = 13, face = "bold"),
      strip.background = element_rect(fill = "gray95", color = "gray60"),
      panel.spacing = unit(1, "lines"),
      panel.grid.major.y = element_line(color = "gray92"),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    )

  return(p)
}

#' Plot barcode with text annotations
plot_barcode_annotated <- function(pd, show_top = 20) {

  diag_mat <- pd$diagram
  diag_df <- data.frame(
    dimension = diag_mat[, "dimension"],
    birth = diag_mat[, "Birth"],
    death = diag_mat[, "Death"]
  )

  diag_df <- diag_df[!is.infinite(diag_df$death), ]
  diag_df$persistence <- diag_df$death - diag_df$birth

  # Get top features per dimension
  diag_df <- diag_df %>%
    group_by(dimension) %>%
    arrange(desc(persistence)) %>%
    slice_head(n = show_top) %>%
    mutate(feature_id = row_number()) %>%
    ungroup()

  # Create readable labels
  diag_df$label <- paste0(
    "H", diag_df$dimension, "-", diag_df$feature_id,
    " [", round(diag_df$birth, 2), " → ", round(diag_df$death, 2), "]",
    " Δ=", round(diag_df$persistence, 2)
  )

  # Color by dimension
  diag_df$dim_factor <- factor(diag_df$dimension)

  p <- ggplot(diag_df, aes(y = reorder(label, persistence))) +
    geom_segment(aes(x = birth, xend = death, yend = label, color = dim_factor),
                 linewidth = 3.5, lineend = "round", alpha = 0.8) +
    geom_point(aes(x = birth, color = dim_factor), size = 3, shape = 124, stroke = 2) +
    geom_point(aes(x = death, color = dim_factor), size = 3, shape = 124, stroke = 2) +
    scale_color_manual(
      values = c("0" = "steelblue", "1" = "coral", "2" = "darkgreen"),
      labels = c("0" = "H₀ (Components)", "1" = "H₁ (Cycles)", "2" = "H₂ (Voids)"),
      name = "Homology"
    ) +
    labs(
      title = paste("Top", show_top, "Persistent Features per Dimension"),
      subtitle = "Format: H[dim]-[id] [birth → death] Δ=persistence",
      x = "Filtration value (ε)",
      y = ""
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "gray40"),
      axis.text.y = element_text(size = 7, family = "mono"),
      panel.grid.major.y = element_line(color = "gray92", linetype = "dotted"),
      panel.grid.minor = element_blank(),
      legend.position = "bottom"
    )

  return(p)
}

# ====================================================================
# Generate visualizations
# ====================================================================

cat("\n========================================\n")
cat("Creating Enhanced Barcode Visualizations\n")
cat("========================================\n")

# 1. Enhanced barcode
cat("\n1. Enhanced barcode diagram...\n")
p1 <- plot_barcode_enhanced(pd, title = "GRN Persistence Barcode (Complex Network)")
ggsave("barcode_enhanced.png", p1, width = 14, height = 10, dpi = 150)
cat("   Saved: barcode_enhanced.png\n")

# 2. Annotated barcode
cat("\n2. Annotated barcode (top 20 per dimension)...\n")
p2 <- plot_barcode_annotated(pd, show_top = 20)
ggsave("barcode_annotated.png", p2, width = 14, height = 12, dpi = 150)
cat("   Saved: barcode_annotated.png\n")

# 3. Also create the barcode function in main library
cat("\n3. Creating barcode for all features...\n")

diag_mat <- pd$diagram
diag_df <- data.frame(
  dimension = diag_mat[, "dimension"],
  birth = diag_mat[, "Birth"],
  death = diag_mat[, "Death"]
)
diag_df <- diag_df[!is.infinite(diag_df$death), ]
diag_df$persistence <- diag_df$death - diag_df$birth

# Separate by dimension
diag_df <- diag_df %>%
  arrange(dimension, desc(persistence)) %>%
  group_by(dimension) %>%
  mutate(feature_id = row_number()) %>%
  ungroup()

# Create multi-panel plot
p3 <- ggplot(diag_df, aes(y = feature_id, color = persistence)) +
  geom_segment(aes(x = birth, xend = death, yend = feature_id),
               linewidth = 1.5, lineend = "round", alpha = 0.7) +
  facet_wrap(~ dimension, ncol = 1, scales = "free_y",
             labeller = labeller(dimension = c("0" = "H₀: Connected Components",
                                               "1" = "H₁: Cycles/Loops",
                                               "2" = "H₂: Voids"))) +
  scale_color_viridis_c(option = "plasma", name = "Persistence\n(lifetime)") +
  labs(
    title = "Complete Persistence Barcode Diagram",
    subtitle = paste("Network:", vcount(g_subset), "nodes,", ecount(g_subset), "edges"),
    x = "Filtration parameter ε (distance threshold)",
    y = "Feature index"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    strip.text = element_text(size = 11, face = "bold", hjust = 0),
    strip.background = element_rect(fill = "gray90", color = NA),
    panel.spacing = unit(1.5, "lines"),
    legend.position = "right"
  )

ggsave("barcode_complete.png", p3, width = 12, height = 9, dpi = 150)
cat("   Saved: barcode_complete.png\n")

# ====================================================================
# Print Statistics
# ====================================================================

cat("\n========================================\n")
cat("Persistence Statistics\n")
cat("========================================\n")

diag_stats <- diag_df %>%
  group_by(dimension) %>%
  summarise(
    count = n(),
    mean_persistence = round(mean(persistence), 3),
    median_persistence = round(median(persistence), 3),
    max_persistence = round(max(persistence), 3),
    total_persistence = round(sum(persistence), 3)
  )

print(diag_stats)

cat("\n--- Top 5 features per dimension ---\n")
top_features <- diag_df %>%
  group_by(dimension) %>%
  arrange(desc(persistence)) %>%
  slice_head(n = 5) %>%
  select(dimension, birth, death, persistence) %>%
  mutate(across(where(is.numeric), ~round(., 3)))

print(top_features)

# H1 specific stats
h1_features <- diag_df %>% filter(dimension == 1)
if (nrow(h1_features) > 0) {
  cat("\n--- H1 (Cycles) Analysis ---\n")
  cat(paste("Number of cycles detected:", nrow(h1_features), "\n"))
  cat(paste("Most persistent cycle lifetime:", round(max(h1_features$persistence), 3), "\n"))
  cat(paste("Mean cycle lifetime:", round(mean(h1_features$persistence), 3), "\n"))
}

cat("\n========================================\n")
cat("Barcode visualization completed!\n")
cat("========================================\n")
cat("\nGenerated files:\n")
cat("  - barcode_enhanced.png     : Enhanced barcode with birth/death points\n")
cat("  - barcode_annotated.png    : Detailed annotations for top features\n")
cat("  - barcode_complete.png     : Complete barcode for all features\n")
cat("\n")
