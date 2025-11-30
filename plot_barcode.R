# ====================================================================
# Barcode Diagram Visualization for Persistent Homology
# ====================================================================
# Visualize persistence features as timeline barcodes
# ====================================================================

library(igraph)
library(TDA)
library(ggplot2)
library(dplyr)

source("grn_ph_analysis.R")

set.seed(42)

# ====================================================================
# Generate test network and compute PH
# ====================================================================

cat("Generating test GRN and computing PH...\n")

# Generate network
n_nodes <- 1200
g_test <- sample_pa(n_nodes, m = 3, directed = FALSE)
E(g_test)$weight <- runif(ecount(g_test), min = 0.1, max = 1.0)

# Extract subset for analysis
components <- decompose(g_test)
g_largest <- components[[which.max(sapply(components, vcount))]]
subset_nodes <- sample(1:vcount(g_largest), 150)
g_subset <- induced_subgraph(g_largest, subset_nodes)

cat(paste("Analyzing", vcount(g_subset), "nodes\n"))

# Compute PH
result <- analyze_grn(g_subset, max_dimension = 1, distance_method = "shortest_path")
pd <- result$persistence_diagram

# ====================================================================
# Create Barcode Diagram Visualization
# ====================================================================

#' Plot persistence barcode diagram
#'
#' @param pd persistence diagram
#' @param max_features maximum number of features to show per dimension
#' @param title plot title
#' @return ggplot object
plot_barcode_diagram <- function(pd, max_features = 50, title = "Persistence Barcode Diagram") {

  # Extract diagram data
  diag_mat <- pd$diagram
  diag_df <- data.frame(
    dimension = diag_mat[, "dimension"],
    birth = diag_mat[, "Birth"],
    death = diag_mat[, "Death"]
  )

  # Remove infinite deaths
  diag_df <- diag_df[!is.infinite(diag_df$death), ]

  # Calculate persistence (lifetime)
  diag_df$persistence <- diag_df$death - diag_df$birth

  # Sort by persistence (longest first) within each dimension
  diag_df <- diag_df %>%
    group_by(dimension) %>%
    arrange(desc(persistence)) %>%
    slice_head(n = max_features) %>%
    ungroup()

  # Add feature ID for y-axis ordering
  diag_df <- diag_df %>%
    group_by(dimension) %>%
    mutate(feature_id = row_number()) %>%
    ungroup()

  # Create dimension labels
  diag_df$dim_label <- paste0("Dimension ", diag_df$dimension)

  # Plot
  p <- ggplot(diag_df, aes(y = feature_id)) +
    geom_segment(aes(x = birth, xend = death, yend = feature_id, color = persistence),
                 linewidth = 2, lineend = "round") +
    facet_wrap(~ dim_label, ncol = 1, scales = "free_y") +
    scale_color_gradient(low = "lightblue", high = "darkred", name = "Persistence") +
    labs(
      title = title,
      x = "Filtration value (ε)",
      y = "Feature ID"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      strip.text = element_text(size = 12, face = "bold"),
      strip.background = element_rect(fill = "gray90", color = "gray50"),
      panel.grid.major.y = element_line(color = "gray90"),
      panel.grid.minor.y = element_blank(),
      legend.position = "right"
    )

  return(p)
}

#' Plot combined barcode + persistence diagram
#'
#' @param pd persistence diagram
#' @param max_features maximum features per dimension
#' @return ggplot object
plot_barcode_combined <- function(pd, max_features = 50) {

  # Extract and prepare data
  diag_mat <- pd$diagram
  diag_df <- data.frame(
    dimension = diag_mat[, "dimension"],
    birth = diag_mat[, "Birth"],
    death = diag_mat[, "Death"]
  )

  diag_df <- diag_df[!is.infinite(diag_df$death), ]
  diag_df$persistence <- diag_df$death - diag_df$birth

  # Filter top features
  diag_df <- diag_df %>%
    group_by(dimension) %>%
    arrange(desc(persistence)) %>%
    slice_head(n = max_features) %>%
    mutate(feature_id = row_number()) %>%
    ungroup()

  diag_df$dim_label <- paste0("Dim ", diag_df$dimension)

  # Barcode plot
  p1 <- ggplot(diag_df, aes(y = feature_id)) +
    geom_segment(aes(x = birth, xend = death, yend = feature_id, color = dimension),
                 linewidth = 2.5, lineend = "round") +
    facet_wrap(~ dim_label, ncol = 1, scales = "free_y") +
    scale_color_gradient(low = "steelblue", high = "coral") +
    labs(
      title = "Barcode Diagram",
      x = "Filtration value",
      y = "Feature"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      strip.text = element_text(face = "bold"),
      legend.position = "none"
    )

  # Persistence diagram
  max_val <- max(c(diag_df$birth, diag_df$death))

  p2 <- ggplot(diag_df, aes(x = birth, y = death, color = factor(dimension))) +
    geom_point(size = 3, alpha = 0.7) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    coord_fixed() +
    xlim(0, max_val) +
    ylim(0, max_val) +
    labs(
      title = "Persistence Diagram",
      x = "Birth",
      y = "Death",
      color = "Dimension"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right"
    )

  # Combine plots
  library(gridExtra)
  combined <- grid.arrange(p1, p2, ncol = 2, widths = c(1.2, 1))

  return(combined)
}

#' Plot detailed barcode with annotations
#'
#' @param pd persistence diagram
#' @param top_n show top N most persistent features
#' @return ggplot object
plot_barcode_detailed <- function(pd, top_n = 30) {

  diag_mat <- pd$diagram
  diag_df <- data.frame(
    dimension = diag_mat[, "dimension"],
    birth = diag_mat[, "Birth"],
    death = diag_mat[, "Death"]
  )

  diag_df <- diag_df[!is.infinite(diag_df$death), ]
  diag_df$persistence <- diag_df$death - diag_df$birth

  # Get top N features overall
  diag_df <- diag_df %>%
    arrange(desc(persistence)) %>%
    slice_head(n = top_n) %>%
    mutate(rank = row_number())

  # Create labels for top features
  diag_df$label <- paste0("#", diag_df$rank,
                          " (d=", diag_df$dimension,
                          ", p=", round(diag_df$persistence, 2), ")")

  p <- ggplot(diag_df, aes(y = reorder(label, persistence))) +
    geom_segment(aes(x = birth, xend = death, yend = label, color = persistence),
                 linewidth = 3, lineend = "round") +
    geom_point(aes(x = birth), size = 2, color = "green4") +
    geom_point(aes(x = death), size = 2, color = "red3") +
    scale_color_gradient(low = "lightblue", high = "darkred", name = "Persistence") +
    labs(
      title = paste("Top", top_n, "Most Persistent Features"),
      subtitle = "Green: Birth | Red: Death",
      x = "Filtration value (ε)",
      y = "Feature (rank, dimension, persistence)"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 10),
      axis.text.y = element_text(size = 8),
      panel.grid.major.y = element_line(color = "gray90"),
      panel.grid.minor = element_blank()
    )

  return(p)
}

# ====================================================================
# Generate visualizations
# ====================================================================

cat("\n========================================\n")
cat("Creating Barcode Visualizations...\n")
cat("========================================\n")

# 1. Basic barcode diagram
cat("\n1. Basic barcode diagram...\n")
p1 <- plot_barcode_diagram(pd, max_features = 50)
ggsave("barcode_basic.png", p1, width = 12, height = 8, dpi = 150)
cat("   Saved: barcode_basic.png\n")

# 2. Detailed barcode with annotations
cat("\n2. Detailed barcode (top 30 features)...\n")
p2 <- plot_barcode_detailed(pd, top_n = 30)
ggsave("barcode_detailed.png", p2, width = 12, height = 10, dpi = 150)
cat("   Saved: barcode_detailed.png\n")

# 3. Combined barcode + persistence diagram
cat("\n3. Combined barcode + persistence diagram...\n")
png("barcode_combined.png", width = 2400, height = 1200, res = 150)
plot_barcode_combined(pd, max_features = 40)
dev.off()
cat("   Saved: barcode_combined.png\n")

# ====================================================================
# Statistics
# ====================================================================

cat("\n========================================\n")
cat("Persistence Statistics\n")
cat("========================================\n")

diag_mat <- pd$diagram
diag_df <- data.frame(
  dimension = diag_mat[, "dimension"],
  birth = diag_mat[, "Birth"],
  death = diag_mat[, "Death"]
)
diag_df <- diag_df[!is.infinite(diag_df$death), ]
diag_df$persistence <- diag_df$death - diag_df$birth

cat("\nBy dimension:\n")
summary_stats <- diag_df %>%
  group_by(dimension) %>%
  summarise(
    count = n(),
    mean_persistence = mean(persistence),
    median_persistence = median(persistence),
    max_persistence = max(persistence),
    min_persistence = min(persistence)
  )
print(summary_stats)

cat("\nTop 10 most persistent features:\n")
top_features <- diag_df %>%
  arrange(desc(persistence)) %>%
  slice_head(n = 10) %>%
  mutate(rank = row_number()) %>%
  select(rank, dimension, birth, death, persistence)
print(top_features)

cat("\n========================================\n")
cat("Barcode visualization completed!\n")
cat("========================================\n")
cat("\nGenerated files:\n")
cat("  - barcode_basic.png        : Basic barcode by dimension\n")
cat("  - barcode_detailed.png     : Top 30 features with annotations\n")
cat("  - barcode_combined.png     : Barcode + Persistence diagram\n")
cat("\n")
