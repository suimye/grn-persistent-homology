# ====================================================================
# GRN Persistent Homology Analysis
# ====================================================================
# This script implements Persistent Homology analysis for Gene Regulatory Networks
# Based on the specification in specification.md
# ====================================================================

library(igraph)
library(TDA)
library(ggplot2)
library(dplyr)
library(tidyr)

# ====================================================================
# 1. Distance Matrix Computation
# ====================================================================

#' Compute distance matrix from igraph object
#'
#' @param g igraph object
#' @param method distance method ("shortest_path", "weighted_shortest_path")
#' @return N x N distance matrix
compute_distance_matrix <- function(g, method = "shortest_path") {
  n <- vcount(g)

  if (method == "shortest_path") {
    # Unweighted shortest path
    D <- distances(g, mode = "all")

  } else if (method == "weighted_shortest_path") {
    # Weighted shortest path (convert edge weight to distance)
    # Assuming edge weights are in [0,1], use 1/w as distance
    if ("weight" %in% edge_attr_names(g)) {
      # Convert weights to distances
      E(g)$distance <- 1 / (E(g)$weight + 1e-10)
      D <- distances(g, weights = E(g)$distance, mode = "all")
    } else {
      warning("No edge weights found, using unweighted shortest path")
      D <- distances(g, mode = "all")
    }
  }

  # Handle infinite distances (disconnected nodes)
  D[is.infinite(D)] <- max(D[!is.infinite(D)]) * 2

  return(D)
}

# ====================================================================
# 2. Persistent Homology Computation
# ====================================================================

#' Compute persistence diagram from distance matrix
#'
#' @param dist_mat N x N distance matrix
#' @param max_dimension maximum homology dimension (default: 2)
#' @param max_scale maximum filtration value
#' @return persistence diagram
compute_persistence_diagram <- function(dist_mat, max_dimension = 2, max_scale = NULL) {

  if (is.null(max_scale)) {
    max_scale <- max(dist_mat[dist_mat < Inf])
  }

  # Use TDA package to compute Rips persistence
  # ripsDiag computes persistence diagram from distance matrix
  # Note: dist = "arbitrary" is used for precomputed distance matrices
  # GUDHI has limitations with arbitrary distance and dimension > 1
  # So we use Dionysus library or limit max_dimension to 1

  # Try Dionysus first, fall back to GUDHI with max_dimension=1
  tryCatch({
    diag <- ripsDiag(
      X = dist_mat,
      maxdimension = max_dimension,
      maxscale = max_scale,
      library = "Dionysus",
      printProgress = FALSE,
      dist = "arbitrary"
    )
  }, error = function(e) {
    warning("Dionysus failed or not available, using GUDHI with max_dimension=1")
    diag <<- ripsDiag(
      X = dist_mat,
      maxdimension = 1,  # GUDHI limitation with arbitrary distance
      maxscale = max_scale,
      library = "GUDHI",
      printProgress = FALSE,
      dist = "arbitrary"
    )
  })

  return(diag)
}

# ====================================================================
# 3. Betti Curve Computation
# ====================================================================

#' Compute Betti curve from persistence diagram
#'
#' @param pd persistence diagram (from ripsDiag)
#' @param dimension homology dimension (0, 1, or 2)
#' @param epsilon_grid vector of epsilon values
#' @return data frame with epsilon and betti number
compute_betti_curve <- function(pd, dimension = 1, epsilon_grid = NULL) {

  # Extract diagram matrix
  diag_mat <- pd$diagram

  # Filter by dimension
  dim_idx <- which(diag_mat[, "dimension"] == dimension)

  if (length(dim_idx) == 0) {
    warning(paste("No features found for dimension", dimension))
    if (is.null(epsilon_grid)) {
      epsilon_grid <- seq(0, 1, length.out = 100)
    }
    return(data.frame(epsilon = epsilon_grid, betti = 0))
  }

  births <- diag_mat[dim_idx, "Birth"]
  deaths <- diag_mat[dim_idx, "Death"]

  # Create epsilon grid if not provided
  if (is.null(epsilon_grid)) {
    max_val <- max(deaths[!is.infinite(deaths)])
    epsilon_grid <- seq(0, max_val, length.out = 100)
  }

  # Compute Betti number for each epsilon
  betti_numbers <- sapply(epsilon_grid, function(eps) {
    sum(births <= eps & deaths > eps)
  })

  return(data.frame(epsilon = epsilon_grid, betti = betti_numbers))
}

#' Compute Betti curves for all dimensions
#'
#' @param pd persistence diagram
#' @param max_dimension maximum dimension
#' @param epsilon_grid vector of epsilon values
#' @return data frame with epsilon, dimension, and betti number
compute_all_betti_curves <- function(pd, max_dimension = 2, epsilon_grid = NULL) {

  betti_list <- lapply(0:max_dimension, function(dim) {
    bc <- compute_betti_curve(pd, dimension = dim, epsilon_grid = epsilon_grid)
    bc$dimension <- dim
    return(bc)
  })

  return(bind_rows(betti_list))
}

# ====================================================================
# 4. Distance Metrics Between Persistence Diagrams
# ====================================================================

#' Compute Bottleneck distance between two persistence diagrams
#'
#' @param pd1 persistence diagram 1
#' @param pd2 persistence diagram 2
#' @param dimension homology dimension
#' @return bottleneck distance
compute_bottleneck_distance <- function(pd1, pd2, dimension = 1) {

  dist <- bottleneck(
    Diag1 = pd1$diagram,
    Diag2 = pd2$diagram,
    dimension = dimension
  )

  return(dist)
}

#' Compute Wasserstein distance between two persistence diagrams
#'
#' @param pd1 persistence diagram 1
#' @param pd2 persistence diagram 2
#' @param dimension homology dimension
#' @param p Wasserstein p-norm (default: 2)
#' @return Wasserstein distance
compute_wasserstein_distance <- function(pd1, pd2, dimension = 1, p = 2) {

  dist <- wasserstein(
    Diag1 = pd1$diagram,
    Diag2 = pd2$diagram,
    dimension = dimension,
    p = p
  )

  return(dist)
}

# ====================================================================
# 5. Visualization Functions
# ====================================================================

#' Plot Betti curves
#'
#' @param betti_df data frame with epsilon, betti, dimension columns
#' @param title plot title
#' @return ggplot object
plot_betti_curves <- function(betti_df, title = "Betti Curves") {

  p <- ggplot(betti_df, aes(x = epsilon, y = betti, color = factor(dimension))) +
    geom_line(linewidth = 1) +
    labs(
      title = title,
      x = "Filtration value (ε)",
      y = "Betti number",
      color = "Dimension"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.position = "right"
    )

  return(p)
}

#' Plot persistence barcode diagram
#'
#' @param pd persistence diagram
#' @param max_features maximum number of features to show per dimension
#' @param title plot title
#' @return ggplot object
plot_barcode_diagram <- function(pd, max_features = 50, title = "Persistence Barcode") {

  # Extract diagram data
  diag_mat <- pd$diagram
  diag_df <- data.frame(
    dimension = diag_mat[, "dimension"],
    birth = diag_mat[, "Birth"],
    death = diag_mat[, "Death"]
  )

  # Remove infinite deaths
  diag_df <- diag_df[!is.infinite(diag_df$death), ]

  # Calculate persistence
  diag_df$persistence <- diag_df$death - diag_df$birth

  # Sort by persistence within each dimension and limit features
  diag_df <- diag_df %>%
    group_by(dimension) %>%
    arrange(desc(persistence)) %>%
    slice_head(n = max_features) %>%
    mutate(feature_id = row_number()) %>%
    ungroup()

  # Create dimension labels
  diag_df$dim_label <- paste0("H", diag_df$dimension)

  # Plot
  p <- ggplot(diag_df, aes(y = feature_id)) +
    geom_segment(aes(x = birth, xend = death, yend = feature_id,
                    color = persistence, alpha = persistence),
                 linewidth = 2, lineend = "round") +
    geom_point(aes(x = birth), size = 1.5, color = "green4", alpha = 0.6) +
    geom_point(aes(x = death), size = 1.5, color = "red3", alpha = 0.6) +
    facet_wrap(~ dim_label, ncol = 1, scales = "free_y") +
    scale_color_gradient(low = "skyblue", high = "darkred", name = "Persistence") +
    scale_alpha_continuous(range = c(0.3, 1), guide = "none") +
    labs(
      title = title,
      subtitle = "Green: Birth | Red: Death | Bar length: Persistence",
      x = "Filtration value (ε)",
      y = "Feature ID (sorted by persistence)"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "gray40"),
      strip.text = element_text(size = 12, face = "bold"),
      strip.background = element_rect(fill = "gray95", color = "gray60"),
      panel.spacing = unit(1, "lines"),
      panel.grid.major.y = element_line(color = "gray92"),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    )

  return(p)
}

#' Plot persistence diagram
#'
#' @param pd persistence diagram
#' @param title plot title
#' @return ggplot object
plot_persistence_diagram <- function(pd, title = "Persistence Diagram") {

  # Extract diagram and convert to data frame
  diag_mat <- pd$diagram
  diag_df <- data.frame(
    dimension = diag_mat[, "dimension"],
    birth = diag_mat[, "Birth"],
    death = diag_mat[, "Death"]
  )

  # Remove infinite deaths for plotting
  diag_df <- diag_df[!is.infinite(diag_df$death), ]

  # Get max value for diagonal line
  max_val <- max(c(diag_df$birth, diag_df$death))

  p <- ggplot(diag_df, aes(x = birth, y = death, color = factor(dimension))) +
    geom_point(size = 2, alpha = 0.6) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    coord_fixed() +
    xlim(0, max_val) +
    ylim(0, max_val) +
    labs(
      title = title,
      x = "Birth",
      y = "Death",
      color = "Dimension"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.position = "right"
    )

  return(p)
}

# ====================================================================
# 6. Complete Analysis Pipeline
# ====================================================================

#' Run complete PH analysis on a GRN
#'
#' @param g igraph object
#' @param max_dimension maximum homology dimension
#' @param distance_method distance computation method
#' @return list with distance matrix, persistence diagram, and betti curves
analyze_grn <- function(g, max_dimension = 2, distance_method = "shortest_path") {

  cat("Computing distance matrix...\n")
  dist_mat <- compute_distance_matrix(g, method = distance_method)

  cat("Computing persistence diagram...\n")
  pd <- compute_persistence_diagram(dist_mat, max_dimension = max_dimension)

  cat("Computing Betti curves...\n")
  betti_curves <- compute_all_betti_curves(pd, max_dimension = max_dimension)

  result <- list(
    distance_matrix = dist_mat,
    persistence_diagram = pd,
    betti_curves = betti_curves
  )

  return(result)
}

# ====================================================================
# 7. Comparison with Random Networks
# ====================================================================

#' Generate random network with same size as input network
#'
#' @param g original igraph object
#' @param model random model ("erdos_renyi", "barabasi_albert", "configuration")
#' @return random igraph object
generate_random_network <- function(g, model = "erdos_renyi") {

  n <- vcount(g)
  m <- ecount(g)

  if (model == "erdos_renyi") {
    # Erdos-Renyi with same edge density
    p <- m / (n * (n - 1) / 2)
    g_rand <- sample_gnp(n, p)

  } else if (model == "barabasi_albert") {
    # Barabasi-Albert with similar number of edges
    m_ba <- round(m / n)
    g_rand <- sample_pa(n, m = m_ba, directed = FALSE)

  } else if (model == "configuration") {
    # Configuration model preserving degree sequence
    deg_seq <- degree(g)
    g_rand <- sample_degseq(deg_seq, method = "simple")
  }

  return(g_rand)
}

#' Compare real network with random networks
#'
#' @param g_real real igraph object
#' @param n_random number of random networks to generate
#' @param random_model random network model
#' @param dimension homology dimension for comparison
#' @return list with comparison results
compare_with_random <- function(g_real, n_random = 10,
                                random_model = "erdos_renyi",
                                dimension = 1) {

  cat("Analyzing real network...\n")
  result_real <- analyze_grn(g_real)
  pd_real <- result_real$persistence_diagram

  cat(paste("Generating and analyzing", n_random, "random networks...\n"))

  bottleneck_dists <- numeric(n_random)
  wasserstein_dists <- numeric(n_random)

  for (i in 1:n_random) {
    cat(paste("  Random network", i, "/", n_random, "\n"))
    g_rand <- generate_random_network(g_real, model = random_model)
    result_rand <- analyze_grn(g_rand)
    pd_rand <- result_rand$persistence_diagram

    bottleneck_dists[i] <- compute_bottleneck_distance(pd_real, pd_rand, dimension)
    wasserstein_dists[i] <- compute_wasserstein_distance(pd_real, pd_rand, dimension)
  }

  comparison <- list(
    real_result = result_real,
    bottleneck_distances = bottleneck_dists,
    wasserstein_distances = wasserstein_dists,
    mean_bottleneck = mean(bottleneck_dists),
    sd_bottleneck = sd(bottleneck_dists),
    mean_wasserstein = mean(wasserstein_dists),
    sd_wasserstein = sd(wasserstein_dists)
  )

  return(comparison)
}

cat("GRN Persistent Homology Analysis functions loaded successfully.\n")
