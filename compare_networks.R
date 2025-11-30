# ====================================================================
# Network Comparison Functions using Persistent Homology
# ====================================================================
# Compare multiple GRNs using PH-based distance metrics
# ====================================================================

library(igraph)
library(TDA)
library(ggplot2)
library(dplyr)
library(tidyr)

source("grn_ph_analysis.R")

# ====================================================================
# Core Comparison Functions
# ====================================================================

#' Compare multiple networks using Persistent Homology
#'
#' @param network_list Named list of igraph objects
#' @param max_dimension Maximum homology dimension (default: 1)
#' @param distance_method Distance computation method
#' @param dimensions Vector of dimensions to compare (default: c(0, 1))
#' @return List containing all PH results and distance matrices
#' @export
compare_multiple_networks <- function(network_list,
                                     max_dimension = 1,
                                     distance_method = "shortest_path",
                                     dimensions = c(0, 1)) {

  if (is.null(names(network_list))) {
    names(network_list) <- paste0("Network_", seq_along(network_list))
  }

  n_networks <- length(network_list)
  network_names <- names(network_list)

  cat("========================================\n")
  cat("Comparing", n_networks, "networks using Persistent Homology\n")
  cat("========================================\n\n")

  # Compute PH for all networks
  cat("Step 1: Computing Persistent Homology for each network...\n")
  ph_results <- list()

  for (i in seq_along(network_list)) {
    name <- network_names[i]
    g <- network_list[[i]]

    cat(sprintf("  [%d/%d] %s: %d nodes, %d edges\n",
                i, n_networks, name, vcount(g), ecount(g)))

    result <- analyze_grn(g, max_dimension = max_dimension,
                         distance_method = distance_method)
    ph_results[[name]] <- result
  }

  cat("\nStep 2: Computing pairwise distances...\n")

  # Initialize distance matrices for each dimension
  distance_results <- list()

  for (dim in dimensions) {
    cat(sprintf("  Computing distances for H%d...\n", dim))

    bottleneck_mat <- matrix(0, n_networks, n_networks,
                             dimnames = list(network_names, network_names))
    wasserstein_mat <- matrix(0, n_networks, n_networks,
                              dimnames = list(network_names, network_names))

    for (i in 1:(n_networks - 1)) {
      for (j in (i + 1):n_networks) {
        name_i <- network_names[i]
        name_j <- network_names[j]

        pd_i <- ph_results[[name_i]]$persistence_diagram
        pd_j <- ph_results[[name_j]]$persistence_diagram

        # Bottleneck distance
        bn_dist <- compute_bottleneck_distance(pd_i, pd_j, dimension = dim)
        bottleneck_mat[i, j] <- bn_dist
        bottleneck_mat[j, i] <- bn_dist

        # Wasserstein distance
        ws_dist <- compute_wasserstein_distance(pd_i, pd_j, dimension = dim, p = 2)
        wasserstein_mat[i, j] <- ws_dist
        wasserstein_mat[j, i] <- ws_dist
      }
    }

    distance_results[[paste0("H", dim)]] <- list(
      bottleneck = bottleneck_mat,
      wasserstein = wasserstein_mat
    )
  }

  cat("\nComparison completed!\n\n")

  result <- list(
    ph_results = ph_results,
    distance_matrices = distance_results,
    network_names = network_names,
    dimensions = dimensions
  )

  class(result) <- "ph_network_comparison"
  return(result)
}

#' Print summary of network comparison
#'
#' @param comparison Result from compare_multiple_networks
#' @export
print.ph_network_comparison <- function(comparison) {
  cat("========================================\n")
  cat("Persistent Homology Network Comparison\n")
  cat("========================================\n\n")

  cat("Networks compared:", length(comparison$network_names), "\n")
  cat("  -", paste(comparison$network_names, collapse = "\n  - "), "\n\n")

  cat("Dimensions analyzed:", paste0("H", comparison$dimensions), "\n\n")

  for (dim_name in names(comparison$distance_matrices)) {
    cat("Distance matrices for", dim_name, ":\n")
    cat("  Bottleneck distance:\n")
    print(round(comparison$distance_matrices[[dim_name]]$bottleneck, 4))
    cat("\n  Wasserstein distance:\n")
    print(round(comparison$distance_matrices[[dim_name]]$wasserstein, 4))
    cat("\n")
  }
}

#' Plot distance heatmaps
#'
#' @param comparison Result from compare_multiple_networks
#' @param dimension Homology dimension to plot
#' @param metric "bottleneck" or "wasserstein"
#' @return ggplot object
#' @export
plot_distance_heatmap <- function(comparison, dimension = 1,
                                  metric = "bottleneck") {

  dim_name <- paste0("H", dimension)
  dist_mat <- comparison$distance_matrices[[dim_name]][[metric]]

  # Convert to long format
  dist_df <- as.data.frame(dist_mat) %>%
    mutate(Network1 = rownames(dist_mat)) %>%
    pivot_longer(-Network1, names_to = "Network2", values_to = "Distance")

  # Create heatmap
  p <- ggplot(dist_df, aes(x = Network1, y = Network2, fill = Distance)) +
    geom_tile(color = "white", linewidth = 1) +
    geom_text(aes(label = sprintf("%.3f", Distance)), size = 4) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                        midpoint = median(dist_df$Distance),
                        name = paste(tools::toTitleCase(metric), "\nDistance")) +
    labs(
      title = sprintf("%s Distance Heatmap (H%d)", tools::toTitleCase(metric), dimension),
      x = "", y = ""
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid = element_blank()
    ) +
    coord_fixed()

  return(p)
}

#' Plot Betti curves comparison
#'
#' @param comparison Result from compare_multiple_networks
#' @param dimension Homology dimension to plot
#' @return ggplot object
#' @export
plot_betti_comparison <- function(comparison, dimension = 1) {

  # Extract Betti curves for all networks
  betti_list <- lapply(names(comparison$ph_results), function(name) {
    bc <- comparison$ph_results[[name]]$betti_curves
    bc <- bc[bc$dimension == dimension, ]
    bc$network <- name
    return(bc)
  })

  betti_df <- bind_rows(betti_list)

  p <- ggplot(betti_df, aes(x = epsilon, y = betti, color = network)) +
    geom_line(linewidth = 1.2, alpha = 0.8) +
    labs(
      title = sprintf("Betti Curve Comparison (H%d)", dimension),
      x = "Filtration parameter ε",
      y = sprintf("β%d(ε)", dimension),
      color = "Network"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.position = "right"
    )

  return(p)
}

#' Plot dendrogram based on PH distances
#'
#' @param comparison Result from compare_multiple_networks
#' @param dimension Homology dimension to use
#' @param metric "bottleneck" or "wasserstein"
#' @return Plot dendrogram
#' @export
plot_ph_dendrogram <- function(comparison, dimension = 1,
                               metric = "bottleneck") {

  dim_name <- paste0("H", dimension)
  dist_mat <- comparison$distance_matrices[[dim_name]][[metric]]

  # Convert to dist object
  dist_obj <- as.dist(dist_mat)

  # Hierarchical clustering
  hc <- hclust(dist_obj, method = "average")

  # Plot
  plot(hc,
       main = sprintf("Network Clustering (H%d %s distance)",
                     dimension, tools::toTitleCase(metric)),
       xlab = "",
       sub = "",
       cex.main = 1.3)
}

#' Compute similarity scores from distances
#'
#' @param distance Distance value
#' @param method Transformation method ("exponential", "inverse", "normalize")
#' @param scale Scale parameter
#' @return Similarity score (0-1)
#' @export
distance_to_similarity <- function(distance, method = "exponential", scale = 1.0) {

  if (method == "exponential") {
    # Exponential decay: similarity = exp(-distance / scale)
    similarity <- exp(-distance / scale)

  } else if (method == "inverse") {
    # Inverse: similarity = 1 / (1 + distance)
    similarity <- 1 / (1 + distance)

  } else if (method == "normalize") {
    # Normalize: similarity = 1 - (distance / max_distance)
    max_dist <- max(distance)
    similarity <- 1 - (distance / max_dist)
  }

  return(similarity)
}

#' Get similarity matrix from distance matrix
#'
#' @param comparison Result from compare_multiple_networks
#' @param dimension Homology dimension
#' @param metric "bottleneck" or "wasserstein"
#' @param method Similarity transformation method
#' @param scale Scale parameter
#' @return Similarity matrix
#' @export
get_similarity_matrix <- function(comparison, dimension = 1,
                                  metric = "bottleneck",
                                  method = "exponential",
                                  scale = 1.0) {

  dim_name <- paste0("H", dimension)
  dist_mat <- comparison$distance_matrices[[dim_name]][[metric]]

  similarity_mat <- distance_to_similarity(dist_mat, method = method, scale = scale)

  return(similarity_mat)
}

# ====================================================================
# Utility Functions
# ====================================================================

#' Load multiple networks from files
#'
#' @param file_paths Named vector or list of file paths
#' @param format File format ("graphml", "gml", "edgelist", etc.)
#' @return Named list of igraph objects
#' @export
load_networks <- function(file_paths, format = "graphml") {

  network_list <- lapply(file_paths, function(path) {
    read_graph(path, format = format)
  })

  if (is.null(names(file_paths))) {
    names(network_list) <- basename(file_paths)
  } else {
    names(network_list) <- names(file_paths)
  }

  return(network_list)
}

#' Generate example networks for testing
#'
#' @param n_networks Number of networks to generate
#' @param n_nodes Number of nodes per network
#' @param model Network model ("scale_free", "random", "small_world")
#' @return Named list of igraph objects
#' @export
generate_example_networks <- function(n_networks = 3,
                                     n_nodes = 100,
                                     model = "scale_free") {

  network_list <- list()

  for (i in 1:n_networks) {
    set.seed(i * 100)

    if (model == "scale_free") {
      g <- sample_pa(n_nodes, m = 3, directed = FALSE)
    } else if (model == "random") {
      g <- sample_gnp(n_nodes, p = 0.05)
    } else if (model == "small_world") {
      g <- sample_smallworld(1, n_nodes, 4, 0.05)
    }

    E(g)$weight <- runif(ecount(g), 0.1, 1.0)
    network_list[[paste0(tools::toTitleCase(model), "_", i)]] <- g
  }

  return(network_list)
}

cat("Network comparison functions loaded successfully.\n")
cat("Main function: compare_multiple_networks()\n")
cat("See vignette for usage examples.\n")
