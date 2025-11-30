# Vignette: Comparing Gene Regulatory Networks using Persistent Homology

**Version:** 1.0
**Date:** 2025-11-30
**Author:** GRN PH Analysis Package

---

## Table of Contents

1. [Introduction](#introduction)
2. [Requirements](#requirements)
3. [Installation](#installation)
4. [Quick Start](#quick-start)
5. [Understanding Distance Metrics](#understanding-distance-metrics)
6. [Complete Workflow](#complete-workflow)
7. [Interpreting Results](#interpreting-results)
8. [Advanced Usage](#advanced-usage)
9. [Troubleshooting](#troubleshooting)

---

## Introduction

This vignette demonstrates how to compare multiple Gene Regulatory Networks (GRNs) using **Persistent Homology (PH)**. PH provides a mathematically rigorous way to quantify topological differences between networks.

### What is Persistent Homology?

Persistent Homology tracks topological features (components, cycles, voids) as we gradually connect nodes based on distance thresholds (filtration parameter ε).

**Key concepts:**
- **H₀ (0-dimensional homology)**: Connected components / clusters
- **H₁ (1-dimensional homology)**: Cycles / feedback loops
- **Persistence Diagram**: Birth-death pairs of features
- **Betti Curves**: Number of features as a function of ε

### Why use PH for network comparison?

Traditional network metrics (degree distribution, clustering coefficient) capture local properties. PH captures **global topological structure**:

- Modular organization (H₀)
- Regulatory feedback loops (H₁)
- Robustness to noise
- Scale-independent features

---

## Requirements

### R Packages

```r
# Core packages
install.packages(c(
  "igraph",      # Network analysis (>= 2.0.0)
  "TDA",         # Topological Data Analysis (>= 1.9.0)
  "ggplot2",     # Visualization (>= 3.4.0)
  "dplyr",       # Data manipulation (>= 1.1.0)
  "tidyr"        # Data tidying (>= 1.3.0)
))
```

### System Requirements

- **R version**: >= 4.0.0
- **Memory**: Minimum 4GB RAM (8GB+ recommended for large networks)
- **CPU**: Multi-core recommended for parallel processing

### Tested Platforms

- macOS (ARM64, x86_64)
- Linux (Ubuntu 20.04+)
- Windows 10/11

---

## Installation

### 1. Download the package files

```bash
git clone https://github.com/your-repo/grn-ph-analysis
cd grn-ph-analysis
```

### 2. Load the main libraries

```r
# Set working directory
setwd("/path/to/persistent_homology")

# Load core functions
source("grn_ph_analysis.R")
source("compare_networks.R")
```

### 3. Verify installation

```r
# Test with small example
library(igraph)
library(TDA)

g <- sample_pa(50, m = 2, directed = FALSE)
result <- analyze_grn(g, max_dimension = 1)
print(result$persistence_diagram)
```

---

## Quick Start

### Example 1: Compare 3 synthetic networks

```r
library(igraph)
source("grn_ph_analysis.R")
source("compare_networks.R")

# Generate example networks
networks <- generate_example_networks(
  n_networks = 3,
  n_nodes = 100,
  model = "scale_free"
)

# Compare networks
comparison <- compare_multiple_networks(
  network_list = networks,
  max_dimension = 1,
  dimensions = c(0, 1)
)

# View results
print(comparison)

# Plot distance heatmap
p1 <- plot_distance_heatmap(comparison, dimension = 1, metric = "bottleneck")
ggsave("distance_heatmap.png", p1, width = 8, height = 7)

# Plot Betti curve comparison
p2 <- plot_betti_comparison(comparison, dimension = 1)
ggsave("betti_comparison.png", p2, width = 10, height = 6)
```

### Example 2: Load networks from files

```r
# Load networks from GraphML files
file_paths <- c(
  "Control" = "data/control_network.graphml",
  "Treatment1" = "data/treatment1_network.graphml",
  "Treatment2" = "data/treatment2_network.graphml"
)

networks <- load_networks(file_paths, format = "graphml")

# Compare
comparison <- compare_multiple_networks(networks)

# Hierarchical clustering
plot_ph_dendrogram(comparison, dimension = 1, metric = "bottleneck")
```

---

## Understanding Distance Metrics

### Bottleneck Distance

**Definition:**
The bottleneck distance between two persistence diagrams is the minimum over all matchings of the maximum distance between matched points.

**Mathematical formula:**
```
d_B(PD_A, PD_B) = inf_{γ} sup_{p ∈ PD_A} ||p - γ(p)||_∞
```

Where:
- γ is a matching between points in PD_A and PD_B
- ||·||_∞ is the supremum norm: max(|x₁-x₂|, |y₁-y₂|)
- Unmatched points are matched to the diagonal (birth = death)

**Interpretation:**
- **0**: Identical topological structure
- **Small (< 0.5)**: Very similar structure
- **Medium (0.5 - 2.0)**: Moderate differences
- **Large (> 2.0)**: Significantly different structure

**Advantages:**
- Stable to small perturbations
- Focus on the most persistent features
- Good for detecting major structural changes

**When to use:**
- Comparing overall network architecture
- Detecting major regulatory reorganization
- Robust comparison when data is noisy

---

### Wasserstein Distance

**Definition:**
The p-Wasserstein distance is the optimal transport cost between two persistence diagrams.

**Mathematical formula:**
```
d_W^p(PD_A, PD_B) = [inf_{γ} Σ ||p - γ(p)||_∞^p]^(1/p)
```

Commonly used: **p = 2** (2-Wasserstein distance)

**Interpretation:**
- Takes into account ALL features, not just the most persistent
- More sensitive to small differences
- **0**: Identical
- **< 1**: Very similar
- **1 - 5**: Moderate differences
- **> 5**: Very different

**Advantages:**
- Sensitive to subtle changes
- Captures differences in minor features
- Better discrimination between similar networks

**When to use:**
- Fine-grained comparison
- Detecting subtle regulatory changes
- When all features are biologically relevant

---

### Distance to Similarity Conversion

Distances can be converted to similarity scores (0-1 scale):

#### Method 1: Exponential decay (recommended)

```r
similarity = exp(-distance / scale)
```

**Parameters:**
- `scale`: Controls decay rate (default: 1.0)
  - Larger scale → slower decay (more generous)
  - Smaller scale → faster decay (more stringent)

**Example:**
```r
distance <- 0.5
similarity <- exp(-distance / 1.0)  # = 0.606
```

**Interpretation:**
- similarity = 1.0: Identical networks
- similarity > 0.8: Highly similar
- similarity 0.5-0.8: Moderately similar
- similarity < 0.5: Dissimilar

#### Method 2: Inverse transformation

```r
similarity = 1 / (1 + distance)
```

**Interpretation:**
- Less sensitive to large distances
- Good for ranking networks

#### Method 3: Normalization

```r
similarity = 1 - (distance / max_distance)
```

**Interpretation:**
- Relative similarity within a dataset
- Max distance in dataset = 0 similarity

---

### Choosing the Right Metric

| Scenario | Recommended Metric | Dimension | Reason |
|----------|-------------------|-----------|--------|
| Comparing modular structure | Bottleneck | H₀ | Robust to noise |
| Detecting feedback changes | Wasserstein | H₁ | Sensitive to cycles |
| Overall topology | Bottleneck | H₀ + H₁ | Stable comparison |
| Subtle regulatory shifts | Wasserstein | H₁ | Detects minor changes |
| Noisy experimental data | Bottleneck | H₀ | More robust |
| High-quality data | Wasserstein | H₀ + H₁ | Full information |

---

## Complete Workflow

### Step 1: Prepare your networks

```r
# Option A: Create igraph objects programmatically
library(igraph)

# From adjacency matrix
adj_matrix <- read.csv("adjacency.csv", row.names = 1)
g <- graph_from_adjacency_matrix(as.matrix(adj_matrix), mode = "undirected", weighted = TRUE)

# From edge list
edges <- read.csv("edges.csv")  # columns: from, to, weight
g <- graph_from_data_frame(edges, directed = FALSE)

# Option B: Load from files
g <- read_graph("network.graphml", format = "graphml")
```

### Step 2: Create network list

```r
networks <- list(
  "Condition_A" = network_A,
  "Condition_B" = network_B,
  "Condition_C" = network_C
)
```

### Step 3: Run comparison

```r
source("grn_ph_analysis.R")
source("compare_networks.R")

comparison <- compare_multiple_networks(
  network_list = networks,
  max_dimension = 1,           # Compute up to H₁
  distance_method = "shortest_path",  # or "weighted_shortest_path"
  dimensions = c(0, 1)         # Compare both H₀ and H₁
)
```

### Step 4: Analyze results

```r
# Print summary
print(comparison)

# Extract distance matrices
h0_bottleneck <- comparison$distance_matrices$H0$bottleneck
h1_wasserstein <- comparison$distance_matrices$H1$wasserstein

# Convert to similarity
h1_similarity <- get_similarity_matrix(
  comparison,
  dimension = 1,
  metric = "wasserstein",
  method = "exponential",
  scale = 1.0
)

print("H1 Similarity Matrix:")
print(round(h1_similarity, 3))
```

### Step 5: Visualize

```r
# Heatmap
p1 <- plot_distance_heatmap(comparison, dimension = 1, metric = "bottleneck")
ggsave("h1_bottleneck_heatmap.png", p1, width = 8, height = 7, dpi = 150)

# Betti curves
p2 <- plot_betti_comparison(comparison, dimension = 0)
ggsave("h0_betti_comparison.png", p2, width = 12, height = 6, dpi = 150)

p3 <- plot_betti_comparison(comparison, dimension = 1)
ggsave("h1_betti_comparison.png", p3, width = 12, height = 6, dpi = 150)

# Dendrogram
png("network_clustering.png", width = 1200, height = 800, res = 150)
plot_ph_dendrogram(comparison, dimension = 1, metric = "wasserstein")
dev.off()

# Individual persistence diagrams
for (name in names(comparison$ph_results)) {
  pd <- comparison$ph_results[[name]]$persistence_diagram
  p <- plot_persistence_diagram(pd, title = paste("PD:", name))
  ggsave(paste0("pd_", name, ".png"), p, width = 8, height = 8, dpi = 150)
}

# Barcode diagrams
for (name in names(comparison$ph_results)) {
  pd <- comparison$ph_results[[name]]$persistence_diagram
  p <- plot_barcode_diagram(pd, max_features = 50, title = paste("Barcode:", name))
  ggsave(paste0("barcode_", name, ".png"), p, width = 12, height = 8, dpi = 150)
}
```

---

## Interpreting Results

### Example Output

```
========================================
Persistent Homology Network Comparison
========================================

Networks compared: 3
  - Control
  - Treatment_1
  - Treatment_2

Dimensions analyzed: H0 H1

Distance matrices for H0 :
  Bottleneck distance:
           Control Treatment_1 Treatment_2
Control      0.000       0.234       0.567
Treatment_1  0.234       0.000       0.489
Treatment_2  0.567       0.489       0.000

  Wasserstein distance:
           Control Treatment_1 Treatment_2
Control      0.000       1.234       2.456
Treatment_1  1.234       0.000       2.012
Treatment_2  2.456       2.012       0.000
```

### Interpretation Guidelines

#### H₀ (Connected Components)

**Small distances (< 0.5):**
- Similar modular organization
- Comparable clustering structure
- Similar gene module sizes

**Large distances (> 1.0):**
- Different modular architecture
- Reorganization of gene clusters
- Change in functional modules

**Biological meaning:**
- How gene regulatory modules are organized
- Stability of co-regulated gene groups
- Hierarchical structure changes

#### H₁ (Cycles)

**Small distances (< 0.5):**
- Similar feedback loop structure
- Preserved regulatory circuits
- Maintained control mechanisms

**Large distances (> 1.0):**
- Altered feedback topology
- Gain/loss of regulatory loops
- Rewired control circuits

**Biological meaning:**
- Feedback regulation patterns
- Homeostatic mechanisms
- Oscillatory behavior potential

---

## Advanced Usage

### Custom distance computations

```r
# Access individual persistence diagrams
pd_control <- comparison$ph_results$Control$persistence_diagram
pd_treatment <- comparison$ph_results$Treatment$persistence_diagram

# Compute distance for specific dimension
bottleneck_h1 <- compute_bottleneck_distance(
  pd_control,
  pd_treatment,
  dimension = 1
)

wasserstein_h0 <- compute_wasserstein_distance(
  pd_control,
  pd_treatment,
  dimension = 0,
  p = 2
)
```

### Statistical testing

```r
# Compare against random networks
set.seed(123)
n_random <- 10

random_networks <- generate_example_networks(
  n_networks = n_random,
  n_nodes = vcount(networks[[1]]),
  model = "random"
)

# Compute distances to random networks
random_distances <- numeric(n_random)

for (i in 1:n_random) {
  result_random <- analyze_grn(random_networks[[i]])
  random_distances[i] <- compute_bottleneck_distance(
    comparison$ph_results$Control$persistence_diagram,
    result_random$persistence_diagram,
    dimension = 1
  )
}

# Statistical test
observed_distance <- comparison$distance_matrices$H1$bottleneck["Control", "Treatment"]
p_value <- mean(random_distances <= observed_distance)

cat("Observed distance:", observed_distance, "\n")
cat("P-value:", p_value, "\n")
```

### Large-scale analysis

```r
# For networks > 500 nodes, consider subsampling
subsample_network <- function(g, n_nodes = 300) {
  if (vcount(g) <= n_nodes) return(g)

  # Preferential sampling (keep high-degree nodes)
  degrees <- degree(g)
  prob <- degrees / sum(degrees)
  sampled_nodes <- sample(V(g), n_nodes, prob = prob)

  return(induced_subgraph(g, sampled_nodes))
}

# Apply to large networks
networks_sub <- lapply(networks, subsample_network, n_nodes = 300)
comparison <- compare_multiple_networks(networks_sub)
```

---

## Troubleshooting

### Issue 1: "No H1 features detected"

**Cause:** Network is tree-like (no cycles)

**Solutions:**
- Increase network size
- Use denser networks
- Focus on H₀ comparison only
- Check if biological data actually has feedback loops

### Issue 2: Computation takes too long

**Cause:** Network too large (> 500 nodes)

**Solutions:**
```r
# Option 1: Reduce max_dimension
comparison <- compare_multiple_networks(networks, max_dimension = 1)

# Option 2: Subsample networks
networks_sub <- lapply(networks, subsample_network, n_nodes = 200)

# Option 3: Use sparse distance matrix (future feature)
```

### Issue 3: All distances are very small

**Cause:** Networks are too similar

**Solutions:**
- Use Wasserstein instead of Bottleneck (more sensitive)
- Check if networks are actually different
- Verify network construction

### Issue 4: Memory errors

**Cause:** Distance matrix too large

**Solutions:**
- Reduce network size
- Close other applications
- Use 64-bit R
- Increase system RAM

---

## Complete Example Script

```r
#!/usr/bin/env Rscript
# complete_comparison_example.R

# ============================================================
# Complete Network Comparison Example
# ============================================================

library(igraph)
library(ggplot2)

setwd("/path/to/persistent_homology")
source("grn_ph_analysis.R")
source("compare_networks.R")

# ------------------------------------------------------------
# 1. Generate/Load Networks
# ------------------------------------------------------------

# Example: Generate 4 different network types
set.seed(42)

networks <- list(
  "Scale_Free" = sample_pa(150, m = 3, directed = FALSE),
  "Random" = sample_gnp(150, p = 0.04),
  "Small_World" = sample_smallworld(1, 150, 4, 0.05),
  "Modular" = {
    # Create modular network
    g1 <- sample_gnp(50, 0.15)
    g2 <- sample_gnp(50, 0.15)
    g3 <- sample_gnp(50, 0.15)
    g <- disjoint_union(list(g1, g2, g3))
    # Add inter-module edges
    g <- add_edges(g, c(1, 51, 1, 101, 51, 101))
    g
  }
)

# Add edge weights
for (i in seq_along(networks)) {
  E(networks[[i]])$weight <- runif(ecount(networks[[i]]), 0.1, 1.0)
}

# ------------------------------------------------------------
# 2. Run Comparison
# ------------------------------------------------------------

cat("Running PH comparison...\n")
comparison <- compare_multiple_networks(
  network_list = networks,
  max_dimension = 1,
  dimensions = c(0, 1)
)

# ------------------------------------------------------------
# 3. Analyze Results
# ------------------------------------------------------------

# Print summary
print(comparison)

# Extract and display similarity matrices
cat("\n=== H1 Similarity Matrix (Exponential) ===\n")
h1_sim <- get_similarity_matrix(
  comparison,
  dimension = 1,
  metric = "bottleneck",
  method = "exponential",
  scale = 0.5
)
print(round(h1_sim, 3))

# ------------------------------------------------------------
# 4. Create Visualizations
# ------------------------------------------------------------

dir.create("results", showWarnings = FALSE)

# Heatmaps
p1 <- plot_distance_heatmap(comparison, dimension = 0, metric = "bottleneck")
ggsave("results/h0_bottleneck_heatmap.png", p1, width = 8, height = 7)

p2 <- plot_distance_heatmap(comparison, dimension = 1, metric = "wasserstein")
ggsave("results/h1_wasserstein_heatmap.png", p2, width = 8, height = 7)

# Betti curves
p3 <- plot_betti_comparison(comparison, dimension = 0)
ggsave("results/h0_betti_curves.png", p3, width = 12, height = 6)

p4 <- plot_betti_comparison(comparison, dimension = 1)
ggsave("results/h1_betti_curves.png", p4, width = 12, height = 6)

# Dendrograms
png("results/h0_dendrogram.png", width = 1200, height = 800, res = 150)
plot_ph_dendrogram(comparison, dimension = 0, metric = "bottleneck")
dev.off()

png("results/h1_dendrogram.png", width = 1200, height = 800, res = 150)
plot_ph_dendrogram(comparison, dimension = 1, metric = "wasserstein")
dev.off()

cat("\nAnalysis complete! Results saved to 'results/' directory.\n")
```

---

## Citation

If you use this package, please cite:

```
GRN Persistent Homology Analysis Package (2025)
https://github.com/your-repo/grn-ph-analysis
```

**References:**
- Masoomy et al. (2021) - Betti curve network comparison
- TDA package documentation
- Persistent Homology theory

---

## Support

For issues, questions, or contributions:
- GitHub: https://github.com/your-repo/grn-ph-analysis
- Email: your-email@example.com

---

**End of Vignette**
