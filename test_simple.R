# Simple test to understand TDA output structure
library(igraph)
library(TDA)

set.seed(42)

# Create small test network
g <- sample_pa(50, m = 2, directed = FALSE)
D <- distances(g, mode = "all")
D[is.infinite(D)] <- max(D[!is.infinite(D)]) * 2

# Compute PH
pd <- ripsDiag(
  X = D,
  maxdimension = 1,
  maxscale = max(D),
  library = "GUDHI",
  printProgress = FALSE,
  dist = "arbitrary"
)

# Inspect structure
cat("Class of pd:\n")
print(class(pd))
cat("\nNames of pd:\n")
print(names(pd))
cat("\nClass of pd$diagram:\n")
print(class(pd$diagram))
cat("\nDimensions of pd$diagram:\n")
print(dim(pd$diagram))
cat("\nColumn names of pd$diagram:\n")
print(colnames(pd$diagram))
cat("\nFirst few rows:\n")
print(head(pd$diagram))
