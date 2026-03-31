#!/bin/bash
# Install R packages for the Flow Cytometry project
# Run with: bash install_packages.sh

mkdir -p ~/R/library

Rscript -e '
.libPaths(c("~/R/library", .libPaths()))

# Bioconductor manager
if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager", lib="~/R/library", repos="https://cloud.r-project.org")

# Bioconductor packages (pcalg, gRbase, graph utilities)
BiocManager::install(c("graph", "Rgraphviz", "RBGL", "gRbase", "pcalg"),
                     lib="~/R/library", ask=FALSE, update=FALSE)

# Verify all packages
pkgs <- c("bnlearn", "pcalg", "igraph", "gRbase", "graph", "Rgraphviz",
          "ggplot2", "corrplot", "GGally", "reshape2")
for (p in pkgs) {
  ok <- requireNamespace(p, quietly=TRUE)
  cat(sprintf("  %-12s %s\n", p, ifelse(ok, "OK", "MISSING")))
}
'
