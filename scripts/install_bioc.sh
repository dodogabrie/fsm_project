#!/bin/bash
# Install missing Bioconductor packages (pcalg, Rgraphviz)
# Run with: bash install_bioc.sh

mkdir -p ~/R/library

Rscript -e '
.libPaths(c("~/R/library", .libPaths()))

if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager", lib="~/R/library", repos="https://cloud.r-project.org")

# Install one at a time to isolate failures
pkgs <- c("BiocGenerics", "graph", "Rgraphviz", "RBGL", "gRbase", "pcalg")
for (p in pkgs) {
  if (!requireNamespace(p, quietly=TRUE)) {
    cat(sprintf("\n>>> Installing %s...\n", p))
    BiocManager::install(p, lib="~/R/library", ask=FALSE, update=FALSE)
  } else {
    cat(sprintf(">>> %s already installed\n", p))
  }
}

# Verify
cat("\n--- Verification ---\n")
for (p in c("pcalg", "Rgraphviz", "gRbase", "graph")) {
  cat(sprintf("  %-12s %s\n", p, ifelse(requireNamespace(p, quietly=TRUE), "OK", "MISSING")))
}
'
