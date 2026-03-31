###############################################################################
# Flow Cytometry Project -- FSM 2025-26
# Research Question: How does interventional data resolve the ambiguities
# of observational structure learning in protein signaling networks?
#
# Dataset: Sachs et al. (2005), Science 308, pp. 523-529
###############################################################################

rm(list = ls(all = TRUE))
.libPaths(c("~/R/library", .libPaths()))

library(bnlearn)
library(pcalg)
library(igraph)
library(gRbase)
library(Rgraphviz)
library(ggplot2)
library(corrplot)
library(reshape2)

# Set working directory to project root
setwd("~/Documents/Universita/STATISTICAL LEARNIN/Esame/Progetto/FSM")
dir.create("output", showWarnings = FALSE)

###############################################################################
# 1. LOAD AND PREPARE DATA
###############################################################################

load("flow_data.RData")

# Protein name mapping (data columns -> biological names)
protein_labels <- c(
  praf = "Raf", pmek = "Mek", plcg = "PLCg", pip2 = "PIP2", pip3 = "PIP3",
  p44.42 = "Erk", pakts473 = "Akt", PKA = "PKA", PKC = "PKC",
  P38 = "p38", pjnk = "Jnk"
)

cat("Full dataset:", nrow(flow), "observations,", ncol(flow), "variables\n")
cat("Treatment distribution:\n")
print(table(flow$treat))

# Split by condition
flow_obs <- flow[flow$treat == 0, -1]  # observational (853 obs)
flow_int <- flow[flow$treat == 1, -1]  # interventional / PKC activated (913 obs)
flow_all <- flow[, -1]                  # combined (1766 obs)

cat("\nObservational:", nrow(flow_obs), "obs")
cat("\nInterventional:", nrow(flow_int), "obs\n")

###############################################################################
# 2. EXPLORATORY DATA ANALYSIS
###############################################################################

# 2a. Summary statistics by condition
cat("\n--- Observational data summary ---\n")
print(summary(flow_obs))
cat("\n--- Interventional data summary ---\n")
print(summary(flow_int))

# 2b. Distribution plots -- density for each protein, by condition
flow_long <- melt(flow, id.vars = "treat", variable.name = "protein", value.name = "abundance")
flow_long$condition <- factor(flow_long$treat, labels = c("Observational", "Interventional"))

p_dist <- ggplot(flow_long, aes(x = abundance, fill = condition)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~protein, scales = "free", ncol = 4) +
  scale_fill_manual(values = c("steelblue", "tomato")) +
  labs(title = "Protein abundance distributions by condition",
       x = "Abundance", y = "Density", fill = "Condition") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")
print(p_dist)
ggsave("output/fig_distributions.pdf", p_dist, width = 10, height = 8)

# 2c. Log-transform assessment
# Most proteins are right-skewed; log-transform improves normality for Gaussian methods
flow_obs_log <- log(flow_obs)
flow_int_log <- log(flow_int)
flow_all_log <- log(flow_all)

# Density after log-transform
flow_log_long <- melt(cbind(treat = flow$treat, log(flow[, -1])),
                      id.vars = "treat", variable.name = "protein", value.name = "log_abundance")
flow_log_long$condition <- factor(flow_log_long$treat, labels = c("Observational", "Interventional"))

p_log_dist <- ggplot(flow_log_long, aes(x = log_abundance, fill = condition)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~protein, scales = "free", ncol = 4) +
  scale_fill_manual(values = c("steelblue", "tomato")) +
  labs(title = "Log-transformed protein abundance distributions",
       x = "Log(Abundance)", y = "Density", fill = "Condition") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")
print(p_log_dist)
ggsave("output/fig_distributions_log.pdf", p_log_dist, width = 10, height = 8)

# 2d. Correlation heatmaps
pdf("output/fig_correlation_heatmaps.pdf", width = 12, height = 5.5)
par(mfrow = c(1, 2))
corrplot(cor(flow_obs_log), method = "color", type = "upper", order = "hclust",
         tl.col = "black", tl.cex = 0.8, addCoef.col = "black", number.cex = 0.6,
         title = "Observational (log)", mar = c(0, 0, 2, 0))
corrplot(cor(flow_int_log), method = "color", type = "upper", order = "hclust",
         tl.col = "black", tl.cex = 0.8, addCoef.col = "black", number.cex = 0.6,
         title = "Interventional (log)", mar = c(0, 0, 2, 0))
dev.off()

# Also print to screen
par(mfrow = c(1, 2))
corrplot(cor(flow_obs_log), method = "color", type = "upper", order = "hclust",
         tl.col = "black", tl.cex = 0.8, addCoef.col = "black", number.cex = 0.6,
         title = "Observational (log)", mar = c(0, 0, 2, 0))
corrplot(cor(flow_int_log), method = "color", type = "upper", order = "hclust",
         tl.col = "black", tl.cex = 0.8, addCoef.col = "black", number.cex = 0.6,
         title = "Interventional (log)", mar = c(0, 0, 2, 0))
par(mfrow = c(1, 1))

###############################################################################
# 3. GROUND TRUTH NETWORK (Sachs et al. 2005, Fig. 3A)
###############################################################################

# 17 known arcs from the consensus signaling network
protein_names <- names(flow_obs)

true_dag <- empty.graph(protein_names)
true_arcs <- matrix(c(
  "plcg",   "PIP3",     # PLCg -> PIP3  (note: but PIP3 col name is "pip3")
  "plcg",   "pip2",     # PLCg -> PIP2
  "pip3",   "pip2",     # PIP3 -> PIP2
  "PKC",    "pmek",     # PKC -> Mek
  "PKC",    "praf",     # PKC -> Raf
  "PKC",    "P38",      # PKC -> p38
  "PKC",    "pjnk",     # PKC -> Jnk
  "PKC",    "PKA",      # PKC -> PKA
  "PKA",    "praf",     # PKA -> Raf
  "PKA",    "pmek",     # PKA -> Mek
  "PKA",    "p44.42",   # PKA -> Erk
  "PKA",    "pakts473", # PKA -> Akt
  "PKA",    "P38",      # PKA -> p38
  "PKA",    "pjnk",     # PKA -> Jnk
  "praf",   "pmek",     # Raf -> Mek
  "pmek",   "p44.42",   # Mek -> Erk
  "p44.42", "pakts473"  # Erk -> Akt
), ncol = 2, byrow = TRUE, dimnames = list(NULL, c("from", "to")))

# Fix: PIP3 column is actually "pip3" not "PIP3"
true_arcs[true_arcs == "PIP3"] <- "pip3"

arcs(true_dag) <- true_arcs

cat("\nGround truth network: ", narcs(true_dag), "arcs\n")
cat("Arcs:\n")
print(true_arcs)

# Plot ground truth
pdf("output/fig_ground_truth.pdf", width = 8, height = 6)
graphviz.plot(true_dag, main = "Ground Truth Network (Sachs et al. 2005)",
              shape = "ellipse",
              highlight = list(nodes = c("PKC", "PKA"), fill = "tomato"))
dev.off()
graphviz.plot(true_dag, main = "Ground Truth Network (Sachs et al. 2005)",
              shape = "ellipse",
              highlight = list(nodes = c("PKC", "PKA"), fill = "tomato"))

###############################################################################
# 4. STRUCTURE LEARNING -- OBSERVATIONAL DATA
###############################################################################

# Using log-transformed data for Gaussian methods
cat("\n=== Structure Learning: Observational Data (n=853) ===\n")

# 4a. PC Algorithm (constraint-based) -- pcalg
# Returns a CPDAG: some edges may remain undirected (ambiguous)
suffStat_obs <- list(C = cor(flow_obs_log), n = nrow(flow_obs_log))
pc_obs <- pc(suffStat_obs, indepTest = gaussCItest,
             alpha = 0.01,
             labels = protein_names)

cat("\nPC Algorithm (obs) -- edges found:", numEdges(pc_obs@graph), "\n")

pdf("output/fig_pc_obs.pdf", width = 8, height = 6)
plot(pc_obs, main = "PC Algorithm -- Observational Data (alpha=0.01)")
dev.off()
plot(pc_obs, main = "PC Algorithm -- Observational Data (alpha=0.01)")

# 4b. Hill-Climbing (score-based) -- bnlearn
# Returns a fully directed DAG
hc_obs <- hc(flow_obs_log, score = "bic-g")
cat("\nHill-Climbing (obs) -- arcs found:", narcs(hc_obs), "\n")

pdf("output/fig_hc_obs.pdf", width = 8, height = 6)
graphviz.plot(hc_obs, main = "Hill-Climbing (BIC-g) -- Observational Data",
              shape = "ellipse")
dev.off()
graphviz.plot(hc_obs, main = "Hill-Climbing (BIC-g) -- Observational Data",
              shape = "ellipse")

# 4c. Tabu Search (score-based) -- bnlearn
tabu_obs <- tabu(flow_obs_log, score = "bic-g")
cat("Tabu Search (obs) -- arcs found:", narcs(tabu_obs), "\n")

# 4d. Compare with ground truth
cat("\n--- Comparison with Ground Truth (Observational) ---\n")
cat("\nHill-Climbing vs Ground Truth:\n")
print(bnlearn::compare(true_dag, hc_obs))

cat("\nTabu Search vs Ground Truth:\n")
print(bnlearn::compare(true_dag, tabu_obs))

# For PC algorithm, convert to bnlearn format for comparison
# Extract adjacency from pcalg result
pc_obs_amat <- as(pc_obs, "amat")

###############################################################################
# 5. STRUCTURE LEARNING -- INTERVENTIONAL DATA
###############################################################################

cat("\n=== Structure Learning: Interventional Data (n=913, PKC activated) ===\n")

# 5a. PC Algorithm
suffStat_int <- list(C = cor(flow_int_log), n = nrow(flow_int_log))
pc_int <- pc(suffStat_int, indepTest = gaussCItest,
             alpha = 0.01,
             labels = protein_names)

cat("\nPC Algorithm (int) -- edges found:", numEdges(pc_int@graph), "\n")

pdf("output/fig_pc_int.pdf", width = 8, height = 6)
plot(pc_int, main = "PC Algorithm -- Interventional Data (alpha=0.01)")
dev.off()
plot(pc_int, main = "PC Algorithm -- Interventional Data (alpha=0.01)")

# 5b. Hill-Climbing
hc_int <- hc(flow_int_log, score = "bic-g")
cat("\nHill-Climbing (int) -- arcs found:", narcs(hc_int), "\n")

pdf("output/fig_hc_int.pdf", width = 8, height = 6)
graphviz.plot(hc_int, main = "Hill-Climbing (BIC-g) -- Interventional Data",
              shape = "ellipse")
dev.off()
graphviz.plot(hc_int, main = "Hill-Climbing (BIC-g) -- Interventional Data",
              shape = "ellipse")

# 5c. Tabu Search
tabu_int <- tabu(flow_int_log, score = "bic-g")

# 5d. Compare with ground truth
cat("\n--- Comparison with Ground Truth (Interventional) ---\n")
cat("\nHill-Climbing vs Ground Truth:\n")
print(bnlearn::compare(true_dag, hc_int))

cat("\nTabu Search vs Ground Truth:\n")
print(bnlearn::compare(true_dag, tabu_int))

###############################################################################
# 6. STRUCTURE LEARNING -- COMBINED DATA
###############################################################################

cat("\n=== Structure Learning: Combined Data (n=1766) ===\n")

suffStat_all <- list(C = cor(flow_all_log), n = nrow(flow_all_log))
pc_all <- pc(suffStat_all, indepTest = gaussCItest,
             alpha = 0.01,
             labels = protein_names)

hc_all <- hc(flow_all_log, score = "bic-g")
tabu_all <- tabu(flow_all_log, score = "bic-g")

cat("\nHill-Climbing (combined) vs Ground Truth:\n")
print(bnlearn::compare(true_dag, hc_all))

###############################################################################
# 7. AMBIGUITY RESOLUTION ANALYSIS
###############################################################################

cat("\n=== Ambiguity Resolution: Obs vs Int CPDAGs ===\n")

# Convert PC results to adjacency matrices
amat_obs <- as(pc_obs, "amat")
amat_int <- as(pc_int, "amat")

# In a CPDAG adjacency matrix:
# - Directed edge i->j: amat[i,j]=0, amat[j,i]=1
# - Undirected edge i-j: amat[i,j]=1, amat[j,i]=1

# Count undirected edges in observational CPDAG
n_vars <- ncol(amat_obs)
undirected_obs <- matrix(FALSE, n_vars, n_vars, dimnames = dimnames(amat_obs))
directed_obs <- matrix(FALSE, n_vars, n_vars, dimnames = dimnames(amat_obs))

for (i in 1:n_vars) {
  for (j in (1:n_vars)[-i]) {
    if (amat_obs[i, j] == 1 && amat_obs[j, i] == 1) {
      undirected_obs[i, j] <- TRUE  # undirected edge i-j
    } else if (amat_obs[i, j] == 0 && amat_obs[j, i] == 1) {
      directed_obs[j, i] <- TRUE    # directed edge j->i
    }
  }
}

# Count (each undirected edge counted twice in matrix, so divide by 2)
n_undirected_obs <- sum(undirected_obs) / 2
n_directed_obs <- sum(directed_obs)
cat("\nObservational CPDAG:")
cat("\n  Directed edges:", n_directed_obs)
cat("\n  Undirected edges:", n_undirected_obs, "\n")

# Same for interventional
undirected_int <- matrix(FALSE, n_vars, n_vars, dimnames = dimnames(amat_int))
directed_int <- matrix(FALSE, n_vars, n_vars, dimnames = dimnames(amat_int))

for (i in 1:n_vars) {
  for (j in (1:n_vars)[-i]) {
    if (amat_int[i, j] == 1 && amat_int[j, i] == 1) {
      undirected_int[i, j] <- TRUE
    } else if (amat_int[i, j] == 0 && amat_int[j, i] == 1) {
      directed_int[j, i] <- TRUE
    }
  }
}

n_undirected_int <- sum(undirected_int) / 2
n_directed_int <- sum(directed_int)
cat("\nInterventional CPDAG:")
cat("\n  Directed edges:", n_directed_int)
cat("\n  Undirected edges:", n_undirected_int, "\n")

# Identify which undirected edges in obs became directed in int
cat("\n--- Edges that were undirected in obs CPDAG ---\n")
for (i in 1:(n_vars - 1)) {
  for (j in (i + 1):n_vars) {
    if (undirected_obs[i, j]) {
      node_i <- protein_names[i]
      node_j <- protein_names[j]
      # Check status in interventional CPDAG
      if (amat_int[i, j] == 0 && amat_int[j, i] == 1) {
        cat(sprintf("  %s - %s  =>  %s -> %s (RESOLVED)\n", node_i, node_j, node_j, node_i))
      } else if (amat_int[j, i] == 0 && amat_int[i, j] == 1) {
        cat(sprintf("  %s - %s  =>  %s -> %s (RESOLVED)\n", node_i, node_j, node_i, node_j))
      } else if (amat_int[i, j] == 1 && amat_int[j, i] == 1) {
        cat(sprintf("  %s - %s  =>  %s - %s (STILL UNDIRECTED)\n", node_i, node_j, node_i, node_j))
      } else {
        cat(sprintf("  %s - %s  =>  ABSENT in int CPDAG\n", node_i, node_j))
      }
    }
  }
}

###############################################################################
# 8. SENSITIVITY ANALYSIS -- varying alpha in PC algorithm
###############################################################################

cat("\n=== Sensitivity Analysis: PC algorithm alpha values ===\n")

alphas <- c(0.001, 0.005, 0.01, 0.05, 0.1)
results <- data.frame(alpha = alphas,
                      edges_obs = NA, edges_int = NA,
                      undirected_obs = NA, undirected_int = NA)

for (k in seq_along(alphas)) {
  a <- alphas[k]

  pc_o <- pc(suffStat_obs, indepTest = gaussCItest,
             alpha = a, labels = protein_names)
  pc_i <- pc(suffStat_int, indepTest = gaussCItest,
             alpha = a, labels = protein_names)

  am_o <- as(pc_o, "amat")
  am_i <- as(pc_i, "amat")

  results$edges_obs[k] <- numEdges(pc_o@graph)
  results$edges_int[k] <- numEdges(pc_i@graph)

  # Count undirected
  n_und_o <- 0
  n_und_i <- 0
  for (i in 1:(n_vars - 1)) {
    for (j in (i + 1):n_vars) {
      if (am_o[i, j] == 1 && am_o[j, i] == 1) n_und_o <- n_und_o + 1
      if (am_i[i, j] == 1 && am_i[j, i] == 1) n_und_i <- n_und_i + 1
    }
  }
  results$undirected_obs[k] <- n_und_o
  results$undirected_int[k] <- n_und_i
}

cat("\n")
print(results)

###############################################################################
# 9. SUMMARY COMPARISON TABLE
###############################################################################

cat("\n=== Summary: All Methods vs Ground Truth ===\n\n")

methods <- list(
  "HC (obs)" = hc_obs, "HC (int)" = hc_int, "HC (combined)" = hc_all,
  "Tabu (obs)" = tabu_obs, "Tabu (int)" = tabu_int, "Tabu (combined)" = tabu_all
)

summary_table <- data.frame(
  Method = names(methods),
  Arcs = NA, TP = NA, FP = NA, FN = NA,
  Precision = NA, Recall = NA
)

for (i in seq_along(methods)) {
  comp <- bnlearn::compare(true_dag, methods[[i]])
  tp <- comp$tp
  fp <- comp$fp
  fn <- comp$fn
  summary_table$Arcs[i] <- narcs(methods[[i]])
  summary_table$TP[i] <- tp
  summary_table$FP[i] <- fp
  summary_table$FN[i] <- fn
  summary_table$Precision[i] <- round(tp / max(tp + fp, 1), 3)
  summary_table$Recall[i] <- round(tp / max(tp + fn, 1), 3)
}

print(summary_table)

cat("\n=== Analysis complete ===\n")
