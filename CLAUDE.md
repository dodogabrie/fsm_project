# FSM Project — Statistical Learning Exam 2025-26

## Overview

This is a university exam project for a **Statistical Learning** course (FSM 2025-26). The topic is **graphical models and causal inference** implemented in R. The project revolves around three case studies that exercise different facets of graphical modelling: causal inference from experimental data, undirected/Gaussian graphical models on continuous data, and Bayesian network structure learning from observational + interventional biological data.

## Case Studies

### 1. Black Politicians (Causal Inference / Matching)

- **Source**: Broockman (2013), "Black politicians are more intrinsically motivated to advance blacks' interests", *American Journal of Political Science* 57(3), pp. 521-536.
- **Dataset**: `black_politicians` from the R package `causaldata` (5593 rows, 14 variables).
- **Design**: Field experiment where fictional emails purportedly from Black constituents were sent to US legislators. The treatment is whether the email is from "out-of-district" (no extrinsic incentive to reply). The hypothesis: Black legislators show a smaller drop in response rate for out-of-district emails than non-Black legislators, evidencing intrinsic motivation.
- **Key variables**: `leg_black` (legislator is Black), `treat_out` (out-of-district treatment), `responded` (outcome), plus district-level covariates (population, income, racial composition, urbanisation, party, chamber).
- **Methods expected**: Matching, difference-in-differences, or related causal inference techniques.
- **R package**: `causaldata` (v0.1.4) — a collection of datasets for causal inference textbooks (Huntington-Klein's *The Effect*, Cunningham's *Causal Inference: The Mixtape*, Hernan & Robins' *Causal Inference: What If*).

### 2. Wine (Gaussian Graphical Models)

- **Source**: UCI ML Repository Wine dataset; also used in Hojsgaard et al. (2012), *Graphical Models with R*.
- **Dataset**: `wine` from the R package `gRbase` (178 observations, 14 variables: 1 discrete grape variety + 13 continuous chemical constituents).
- **Design**: Chemical analysis of wines from three Italian grape cultivars grown in the same region. All continuous variables measure chemical properties (alcohol, malic acid, ash, alcalinity, magnesium, phenols, flavanoids, etc.).
- **Methods expected**: Undirected Gaussian Graphical Models (GGMs), concentration/partial correlation matrices, model selection (stepwise, lasso/glasso, thresholding), possibly mixed interaction models. The book covers the PC algorithm, decomposition of UGGMs, and Markov equivalence — all relevant here.
- **R packages**: `gRbase`, and likely `gRim` (for model fitting/selection), `graph`, `Rgraphviz`, `igraph` for graph manipulation and visualisation.

### 3. Flow Cytometry (Bayesian Network Structure Learning)

- **Source**: Sachs et al. (2005), "Causal Protein-Signaling Networks Derived from Multiparameter Single-Cell Data", *Science* 308, pp. 523-529. This is a landmark paper in computational biology / causal discovery.
- **Dataset**: `flow_data.RData` containing a data frame `flow` with 1766 observations (853 observational + 913 interventional) on 12 variables: `treat` (0 = observational, 1 = PKC activated) + 11 phosphorylated proteins/phospholipids.
- **The 11 biochemical agents measured**:
  - Phosphoproteins: Raf (S259), Erk1/2 (T202/Y204), p38 (T180/Y182), Jnk (T183/Y185), AKT (S473), Mek1/2 (S217/S221)
  - PKA substrates (via motif-specific antibody)
  - PKC (multiple isoforms at C-terminal residue)
  - PLC-gamma (Y783), PIP2, PIP3
- **Design**: Flow cytometry simultaneously measures multiple signaling molecules in individual human primary T cells. The observational condition has no specific perturbation; the interventional condition activates PKC. The original paper used 9 perturbation conditions to learn a Bayesian network with 17 high-confidence causal arcs. For this project, we work with 2 conditions (observational vs. PKC intervention).
- **Known ground-truth network**: The Sachs et al. paper recovered 15/17 expected arcs and discovered novel connections, validated experimentally via siRNA. Key pathways: PKA->Raf->Mek->Erk, PKC->Mek (indirect via Raf), PLC-gamma->PIP2->PIP3, Erk->AKT.
- **Methods expected**: Bayesian network structure learning (score-based and/or constraint-based), possibly using `bnlearn` or `pcalg` packages. Comparison of structure learned from observational vs. interventional data. The interventional data allows stronger causal claims (directionality).
- **R packages**: Likely `bnlearn`, `pcalg`, `gRain`, or methods from the textbook (Ch. 3: Bayesian Networks, Ch. 4.5-4.6: Directed GGMs, PC algorithm).

## Reference Materials

| File | Description |
|------|-------------|
| `FSM25-26.R` | Starter R script provided by the instructor. Loads the three datasets, no analysis yet. |
| `Sachs et al. 2005.pdf` | The original Science paper on causal protein-signaling networks via Bayesian networks + flow cytometry. |
| `Graphical-Models-with-R.pdf` | Textbook by Hojsgaard, Edwards & Lauritzen (Springer, 2012). Covers: Ch.1 Graphs & conditional independence, Ch.2 Log-linear models, Ch.3 Bayesian networks, Ch.4 Gaussian graphical models (UGGMs, DGGMs, PC algorithm), Ch.5 Mixed interaction models, Ch.6 Complex stochastic systems (MCMC), Ch.7 High-dimensional modelling. |
| `causaldata.pdf` | Documentation for the `causaldata` R package (v0.1.4). |
| `Martin et al. 2007.html` | Paper: "Novel aspects of PPAR-alpha-mediated regulation of lipid and xenobiotic metabolism revealed through a nutrigenomic study" (Hepatology, 2007). Likely supplementary reading on biological network analysis or an additional case study. |
| `flow_data.RData` | Binary R data file containing the `flow` data frame for case study 3. |

## Key R Packages

- **`causaldata`**: Datasets for causal inference (case study 1)
- **`gRbase`**: Core graphical models infrastructure — graph creation (`ug()`, `dag()`), representations, algorithms
- **`gRim`**: Graphical interaction models — model fitting, selection, stepwise procedures
- **`graph` / `Rgraphviz` / `igraph`**: Graph data structures and visualisation
- **`bnlearn`** (likely needed): Bayesian network structure learning algorithms (hill-climbing, tabu, PC, GS, etc.)
- **`pcalg`** (likely needed): PC algorithm and causal inference from observational/interventional data

## Language

All analysis is in **R**. The project directory does not use any build system or package manager beyond standard R `require()`/`library()` calls.
