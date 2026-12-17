# LineaLinkR

LineaLinkR compares ligand–receptor activity between related cell populations in an RNA-state tree. It selects a reference branch from shared transcriptional changes, estimates paired effects within samples, and aligns the comparisons across state resolutions.

## Installation

Source builds require R 4.2 or later, a C++17 compiler, and Rust with Cargo 1.80 or later. On Windows, use the Rtools version for your R installation and the `x86_64-pc-windows-gnu` Rust toolchain. Both `cargo` and `rustc` must be on `PATH`.

```r
install.packages("remotes")
remotes::install_github(
  "aeqby770/manuscript-materials",
  subdir = "source/LineaLinkR",
  upgrade = "never"
)
```

To install a local source archive with dependencies already installed, use `R CMD INSTALL <path-to-archive>`.

## Build a state tree

Supply one row per cell and a sparse graph in the same cell order. For a ligand–receptor analysis, omit the tested ligand and receptor genes when constructing the embedding and graph. Retain their expression for scoring.

```r
library(LineaLinkR)

embedding <- rbind(
  c(0.0, 0.0), c(0.4, 0.0), c(0.9, 0.0), c(1.4, 0.6),
  c(1.8, 1.0), c(1.4, -0.6), c(1.8, -1.0), c(2.2, -1.2)
)
knn_conn <- Matrix::sparseMatrix(
  i = c(1, 2, 3, 4, 3, 6, 7),
  j = c(2, 3, 4, 5, 6, 7, 8),
  x = 1, dims = c(8, 8), symmetric = TRUE
)
states <- RefineStateGraph(
  embedding, knn_conn, start_cell = 1L,
  k = 4L, n_neighbors = 3L, seed = 12345L,
  project_root = FALSE
)
data.frame(cell = seq_len(nrow(embedding)), state = states$labels)
states$lineage_paths
states$lineage_weights
```

## Select a reference branch

Each row below records a daughter population's change from its parent across three genes outside the ligand–receptor set. The first two populations respond in the same direction.

```r
changes <- rbind(
  focal = c(1.0, -0.5, 0.2),
  sister = c(0.9, -0.4, 0.1),
  other = c(-0.3, 0.2, 0.7)
)
similarity <- SisterSimilarity(changes, child_n = c(50, 48, 52), parent_n = 80)
colnames(similarity) <- rownames(changes)
similarity[1, -1]
```

The higher off-diagonal score identifies the closer reference. Use the original gene-by-cell expression matrix and biological sample identifiers for the paired ligand–receptor analysis.

## Function guide

| Task | Functions |
| --- | --- |
| Estimate an RNA origin and construct a state tree | `SharedRNAOrigin()`, `RefineStateGraph()` |
| Compare daughters within samples | `SisterSimilarity()`, `ComputeForkContrastsEvent()` |
| Rank paired effects and estimate the focal peak | `SummarizeForkDynamics()`, `ScoreReceiverEffects()`, `LocateBranchPulse()` |
| Match both branches across resolutions | `ChooseReceiverScale()`, `MatchReceiverContrast()`, `ConsensusForkEvidence()` |
| Account for the number of receptor and branch comparisons | `RankLROpportunities()`, `RankSupportedLigands()` |
| Estimate source contributions and descendant composition | `ComputeSourceRemovalLR()`, `PredictLineageComposition()` |

For argument definitions and return values, run `help(package = "LineaLinkR")` or `?ConsensusForkEvidence`.

## License

MIT. See [LICENSE](LICENSE).
