\name{LocateForkBinsOnGrid}
\alias{LocateForkBinsOnGrid}
\alias{ComputeMergedIntervalForkContrasts}
\alias{ComputeCommonBinBounds}
\title{Shared time bins and contrasts around a fork}
\description{ComputeCommonBinBounds builds a grid shared by the paths. LocateForkBinsOnGrid places each split on that grid. ComputeMergedIntervalForkContrasts pools adjacent intervals when the original windows give too little support for a paired comparison.}
\usage{
LocateForkBinsOnGrid(sibling_map, cluster_labels, pseudotime, bin_bounds)

ComputeMergedIntervalForkContrasts( temporal_scores, bif_df, sibling_map,
  expr, celltypes, lr_db, pseudotime, lineage_weights, fork_bins,
  window_bins = 2L, min_n_eff = 5.0, min_pct = 0.05, activity_floor = 1e-4,
  hill_scale = NULL, sample_col = NULL)

ComputeCommonBinBounds(pseudotime, lineage_weights, n_bins = 12L)
}
\arguments{
  \item{sibling_map}{Focal paths, their siblings and the parent state, as returned by BuildSiblingContrastMap.}
  \item{cluster_labels}{State identifier for each cell, in embedding order.}
  \item{pseudotime}{Numeric RNA coordinate for each cell.}
  \item{bin_bounds}{Common bin edges used to calculate temporal scores.}
  \item{temporal_scores}{Binned ligand-receptor scores on a common grid.}
  \item{bif_df}{Bifurcation bin estimates from FindBifurcationBins.}
  \item{expr}{Gene-by-cell expression matrix with gene identifiers on rows.}
  \item{celltypes}{Sender and receiver cell-type labels in column order.}
  \item{lr_db}{Ligand and receptor subunit row indices for the expression matrix.}
  \item{lineage_weights}{Cell-by-lineage weights, with columns in path order.}
  \item{fork_bins}{Location of each split on its temporal grid.}
  \item{window_bins}{Number of neighboring bins in the local window.}
  \item{min_n_eff}{Minimum effective cell count for a weighted population.}
  \item{min_pct}{Minimum fraction of expressing cells.}
  \item{activity_floor}{Minimum activity used to assess support.}
  \item{hill_scale}{Saturation scale for ligand-receptor activity.}
  \item{sample_col}{Name of the biological sample column, if supplied.}
  \item{n_bins}{Number of temporal bins.}
}
\value{The boundary vector runs from zero to one. The two fork functions return data frames of fork locations and local contrasts, respectively. The latter records which intervals could be estimated.}
\examples{
t <- seq(0, 1, length.out = 30)
w <- cbind(1 - t, t)
ComputeCommonBinBounds(t, w, n_bins = 4L)
}
