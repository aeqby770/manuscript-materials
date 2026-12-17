\name{ConsensusForkEvidence}
\alias{ConsensusForkEvidence}
\alias{ChooseReceiverScale}
\alias{RankSupportedLigands}
\alias{BalanceLineageComposition}
\alias{AdaptiveLineageComposition}
\alias{ReceiverFeatureRoles}
\title{Align receiver contrasts across state resolutions and reserve response genes}
\usage{
ChooseReceiverScale(fits, resolutions, observations = NULL, min_cells = 5L)
ConsensusForkEvidence(fits, resolutions, reference = NULL,
  aggregation = c("transport", "equal", "individual"))
RankSupportedLigands(effect, ligand, receptor, child, sister, segment,
  context = NULL)
BalanceLineageComposition(probability, reference_outcomes, time,
  tolerance = 1e-9, max_iter = 1000L)
AdaptiveLineageComposition(probability, reference_outcomes, time,
  effective_neighbors, reference_prior = NULL, tolerance=1e-9, max_iter=1000L)
ReceiverFeatureRoles(genes, lr_genes, response_genes)
}
\arguments{
 \item{fits}{Fitted trees on the same named cells, with cells, celltypes, event_lineage_clusters, pair_gene_map and fork_contrasts.}
 \item{resolutions}{Distinct positive state counts, one per fit.}
 \item{observations,min_cells}{Optional named observation groups and minimum cells per side. For a contemporaneous level query, count dates with at least two supported child subtrees in any order and prefer trees covering the largest number of dates before comparing cell overlaps.}
 \item{reference}{Resolution on which events are reported. If omitted use the partition with greatest two-way segment correspondence.}
 \item{aggregation}{Use overlap-weighted, equally weighted, or single-resolution scores.}
 \item{effect,ligand,receptor}{Signed event scores and matched ligand and receptor identifiers.}
 \item{child,sister}{Ordered segment identifiers for the comparison.}
 \item{segment}{Segment assigned to each contributing cell.}
 \item{context}{Strata of the ranking panels.}
 \item{probability}{Cell by fate probabilities.}
 \item{reference_outcomes}{Terminal cell by fate indicators or probabilities.}
 \item{effective_neighbors,reference_prior}{Effective sample size for each local estimate and optional prior probabilities from RNA lineage memberships.}
 \item{time}{One observation group per query cell.}
 \item{tolerance,max_iter}{Convergence tolerance on group proportions and iteration limit.}
 \item{genes,lr_genes,response_genes}{Gene symbols of observed, signaling and prespecified response features.}
}
\description{The carrier maximizes the average harmonic mean of forward and reverse branch correspondence. Each other tree contributes the score of the best cell match in the same receiver context, weighted by the smaller of the two segment Jaccard indices. The signed contrast at the carrier is retained separately. RankSupportedLigands uses the effective rank of the standardized comparison design to account for shared segments. BalanceLineageComposition projects local probabilities onto the smoothed terminal marginal distribution within each time group. ReceiverFeatureRoles separates graph, molecular and reserved outcome features.}
\value{ChooseReceiverScale returns the carrier resolution and pairwise agreement. ConsensusForkEvidence returns the reference resolution, event rows, cell-set mappings and support. RankSupportedLigands returns adjusted priorities and effective opportunity counts. BalanceLineageComposition returns a cell by fate probability matrix. AdaptiveLineageComposition returns the regularized prediction matrix and time-specific effective outcome counts, shrinkage and projection status. ReceiverFeatureRoles returns the feature mask, assigning overlaps to communication only.}
