\name{ComputeLineageWeightsLocalBranchResidual}
\alias{ComputeLineageWeightsLocalBranchResidual}
\alias{ComputeIntermediateLineagePriming}
\title{Lineage membership near a branch}
\description{ComputeLineageWeightsLocalBranchResidual projects a cell's displacement from its state centre onto the outgoing branches. ComputeIntermediateLineagePriming updates membership for states on a single path before the terminal state.}
\usage{
ComputeLineageWeightsLocalBranchResidual(embedding, cluster_labels,
  lineage_paths, priming = FALSE)

ComputeIntermediateLineagePriming(embedding, cluster_labels, lineage_paths,
  lineage_weights)
}
\arguments{
  \item{embedding}{Numeric matrix with one row per cell.}
  \item{cluster_labels}{State identifier for each cell, in embedding order.}
  \item{lineage_paths}{List of ordered cluster paths from root to terminal state.}
  \item{priming}{Use continuous fork-centered weights for fate tendency.}
  \item{lineage_weights}{Cell-by-lineage weights, with columns in path order.}
}
\value{A matrix with one row per cell and one column per lineage.}
