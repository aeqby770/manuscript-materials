\name{BuildRootRNAFeatures}
\alias{BuildRootRNAFeatures}
\alias{BuildLineageProgramBasis}
\title{RNA features for the root and lineage programmes}
\description{BuildRootRNAFeatures extracts expression components from the root population. BuildLineageProgramBasis uses state and time information to describe programme changes along the fitted paths.}
\usage{
BuildRootRNAFeatures(counts, root_cells, initial, n_components = 30L,
  expression_scale = 1e4)

BuildLineageProgramBasis(counts, cluster_labels, pseudotime, lineage_paths,
  embedding, exclude_genes = character(), expression_scale = 1e4,
  activity_genes = NULL, reference_basis = NULL)
}
\arguments{
  \item{counts}{Gene-by-cell count matrix.}
  \item{root_cells}{Indices of cells at the inferred origin.}
  \item{initial}{Initial cell coordinate used to orient the root decomposition.}
  \item{n_components}{Number of components requested.}
  \item{expression_scale}{Library size used before log normalization.}
  \item{cluster_labels}{State identifier for each cell, in embedding order.}
  \item{pseudotime}{Numeric RNA coordinate for each cell.}
  \item{lineage_paths}{List of ordered cluster paths from root to terminal state.}
  \item{embedding}{Numeric matrix with one row per cell.}
  \item{exclude_genes}{Genes omitted from the programme basis.}
  \item{activity_genes}{Optional genes defining the activity component.}
  \item{reference_basis}{Optional reference for projecting expression.}
}
\value{A list with the expression basis and its fitted features or state profiles.}
