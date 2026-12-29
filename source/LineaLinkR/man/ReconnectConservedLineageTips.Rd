\name{ReconnectConservedLineageTips}
\alias{ReconnectConservedLineageTips}
\alias{RecoverPersistentLineageIdentity}
\alias{ResolvePersistentLineageMembership}
\alias{RefineLineageProgramTopology}
\title{Persistent programme identity across lineage tips}
\description{ReconnectConservedLineageTips identifies continuations across tips. RecoverPersistentLineageIdentity follows conserved profiles through candidate ancestors. ResolvePersistentLineageMembership assigns cells to the resulting programmes. RefineLineageProgramTopology combines these steps.}
\usage{
ReconnectConservedLineageTips(program_profiles, induced_program,
  cluster_labels, pseudotime, lineage_paths, lineage_weights,
  direction = "forward", prediction = max.col(lineage_weights,
  ties.method = "first"), identity_terminals = integer())

RecoverPersistentLineageIdentity(program_profiles, cluster_labels,
  pseudotime, lineage_paths, lineage_weights, embedding, ancestor_candidates,
  sigma = 1, prediction = max.col(lineage_weights, ties.method = "first"))

ResolvePersistentLineageMembership(program_profiles, cluster_labels,
  pseudotime, lineage_paths, lineage_weights,
  prediction = max.col(lineage_weights, ties.method = "first"),
  cell_counts = NULL)

RefineLineageProgramTopology(program_profiles, induced_program,
  cluster_labels, pseudotime, lineage_paths, lineage_weights, embedding,
  ancestor_candidates, cell_counts = NULL, sigma = 1,
  prediction = max.col(lineage_weights, ties.method = "first"),
  knn_conn = NULL)
}
\arguments{
  \item{program_profiles}{Profiles describing the transcriptional programmes of the states.}
  \item{induced_program}{Programme changes associated with the inferred lineage.}
  \item{cluster_labels}{State identifier for each cell, in embedding order.}
  \item{pseudotime}{Numeric RNA coordinate for each cell.}
  \item{lineage_paths}{List of ordered cluster paths from root to terminal state.}
  \item{lineage_weights}{Cell-by-lineage weights, with columns in path order.}
  \item{direction}{Rule for handling the direction of a possible reconnection.}
  \item{prediction}{Current lineage assignments aligned to the cells.}
  \item{identity_terminals}{Terminal states with assigned programme identities.}
  \item{embedding}{Numeric matrix with one row per cell.}
  \item{ancestor_candidates}{Candidate ancestral states for each continuation.}
  \item{sigma}{Positive bandwidth for lineage weighting.}
  \item{cell_counts}{Optional cell counts by state.}
  \item{knn_conn}{Cell-by-cell sparse adjacency matrix.}
}
\value{A list of lineage assignments, weights and the supporting programme or topology summaries.}
