\name{RefineLineageProgramTopologyFromCounts}
\alias{RefineLineageProgramTopologyFromCounts}
\alias{ResolveLineageRNAIdentities}
\title{Map terminal RNA identities from counts}
\description{ResolveLineageRNAIdentities associates terminal states with reference RNA profiles. RefineLineageProgramTopologyFromCounts constructs programme profiles from counts and fits the lineage topology.}
\usage{
RefineLineageProgramTopologyFromCounts(counts, cluster_labels, pseudotime,
  lineage_paths, lineage_weights, embedding, exclude_genes = character(),
  expression_scale = 1e4, sigma = 1, count_identity = FALSE, knn_conn = NULL,
  activity_genes = NULL, reference_basis = NULL, coarse_labels = NULL)

ResolveLineageRNAIdentities(counts, cluster_labels, terminal_states,
  knn_conn, prediction, template_counts = NULL, aggregate_pseudocount = 0.5,
  template_membership = NULL, program_profiles = NULL, lineage_paths = NULL)
}
\arguments{
  \item{counts}{Gene-by-cell count matrix.}
  \item{cluster_labels}{State identifier for each cell, in embedding order.}
  \item{pseudotime}{Numeric RNA coordinate for each cell.}
  \item{lineage_paths}{List of ordered cluster paths from root to terminal state.}
  \item{lineage_weights}{Cell-by-lineage weights, with columns in path order.}
  \item{embedding}{Numeric matrix with one row per cell.}
  \item{exclude_genes}{Genes omitted from the programme basis.}
  \item{expression_scale}{Library size used before log normalization.}
  \item{sigma}{Positive bandwidth for lineage weighting.}
  \item{count_identity}{Use count-based RNA identities during refinement.}
  \item{knn_conn}{Cell-by-cell sparse adjacency matrix.}
  \item{activity_genes}{Optional genes defining the activity component.}
  \item{reference_basis}{Optional reference for projecting expression.}
  \item{coarse_labels}{Lower-resolution state assignment of each cell.}
  \item{terminal_states}{Identifiers of the terminal states.}
  \item{prediction}{Current lineage assignments aligned to the cells.}
  \item{template_counts}{Reference counts for assigning terminal identities.}
  \item{aggregate_pseudocount}{Offset for aggregated expression profiles.}
  \item{template_membership}{Membership of observations in reference populations.}
  \item{program_profiles}{Profiles describing the transcriptional programmes of the states.}
}
\value{Identity assignment returns a mapping, predictions and RNA affinities. The topology fit returns lineage paths and their membership estimates.}
