\name{RefinePersistentLineageStatesFromCounts}
\alias{RefinePersistentLineageStatesFromCounts}
\alias{SelectPersistentLineageRefinements}
\alias{AllocateRefinedLineageWeights}
\alias{ResolveLineageRefinementByCondition}
\title{Resolve finer states across experimental conditions}
\description{SelectPersistentLineageRefinements compares candidate splits with a coarse tree. AllocateRefinedLineageWeights distributes membership among compatible paths. ResolveLineageRefinementByCondition summarizes which branches have support within each condition. RefinePersistentLineageStatesFromCounts fits these refinements from counts.}
\usage{
RefinePersistentLineageStatesFromCounts(counts, cluster_labels, pseudotime,
  coarse_model, embedding, knn_conn, time, condition = rep("all",
  length(cluster_labels)), expression_scale = 1e4, sigma = 1,
  walk_steps = 4L)

SelectPersistentLineageRefinements(program_profiles, cluster_labels,
  coarse_labels, lineage_paths, coarse_paths, adjacency, time,
  condition = rep("all", length(cluster_labels)))

AllocateRefinedLineageWeights(embedding, cluster_labels, lineage_paths,
  lineage_weights, prediction, coarse_labels, coarse_paths, coarse_weights,
  coarse_prediction, method = "private_entry", time = NULL,
  refinement_roots = integer(), state_support = NULL,
  deferred_weights = NULL, deferred_paths = coarse_paths)

ResolveLineageRefinementByCondition(lineage_weights, reference_weights,
  cluster_labels, coarse_labels, lineage_paths, condition, time,
  terminal_order = vapply(lineage_paths, tail, integer(1L), n = 1L))
}
\arguments{
  \item{counts}{Gene-by-cell count matrix.}
  \item{cluster_labels}{State identifier for each cell, in embedding order.}
  \item{pseudotime}{Numeric RNA coordinate for each cell.}
  \item{coarse_model}{Lower-resolution states and lineage paths.}
  \item{embedding}{Numeric matrix with one row per cell.}
  \item{knn_conn}{Cell-by-cell sparse adjacency matrix.}
  \item{time}{Time coordinates associated with the observations.}
  \item{condition}{Experimental condition of each cell.}
  \item{expression_scale}{Library size used before log normalization.}
  \item{sigma}{Positive bandwidth for lineage weighting.}
  \item{walk_steps}{Number of graph steps for smoothing.}
  \item{program_profiles}{Profiles describing the transcriptional programmes of the states.}
  \item{coarse_labels}{Lower-resolution state assignment of each cell.}
  \item{lineage_paths}{List of ordered cluster paths from root to terminal state.}
  \item{coarse_paths}{Ordered paths in the lower-resolution tree.}
  \item{adjacency}{Connectivity among the states or cells used by the model.}
  \item{lineage_weights}{Cell-by-lineage weights, with columns in path order.}
  \item{prediction}{Current lineage assignments aligned to the cells.}
  \item{coarse_weights}{Membership weights in the lower-resolution partition.}
  \item{coarse_prediction}{Lineage assignment in the lower-resolution partition.}
  \item{method}{Allocation rule for supported states.}
  \item{refinement_roots}{States at which finer paths start.}
  \item{state_support}{Support for states in the refined tree.}
  \item{deferred_weights}{Optional membership weights for deferred assignments.}
  \item{deferred_paths}{Paths associated with deferred weights.}
  \item{reference_weights}{Reference cell-by-lineage weights aligned to the same cells.}
  \item{terminal_order}{Order of terminal states in the result.}
}
\value{Selection returns state and context support. The allocation and resolution functions return memberships and predictions. The counts interface also returns a state map and grafted paths.}
