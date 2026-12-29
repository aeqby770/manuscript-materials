\name{ComputeLineageProgrammeEvidence}
\alias{ComputeLineageProgrammeEvidence}
\alias{ComputeLineageStateProgrammeReadout}
\alias{ComputeLineageRootProgrammeEntry}
\alias{ComputeLineageProgrammePhase}
\title{Transcriptional programmes at lineage entry}
\description{ComputeLineageProgrammeEvidence measures support for terminal programmes at query cells. ComputeLineageRootProgrammeEntry and ComputeLineageProgrammePhase add entry and phase information. ComputeLineageStateProgrammeReadout combines these calculations.}
\usage{
ComputeLineageProgrammeEvidence(embedding, programme_labels, root_cells,
  lineage_weights, reference_weights, supported_terminals,
  condition = rep("all", nrow(embedding)), condition_support = matrix(TRUE,
  nrow = length(unique(condition)), ncol = length(supported_terminals),
  dimnames = list(unique(condition), as.character(supported_terminals))),
  query_cells = root_cells, calibration_context = NULL)

ComputeLineageStateProgrammeReadout(embedding, programme_labels,
  cluster_labels, lineage_paths, lineage_weights, reference_weights,
  supported_terminals, program_profiles, adjacency, context = rep("all",
  nrow(embedding)), condition = rep("all", nrow(embedding)),
  condition_support = matrix(TRUE, nrow = length(unique(condition)),
  ncol = length(supported_terminals), dimnames = list(unique(condition),
  as.character(supported_terminals))), rna_identity = NULL)

ComputeLineageRootProgrammeEntry(evidence, embedding, cluster_labels,
  lineage_paths, lineage_terminals, base_weights, adjacency,
  context = rep("all", nrow(embedding)))

ComputeLineageProgrammePhase(evidence, embedding, cluster_labels,
  lineage_paths, lineage_terminals, program_profiles, adjacency,
  context = rep("all", nrow(embedding)), rna_identity = NULL)
}
\arguments{
  \item{embedding}{Numeric matrix with one row per cell.}
  \item{programme_labels}{Programme identities in observation order.}
  \item{root_cells}{Indices of cells at the inferred origin.}
  \item{lineage_weights}{Cell-by-lineage weights, with columns in path order.}
  \item{reference_weights}{Reference cell-by-lineage weights aligned to the same cells.}
  \item{supported_terminals}{Terminal states supported by the reference data.}
  \item{condition}{Experimental condition of each cell.}
  \item{condition_support}{Logical matrix of available terminals by condition.}
  \item{query_cells}{Indices of cells for which to calculate evidence.}
  \item{calibration_context}{Optional grouping used in calibration.}
  \item{cluster_labels}{State identifier for each cell, in embedding order.}
  \item{lineage_paths}{List of ordered cluster paths from root to terminal state.}
  \item{program_profiles}{Profiles describing the transcriptional programmes of the states.}
  \item{adjacency}{Connectivity among the states or cells used by the model.}
  \item{context}{Observation context for each relevant cell or profile.}
  \item{rna_identity}{Optional identity assignments from the RNA profiles.}
  \item{evidence}{Programme evidence with the associated observation indices.}
  \item{lineage_terminals}{Identifiers of terminal states in lineage order.}
  \item{base_weights}{Membership weights before the root-entry calculation.}
}
\value{An evidence list containing fitted programme information and the requested cell or state readouts.}
