\name{PoolLineageProgrammeIdentities}
\alias{PoolLineageProgrammeIdentities}
\alias{RefineRootEntryMixture}
\title{Pool programme identities and refine entry weights}
\description{Map lineage membership to common programme identities or redistribute weights near the root on the basis of entry evidence.}
\usage{
PoolLineageProgrammeIdentities(lineage_weights, reference_weights,
  lineage_terminals, programme_terminals, identity_mapping)

RefineRootEntryMixture(embedding, cluster_labels, lineage_paths,
  lineage_weights, lineage_terminals, adjacency, covariance,
  context = rep("all", nrow(embedding)), aggregation = "log",
  geometry = c("covariance_contrast", "euclidean_raw"))
}
\arguments{
  \item{lineage_weights}{Cell-by-lineage weights, with columns in path order.}
  \item{reference_weights}{Reference cell-by-lineage weights aligned to the same cells.}
  \item{lineage_terminals}{Identifiers of terminal states in lineage order.}
  \item{programme_terminals}{Identifiers of terminal programmes.}
  \item{identity_mapping}{Correspondence between inferred lineages and reference identities.}
  \item{embedding}{Numeric matrix with one row per cell.}
  \item{cluster_labels}{State identifier for each cell, in embedding order.}
  \item{lineage_paths}{List of ordered cluster paths from root to terminal state.}
  \item{adjacency}{Connectivity among the states or cells used by the model.}
  \item{covariance}{Covariance information for the root-entry geometry.}
  \item{context}{Observation context for each relevant cell or profile.}
  \item{aggregation}{Rule for combining root-entry evidence.}
  \item{geometry}{Distance or covariance model for branch assignment.}
}
\value{Pooling returns weights and the channel map. Refinement returns weights, root rows and the evidence used for the mixture.}
