\name{ComputeUnifiedTreeProjectionTime}
\alias{ComputeUnifiedTreeProjectionTime}
\title{Project cells onto a rooted lineage tree}
\description{Project cells onto edges incident to their assigned state. The root cell anchors the origin. A shared longest-path scale places cells on the same time coordinate across branches.}
\usage{
ComputeUnifiedTreeProjectionTime( embedding, cluster_labels, lineage_paths,
  start_cell, lineage_weights = NULL, edge_constraint = c("incident_cluster",
  "dominant_lineage_path"))
}
\arguments{
  \item{embedding}{Numeric matrix with one row per cell.}
  \item{cluster_labels}{State identifier for each cell, in embedding order.}
  \item{lineage_paths}{List of ordered cluster paths from root to terminal state.}
  \item{start_cell}{One-based index of the root cell.}
  \item{lineage_weights}{Cell-by-lineage weights, with columns in path order.}
  \item{edge_constraint}{Rule for restricting possible projection edges.}
}
\value{A list containing pseudotime, per-cell projections, the node table, root cluster and normalization length.}
\examples{
xy <- rbind(c(0,0), c(1,1), c(1,-1))
paths <- list(c(1L,2L), c(1L,3L))
ComputeUnifiedTreeProjectionTime(xy, 1:3, paths, 1L)$pseudotime
}
