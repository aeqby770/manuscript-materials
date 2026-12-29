\name{ComputeForkContrastEmbedding}
\alias{ComputeForkContrastEmbedding}
\title{Embedding in the span of branch contrasts}
\description{Project the cell embedding onto the directions separating daughter state centres at each fork. Adjacent state changes can be included in the basis.}
\usage{
ComputeForkContrastEmbedding(embedding, cluster_labels, lineage_paths,
  include_state_changes = FALSE)
}
\arguments{
  \item{embedding}{Numeric matrix with one row per cell.}
  \item{cluster_labels}{State identifier for each cell, in embedding order.}
  \item{lineage_paths}{List of ordered cluster paths from root to terminal state.}
  \item{include_state_changes}{Include changes across adjacent states in the contrast basis.}
}
\value{A list with the projected embedding, basis, rank, state centres and fork pairs.}
\examples{
xy <- rbind(c(0,0), c(1,1), c(1,-1))
paths <- list(c(1L,2L), c(1L,3L))
ComputeForkContrastEmbedding(xy, 1:3, paths)$rank
}
