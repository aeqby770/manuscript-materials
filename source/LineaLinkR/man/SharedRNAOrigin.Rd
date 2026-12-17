\name{SharedRNAOrigin}
\alias{SharedRNAOrigin}
\alias{InferForkOrigin}
\alias{ScoreReceiverEffects}
\title{Find a common RNA origin and compare branch effects on shared units}
\usage{
SharedRNAOrigin(embedding, knn_conn, sample = NULL, detected = NULL,
  resolutions = c(10L, 15L, 20L), n_neighbors = 50L, seed = 12345L)
InferForkOrigin(embedding, state, endpoints, sample = NULL)
ScoreReceiverEffects(events, state, paths, use_profile = TRUE,
  use_precision = TRUE, use_gain = TRUE)
}
\arguments{
\item{embedding}{Cells by RNA coordinates. Construct these without tested ligand and receptor genes.}
\item{knn_conn}{Cell-by-cell sparse neighborhood connectivity.}
\item{sample}{Sample identifier per cell. Cells are weighted equally within a sample.}
\item{detected}{Number of non-LR genes detected per cell, used for an initial orientation and unresolved tips.}
\item{resolutions}{Numbers of states in the RNA trees.}
\item{n_neighbors,seed}{Neighborhood size and partition seed.}
\item{state}{Integer state of each cell or, for scoring, the event segment of each cell.}
\item{endpoints}{State labels for terminals in the undirected component.}
\item{events}{Paired branch effects and temporal model estimates, including the parent and focal segment labels.}
\item{paths}{Root-to-leaf paths through the event segments.}
\item{use_profile,use_precision,use_gain}{Include the bounded profile adjustment, measurement precision or evidence weight, respectively.}
}
\description{For an unanchored connected tree the preferred endpoint has the highest mean cosine between its chords to the other endpoints. Each partition votes for cells in its preferred state. A known start or collection-time anchor takes precedence. Two endpoints alone leave progression ambiguous.

The score uses a paired local contrast in log exposure. The difference between its fitted temporal extremum and its local value contributes at most half the smaller of the standard error and the absolute local contrast. Missing profiles leave the paired estimate intact.}
\value{The orientation functions return a starting cell and endpoint evidence. ScoreReceiverEffects returns the signed priority, reliability, temporal adjustment and branch balance in input row order.}
