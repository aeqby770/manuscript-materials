\name{ReceiverSelection}
\alias{ConsensusRoot}
\alias{SisterSimilarity}
\alias{RankLROpportunities}
\title{Orient receiver trees and rank supported ligand opportunities}
\usage{
ConsensusRoot(state, paths, start, detected, sample, min_cells = 5L)
SisterSimilarity(delta, child_n, parent_n, min_cells = 5,
  method = c("balanced", "overlap"))
RankLROpportunities(effect, candidate, opportunity = seq_along(effect),
  partner = NULL, estimand = c("branch", "source"))
}
\arguments{
\item{state, paths, start}{State per cell, list of state paths and initial root cell index.}
\item{detected, sample}{Detected non-LR gene counts and biological samples per cell.}
\item{min_cells}{Minimum block support or reference sample size for precision weighting.}
\item{delta, child_n, parent_n}{Child-by-feature changes and effective child and parent sizes.}
\item{method}{Bounded agreement or unnormalized overlap.}
\item{estimand}{For a branch panel, a ligand with ordered tail score u and average ascending rank r in a group of n ligands with the same receptor and distinct contrast counts receives (r - 1 + u) / n. For source removal, the estimand is the mean mid-rank of receptor-specific losses from one source context.}
\item{partner}{Optional receptor identity. Order the receptor mid-ranks from largest to smallest. For R receptors with ordered scores u[j], the ordered tail score is 1 - min(R (1 - u[j]) / j). Ties use the last position.}
\item{effect, candidate, opportunity}{One numeric effect and two identifiers per record. Use a common opportunity identifier for repeated views of a single contrast.}
}
\value{Root and block evidence; a pairwise similarity matrix; or a data frame of maxima, distinct opportunity counts, panel sizes, finite-population ranking scores and ranks, respectively.}
\description{For autonomous roots, require a consistent increase in median within-sample detection ranks. Compare expression changes outside the tested molecular resource. At nomination, calibrate maxima against an exchangeable ordering without replacement within the supplied panel. The score is a ranking statistic, not a probability of signaling.}
\examples{
RankLROpportunities(c(.2,.5,.6),c("A","A","B"))
}
