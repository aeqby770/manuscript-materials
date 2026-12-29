\name{BuildKnnClusterTree}
\alias{BuildKnnClusterTree}
\alias{ExtractLineagesFromKnnGraph}
\alias{ComputeLineageWeightsFromKnnGraph}
\title{Paths and weights on a cluster tree}
\description{BuildKnnClusterTree aggregates connections between clusters. ExtractLineagesFromKnnGraph traces paths from the root. ComputeLineageWeightsFromKnnGraph estimates cell memberships along these paths.}
\usage{
BuildKnnClusterTree(knn_conn, cluster_labels, start_cluster)

ExtractLineagesFromKnnGraph(knn_conn, cluster_labels, start_cluster)

ComputeLineageWeightsFromKnnGraph(knn_conn, embedding, cluster_labels,
  start_cluster, sigma = 1.0, tree = NULL)
}
\arguments{
  \item{knn_conn}{Cell-by-cell sparse adjacency matrix.}
  \item{cluster_labels}{State identifier for each cell, in embedding order.}
  \item{start_cluster}{One-based root cluster index.}
  \item{embedding}{Numeric matrix with one row per cell.}
  \item{sigma}{Positive bandwidth for lineage weighting.}
  \item{tree}{Optional previously fitted kNN cluster tree.}
}
\value{The tree contains edges, components and their support. Path extraction returns a list of integer paths. Membership is a cell-by-path matrix.}
\examples{
g <- Matrix::sparseMatrix(i = c(1,1), j = c(2,3), x = 1,
                          dims = c(3,3), symmetric = TRUE)
BuildKnnClusterTree(g, 1:3, 1L)$edges
ExtractLineagesFromKnnGraph(g, 1:3, 1L)
}
