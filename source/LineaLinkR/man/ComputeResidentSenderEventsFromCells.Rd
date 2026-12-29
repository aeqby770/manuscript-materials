\name{ComputeResidentSenderEventsFromCells}
\alias{ComputeResidentSenderEventsFromCells}
\alias{ComputeResidentSenderEvents}
\title{Exposure from resident senders}
\description{ComputeResidentSenderEventsFromCells forms profiles and reference matches from cells. ComputeResidentSenderEvents works directly with profiles and residency information.}
\usage{
ComputeResidentSenderEventsFromCells( expr, celltypes, lineage_clusters,
  lineage_paths, event_units, knn_conn, pair_gene_map, hill_scale,
  stage = rep("snapshot", ncol(expr)), context_order = unique(stage),
  embedding = NULL, observed_time = NULL, condition = rep("all", ncol(expr)),
  min_cells = 5, min_pct = 0.05, sender_scope = "parent_and_ancestor",
  structural_reference = "parent_graph")

ComputeResidentSenderEvents( node_profiles, pair_gene_map, event_units,
  branch_residency, parent_residency, hill_scale, context_order,
  min_cells = 5, min_pct = 0.05, lineage_paths = NULL,
  sender_scope = "parent", counterfactual = "original",
  history_matches = NULL, structural_matches = NULL)
}
\arguments{
  \item{expr}{Gene-by-cell expression matrix with gene identifiers on rows.}
  \item{celltypes}{Sender and receiver cell-type labels in column order.}
  \item{lineage_clusters}{Lineage state assigned to each cell.}
  \item{lineage_paths}{List of ordered cluster paths from root to terminal state.}
  \item{event_units}{Fork units describing the parent, focal and reference segments.}
  \item{knn_conn}{Cell-by-cell sparse adjacency matrix.}
  \item{pair_gene_map}{Table mapping pair indices to ligand and receptor genes.}
  \item{hill_scale}{Saturation scale for ligand-receptor activity.}
  \item{stage}{Stage labels for the cells.}
  \item{context_order}{Order of the observation contexts.}
  \item{embedding}{Numeric matrix with one row per cell.}
  \item{observed_time}{Collection times corresponding to the input cells.}
  \item{condition}{Experimental condition of each cell.}
  \item{min_cells}{Minimum group size for estimating expression.}
  \item{min_pct}{Minimum fraction of expressing cells.}
  \item{sender_scope}{States from which sender populations may be drawn.}
  \item{structural_reference}{Rule for matching the structural reference population.}
  \item{node_profiles}{Population expression summaries by cell type, context and state.}
  \item{branch_residency}{Evidence of sender residency in the branch.}
  \item{parent_residency}{Evidence of sender residency in the parent population.}
  \item{counterfactual}{Choice of reference exposure for the sender comparison.}
  \item{history_matches}{Optional matches to preceding populations.}
  \item{structural_matches}{Optional state matches based on the tree or embedding.}
}
\value{A table of receiver states, exposure contrasts and event priorities. The cell-based function also attaches the history and structural matches.}
