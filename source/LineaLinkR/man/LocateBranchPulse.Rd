\name{LocateBranchPulse}
\alias{LocateBranchPulse}
\alias{MatchReceiverContrast}
\title{Branch comparison and focal pulse readouts}
\usage{
LocateBranchPulse(ligand, receptor, time, membership, sender, receiver,
  sample, breaks, adjusted, min_n_eff = 5, min_pct = NULL,
  block_size = 128L, hill_scale = NULL)
MatchReceiverContrast(reference, comparison, queries, alternatives)
}
\arguments{
\item{reference,comparison}{Named per-cell segment labels from two fits to the same cells. Names are unique cell identifiers; order may differ between the two vectors.}
\item{queries,alternatives}{Data frames with columns child and sister, giving ordered segment identifiers in the reference and comparison fits, respectively.}
\item{ligand,receptor}{Nonnegative matrices of normalized RNA values for single-gene pairs, one row per pair and one column per cell.}
\item{time}{RNA coordinate of each cell.}
\item{membership}{Nonnegative focal branch weight per cell, including shared ancestors.}
\item{sender,receiver}{Logical cell membership vectors.}
\item{sample}{Biological sample identifier for each cell.}
\item{breaks}{Ordered breaks used to compute the focal temporal profile.}
\item{adjusted}{Focal peak times from the sample-adjusted fit on the same RNA coordinate, one per pair.}
\item{min_n_eff}{Minimum effective cell count per population.}
\item{min_pct}{Minimum expressing fraction. With a supplied scale the default is zero for continuous exposure. The unscaled diagnostic uses 0.05.}
\item{hill_scale}{Positive Hill scale from the fitted anchor. Supply this value for the donor-balanced log exposure peak.}
\item{block_size}{Number of centers processed together.}
}
\description{MatchReceiverContrast maximizes the smaller of the two cell-set Jaccard overlaps, breaking ties by the larger sum and then input order. A zero joint overlap is reported as unmatched. For LocateBranchPulse, the direct maximum uses the original bins. The continuous estimate uses a triangular kernel of radius one interval on the fractional bin coordinate. At each center, samples supporting both populations contribute equal weights. With hill_scale, the focal readout maximizes the average within-donor log exposure over the path. Without a scale the function summarizes three locations by their median.}
\value{MatchReceiverContrast returns a table of match indices, both Jaccards, their minimum and the number of tied matches. LocateBranchPulse returns a data frame containing peak, direct, adjusted, continuous, lower, upper, n_centers and n_samples. With a scale, peak and kernel_mean give the donor-mean exposure maximum. Lower and upper bracket adjacent centers. Supporting_donors counts contributing donors. Standardized and bin_standardized remove sample offsets estimated from overlapping windows. Without a scale, the extrema describe estimator spread and incomplete estimates propagate to the median.}
