\name{plot_locus}
\alias{plot_locus}
\alias{locus_profile}
\alias{write_locus_results}
\title{Plot, summarize and export locus experiments}
\description{Generate per-read heatmaps, pooled accessibility profiles and
available footprint tracks directly from RangedSummarizedExperiment objects.}
\usage{
plot_locus(x, type = c("heatmap", "profile", "footprints"), clustered = FALSE,
    coordinates = c("auto", "genomic"))
locus_profile(x, by_cluster = FALSE)
write_locus_results(results, directory)
}
\arguments{
\item{x}{A locus RangedSummarizedExperiment from \code{\link{analyze_loci}}.}
\item{type}{Plot to construct.}
\item{clustered, by_cluster}{Use existing cluster assignments for ordering or
profile groups; does not run clustering. FALSE uses sample, read start, RID order.}
\item{coordinates}{Default auto uses TSS-relative, strand-oriented coordinates
for promoters and center-relative coordinates otherwise. Genomic uses absolute
increasing one-based coordinates for either strand. All plot panels use the same axis.}
\item{results}{A locus experiment or named SimpleList of locus experiments.}
\item{directory}{New or empty output directory.}
}
\value{\code{plot_locus} returns a ComplexHeatmap Heatmap (heatmap), a ggplot
(profile), or a patchwork composition of ggplots (footprints).
\code{locus_profile} returns a DataFrame with one-based pos, base, group, cov,
met, frac, smooth_cov and smooth_frac. \code{write_locus_results} returns the
output directory invisibly.}
\details{The pooled denominator includes every retained read, including reads
with zero calls. Profiles use observed m6A positions and the tutorial sliding
window; all-zero loci use all positions. Empty loci have NA fractions.
Plots use the current assay columns and do not alter the experiment.
Heatmaps show black calls on white, with unsmoothed per-cluster m6A bar
profiles above clustered reads. Cluster strips precede sample strips on the
left. Profile annotations omit unobserved positions and use a fixed 0--1 scale.
The standalone profile retains the selected smoothing width.
The footprint figure keeps a 2:6:6 profile/m6A/footprint stack using shared
rectangle rendering: purple m6A, grey nucleosomes, orange FIRE and TF classes
in shades of orange. Clustered rows follow cluster, alignment start and RID;
unclustered rows follow sample, start and RID. Promoters with known strand
have upstream on the left by default. Clusters use \code{\link{cluster_colors}}
throughout; sample colors use Dynamic in sample-sheet order.

Each locus output directory contains locus.rds (the complete experiment),
m6a_matrix.rds, reads.tsv, qc.tsv and region.tsv. The unclustered directory
contains m6a_heatmap.pdf, aggregate_m6a_profile.pdf, footprint_tracks.pdf when
available, accessibility_profile.tsv, read_order.tsv and manifest.tsv.
Successful clustering adds a clustered directory with corresponding plots,
assignments.tsv, edges.tsv (the original Manhattan graph), and
clustering_parameters.tsv (including consensus settings and convergence). Names unsafe for file paths are replaced by
underscores, with collisions rejected. Empty panels are recorded in manifest.tsv.
Region TSV coordinates are BED; all in-memory ranges and profile positions are
one-based inclusive, while default plots display relative offsets.}
\examples{
e <- example_data()
x <- analyze_loci(e$samples, e$regions[1], clustering = FALSE)[[1]]
head(locus_profile(x))
plot_locus(x, "profile")
plot_locus(x, "footprints")
write_locus_results(x, tempfile("locus-results-"))
}
