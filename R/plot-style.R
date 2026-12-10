# Return consistent colors for cluster labels.
cluster_colors <- function(clusters) {
    labels <- if (is.factor(clusters)) levels(clusters) else
        unique(as.character(clusters))
    if (anyNA(labels) || any(!nzchar(labels)))
        stop("Cluster labels must be nonempty and nonmissing")
    if (!length(labels)) return(stats::setNames(character(), character()))
    if (all(grepl("^cluster[1-9][0-9]*$", labels)))
        cluster_id_palette(labels) else cluster_palette(labels)
}

# Assign colors to sample labels.
.sample_colors <- function(x) {
    labels <- unique(S4Vectors::metadata(x)$samples$sample_label)
    stats::setNames(grDevices::hcl.colors(length(labels), "Dynamic"), labels)
}

# Adapt a locus to the coordinate conventions of the shared Leiden plots.
.plot_region <- function(x) {
    r <- S4Vectors::metadata(x)$region
    bounds <- range(BiocGenerics::start(SummarizedExperiment::rowRanges(x)))
    tss <- S4Vectors::mcols(r)$tss
    if (length(tss) != 1L) tss <- NA_integer_
    # Give a single-base subset a one-base drawing span.
    if (bounds[1] == bounds[2]) bounds <- bounds + c(-0.5, 0.5)
    list(chr = as.character(GenomicRanges::seqnames(r)),
        start = bounds[1], end = bounds[2],
        analysis_start = bounds[1], analysis_end = bounds[2],
        width = diff(bounds) + 1L, tss = tss,
        strand = as.character(BiocGenerics::strand(r)),
        region_type = if (is.na(tss)) "locus" else "promoter",
        annotation = names(r))
}

.plot_geometry <- function(x, coordinates = "auto") {
    region <- .plot_region(x)
    anchor <- footprint_coordinates(region, coordinates)
    anchor$positions <- function(pos) anchor$direction * (pos - anchor$anchor)
    anchor$marker <- if (is.finite(region$tss)) anchor$positions(region$tss) else numeric()
    anchor
}

.locus_title <- function(x) {
    r <- .plot_region(x)
    paste0(r$annotation, if (is.finite(r$tss)) " promoter" else " locus")
}

.plot_subtitle <- function(x, clustered) {
    sprintf("%d full-span reads; ordered by %sread start and read ID; dashed = TSS",
        ncol(x), if (clustered) "cluster, then " else "sample, then ")
}

# Rectangle coordinates and annotation strips use the shared SMF renderer.
.plot_read_track <- function(x, cd, records, clustered, coordinates) {
    sample_colors <- .sample_colors(x)
    bars <- "sample_label"
    colors <- sample_colors
    if (clustered) {
        bars <- c("cluster", bars)
        colors <- c(cluster_colors(cd$cluster), colors)
    }
    geometry <- .plot_geometry(x, coordinates)
    # The renderer's explicit bars are listed from nearest to farthest left.
    plot_smf_reads(as.data.frame(cd[, c("RID", "start", "end", "sample_label",
        if (clustered) "cluster"), drop = FALSE]), records,
        region = .plot_region(x), coordinates = coordinates,
        group_col = if (clustered) "cluster" else NULL,
        read_order = as.character(cd$RID),
        bar_cols = rev(bars), bar_palette = colors,
        legend_extra = names(colors), markers = geometry$marker,
        legend_title = "Track / annotation")
}
