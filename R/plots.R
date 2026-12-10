# Validate locus ranges, assay and read metadata
.check_locus <- function(x) {
    if (!methods::is(x, "RangedSummarizedExperiment") ||
        !"m6a" %in% SummarizedExperiment::assayNames(x))
        stop("x must be a RangedSummarizedExperiment with an m6a assay")
    methods::validObject(x)
    rr <- SummarizedExperiment::rowRanges(x)
    cd <- SummarizedExperiment::colData(x)
    if (!methods::is(rr, "GRanges") || any(BiocGenerics::width(rr) != 1L) ||
        length(unique(as.character(GenomicRanges::seqnames(rr)))) > 1L ||
        anyDuplicated(BiocGenerics::start(rr))) stop("Invalid single-locus ranges")
    if (ncol(x) && !identical(colnames(x), as.character(cd$RID)))
        stop("Read IDs and colData must match assay columns")
    invisible(TRUE)
}

# Calculate pooled or per-cluster m6A profiles
locus_profile <- function(x, by_cluster = FALSE) {
    .check_locus(x)
    m <- SummarizedExperiment::assay(x, "m6a")
    cd <- SummarizedExperiment::colData(x)
    pos <- BiocGenerics::start(SummarizedExperiment::rowRanges(x))
    groups <- list(All = seq_len(ncol(x)))
    if (by_cluster) {
        if (!"cluster" %in% names(cd)) stop("No clustering in this result")
        groups <- split(seq_len(ncol(x)), droplevels(cd$cluster))
    }
    observed <- Matrix::rowSums(m) > 0
    if (!any(observed)) observed[] <- TRUE
    p <- pos[observed]
    # Calculate fractions and smoothing for each read group.
    out <- lapply(names(groups), function(g) {
        idx <- groups[[g]]
        met <- as.numeric(Matrix::rowSums(m[observed, idx, drop = FALSE]))
        frac <- if (length(idx)) met / length(idx) else rep(NA_real_, length(p))
        S4Vectors::DataFrame(pos = p, base = rep("A", length(p)),
            group = rep(g, length(p)), cov = rep(length(idx), length(p)),
            met = met, frac = frac,
            smooth_cov = rep(length(idx), length(p)),
            smooth_frac = smooth_mean_slidewindow(frac, p,
                S4Vectors::metadata(x)$parameters$smoothing_bp))
    })
    do.call(rbind, out)
}

# Order reads by cluster, sample and alignment.
.read_order <- function(x, clustered) {
    cd <- SummarizedExperiment::colData(x)
    samples <- S4Vectors::metadata(x)$samples$sample_name
    if (clustered && !"cluster" %in% names(cd))
        stop("No clustering in this result")
    if (clustered) order(cd$cluster, cd$start, cd$RID) else
        order(match(cd$sample_name, samples), cd$start, cd$RID)
}

# Create a heatmap, profile or footprint figure
plot_locus <- function(x, type = c("heatmap", "profile", "footprints"),
    clustered = FALSE, coordinates = c("auto", "genomic")) {
    .check_locus(x)
    type <- match.arg(type)
    coordinates <- match.arg(coordinates)
    if (!is.logical(clustered) || length(clustered) != 1L || is.na(clustered))
        stop("clustered must be TRUE or FALSE")
    if (!nrow(x) || !ncol(x)) {
        return(ggplot2::ggplot() + ggplot2::theme_void() +
            ggplot2::labs(title = "No full-span reads or positions"))
    }
    if (type == "heatmap") return(.plot_heatmap(x, clustered, coordinates))
    if (type == "footprints") return(.plot_footprints(x, clustered, coordinates))
    .plot_profile(x, clustered, coordinates = coordinates)
}

# Plot pooled or per-cluster accessibility curves on the shared coordinate axis.
.plot_profile <- function(x, clustered, stacked = FALSE, coordinates = "auto") {
    d <- as.data.frame(locus_profile(x, by_cluster = clustered))
    geometry <- .plot_geometry(x, coordinates)
    d$pos <- geometry$positions(d$pos)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = pos, y = smooth_frac))
    if (clustered) {
        p <- p + ggplot2::geom_line(ggplot2::aes(colour = group), linewidth = 0.6) +
            ggplot2::scale_colour_manual(
                values = cluster_colors(SummarizedExperiment::colData(x)$cluster),
                name = "Cluster")
        subtitle <- sprintf("%d full-span reads; %d bp sliding mean within each cluster; dashed = TSS",
            ncol(x), S4Vectors::metadata(x)$parameters$smoothing_bp)
    } else {
        if (!stacked) p <- p + ggplot2::geom_line(ggplot2::aes(y = frac),
            colour = "grey75", linewidth = 0.3)
        p <- p + ggplot2::geom_line(colour = LCL_TRACK_COLORS[["m6A"]], linewidth = 0.6)
        subtitle <- sprintf("%d full-span reads; grey = per position, purple = %d bp sliding mean; dashed = TSS",
            ncol(x), S4Vectors::metadata(x)$parameters$smoothing_bp)
    }
    p <- p + theme_fiberseq("bw", base_size = if (stacked) 11 else 10) +
        ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
        ggplot2::coord_cartesian(xlim = c(geometry$left, geometry$right)) +
        ggplot2::labs(x = geometry$x_label, y = "m6A fraction of reads",
            title = paste0(.locus_title(x), ": aggregated accessibility"),
            subtitle = subtitle)
    if (length(geometry$marker)) p <- p + ggplot2::geom_vline(
        xintercept = geometry$marker, linetype = "dashed", colour = "#D55E00", linewidth = 0.4)
    p
}

# Match the Leiden heatmap layout, including unsmoothed profiles above each cluster.
.plot_heatmap <- function(x, clustered, coordinates = "auto") {
    ord <- .read_order(x, clustered)
    cd <- SummarizedExperiment::colData(x)[ord, , drop = FALSE]
    geometry <- .plot_geometry(x, coordinates)
    positions <- BiocGenerics::start(SummarizedExperiment::rowRanges(x))
    columns <- order(geometry$positions(positions))
    positions <- positions[columns]
    m <- as.matrix(Matrix::t(SummarizedExperiment::assay(x, "m6a")[columns,
        ord, drop = FALSE]))
    colors <- list(sample = .sample_colors(x))
    annotation <- data.frame(sample = factor(cd$sample_label, levels = names(colors$sample)))
    top <- NULL
    groups <- if (clustered) droplevels(cd$cluster) else NULL
    if (clustered) {
        annotation <- data.frame(cluster = groups, annotation)
        colors$cluster <- cluster_colors(cd$cluster)
        observed <- colSums(m) > 0
        profiles <- lapply(levels(groups), function(group) {
            values <- colMeans(m[groups == group, , drop = FALSE])
            values[!observed] <- NA_real_
            methylation_area_annotation(values, colors$cluster[[group]])
        })
        names(profiles) <- paste0(levels(groups), " m6A")
        top <- do.call(ComplexHeatmap::HeatmapAnnotation, c(profiles,
            list(annotation_name_gp = grid::gpar(fontsize = 8), gap = grid::unit(1.5, "mm"))))
    }
    ticks <- unique(round(seq(1, ncol(m), length.out = 5L)))
    bottom <- list(coordinate = ComplexHeatmap::anno_mark(at = ticks,
        labels = format(geometry$positions(positions[ticks]), scientific = FALSE, trim = TRUE),
        which = "column", side = "bottom", labels_gp = grid::gpar(fontsize = 8)))
    tss_col <- match(.plot_region(x)$tss, positions)
    if (!is.na(tss_col)) bottom$TSS <- ComplexHeatmap::anno_mark(at = tss_col,
        labels = paste0("TSS: ", geometry$marker),
        which = "column", side = "bottom",
        labels_gp = grid::gpar(fontsize = 8, col = "#D55E00"))
    bottom$annotation_name_gp <- grid::gpar(fontsize = 8)
    tss_line <- function(j, i, x, y, width, height, fill) {
        if (!is.na(tss_col)) grid::grid.lines(
            x = rep((tss_col - 0.5) / ncol(m), 2), y = c(0, 1),
            gp = grid::gpar(col = "#D55E00", lty = "dashed", lwd = 1.2))
    }
    ComplexHeatmap::Heatmap(m, name = "m6A",
        col = c("0" = "white", "1" = "black"),
        heatmap_legend_param = list(at = c(0, 1), labels = c("no m6A call", "m6A")),
        cluster_rows = FALSE, cluster_columns = FALSE, cluster_row_slices = FALSE,
        row_split = groups, row_gap = grid::unit(0.6, "mm"), row_title_rot = 0,
        row_title_gp = grid::gpar(fontsize = 8),
        show_row_names = FALSE, show_column_names = FALSE,
        use_raster = TRUE, raster_quality = 2, raster_resize_mat = FALSE,
        raster_by_magick = FALSE, layer_fun = tss_line,
        left_annotation = ComplexHeatmap::rowAnnotation(df = annotation, col = colors,
            annotation_legend_param = list(sample = list(ncol = 2))),
        top_annotation = top,
        bottom_annotation = do.call(ComplexHeatmap::HeatmapAnnotation, bottom),
        column_title = paste(c(.locus_title(x), geometry$x_label,
            if (clustered) "Top: per-base m6A at observed sites per cluster, no smoothing" else NULL,
            .plot_subtitle(x, clustered)), collapse = "\n"),
        column_title_gp = grid::gpar(fontsize = 11))
}

# Stack the profile and two shared rectangle panels with identical molecule order.
.plot_footprints <- function(x, clustered, coordinates = "auto") {
    ord <- .read_order(x, clustered)
    cd <- SummarizedExperiment::colData(x)[ord, , drop = FALSE]
    tracks <- unlist(cd$footprints, use.names = FALSE)
    positions <- BiocGenerics::start(SummarizedExperiment::rowRanges(x))
    calls <- Matrix::summary(SummarizedExperiment::assay(x, "m6a")[, ord, drop = FALSE])
    # Convert inclusive GRanges coordinates to BED edges for the common renderer.
    m6a <- data.frame(RID = cd$RID[calls$j], start = positions[calls$i] - 1L,
        end = positions[calls$i], track = rep("m6A", nrow(calls)))
    records <- data.frame(RID = character(), start = integer(), end = integer(),
        track = character(), track_type = character())
    if (length(tracks)) {
        meta <- as.data.frame(S4Vectors::mcols(tracks))
        records <- data.frame(RID = meta$RID, start = BiocGenerics::start(tracks) - 1L,
            end = BiocGenerics::end(tracks), track = meta$class,
            track_type = ifelse(meta$track == "tf", "TF",
                ifelse(meta$track == "nucleosome", "nucleosome",
                    ifelse(meta$class == "linker", "linker", "FIRE"))))
    }
    ranges <- S4Vectors::metadata(x)$parameters$tf_length_ranges
    tf_levels <- if (is.null(ranges)) "TF (all lengths)" else vapply(ranges,
        function(r) if (identical(as.numeric(r), c(10, 29))) "size10-30" else
            if (identical(as.numeric(r), c(40, 59))) "size40-60" else
            if (identical(as.numeric(r), c(60, 79))) "size60-80" else
            paste0("TF ", r[1], "-", r[2], " bp"), character(1))
    records$track <- factor(records$track, levels = unique(c(
        records$track[records$track_type != "TF"], tf_levels, sort(unique(records$track)))))
    reads <- .plot_read_track(x, cd, m6a, clustered, coordinates) +
        ggplot2::labs(x = NULL, y = "m6A calls")
    footprints <- .plot_read_track(x, cd, records, clustered, coordinates) +
        ggplot2::labs(y = "FIRE / nucleosomes / TF footprints")
    profile <- .plot_profile(x, clustered, stacked = TRUE, coordinates = coordinates) +
        ggplot2::labs(x = NULL, y = "m6A fraction", title = .locus_title(x),
            subtitle = .plot_subtitle(x, clustered))
    profile$coordinates <- reads$coordinates
    profile <- profile + ggplot2::guides(colour = "none")
    # A single shared legend keeps wide sample palettes below the aligned panels.
    tracks <- c(attr(reads, "footprint_data")$colors,
        attr(footprints, "footprint_data")$colors)
    tracks <- tracks[!duplicated(names(tracks))]
    present <- unique(c(as.character(m6a$track), as.character(records$track)))
    tracks <- tracks[names(tracks) %in% present]
    bars <- c(if (clustered) cluster_colors(cd$cluster), .sample_colors(x))
    values <- c(stats::setNames(tracks, paste0("track:", names(tracks))),
        stats::setNames(bars, paste0("bar:", names(bars))))
    legend <- ggplot2::scale_fill_manual(values = values, limits = names(values),
        breaks = names(values), labels = c(names(tracks), names(bars)),
        name = NULL, drop = FALSE)
    reads <- suppressMessages(reads + legend) + ggplot2::guides(fill = "none")
    # Include a key for m6A even though those calls live in the preceding panel.
    for (layer in footprints$layers)
        if ("fill" %in% names(layer$mapping)) layer$show.legend <- TRUE
    footprints <- suppressMessages(footprints + legend) + ggplot2::guides(
        fill = ggplot2::guide_legend(ncol = 6, byrow = TRUE,
            override.aes = list(fill = unname(values))))
    patchwork::wrap_plots(profile, reads, footprints, ncol = 1,
        heights = c(2, 6, 6), guides = "collect") &
        ggplot2::theme(legend.position = "bottom")
}

utils::globalVariables(c("pos", "frac", "smooth_frac", "group", "start",
    "end", "RID", "class", "track", "read_start", "read_end", ".group",
    ".fill", "left", "right", "row"))
