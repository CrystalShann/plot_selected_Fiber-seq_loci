# Shared definitions from code/parsing_functions/plotting_functions.r
# See inst/SHARED_SOURCES.json and inst/SHARED_FUNCTIONS.tsv for provenance.

TF_FOOTPRINT_COLORS <- c("#fdae6b", "#f16913", "#a63603")

LCL_TRACK_COLORS <- c(m6A = "#800080", "ft_nuc_130-160bp" = "#4d4d4d",
  "FiberHMM_10-30bp" = TF_FOOTPRINT_COLORS[1], "FiberHMM_40-60bp" = TF_FOOTPRINT_COLORS[2],
  "FiberHMM_60-80bp" = TF_FOOTPRINT_COLORS[3])

LCL_TRACK_LABELS <- c(m6A = "m6A", "ft_nuc_130-160bp" = "nucleosome footprint (130-160 bp)",
  "FiberHMM_10-30bp" = "TF footprint 10-30 bp", "FiberHMM_40-60bp" = "TF footprint 40-60 bp",
  "FiberHMM_60-80bp" = "TF footprint 60-80 bp")

MOLECULE_TRACK_COLORS <- c("linker (non-FIRE MSP)" = "darkgray", "FIRE element" = "#FF8C00",
  "nucleosome 130-160 bp" = "#4d4d4d", "TF footprint 10-30 bp" = TF_FOOTPRINT_COLORS[1],
  "TF footprint 30-60 bp" = TF_FOOTPRINT_COLORS[2], "TF footprint 60-80 bp" = TF_FOOTPRINT_COLORS[3])

footprint_track_type <- function(track) {
  x <- tolower(as.character(track))
  ifelse(grepl("nucleosome|(^|_)nuc($|_)", x), "nucleosome",
    ifelse(grepl("linker", x), "linker",
      ifelse(x %in% c("fire", "fire element"), "FIRE",
        ifelse(x == "m6a", "m6A", "TF"))))
}

footprint_palette <- function(tracks, types = footprint_track_type(tracks), colors = NULL) {
  stopifnot(length(tracks) == length(types), !anyDuplicated(tracks))
  base <- c(linker = "darkgray", FIRE = "#FF8C00", nucleosome = "#4d4d4d", m6A = "#800080")
  out <- stats::setNames(unname(base[types]), tracks)
  tf <- which(types == "TF")
  if (length(tf)) out[tf] <- if (length(tf) <= 3L) TF_FOOTPRINT_COLORS[seq_along(tf)] else
    grDevices::colorRampPalette(TF_FOOTPRINT_COLORS)(length(tf))
  presets <- c(LCL_TRACK_COLORS, MOLECULE_TRACK_COLORS)
  known <- intersect(names(out), names(presets))
  out[known] <- presets[known]
  if (!is.null(colors)) {
    if (is.null(names(colors)) || anyDuplicated(names(colors))) stop("track_colors must be uniquely named")
    known <- intersect(names(out), names(colors))
    out[known] <- colors[known]
  }
  if (anyNA(out)) stop("Unknown track_type; use linker, FIRE, nucleosome, TF or m6A")
  out
}

footprint_coordinates <- function(region, coordinates) {
  lo <- if (!is.null(region$window_start)) region$window_start else
    if (!is.null(region$analysis_start)) region$analysis_start else region$start
  hi <- if (!is.null(region$window_end)) region$window_end else
    if (!is.null(region$analysis_end)) region$analysis_end else region$end
  if (length(lo) != 1L || length(hi) != 1L || !is.finite(lo) || !is.finite(hi) || hi <= lo)
    stop("region must specify one finite, increasing plotting window")
  chr <- if (!is.null(region$chr)) region$chr else region$chrom
  if (coordinates == "auto") return(plot_anchor(region))
  origin <- 0
  direction <- 1
  label <- paste(chr, "position (bp)")
  if (coordinates == "tss") {
    origin <- region$tss
    if (!isTRUE(region$strand %in% c("+", "-"))) stop("TSS coordinates require strand '+' or '-'")
    direction <- if (region$strand == "-") -1 else 1
    label <- "Position relative to TSS (bp); upstream < 0"
  } else if (coordinates == "snp") {
    origin <- region$focal_pos
    label <- paste0("Position relative to ", if (is.null(region$focal_snp)) "focal SNP" else region$focal_snp, " (bp)")
  } else if (coordinates == "center") {
    origin <- floor(mean(c(lo, hi)))
    label <- "Position relative to region center (bp)"
  }
  if (length(origin) != 1L || !is.finite(origin)) stop("Requested coordinate anchor is missing")
  bounds <- sort(direction * (c(lo, hi) - origin))
  list(anchor = origin, direction = direction, left = bounds[1], right = bounds[2], x_label = label)
}

plot_smf_reads <- function(result, records, sample_colors = NULL, tracks = NULL,
                          include_haplotype = FALSE, track_colors = NULL,
                          track_labels = NULL, sample_label_column = NULL,
                          region = NULL, coordinates = c("auto", "genomic", "tss", "snp", "center", "identity"),
                          interval_coordinates = c("bed", "edges"),
                          group_col = "cluster", group_labels = NULL, read_order = NULL,
                          track_types = NULL, track_order = NULL,
                          bar_cols = NULL, right_bar_cols = character(), bar_palette = NULL,
                          legend_extra = NULL, title = NULL, subtitle = NULL,
                          breaks = NULL, markers = NULL, theme_overrides = list(),
                          show_RIDs = FALSE, backbone = TRUE, legend_drop = TRUE,
                          legend_title = NULL) {
  coordinates <- match.arg(coordinates)
  interval_coordinates <- match.arg(interval_coordinates)
  prefix <- function(kind, values) if (length(values)) paste0(kind, values) else character()
  leiden <- !is.data.frame(result)
  reads <- as.data.frame(if (leiden) result$assignments else result)
  if (is.null(region) && leiden) region <- result$region
  if (is.null(region)) stop("Supply region or result$region")
  anchor <- footprint_coordinates(region, coordinates)
  transform_pos <- function(x) anchor$direction * (x - anchor$anchor)
  if (!"RID" %in% names(reads) || anyNA(reads$RID) || anyDuplicated(reads$RID))
    stop("Read rows require unique, non-missing RID values")
  reads$RID <- as.character(reads$RID)
  if (!nrow(reads)) stop("No molecules to plot")
  if (!is.null(group_col) && !group_col %in% names(reads)) {
    if (missing(group_col)) group_col <- NULL else stop("Missing grouping column: ", group_col)
  }
  reads$.group <- if (is.null(group_col)) factor(rep("All reads", nrow(reads))) else reads[[group_col]]
  if (anyNA(reads$.group)) stop("Grouping values cannot be missing")
  if (!is.factor(reads$.group)) reads$.group <- factor(reads$.group, levels = unique(reads$.group))
  if (!is.null(read_order)) {
    if (anyDuplicated(read_order) || !setequal(read_order, reads$RID)) stop("read_order must contain every displayed RID once")
    reads <- reads[match(read_order, reads$RID), , drop = FALSE]
  } else if (leiden) {
    reads <- reads[order(reads$.group, if ("start" %in% names(reads)) reads$start else seq_len(nrow(reads)), reads$RID), , drop = FALSE]
  }
  reads$row <- as.integer(ave(seq_len(nrow(reads)), reads$.group, FUN = seq_along))
  have_spans <- all(c("start", "end") %in% names(reads))
  reads$left <- if (have_spans) pmax(pmin(transform_pos(reads$start), transform_pos(reads$end)), anchor$left) else anchor$left
  reads$right <- if (have_spans) pmin(pmax(transform_pos(reads$start), transform_pos(reads$end)), anchor$right) else anchor$right

  features <- as.data.frame(records)
  if (!all(c("RID", "start", "end") %in% names(features))) stop("records require RID, start, end")
  if (!"track" %in% names(features)) features$track <- if ("class" %in% names(features)) features$class else rep("TF", nrow(features))
  if (anyNA(features$track) || any(!nzchar(as.character(features$track)))) stop("Footprint classes must be non-missing labels")
  levels_all <- if (is.factor(features$track)) levels(features$track) else unique(as.character(features$track))
  if (!"track_type" %in% names(features)) features$track_type <- footprint_track_type(features$track)
  if (anyNA(features$track_type) || any(!features$track_type %in% c("linker", "FIRE", "nucleosome", "TF", "m6A")))
    stop("Invalid track_type")
  types <- stats::setNames(footprint_track_type(levels_all), levels_all)
  type_pairs <- unique(features[, c("track", "track_type"), drop = FALSE])
  if (anyDuplicated(as.character(type_pairs$track))) stop("Each track label must have one track_type")
  types[as.character(type_pairs$track)] <- as.character(type_pairs$track_type)
  if (!is.null(tracks)) levels_all <- levels_all[levels_all %in% tracks]
  if (!is.null(track_types)) levels_all <- levels_all[types[levels_all] %in% track_types]
  colors <- footprint_palette(levels_all, types[levels_all], track_colors)
  if (is.null(track_order)) track_order <- levels_all[order(match(types[levels_all], c("linker", "FIRE", "nucleosome", "TF", "m6A")))]
  if (anyDuplicated(track_order) || !all(levels_all %in% track_order)) stop("track_order must include every selected class once")
  levels_all <- track_order[track_order %in% levels_all]
  colors <- colors[levels_all]
  labels <- stats::setNames(levels_all, levels_all)
  known <- intersect(levels_all, names(LCL_TRACK_LABELS))
  labels[known] <- LCL_TRACK_LABELS[known]
  if (!is.null(track_labels)) {
    known <- intersect(levels_all, names(track_labels)); labels[known] <- track_labels[known]
  }
  features <- features[features$track %in% levels_all & features$RID %in% reads$RID, , drop = FALSE]
  features <- features[order(match(features$track, levels_all)), , drop = FALSE]
  ix <- match(features$RID, reads$RID)
  features$row <- reads$row[ix]; features$.group <- reads$.group[ix]
  left <- transform_pos(features$start + if (interval_coordinates == "bed") 1 else 0)
  right <- transform_pos(features$end)
  pad <- if (interval_coordinates == "bed") 0.5 else 0
  features$left <- pmax(pmin(left, right) - pad, anchor$left - pad)
  features$right <- pmin(pmax(left, right) + pad, anchor$right + pad)
  features <- features[is.finite(features$left) & is.finite(features$right) & features$right > features$left, , drop = FALSE]
  features$.fill <- prefix("track:", features$track)
  features$fill <- unname(colors[as.character(features$track)])

  # Preserve the entropy report's default cluster/sample/allele bars and spacing.
  default_bars <- is.null(bar_cols) && leiden
  if (default_bars) {
    reads$.cluster_bar <- as.character(reads$.group)
    bar_cols <- if (is.null(group_col)) character() else ".cluster_bar"
    bar_palette <- c(bar_palette, cluster_id_palette(levels(reads$.group)))
    if (!is.null(sample_colors)) {
      reads$.sample_bar <- if (is.null(sample_label_column)) sub("_.*$", "", reads$sample_name) else as.character(reads[[sample_label_column]])
      bar_cols <- c(bar_cols, ".sample_bar"); bar_palette <- c(bar_palette, sample_colors)
      legend_extra <- c(legend_extra, names(sample_colors))
    }
    if (include_haplotype) {
      focal <- identical(region$region_type, "top_asfire_het")
      allele_colors <- if (focal) fiberseq_category_palette(result$allele_display_levels) else LCL_HAPLOTYPE_COLORS
      reads$.allele_bar <- if (focal) as.character(reads$allele_display) else if ("haplotype" %in% names(reads)) as.character(reads$haplotype) else rep("pooled", nrow(reads))
      bar_cols <- c(".allele_bar", bar_cols); bar_palette <- c(bar_palette, allele_colors)
      legend_extra <- c(legend_extra, names(allele_colors))
    }
  }
  if (is.null(bar_cols)) bar_cols <- character()
  if (is.null(bar_palette)) bar_palette <- character()
  bar_palette <- bar_palette[!duplicated(names(bar_palette))]
  width <- max(1, anchor$right - anchor$left)
  make_bars <- function(cols, right = FALSE) {
    if (!length(cols)) return(NULL)
    if (!all(cols %in% names(reads))) stop("Unknown bar column")
    do.call(rbind, lapply(seq_along(cols), function(i) {
      values <- as.character(reads[[cols[i]]])
      if (anyNA(values) || any(!values %in% names(bar_palette))) stop("Missing colors for bar column ", cols[i])
      if (default_bars && !right) {
        x <- anchor$left - (0.04 + 0.035 * (length(cols) - i)) * width; bw <- 0.025 * width
      } else {
        bw <- 0.022 * width
        x <- if (right) anchor$right + 0.006 * width + (i - 1) * 0.028 * width else
          anchor$left - 0.006 * width - (i - 1) * 0.028 * width - bw
      }
      data.frame(.group = reads$.group, row = reads$row, left = x, right = x + bw, .fill = paste0("bar:", values))
    }))
  }
  bars <- rbind(make_bars(bar_cols), make_bars(right_bar_cols, TRUE))
  xleft <- anchor$left - if (default_bars) (if (include_haplotype) 0.12 else 0.085) * width else
    if (length(bar_cols) || (coordinates == "identity" && !is.null(region$window_start)))
      (length(bar_cols) * 0.028 + 0.006) * width else 0
  xright <- anchor$right + if (length(right_bar_cols)) (length(right_bar_cols) * 0.028 + 0.006) * width else if (leiden) 0.5 else 0
  if (is.null(breaks)) breaks <- pretty(c(anchor$left, anchor$right), n = if (leiden) 6 else 5)
  breaks <- breaks[breaks >= anchor$left & breaks <= anchor$right]
  if (is.null(markers)) markers <- if (coordinates %in% c("auto", "tss", "snp", "center")) 0 else
    if (!is.null(region$window_start)) unique(transform_pos(c(region$start, region$end))) else numeric()
  counts <- table(reads$.group)
  if (is.null(group_labels)) group_labels <- stats::setNames(paste0(names(counts), " (n=", as.integer(counts), ")"), names(counts))
  color_values <- c(stats::setNames(colors, prefix("track:", names(colors))), stats::setNames(bar_palette, prefix("bar:", names(bar_palette))))
  shown <- if (legend_drop) levels_all[levels_all %in% features$track] else levels_all
  legend_breaks <- c(prefix("track:", shown), prefix("bar:", legend_extra))
  legend_labels <- c(unname(labels[shown]), legend_extra)
  p <- ggplot2::ggplot()
  if (backbone) p <- p + ggplot2::geom_segment(data = reads, ggplot2::aes(x = left, xend = right, y = row, yend = row), color = "grey80", linewidth = 0.25)
  p <- p + ggplot2::geom_rect(data = features, ggplot2::aes(xmin = left, xmax = right, ymin = row - 0.45, ymax = row + 0.45, fill = .fill))
  if (!is.null(bars) && nrow(bars)) p <- p + ggplot2::geom_rect(data = bars, ggplot2::aes(xmin = left, xmax = right, ymin = row - 0.5, ymax = row + 0.5, fill = .fill))
  if (length(markers)) p <- p + ggplot2::geom_vline(xintercept = markers, linetype = "dashed", color = "grey40", linewidth = 0.3)
  if (!is.null(group_col)) p <- p + ggplot2::facet_grid(.group ~ ., scales = "free_y", space = "free_y", labeller = ggplot2::as_labeller(group_labels))
  if (is.null(title) && leiden) title <- paste(c(region$annotation, result$group_id), collapse = " | ")
  p <- p + ggplot2::scale_fill_manual(values = color_values, breaks = legend_breaks, labels = legend_labels, name = legend_title, drop = legend_drop) +
    ggplot2::scale_x_continuous(breaks = breaks, labels = if (coordinates == "genomic") scales::comma else ggplot2::waiver()) +
    ggplot2::scale_y_reverse(expand = ggplot2::expansion(add = 0.6)) +
    ggplot2::coord_cartesian(xlim = c(xleft, xright), expand = FALSE,
      clip = if (show_RIDs) "off" else "on") +
    ggplot2::labs(x = anchor$x_label, y = "SMF reads", title = title, subtitle = subtitle) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 4, byrow = TRUE)) +
    cowplot::theme_cowplot(font_size = 10) +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(), strip.text.y = ggplot2::element_text(angle = 0),
      panel.spacing.y = grid::unit(2, "mm"), legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 8), legend.key.size = grid::unit(3, "mm"))
  if (show_RIDs) p <- p +
    ggplot2::geom_text(data = reads, ggplot2::aes(x = xleft, y = row, label = RID), hjust = 1.1, size = 2) +
    ggplot2::theme(plot.margin = ggplot2::margin(5.5, 5.5, 5.5, max(40, 3 * max(nchar(reads$RID)))))
  if (length(theme_overrides)) p <- p + do.call(ggplot2::theme, theme_overrides)
  attr(p, "footprint_data") <- list(reads = reads, features = features, colors = colors, anchor = anchor)
  p
}

LEIDEN_CLUSTER_COLORS <- c(
  "dodgerblue2", "#E31A1C", "green4", "#6A3D9A", "#FF7F00", "black", "gold1",
  "skyblue2", "#FB9A99", "palegreen2", "#CAB2D6", "#FDBF6F", "gray70", "khaki2",
  "maroon", "orchid1", "deeppink1", "blue1", "steelblue4", "darkturquoise",
  "green1", "yellow4", "yellow3", "darkorange4", "brown"
)

cluster_palette <- function(levels) {
  n <- length(levels)
  cols <- if (n <= length(LEIDEN_CLUSTER_COLORS)) {
    LEIDEN_CLUSTER_COLORS[seq_len(n)]
  } else {
    grDevices::colorRampPalette(LEIDEN_CLUSTER_COLORS)(n)
  }
  stats::setNames(cols, levels)
}

cluster_id_palette <- function(levels) {
  idx <- suppressWarnings(as.integer(sub("^cluster", "", levels)))
  if (anyNA(idx) || any(!grepl("^cluster[0-9]+$", levels))) idx <- seq_along(levels)
  cols <- if (max(idx) <= length(LEIDEN_CLUSTER_COLORS)) LEIDEN_CLUSTER_COLORS[idx] else
    grDevices::colorRampPalette(LEIDEN_CLUSTER_COLORS)(max(idx))[idx]
  stats::setNames(cols, levels)
}

theme_fiberseq <- function(base = c("classic", "bw", "cowplot"),
                           base_size = 9, base_family = "", overrides = list()) {
  base <- match.arg(base)
  value <- switch(base,
    classic = ggplot2::theme_classic(base_size = base_size, base_family = base_family),
    bw = ggplot2::theme_bw(base_size = base_size, base_family = base_family),
    cowplot = cowplot::theme_cowplot(font_size = base_size, font_family = base_family))
  if (length(overrides)) value <- value + do.call(ggplot2::theme, overrides)
  value
}

LCL_HAPLOTYPE_COLORS <- c(HP1 = "#ADD8E6", HP2 = "#FFF2AE", unphased = "#999999", pooled = "#BBBBBB")

fiberseq_category_palette <- function(categories) {
  categories <- sort(unique(as.character(categories)))
  categories <- c(setdiff(categories, c("unphased", "Unknown allele")),
    intersect(c("unphased", "Unknown allele"), categories))
  colors <- setNames(grDevices::hcl.colors(length(categories), "Dynamic"), categories)
  focal <- categories[grepl("^rs[0-9]+: [ACGT]$", categories)]
  colors[focal] <- c("#0072B2", "#D55E00", "#CC79A7", "#009E73")[seq_along(focal)]
  unknown <- intersect(c("unphased", "Unknown allele"), categories)
  colors[unknown] <- "#555555"
  colors
}

plot_anchor <- function(region) {
  focal <- !is.null(region$focal_pos) && !is.na(region$focal_pos)
  promoter <- !focal && isTRUE(region$region_type == "promoter") &&
    !is.null(region$tss) && !is.na(region$tss) && isTRUE(region$strand %in% c("+", "-"))
  start <- if (!is.null(region$analysis_start)) region$analysis_start else region$start
  end <- if (!is.null(region$analysis_end)) region$analysis_end else region$end
  anchor <- if (focal) region$focal_pos else if (promoter) region$tss else if (length(c(start, end))) floor(mean(c(start, end))) else NA_real_
  direction <- if (promoter && isTRUE(region$strand == "-")) -1L else 1L
  bounds <- sort(direction * (c(start, end) - anchor))
  list(anchor = anchor, direction = direction, left = bounds[1], right = bounds[2],
    promoter = promoter,
    x_label = if (focal) paste0("Position relative to ", region$focal_snp, " (bp)") else if (promoter) "Position relative to canonical TSS (bp); upstream < 0" else "Position relative to region centre (bp)")
}

methylation_area_annotation <- function(values, color, height = grid::unit(12, "mm")) {
  ComplexHeatmap::AnnotationFunction(which="column", n=length(values), height=height,
    var_import=list(values=values,color=color), fun=function(index) {
      y <- values[index]
      x <- seq_along(index)
      keep <- is.finite(y)
      grid::pushViewport(grid::viewport(xscale=c(.5,length(index)+.5),yscale=c(0,1),clip=FALSE))
      if (any(keep)) {
        grid::grid.rect(x=grid::unit(x[keep],"native"),y=grid::unit(0,"native"),
          width=grid::unit(1,"native"),height=grid::unit(y[keep],"native"),
          just=c("centre","bottom"),gp=grid::gpar(fill=color,col=NA))
      }
      grid::grid.yaxis(at=c(0,.5,1),label=c("0",".5","1"),gp=grid::gpar(fontsize=6))
      grid::popViewport()
    })
}
