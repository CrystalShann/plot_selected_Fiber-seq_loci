library(selectFiberseqLociWorkflow)
library(SummarizedExperiment)
e <- example_data()
set.seed(731)
rng <- .Random.seed
x <- analyze_loci(e$samples, e$regions, clustering = TRUE)
stopifnot(identical(rng, .Random.seed))
baseline <- analyze_loci(e$samples, e$regions, clustering = FALSE)
single <- analyze_loci(e$samples, e$regions[1], clustering = TRUE, consensus = FALSE)[[1]]
ns <- asNamespace("selectFiberseqLociWorkflow")
for (i in seq_along(x)) {
    fit <- metadata(x[[i]])$clustering
    stopifnot(identical(assay(x[[i]]), assay(baseline[[i]])),
        identical(colnames(x[[i]]), colnames(baseline[[i]])),
        identical(locus_profile(x[[i]]), locus_profile(baseline[[i]])),
        isTRUE(fit$params$consensus), isTRUE(fit$params$converged),
        fit$params$n_partitions == 100, fit$params$tau == 0.5)
    repeated <- analyze_loci(e$samples, e$regions[i], clustering = TRUE)[[1]]
    stopifnot(identical(colData(x[[i]])$cluster, colData(repeated)$cluster))
    h <- plot_locus(x[[i]], "heatmap", clustered = TRUE)
    stopifnot(length(h@top_annotation@anno_list) == fit$n_clusters,
        identical(names(h@left_annotation), c("cluster", "sample")))
    ord <- ns$.read_order(x[[i]], TRUE)
    stopifnot(identical(rownames(h@matrix), as.character(colData(x[[i]])$RID[ord])))
    # The negative-strand fixture reverses columns onto an increasing TSS axis.
    positions <- start(rowRanges(x[[i]]))
    geometry <- ns$.plot_geometry(x[[i]])
    stopifnot(identical(unname(h@matrix), unname(as.matrix(t(
        assay(x[[i]])[order(geometry$positions(positions)), ord, drop = FALSE])))))
    g <- plot_locus(x[[i]], "heatmap", clustered = TRUE, coordinates = "genomic")
    stopifnot(identical(unname(g@matrix), unname(as.matrix(t(assay(x[[i]])[, ord])))))
    # Draw all panels on both strands; returned heatmaps also work with draw().
    pdf <- tempfile(fileext = ".pdf")
    grDevices::pdf(pdf, width = 10, height = 14)
    for (clustered in c(FALSE, TRUE)) {
        ComplexHeatmap::draw(plot_locus(x[[i]], "heatmap", clustered))
        print(plot_locus(x[[i]], "profile", clustered))
        print(plot_locus(x[[i]], "footprints", clustered))
    }
    grDevices::dev.off()
    stopifnot(file.info(pdf)$size > 1000)
    unlink(pdf)
}
# Single-run compatibility is exactly the weighted Leiden result for this seed.
fit <- metadata(single)$clustering
expected <- withr::with_seed(1, igraph::cluster_leiden(fit$graph,
    objective_function = "modularity", weights = igraph::E(fit$graph)$weight,
    resolution = 1, n_iterations = -1))
labels <- ns$relabel_clusters_by_size(igraph::membership(expected)[rownames(fit$feat_mat)])
stopifnot(identical(fit$assignments$cluster, labels), is.na(fit$params$converged))

# Invalid consensus parameters must fail before file I/O.
for (args in list(list(consensus = NA), list(n_partitions = 0),
    list(n_partitions = 1.5), list(tau = 1.1), list(tau = NA),
    list(max_rounds = 0), list(seed = .Machine$integer.max))) {
    err <- try(do.call(analyze_loci, c(list(samples = NULL, regions = NULL,
        clustering = TRUE), args)), silent = TRUE)
    stopifnot(inherits(err, "try-error"))
}

# A one-partition consensus remains a matrix and can converge.
one <- analyze_loci(e$samples, e$regions[1], clustering = TRUE, n_partitions = 1)[[1]]
stopifnot(isTRUE(metadata(one)$clustering$params$converged))

# Exported summaries expose the method, seed count and convergence.
out <- tempfile("consensus-export-")
write_locus_results(x[[1]], out)
tab <- read.delim(file.path(out, names(x)[1], "clustered", "clustering_parameters.tsv"))
stopifnot(all(c("consensus", "n_partitions", "tau", "n_rounds", "converged") %in% tab$parameter))
unlink(out, recursive = TRUE)

# Single-base and single-read subsets still render on the common coordinate axis.
small <- x[[2]][1, 1, drop = FALSE]
pdf <- tempfile(fileext = ".pdf")
grDevices::pdf(pdf, width = 10, height = 14)
ComplexHeatmap::draw(plot_locus(small, "heatmap", clustered = TRUE))
print(plot_locus(small, "footprints", clustered = TRUE))
grDevices::dev.off()
unlink(pdf)
