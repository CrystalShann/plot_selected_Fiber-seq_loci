# Shared definitions from code/clustering_methods/Leiden_Manhattan/leiden_manhattan_functions.r
# See inst/SHARED_SOURCES.json and inst/SHARED_FUNCTIONS.tsv for provenance.

bin_read_matrix <- function(met_mat, region_start, region_end, window_size = 0) {
  M   <- as.matrix(met_mat)
  pos <- as.integer(colnames(M))

  if (window_size == 0) {
    anno <- data.frame(feature = seq_along(pos), win_start = pos, win_end = pos,
                       mid = pos, n_sites = 1L)
    colnames(M) <- as.character(pos)
    return(list(mat = M, window_anno = anno, window_size = 0))
  }

  starts <- seq(region_start, region_end, by = window_size)
  anno <- data.frame(feature   = seq_along(starts),
                     win_start = starts,
                     win_end   = pmin(starts + window_size - 1, region_end))
  anno$mid <- as.integer(floor((anno$win_start + anno$win_end) / 2))

  win_of_pos <- findInterval(pos, anno$win_start)
  stopifnot(all(win_of_pos >= 1), all(win_of_pos <= nrow(anno)))
  # Counts how many m6A sites fall into each window
  anno$n_sites <- tabulate(win_of_pos, nbins = nrow(anno))

  # sum of each read's site calls per occupied window, then divide by the
  # number of sites in that window -> mean call per window
  win_sums <- t(rowsum(t(M), group = win_of_pos))
  occupied <- as.integer(colnames(win_sums))
  mat <- sweep(win_sums, 2, anno$n_sites[occupied], "/")
  colnames(mat) <- as.character(anno$mid[occupied])
  rownames(mat) <- rownames(M)

  list(mat = mat, window_anno = anno, window_size = window_size)
}

manhattan_knn_graph <- function(mat, k_neighbors = 50, sigma = NULL, verbose = TRUE) {
  n <- nrow(mat)
  if (n < 3) stop("fewer than 3 reads to cluster")
  # determine how many (k) neighbors can be used
  k_eff <- min(k_neighbors, n - 1)
  if (verbose && k_eff < k_neighbors)
    cat(sprintf("KNN graph: k reduced from %d to %d (only %d reads)\n",
                k_neighbors, k_eff, n))

  # calculate the Manhattan distance between every pair of reads
  D <- as.matrix(dist(mat, method = "manhattan"))
  # diagonal contains each read compared with itself, but a read can not count itself as its nearest neighbor
  # change 0 to inf
  diag(D) <- Inf

  # k nearest neighbours of every read
  nn <- t(apply(D, 1, function(d) order(d)[seq_len(k_eff)]))
  # turn the neighbor table into pairs
  from <- rep(seq_len(n), each = k_eff)
  # gets the corresponding nearest neighbor read ID
  to   <- as.vector(t(nn))
  # get distance for each pair
  d_nn <- D[cbind(from, to)]

  
  # convert distance into similarity - use the average distance among nearest neighbor pairs
  if (is.null(sigma)) sigma <- mean(d_nn)
  if (!is.finite(sigma) || sigma <= 0) {
    warning("all KNN distances are 0 (identical reads); using sigma = 1")
    sigma <- 1
  }
  affinity <- exp(-d_nn / sigma)

  # remove duplicate direction edges
  # ex: 1-->3 and 3-->1 is taken as the same representation
  # output is unique undirected pairs --> union KNN graph 
    # if A considers B a neighbor or B considers A a neighbor, A and B get connected
    # does not require both reads to choose each other
  a <- pmin(from, to); b <- pmax(from, to)
  keep <- !duplicated(a * n + b)

  # create the edge table using read ID
  edges <- data.frame(from = rownames(mat)[a[keep]],
                      to   = rownames(mat)[b[keep]],
                      weight = affinity[keep],
                      manhattan_distance = d_nn[keep], stringsAsFactors = FALSE)
  # convert edge table into igraph object
  g <- igraph::graph_from_data_frame(
    edges, directed = FALSE,
    vertices = data.frame(name = rownames(mat), stringsAsFactors = FALSE))

  if (verbose)
    cat(sprintf("KNN graph: %d reads, %d edges, sigma = %.4g, mean KNN distance = %.4g\n",
                n, igraph::ecount(g), sigma, mean(d_nn)))

  list(graph = g, sigma = sigma, k_eff = k_eff,
       mean_knn_dist = mean(d_nn), dist = D)
}

leiden_partition <- function(graph, resolution = 1, n_iterations = -1, seed = 1) {
  set.seed(seed)
  cl <- igraph::cluster_leiden(graph,
                               objective_function = "modularity",
                               weights    = igraph::E(graph)$weight,
                               resolution = resolution,
                               n_iterations = n_iterations)
  list(membership = igraph::membership(cl), quality = cl$quality)
}

leiden_consensus_partition <- function(graph, resolution = 1, n_iterations = -1, seed = 1,
                                       consensus = FALSE, n_partitions = 100,
                                       tau = 0.5, max_rounds = 10) {
  if (!consensus)
    return(leiden_partition(graph, resolution = resolution,
                            n_iterations = n_iterations, seed = seed))
  reads <- igraph::V(graph)$name
  seeds <- seed + seq_len(n_partitions) - 1L

  # reads x partitions table of cluster numbers
  run_all <- function(g) {
    sapply(seeds, function(s) {
      leiden_partition(g, resolution = resolution, n_iterations = n_iterations,
                       seed = s)$membership[reads]
    })
  }
  # fraction of the partitions that co-cluster each pair of reads
  coclustering <- function(memb) {
    coassignment <- matrix(0, nrow = length(reads), ncol = length(reads),
                           dimnames = list(reads, reads))
    for (partition_index in seq_len(ncol(memb))) {
      indicator <- Matrix::sparseMatrix(i = seq_along(reads), j = memb[, partition_index], x = 1)
      coassignment <- coassignment + as.matrix(Matrix::tcrossprod(indicator))
    }
    coassignment / ncol(memb)
  }
  # TRUE when two partitions group the reads identically, whatever the labels
  same_grouping <- function(a, b) {
    n_a <- length(unique(a))
    n_a == length(unique(b)) && nrow(unique(cbind(a, b))) == n_a
  }

  memb <- run_all(graph)
  converged <- FALSE
  for (round in seq_len(max_rounds)) {
    D <- coclustering(memb)
    W <- D
    diag(W) <- 0
    best <- apply(W, 1, max)
    W[W < tau] <- 0
    # reconnect reads that lost every edge to their most co-clustered read(s)
    for (i in which(rowSums(W) == 0 & best > 0)) {
      j <- which(D[i, ] == best[i] & seq_along(reads) != i)
      W[i, j] <- W[j, i] <- best[i]
    }
    g_D <- igraph::graph_from_adjacency_matrix(W, mode = "undirected",
                                              weighted = TRUE, diag = FALSE)
    memb <- run_all(g_D)
    if (all(apply(memb, 2, same_grouping, b = memb[, 1]))) {
      converged <- TRUE
      break
    }
  }
  if (!converged)
    warning(sprintf(paste("consensus clustering did not converge in %d rounds;",
                          "returning the partition of seed %d"), max_rounds, seed))

  membership <- setNames(memb[, 1], reads)
  quality <- igraph::modularity(graph, membership, weights = igraph::E(graph)$weight,
                                resolution = resolution)
  list(membership = membership, quality = quality, n_rounds = round,
       converged = converged, consensus_matrix = D)
}

relabel_clusters_by_size <- function(membership) {
  ord <- names(sort(table(membership), decreasing = TRUE))
  factor(paste0("cluster", match(as.character(membership), ord)),
         levels = paste0("cluster", seq_along(ord)))
}

cluster_feature_profiles <- function(feat_mat, cluster, na.rm = TRUE) {
  profiles <- t(sapply(levels(cluster), function(cl)
    colMeans(feat_mat[cluster == cl, , drop = FALSE], na.rm = na.rm)))
  colnames(profiles) <- colnames(feat_mat)
  profiles
}

leiden_manhattan_consensus_cluster <- function(met_mat, rids_df,
                                               region_start, region_end,
                                               window_size = 0,
                                               k_neighbors = 10,
                                               resolution = 1,
                                               sigma = NULL, seed = 1,
                                               consensus = TRUE,
                                               n_partitions = 100,
                                               tau = 0.5, max_rounds = 10,
                                               verbose = TRUE,
                                               orient_strand = FALSE, strand_col = "tss_strand") {
  rids_df <- rids_df[match(rownames(met_mat), as.character(rids_df$RID)), ]
  stopifnot(!any(is.na(rids_df$RID)))
  if (orient_strand) met_mat <- orient_rows_by_strand(met_mat, rids_df[[strand_col]],
                                                    offsets = colnames(met_mat))

  binned <- bin_read_matrix(met_mat, region_start, region_end, window_size)
  feat   <- binned$mat
  if (ncol(feat) < 2) stop("fewer than 2 informative features")
  if (anyNA(feat))
    warning(sprintf("%d missing feature value(s) remain; use full-span reads", sum(is.na(feat))))

  knn  <- manhattan_knn_graph(feat, k_neighbors = k_neighbors, sigma = sigma,
                              verbose = verbose)
  part <- leiden_consensus_partition(knn$graph, resolution = resolution, seed = seed,
                                     consensus = consensus, n_partitions = n_partitions,
                                     tau = tau, max_rounds = max_rounds)
  cluster <- relabel_clusters_by_size(part$membership[rownames(feat)])
  if (verbose) {
    cat(sprintf("%s Leiden (resolution = %g): %d clusters\n",
                if (consensus) "consensus" else "single", resolution, nlevels(cluster)))
    print(table(cluster))
  }

  meta_cols <- intersect(c("sample_name", "chr", "start", "end", "strand"),
                         colnames(rids_df))
  assignments <- data.frame(RID = rownames(feat), cluster = cluster,
                            stringsAsFactors = FALSE)
  assignments <- cbind(assignments,
                       rids_df[match(assignments$RID, as.character(rids_df$RID)),
                               meta_cols, drop = FALSE])
  rownames(assignments) <- NULL

  list(feat_mat    = feat,
       window_anno = binned$window_anno,
       assignments = assignments,
       profiles    = cluster_feature_profiles(feat, cluster),
       graph       = knn$graph,
       n_clusters  = nlevels(cluster),
       params      = list(window_size = window_size,
                          k_neighbors = k_neighbors, k_eff = knn$k_eff,
                          resolution = resolution, sigma = knn$sigma,
                          mean_knn_dist = knn$mean_knn_dist,
                          quality = part$quality, seed = seed,
                          consensus = consensus,
                          n_partitions = if (consensus) n_partitions else NA_integer_,
                          tau = if (consensus) tau else NA_real_,
                          n_rounds = if (consensus) part$n_rounds else NA_integer_,
                          converged = if (consensus) part$converged else NA,
                          region_start = region_start, region_end = region_end,
                          n_reads = nrow(feat), n_features = ncol(feat),
                          orient_strand = orient_strand))
}
