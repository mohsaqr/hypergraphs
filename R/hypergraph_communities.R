# Repeated Infomap on the association projection, following the paper's
# representation-comparison workflow. hypergraphs owns the hypergraph projection;
# cograph owns the graph clustering and quality kernels.

.thg_partition_vector <- function(partition, nodes) {
  if (inherits(partition, "hg_communities")) partition <- partition$medoid
  if (is.data.frame(partition)) {
    label_col <- intersect(c("community", "cluster", "label", "predicted"),
                           names(partition))
    if (!"node" %in% names(partition) || !length(label_col)) {
      .thg_bad_input("a partition data.frame needs `node` and a label column")
    }
    partition <- stats::setNames(as.character(partition[[label_col[1L]]]),
                                  as.character(partition$node))
  }
  if (is.null(names(partition))) {
    if (length(partition) != length(nodes)) {
      .thg_bad_input("an unnamed partition must have one label per node")
    }
    names(partition) <- nodes
  }
  partition <- .thg_unique_assignment(partition, "partition")
  if (length(setdiff(nodes, names(partition)))) {
    .thg_bad_input("the partition does not cover every projected node")
  }
  labels <- as.character(partition[nodes])
  if (anyNA(labels)) .thg_bad_input("the partition labels contain NA")
  labels
}

# One value per key of a named assignment (node -> community, hyperedge ->
# source). Keys must be present and non-empty; a key repeated with the same
# value is one assignment, a key repeated with different values is refused,
# because which of them wins would depend on row order.
.thg_unique_assignment <- function(values, arg) {
  keys <- names(values)
  if (anyNA(keys) || any(!nzchar(keys))) {
    .thg_bad_input(sprintf("`%s` has missing or empty names", arg))
  }
  pairs <- !duplicated(data.frame(key = keys, value = as.character(values),
                                  stringsAsFactors = FALSE))
  values <- values[pairs]
  conflicting <- unique(names(values)[duplicated(names(values))])
  if (length(conflicting)) {
    .thg_bad_input(sprintf(
      "`%s` assigns different values to the same name: %s", arg,
      paste(utils::head(conflicting, 5L), collapse = ", ")
    ))
  }
  values
}

#' Stable community detection in hypergraphs
#'
#' The hypergraph method of [hg_communities()]. Detects communities using
#' repeated runs of Infomap on a pairwise projection of the hypergraph or
#' iteratively reweighted modularity maximization (IRMM). Computes adjusted
#' mutual information (AMI), adjusted Rand index (ARI) and normalized mutual
#' information (NMI) for every pair of partitions. The partition with the
#' largest sum of pairwise AMI scores is selected as the medoid.
#'
#' By default, Infomap is run on the normalized association graph using
#' 50 independent seeds and 100 trials per seed.
#'
#' @param x A static `net_hg` object.
#' @param n_runs Number of independent seeded runs of Infomap or IRMM.
#'   Defaults to 50.
#' @param trials Number of Infomap trials per run. Defaults to 100.
#' @param seeds Integer vector of seeds for the independent runs.
#'   If `NULL`, uses `seq_len(n_runs)`.
#' @param method Pairwise projection used by Infomap. One of:
#'   - `"association"` (default): the normalized association graph,
#'     corresponding to the hypergraph-derived representations `bh`, `bhs`,
#'     `mh` and `mhs`.
#'   - `"citation"`: the source-to-member graph, corresponding to the
#'     classic graph representations `bg` and `mg`, or their undirected
#'     variants `bgu` and `mgu` when `directed = FALSE`.
#'
#'   See [pairwise_network()].
#' @param duplicate_edges How to handle hyperedges with identical member
#'   sets. Use `"count"` (default) to count every occurrence or
#'   `"collapse"` to count each distinct member set once.
#' @param self_association Logical. For `method = "association"`, whether
#'   to include a source-to-member term. Defaults to `FALSE`.
#' @param edge_source Source node of each hyperedge. Required for the
#'   citation projection or when `self_association = TRUE`. If `NULL`,
#'   uses the `source` attribute. Supply a column name, a vector in
#'   hyperedge order, a vector named by hyperedge, or a data frame with
#'   `edge` and `source` columns.
#' @param directed Logical. For `method = "citation"`, whether Infomap
#'   uses directed flow on the source-to-member graph. Defaults to `FALSE`.
#' @param type Community detection algorithm. One of:
#'   - `"infomap"` (default): Infomap on the pairwise projection specified
#'     by `method`.
#'   - `"irmm"`: iteratively reweighted modularity maximization. Applies
#'     Louvain community detection to the random-walk clique reduction
#'     \eqn{A = H W (D_e - I)^{-1} H^T}. Each hyperedge is then assigned
#'     a new weight
#'     \eqn{w'(e) = \frac{1}{m}\sum_{i=1}^{c} \frac{\delta(e) + c}{k_i(e) + 1}},
#'     which is averaged with its previous weight. This process continues
#'     until the largest weight change is at most `delta` or `max_iter`
#'     is reached.
#'
#'   IRMM operates directly on the hypergraph. The arguments `trials`,
#'   `method`, `duplicate_edges`, `self_association`, `edge_source` and
#'   `directed` do not apply and, if supplied, raise a
#'   `hypergraphs_bad_input` error. Each of the `n_runs` runs is a complete
#'   IRMM fit. The Louvain steps use R's random number generator with the
#'   seed assigned to that run. The caller's RNG state is restored after
#'   fitting. The igraph package is required for IRMM.
#' @param delta Convergence threshold for `type = "irmm"`. Reweighting
#'   stops when no hyperedge weight changes by more than `delta` in a
#'   single pass. Defaults to 0.01.
#' @param max_iter Maximum number of reweighting passes for
#'   `type = "irmm"`. Defaults to 50. A run that reaches this limit is
#'   marked as `converged = FALSE` in the `"runs"` table and raises one
#'   `hypergraphs_no_converge` warning.
#' @param edge_weights Initial positive hyperedge weights for
#'   `type = "irmm"`. Supply one weight per hyperedge or a single weight
#'   to be recycled. If `NULL`, uses the window counts of a
#'   [hypergraph_window()] object, or unit weights otherwise.
#' @param parallel Logical. Whether to execute the `n_runs` independent
#'   runs in parallel using `parallel::mclapply()`. Defaults to `FALSE`.
#'   On Windows, runs are executed serially. Each run uses its
#'   corresponding seed in `seeds`, so parallel and serial execution
#'   produce identical results.
#' @param n_cores Integer. Number of cores to use when `parallel = TRUE`.
#'   Defaults to 2.
#' @return An `hg_communities` object with `print()` and `plot()` methods.
#'   By default, [hg_get()] returns the medoid partition, with one row per
#'   node and its assigned `community`. The `what` argument also provides
#'   access to individual partitions, run summaries, community sizes and
#'   pairwise AMI, ARI and NMI scores. See [hg_get.hg_communities()].
#'
#'   For Infomap, the `"runs"` table contains the following columns:
#'   - `run`: run identifier.
#'   - `seed`: random seed used for the run.
#'   - `n_communities`: number of detected communities.
#'   - `codelength`: two-level map equation codelength, in bits, of the
#'     resulting partition.
#'
#'   Codelength is computed using the flow model implemented in Infomap
#'   2.x. For undirected graphs, node flow is proportional to node
#'   strength, with no teleportation. For directed graphs, node flow is
#'   based on PageRank with a teleportation probability of 0.15 and
#'   teleportation targets weighted by outgoing node strength. Teleportation
#'   is unrecorded, so only steps along links contribute to the encoding.
#'
#'   For undirected graphs, partitions are obtained from igraph's Infomap
#'   implementation. Its reported codelength, which includes teleportation
#'   even for undirected graphs, is not used. For directed graphs, the
#'   initial partition from igraph is refined by moving nodes between
#'   communities using the flow model described above. For directed graphs
#'   with at most 500 nodes, each run also searches for a partition starting
#'   with one community per node and retains the partition with the
#'   shorter codelength.
#'
#'   For IRMM, the `"runs"` table contains the following columns:
#'   - `run`: run identifier.
#'   - `seed`: random seed used for the run.
#'   - `n_communities`: number of detected communities.
#'   - `iterations`: number of reweighting passes.
#'   - `converged`: whether the convergence threshold was reached.
#'   - `max_weight_change`: largest hyperedge weight change in the final
#'     pass.
#'   - `modularity`: linear hypergraph modularity, as computed by
#'     [hg_modularity()].
#'
#'   For IRMM, `projection` contains the final reweighted clique reduction
#'   of the medoid run. Calling `hg_get(fit, what = "weights")` returns
#'   one row per hyperedge, with columns `edge`, `size`, `initial_weight`
#'   and `weight`, where `weight` is the final weight from the medoid run.
#' @seealso [hg_modularity()] for computing the modularity of a partition.
#' @examples
#' dat <- data.frame(
#'   member = c("a", "b", "c", "a", "b", "c", "x", "y", "z", "x", "y", "z"),
#'   edge = rep(paste0("e", 1:4), each = 3)
#' )
#' h <- hypergraph_membership(dat, node = "member", hyperedge = "edge")
#' if (requireNamespace("igraph", quietly = TRUE)) {
#'   fit <- hg_communities(h, n_runs = 2, trials = 2, seeds = 1:2)
#'   hg_get(fit)
#'   irmm <- hg_communities(h, type = "irmm", n_runs = 3, seeds = 1:3)
#'   hg_get(irmm)
#'   hg_get(irmm, what = "runs")
#' }
#' @param ... Must be empty. Supplying an argument supported only by the
#'   memory-network method raises a `hypergraphs_bad_input` error.
#' @export
hg_communities.net_hg <- function(x, n_runs = 50L, trials = 100L,
                                  seeds = NULL,
                                  method = c("association", "citation"),
                                  duplicate_edges = c("count", "collapse"),
                                  self_association = FALSE,
                                  edge_source = NULL, directed = FALSE,
                                  type = c("infomap", "irmm"), delta = 0.01,
                                  max_iter = 50L, edge_weights = NULL,
                                  parallel = FALSE, n_cores = 2L, ...) {
  .ho_no_dots(..., .for = "a hypergraph")
  hg <- x
  .thg_check_hg(hg)
  type <- match.arg(type)
  foreign <- intersect(names(match.call())[-1L], if (identical(type, "irmm")) {
    c("trials", "method", "duplicate_edges", "self_association",
      "edge_source", "directed")
  } else {
    c("delta", "max_iter", "edge_weights")
  })
  if (length(foreign)) {
    .thg_bad_input(sprintf("%s: not used by `type = \"%s\"`",
                           paste0("`", foreign, "`", collapse = ", "), type))
  }
  if (identical(type, "irmm")) {
    return(.hg_irmm_communities(hg, n_runs = n_runs, seeds = seeds,
                                delta = delta, max_iter = max_iter,
                                edge_weights = edge_weights,
                                parallel = parallel, n_cores = n_cores))
  }
  method <- match.arg(method)
  duplicate_edges <- match.arg(duplicate_edges)
  if (!is.logical(directed) || length(directed) != 1L || is.na(directed)) {
    .thg_bad_input("`directed` must be TRUE or FALSE")
  }
  if (directed && !identical(method, "citation")) {
    .thg_bad_input("`directed` applies to `method = \"citation\"` only")
  }
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop(errorCondition(
      "`hg_communities()` needs the suggested package `igraph` for Infomap",
      class = "hypergraphs_missing_dependency", call = NULL
    ))
  }
  whole <- function(x, name) {
    if (length(x) != 1L || !is.numeric(x) || !is.finite(x) || x < 1 ||
        abs(x - round(x)) > sqrt(.Machine$double.eps)) {
      .thg_bad_input(sprintf("`%s` must be one positive whole number", name))
    }
    as.integer(x)
  }
  n_runs <- whole(n_runs, "n_runs")
  trials <- whole(trials, "trials")
  seeds <- seeds %||% seq_len(n_runs)
  if (length(seeds) != n_runs || any(!is.finite(seeds)) ||
      any(abs(seeds - round(seeds)) > sqrt(.Machine$double.eps))) {
    .thg_bad_input("`seeds` must contain one whole-number seed per run")
  }
  seeds <- as.integer(seeds)

  projection <- if (identical(method, "association")) {
    .hg_projection(
      hg, type = "association", what = "matrix",
      duplicate_edges = duplicate_edges,
      self_association = self_association, edge_source = edge_source
    )
  } else {
    .hg_projection(
      hg, type = "citation", what = "matrix",
      duplicate_edges = duplicate_edges, edge_source = edge_source,
      directed = directed
    )
  }
  projection <- as.matrix(projection)
  nodes <- rownames(projection)
  if (length(nodes) == 0L) {
    .thg_bad_input("community detection requires at least one projected node")
  }
  edgeless <- !any(projection != 0)
  # Each run seeds itself (cograph restores the caller's RNG), so the runs
  # are independent and `parallel = TRUE` reproduces the serial result.
  # igraph's directed Infomap searches a flow with recorded teleportation,
  # so its partition need not minimise the codelength reported here. Its
  # partition therefore starts a node-moving search on the reported flow.
  flow <- if (directed && !edgeless) .hcm_flow(unname(projection), tau = 0.15)
  fits <- .ho_apply(seq_len(n_runs), function(i) {
    if (edgeless) {
      tab <- data.frame(node = nodes,
                        community = as.character(seq_along(nodes)),
                        stringsAsFactors = FALSE)
      codelength <- NA_real_
    } else {
      fit <- cograph::community_infomap(
        projection, nb.trials = trials, seed = seeds[i], directed = directed
      )
      tab <- data.frame(node = as.character(fit$node),
                        community = as.character(fit$community),
                        stringsAsFactors = FALSE)
      tab <- tab[match(nodes, tab$node), , drop = FALSE]
      rownames(tab) <- NULL
      if (directed) {
        refined <- .hg_refine_directed(flow, tab$community, seeds[i])
        tab$community <- as.character(refined$module)
        codelength <- refined$codelength
      } else {
        codelength <- .hg_map_codelength(projection, tab$community,
                                         directed = FALSE)
      }
    }
    tab$run <- i
    tab$seed <- seeds[i]
    list(partition = tab, metadata = data.frame(
      run = i, seed = seeds[i], n_communities = length(unique(tab$community)),
      codelength = as.numeric(codelength), stringsAsFactors = FALSE
    ))
  }, parallel = parallel, n_cores = n_cores)
  partitions <- lapply(fits, `[[`, "partition")
  metadata <- lapply(fits, `[[`, "metadata")

  similarities <- .hg_run_similarity(
    lapply(partitions, `[[`, "community")
  )
  medoid_run <- unname(which.max(rowSums(similarities$ami))[1L])
  medoid <- partitions[[medoid_run]][, c("node", "community"), drop = FALSE]
  sizes <- as.data.frame(table(medoid$community), stringsAsFactors = FALSE)
  names(sizes) <- c("community", "n_nodes")
  sizes <- sizes[.ho_order(-sizes$n_nodes, sizes$community), , drop = FALSE]
  rownames(sizes) <- NULL

  structure(list(
    medoid = medoid,
    partitions = do.call(rbind, partitions),
    similarity = similarities,
    runs = do.call(rbind, metadata),
    sizes = sizes,
    projection = projection,
    medoid_run = medoid_run,
    params = list(n_runs = n_runs, trials = trials, seeds = seeds,
                  method = method, duplicate_edges = duplicate_edges,
                  self_association = self_association, directed = directed)
  ), class = "hg_communities")
}

#' Compare community structure across network representations
#'
#' Compares community detection results obtained from different
#' representations of the same data, such as the eight GFCC representations.
#' The comparison uses the AMI medoid of each [hg_communities()] fit and
#' includes community size distributions, pairwise adjusted mutual
#' information (AMI), adjusted Rand index (ARI) and normalized mutual
#' information (NMI), as well as summaries of the number of communities,
#' singleton communities and the relative sizes of the two largest
#' communities.
#'
#' @param ... At least two uniquely named [hg_communities()] fits on the
#'   same nodes, or a single named list of such fits. The names are used
#'   as model labels in the output tables. For example,
#'   `mh = multi, bh = binary` labels the two fits `mh` and `bh`.
#'   Must be empty for [hg_get()]. The `print()` and `plot()` methods
#'   ignore additional arguments.
#' @param hg Optional static `net_hg` object on which the fits were
#'   computed. If supplied, [hg_community_quality()] is used to evaluate
#'   each medoid partition on the projection stored in its corresponding
#'   fit. For `type = "irmm"`, this is the final reweighted clique
#'   reduction. The resulting scores are available through
#'   `hg_get(what = "quality")`. Community quality measures are defined
#'   only for undirected graphs. A fit obtained from a directed citation
#'   graph therefore has `NA` quality scores and raises a
#'   `hypergraphs_undefined_statistic` warning.
#' @return A `hypergraphs_community_comparison` object. Use [hg_get()]
#'   with the `what` argument to retrieve one of the following tables:
#'
#'   - `"summary"` (default): one row per fit, with columns `model`,
#'     `medoid_seed`, `n_runs`, `n_communities`, `n_singletons`,
#'     `n_nontrivial`, `largest_size`, `second_size` and `balance`.
#'     Balance is the size of the second-largest community divided by
#'     the size of the largest community.
#'   - `"similarity"`: one row per pair of fits, with columns `model_a`,
#'     `model_b`, `n_nodes`, `ami`, `ari` and `nmi`. Similarity scores
#'     are computed on the nodes shared by both medoid partitions.
#'     The number of shared nodes is reported in `n_nodes`. If fewer
#'     than two nodes are shared, all three similarity scores are `NA`
#'     and a `hypergraphs_undefined_statistic` warning is raised.
#'   - `"sizes"`: one row per community in each medoid partition, with
#'     columns `model`, `rank` and `n_nodes`.
#'   - `"quality"`: one row per fit, with the columns returned by
#'     [hg_community_quality()]. Available only when `hg` is supplied.
#'
#'   The `plot()` method supports the following visualizations:
#'
#'   - `what = "sizes"`: complementary cumulative community size
#'     distributions, showing the number of communities at least as
#'     large as a given size. Both axes are logarithmic. Each distinct
#'     community size is represented by a point, so fits whose
#'     communities are all of equal size remain visible.
#'   - `what = "similarity"`: a pairwise similarity matrix with AMI
#'     below the diagonal and ARI above it. Values are displayed in
#'     the cells. The diverging color scale ranges from -1 to 1,
#'     with white at zero, because chance-corrected agreement scores
#'     can be negative. Undefined values are shown in gray.
#' @examples
#' dat <- data.frame(
#'   member = c("a", "b", "c", "a", "b", "c", "x", "y", "z", "x", "y", "z"),
#'   edge = rep(paste0("e", 1:4), each = 3)
#' )
#' h <- hypergraph_membership(dat, node = "member", hyperedge = "edge")
#' if (requireNamespace("igraph", quietly = TRUE)) {
#'   multi <- hg_communities(h, n_runs = 2, trials = 2, seeds = 1:2)
#'   binary <- hg_communities(h, n_runs = 2, trials = 2, seeds = 1:2,
#'                            duplicate_edges = "collapse")
#'   comparison <- hg_compare_communities(mh = multi, bh = binary)
#'   hg_get(comparison)
#'   hg_get(comparison, what = "similarity")
#' }
#' @export
hg_compare_communities <- function(..., hg = NULL) {
  fits <- list(...)
  if (length(fits) == 1L && is.list(fits[[1L]]) &&
      !inherits(fits[[1L]], "hg_communities")) {
    fits <- fits[[1L]]
  }
  if (!is.null(hg)) .thg_check_hg(hg)
  if (length(fits) < 2L || is.null(names(fits)) || any(!nzchar(names(fits))) ||
      anyDuplicated(names(fits)) ||
      !all(vapply(fits, inherits, logical(1L), "hg_communities"))) {
    .thg_bad_input("supply at least two distinctly named hg_communities() fits")
  }
  models <- names(fits)
  summary_rows <- lapply(models, function(model) {
    fit <- fits[[model]]
    sizes <- fit$sizes$n_nodes
    data.frame(
      model = model, medoid_seed = fit$runs$seed[fit$medoid_run],
      n_runs = nrow(fit$runs), n_communities = length(sizes),
      n_singletons = sum(sizes == 1L), n_nontrivial = sum(sizes > 1L),
      largest_size = sizes[[1L]],
      second_size = if (length(sizes) > 1L) sizes[[2L]] else NA_integer_,
      balance = if (length(sizes) > 1L) sizes[[2L]] / sizes[[1L]] else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  size_rows <- lapply(models, function(model) {
    sizes <- fits[[model]]$sizes$n_nodes
    data.frame(model = model, rank = seq_along(sizes), n_nodes = sizes,
               stringsAsFactors = FALSE)
  })
  pairs <- utils::combn(models, 2L)
  similarity_rows <- lapply(seq_len(ncol(pairs)), function(k) {
    a <- fits[[pairs[1L, k]]]$medoid
    b <- fits[[pairs[2L, k]]]$medoid
    joined <- merge(a, b, by = "node", suffixes = c("_a", "_b"))
    # Agreement compares how two partitions group the same nodes; with
    # fewer than two shared nodes there is no pair of nodes to agree on, so
    # the scores are undefined, not perfect.
    defined <- nrow(joined) >= 2L
    agreement <- function(metric) {
      if (defined) metric(joined$community_a, joined$community_b) else NA_real_
    }
    data.frame(
      model_a = pairs[1L, k], model_b = pairs[2L, k], n_nodes = nrow(joined),
      ami = agreement(.thg_ami), ari = agreement(.thg_ari),
      nmi = agreement(.thg_nmi),
      stringsAsFactors = FALSE
    )
  })
  similarity <- do.call(rbind, similarity_rows)
  undefined <- similarity$n_nodes < 2L
  if (any(undefined)) {
    warning(warningCondition(
      sprintf(paste0("%d pair(s) of fits share fewer than two nodes (%s); ",
                     "their AMI, ARI and NMI are NA."),
              sum(undefined),
              paste(sprintf("%s-%s", similarity$model_a[undefined],
                            similarity$model_b[undefined]),
                    collapse = ", ")),
      class = "hypergraphs_undefined_statistic"
    ))
  }
  directed <- vapply(fits, \(fit) isTRUE(fit$params$directed), logical(1L))
  if (!is.null(hg) && any(directed)) {
    warning(warningCondition(
      sprintf(paste0("fit(s) %s ran on a directed citation graph; the quality ",
                     "scores are defined on undirected projections, so their ",
                     "quality row is NA."),
              paste(sprintf("`%s`", models[directed]), collapse = ", ")),
      class = "hypergraphs_undefined_statistic"
    ))
  }
  quality <- if (is.null(hg)) NULL else do.call(rbind, lapply(models, function(model) {
    fit <- fits[[model]]
    if (directed[[model]]) {
      # Score the symmetrised projection only to obtain the column layout;
      # every value is then blanked, never reported.
      projection <- as.matrix(fit$projection)
      q <- .thg_projection_quality(projection + t(projection), fit)
      q[] <- lapply(q, \(column) column[NA_integer_])
    } else {
      q <- .thg_projection_quality(fit$projection, fit)
    }
    data.frame(model = model, q, stringsAsFactors = FALSE)
  }))
  structure(list(
    models = models,
    summary = do.call(rbind, summary_rows),
    sizes = do.call(rbind, size_rows),
    similarity = similarity,
    quality = quality
  ), class = "hypergraphs_community_comparison")
}

#' @rdname hg_compare_communities
#' @param x A `hypergraphs_community_comparison` object.
#' @param n Number of rows of the default table to print. Default `10`.
#' @export
print.hypergraphs_community_comparison <- function(x, n = 10L, ...) {
  .ho_cat(sprintf("Community comparison across %d representations: %s\n",
                  length(x$models), paste(x$models, collapse = ", ")))
  .ho_print_table(x, n)
  invisible(x)
}

#' @rdname hg_compare_communities
#' @param what For [hg_get()], choose `"summary"` (default), `"similarity"`,
#'   `"sizes"` or `"quality"` (requires `hg`). For `plot()`, choose
#'   `"sizes"` (default) or `"similarity"`.
#' @export
hg_get.hypergraphs_community_comparison <- function(x,
                                                  what = c("summary",
                                                           "similarity",
                                                           "sizes",
                                                           "quality"),
                                                  ...) {
  .ho_no_dots(..., .for = "hg_get() on a `hypergraphs_community_comparison`")
  what <- .ho_match_what(what)
  out <- x[[what]]
  if (is.null(out)) {
    .thg_bad_input("quality scores need the hypergraph: hg_compare_communities(..., hg = )")
  }
  rownames(out) <- NULL
  out
}

#' @rdname result-summary
#' @export
summary.hypergraphs_community_comparison <- function(object, ...) {
  .ho_summary(object)
}

#' @rdname result-summary
#' @export
summary.hg_communities <- function(object, ...) .ho_summary(object)

#' @rdname hg_compare_communities
#' @return For `plot`, a ggplot object.
#' @export
plot.hypergraphs_community_comparison <- function(x, what = c("sizes", "similarity"),
                                             ...) {
  what <- .ho_match_what(what)
  if (identical(what, "sizes")) {
    sizes <- hg_get(x, what = "sizes")
    curve <- do.call(rbind, lapply(split(sizes, sizes$model), function(d) {
      s <- .ho_sort(d$n_nodes)
      distinct <- unique(s)
      data.frame(model = d$model[[1L]], size = distinct,
                 n_at_least = vapply(distinct, function(v) sum(s >= v), numeric(1L)),
                 stringsAsFactors = FALSE)
    }))
    curve$model <- factor(curve$model, levels = x$models)
    n_models <- length(x$models)
    # a fit whose communities share one size is a single point: geom_step
    # draws nothing for it, so every distinct size is also marked
    stepped <- curve[curve$model %in% names(which(table(curve$model) > 1L)), ,
                     drop = FALSE]
    return(
      ggplot2::ggplot(curve, ggplot2::aes(x = .data$size, y = .data$n_at_least,
                                          colour = .data$model,
                                          linetype = .data$model,
                                          shape = .data$model)) +
        ggplot2::geom_step(data = stepped, direction = "vh", linewidth = 0.7) +
        ggplot2::geom_point(size = 2) +
        ggplot2::scale_shape_manual(
          values = rep_len(c(16, 17, 15, 3, 4, 8), n_models), name = NULL) +
        ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
        ggplot2::scale_colour_manual(values = rep_len(.thg_okabe_ito, n_models),
                                     name = NULL) +
        ggplot2::scale_linetype_manual(
          values = rep_len(c("solid", "dashed", "dotted", "dotdash",
                             "longdash", "twodash"), n_models), name = NULL) +
        ggplot2::labs(x = "cluster size", y = "number of clusters at least this large") +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(legend.position = "right")
    )
  }
  # AMI below the diagonal, ARI above it, as in the paper's Figure 8c;
  # cograph draws the matrix.
  # AMI and ARI are chance-corrected and can be negative (agreement below
  # chance): a diverging scale over [-1, 1] with a white zero, and a grey
  # that no agreement value maps to for undefined cells.
  cograph::plot_heatmap(
    .thg_similarity_matrix(x), show_values = TRUE, limits = c(-1, 1),
    midpoint = 0, colors = c("#D33F6A", "#FFFFFF", "#4A6FE3"),
    na_color = "#999999", show_diagonal = FALSE,
    legend_title = "AMI (below)\nARI (above)", axis_text_angle = 0,
    value_size = 3
  )
}

# The similarity matrix with AMI below and ARI above the diagonal.
.thg_similarity_matrix <- function(x) {
  models <- x$models
  sim <- x$similarity
  m <- matrix(NA_real_, length(models), length(models),
              dimnames = list(models, models))
  m[cbind(match(sim$model_b, models), match(sim$model_a, models))] <- sim$ami
  m[cbind(match(sim$model_a, models), match(sim$model_b, models))] <- sim$ari
  m
}

#' @rdname hg_get.hg_communities
#' @param n Number of rows of the default table to print. Default `10`.
#' @export
print.hg_communities <- function(x, n = 10L, ...) {
  algorithm <- if (identical(x$params$type, "irmm")) "IRMM" else "Infomap"
  .ho_cat(sprintf(paste0("Hypergraph %s communities: %s, %s ",
                         "(the medoid of %s, run %d, seed %d)\n"),
                  algorithm, .ho_n(nrow(x$medoid), "node"),
                  .ho_n(nrow(x$sizes), "community", "communities"),
                  .ho_n(nrow(x$runs), "run"),
                  x$medoid_run, x$runs$seed[x$medoid_run]))
  .ho_print_table(x, n)
  invisible(x)
}

#' Inspect and plot hypergraph community detection results
#'
#' Extracts tables, prints results and plots communities from an ensemble
#' of community detection runs obtained with [hg_communities()].
#'
#' @param x An `hg_communities` object.
#' @param what Character string specifying the table to return. One of:
#'   \describe{
#'     \item{`"medoid"`}{One row per node, giving its community assignment
#'       in the AMI-medoid run (default).}
#'     \item{`"partitions"`}{One row per node and run, with columns `node`,
#'       `community`, `run` and `seed`.}
#'     \item{`"runs"`}{One row per run. For Infomap fits, the columns are
#'       `run`, `seed`, `n_communities` and `codelength`.}
#'     \item{`"sizes"`}{One row per community in the medoid partition,
#'       with columns `community` and `n_nodes`.}
#'     \item{`"ami"`, `"ari"`, `"nmi"`}{Pairwise similarities between
#'       runs. Each table contains one row per distinct pair of runs,
#'       excluding the diagonal, with columns `run_a`, `run_b` and
#'       the corresponding similarity measure.}
#'     \item{`"weights"`}{Weights from an IRMM fit. Available only for
#'       IRMM fits.}
#'   }
#' @param converged Logical value used to filter the runs table of an
#'   IRMM fit (`what = "runs"`). If `TRUE`, retain runs whose weights
#'   converged. If `FALSE`, retain runs that reached `max_iter`.
#'   The default, `NULL`, retains all runs.
#' @param sort_by Character string specifying a numeric column by which
#'   to sort the runs table (`what = "runs"`): `"modularity"`,
#'   `"n_communities"` or `"iterations"`. Runs are sorted in decreasing
#'   order, with ties broken by run number. The default, `NULL`,
#'   preserves the original run order.
#' @param top Number of rows to return from the beginning of the selected
#'   table, after filtering and sorting. The default, `NULL`, returns
#'   all rows.
#' @param ... Additional graphical arguments passed to `plot()` to
#'   override the default network style. See [plot.net_hg_pairwise()]
#'   for additional style settings. Must be empty for [hg_get()].
#'   Ignored by `print()`.
#'
#'   **Community plot settings**
#'   \describe{
#'     \item{`label_cex`}{Size multiplier for node labels drawn with
#'       a halo (default `0.8`).}
#'     \item{`labels`}{If `FALSE` (default), node names are drawn with
#'       a halo by the package. If `TRUE`, labels are drawn by
#'       [cograph::splot()].}
#'     \item{`layout`}{Node layout (default `"oval"`).}
#'     \item{`node_fill`}{Node fill color (default `"#B3DDF5"`).}
#'     \item{`node_size`}{Node size (default `7.5`).}
#'     \item{`edge_color`}{Edge color (default `"#5A5A5A"`).}
#'     \item{`edge_alpha`}{Edge opacity (default `0.55`).}
#'     \item{`edge_width_range`}{Minimum and maximum edge widths
#'       (default `c(0.4, 6)`). With the default
#'       `edge_scale_mode = "sqrt"`, edge widths are scaled by the
#'       square root of the edge weights.}
#'   }
#' @return
#'   `hg_get()` returns a base data frame containing the requested table.
#'   An error of class `hypergraphs_bad_input` is raised if `converged`
#'   or `sort_by` is used with a table other than `"runs"`, or if
#'   `converged` is used with an Infomap fit.
#'
#'   `print()` returns `x` invisibly.
#'
#'   `plot()` returns `x` invisibly after plotting the projection in
#'   the style of [plot.net_hg_pairwise()]. Each community in the medoid
#'   partition is shown as a shaded region surrounding its nodes,
#'   with a legend below the plot.
#' @examples
#' dat <- data.frame(
#'   member = c("a", "b", "c", "a", "b", "c", "x", "y", "z", "x", "y", "z"),
#'   edge = rep(paste0("e", 1:4), each = 3)
#' )
#' h <- hypergraph_membership(dat, node = "member", hyperedge = "edge")
#' if (requireNamespace("igraph", quietly = TRUE)) {
#'   fit <- hg_communities(h, n_runs = 2, trials = 2, seeds = 1:2)
#'   hg_get(fit, what = "runs")
#'   hg_get(fit, what = "runs", sort_by = "n_communities", top = 1)
#' }
#' @export
hg_get.hg_communities <- function(x, what = c("medoid", "partitions", "runs",
                                              "sizes", "ami", "ari", "nmi",
                                              "weights"),
                                  ..., converged = NULL, sort_by = NULL,
                                  top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `hg_communities`")
  what <- .ho_match_what(what)
  if ((!is.null(converged) || !is.null(sort_by)) && !identical(what, "runs")) {
    .thg_bad_input("`converged` and `sort_by` apply only to `what = \"runs\"`")
  }
  if (identical(what, "runs")) {
    out <- x$runs
    if (!is.null(converged)) {
      if (!isTRUE(converged) && !isFALSE(converged)) {
        .thg_bad_input("`converged` must be TRUE, FALSE or NULL")
      }
      if (!"converged" %in% names(out)) {
        .thg_bad_input("`converged` needs an `hg_communities(type = \"irmm\")` fit")
      }
      out <- out[out$converged == converged, , drop = FALSE]
    }
    if (!is.null(sort_by)) {
      sortable <- intersect(c("modularity", "n_communities", "iterations"),
                            names(out))
      if (!is.character(sort_by) || length(sort_by) != 1L ||
          !sort_by %in% sortable) {
        .thg_bad_input(sprintf("`sort_by` must be one of %s",
                               paste(sprintf("\"%s\"", sortable), collapse = ", ")))
      }
      out <- out[.ho_order(-out[[sort_by]], out$run), , drop = FALSE]
    }
    rownames(out) <- NULL
    return(.ho_top(out, top))
  }
  if (identical(what, "weights") && is.null(x$weights)) {
    .thg_bad_input("`what = \"weights\"` needs an `hg_communities(type = \"irmm\")` fit")
  }
  if (what %in% c("ami", "ari", "nmi")) {
    # one row per distinct pair of runs (a < b); the diagonal is 1 by
    # definition and the matrix is symmetric, so neither carries information
    m <- x$similarity[[what]]
    pairs <- which(upper.tri(m), arr.ind = TRUE)
    runs <- rownames(m) %||% paste0("run_", seq_len(nrow(m)))
    out <- data.frame(run_a = runs[pairs[, "row"]], run_b = runs[pairs[, "col"]],
                      stringsAsFactors = FALSE)
    out[[what]] <- m[pairs]
    out <- out[.ho_order(pairs[, "row"], pairs[, "col"]), , drop = FALSE]
    rownames(out) <- NULL
    return(.ho_top(out, top))
  }
  .ho_top(x[[what]], top)
}

#' @rdname hg_get.hg_communities
#' @export
plot.hg_communities <- function(x, ...) {
  nodes <- rownames(x$projection)
  membership <- x$medoid$community[match(nodes, x$medoid$node)]
  communities <- split(nodes, membership)
  names(communities) <- sprintf("Community %s (%d)", names(communities),
                                lengths(communities))
  # the pairwise theme, each community a shaded region around its nodes
  .hg_pairwise_draw(x$projection, directed = isTRUE(x$params$directed),
                    regions = communities,
                    key_title = "Communities (number of nodes)", ...)
  invisible(x)
}

#' Evaluate partition quality on a hypergraph projection
#'
#' Computes graph partition quality measures on a hypergraph projection,
#' using the association projection by default. The measures include
#' unweighted coverage, weighted coverage, performance, weighted
#' modularity and conductance.
#'
#' Conductance is reported as the maximum (worst) conductance across
#' all communities. For a community \eqn{S}, conductance is defined as
#' \eqn{cut(S, \bar S) / min(vol(S), vol(\bar S))}, where \eqn{\bar S}
#' is the complement of the community. Lower conductance indicates
#' a better partition.
#'
#' @param hg A static `net_hg` object.
#' @param partition Community assignments supplied as an
#'   [hg_communities()] result, a tidy table of nodes and community
#'   labels, or a named vector of community labels. Each node in the
#'   projection must have a single non-missing community label.
#'   If a node is assigned conflicting labels, an error of class
#'   `hypergraphs_bad_input` is raised.
#' @param method Character string specifying the projection on which
#'   to evaluate the partition: `"association"` (default) for the
#'   association graph or `"citation"` for the undirected citation graph.
#' @inheritParams hg_communities.net_hg
#' @return A one-row data frame with columns `coverage`,
#'   `weighted_coverage`, `performance`, `modularity`, `conductance`
#'   and `n_communities`.
#' @examples
#' meetings <- data.frame(
#'   member = c("a", "b", "c", "a", "b", "c", "x", "y", "z", "c", "x"),
#'   meeting = c("m1", "m1", "m1", "m2", "m2", "m2", "m3", "m3", "m3",
#'               "m4", "m4")
#' )
#' hg <- hypergraph_membership(meetings, node = "member", hyperedge = "meeting")
#' groups <- c(a = "A", b = "A", c = "A", x = "B", y = "B", z = "B")
#' hg_community_quality(hg, groups)
#' @export
hg_community_quality <- function(hg, partition,
                                 method = c("association", "citation"),
                                 duplicate_edges = c("count", "collapse"),
                                 self_association = FALSE, edge_source = NULL) {
  .thg_check_hg(hg)
  method <- match.arg(method)
  duplicate_edges <- match.arg(duplicate_edges)
  projection <- if (identical(method, "association")) {
    .hg_projection(
      hg, type = "association", what = "matrix",
      duplicate_edges = duplicate_edges,
      self_association = self_association, edge_source = edge_source
    )
  } else {
    .hg_projection(
      hg, type = "citation", what = "matrix",
      duplicate_edges = duplicate_edges, edge_source = edge_source
    )
  }
  .thg_projection_quality(projection, partition)
}

# The quality measures of hg_community_quality() on a given undirected
# projection matrix: hg_community_quality() builds the projection from the
# hypergraph, hg_compare_communities() passes the one each fit saved.
.thg_projection_quality <- function(projection, partition) {
  projection <- as.matrix(projection)
  nodes <- rownames(projection)
  labels <- .thg_partition_vector(partition, nodes)
  binary <- (projection != 0) * 1
  upper <- upper.tri(binary)
  same <- outer(labels, labels, `==`)
  m <- sum(binary[upper])
  internal <- sum(binary[upper & same])
  total_weight <- sum(projection[upper])
  internal_weight <- sum(projection[upper & same])
  possible <- choose(length(nodes), 2)
  inter_nonedges <- sum(binary[upper & !same] == 0)
  weighted_quality <- cograph::cluster_quality(
    projection, labels, weighted = TRUE, directed = FALSE
  )
  # An undirected self-loop contributes twice to weighted degree. It never
  # crosses a cut, but it does increase the volume on its side.
  strength <- rowSums(projection) + diag(projection)
  total_volume <- sum(strength)
  community_conductance <- vapply(unique(labels), function(group) {
    inside <- labels == group
    volume <- sum(strength[inside])
    denominator <- min(volume, total_volume - volume)
    if (denominator <= 0) return(NA_real_)
    cut <- sum(projection[inside, !inside, drop = FALSE])
    cut / denominator
  }, numeric(1))
  conductance <- if (all(is.na(community_conductance))) NA_real_ else
    max(community_conductance, na.rm = TRUE)
  data.frame(
    coverage = if (m > 0) internal / m else NA_real_,
    weighted_coverage = if (total_weight > 0) internal_weight / total_weight else NA_real_,
    performance = if (possible > 0) (internal + inter_nonedges) / possible else NA_real_,
    modularity = weighted_quality$global$modularity,
    conductance = conductance,
    n_communities = length(unique(labels)), row.names = NULL
  )
}

#' Refine a partition on the directed flow whose codelength is reported
#'
#' Node moves and aggregation (the core loop of Rosvall & Bergstrom 2008, as
#' `.hcm_aggregate()` runs it) start from `community`; on a small graph a
#' search from singletons is a second candidate. A candidate replaces the
#' start only when its codelength is lower.
#'
#' @param flow Output of `.hcm_flow()`.
#' @param community Starting community of each node.
#' @param seed Seed of the node order.
#' @return list(module, codelength).
#' @noRd
.HG_DIRECTED_FULL_SEARCH <- 500L

.hg_refine_directed <- function(flow, community, seed) {
  n <- length(flow$node_flow)
  phys <- seq_len(n)
  start <- match(as.character(community), unique(as.character(community)))
  start_length <- .hcm_codelength(flow, phys, start)$codelength
  .ho_local_seed(seed)
  moved <- .hcm_aggregate(flow, phys, n, start)
  moved_length <- .hcm_codelength(flow, phys, moved)$codelength
  if (moved_length < start_length - 1e-10) {
    start <- moved
    start_length <- moved_length
  }
  # Node moves cannot split a module, so a start that is too coarse stays
  # too coarse. A search from singletons finds the finer partition; it costs
  # seconds per run beyond a few hundred nodes and is run below that size.
  if (n <= .HG_DIRECTED_FULL_SEARCH) {
    fresh <- .hcm_trial(flow, phys, n)
    fresh_length <- .hcm_codelength(flow, phys, fresh)$codelength
    if (fresh_length < start_length - 1e-10) {
      start <- fresh
      start_length <- fresh_length
    }
  }
  list(module = .hcm_relabel(start, flow$node_flow),
       codelength = start_length)
}

#' Two-level map-equation codelength of a partition of a projection
#'
#' The codelength of Rosvall & Bergstrom (2008), in bits, of the partition
#' `community` of the weighted graph `projection`, with the flow model of
#' current Infomap (Infomap 2.x, the authors' code). Undirected: node flow is
#' strength over total strength and link flow is weight over total strength,
#' with no teleportation. Directed: PageRank with teleportation probability
#' 0.15 to nodes in proportion to their out-weight, UNRECORDED (Lambiotte &
#' Rosvall 2012), so only link steps are encoded (`.hcm_flow()`).
#'
#' @param projection Square non-negative weight matrix (rows = from).
#' @param community Community of each row of `projection`.
#' @param directed Logical scalar.
#' @return A length-one numeric codelength in bits.
#' @noRd
.hg_map_codelength <- function(projection, community, directed) {
  .ho_require(
    "`projection` must be a square numeric matrix" =
      is.matrix(projection) && is.numeric(projection) &&
      nrow(projection) == ncol(projection),
    "`community` needs one entry per node" =
      length(community) == nrow(projection) && !anyNA(community),
    "`directed` must be TRUE or FALSE" = isTRUE(directed) || isFALSE(directed)
  )
  weights <- unname(projection)
  flow <- if (directed) {
    .hcm_flow(weights, tau = 0.15)
  } else {
    links <- which(weights > 0, arr.ind = TRUE)
    total <- sum(weights[links])
    list(node_flow = rowSums(weights) / total,
         from = unname(links[, 1L]), to = unname(links[, 2L]),
         flow = weights[links] / total)
  }
  module <- match(as.character(community), unique(as.character(community)))
  .hcm_codelength(flow, phys = seq_len(nrow(weights)),
                  module = module)$codelength
}
