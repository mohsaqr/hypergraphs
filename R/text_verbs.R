# Tidy text-facing analysis verbs. Each delegates to the matching engine in
# the hypergraph family (.hg_measures_fit, .hg_centrality_fit,
# .hg_cluster_fit, .hg_transduction_fit) and returns a base data.frame.

.thg_check_hg <- function(hg) {
  if (!inherits(hg, "net_hg")) {
    stop(errorCondition(
      "`hg` must be a net_hg (text_hypergraph, knn_hypergraph, hypergraph_membership, ...)",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  invisible(hg)
}

#' Structural measures of a hypergraph
#'
#' Computes structural measures of individual nodes, hyperedges and
#' the entire hypergraph from the incidence matrix of a
#' [net_hg][hypergraph_cliques] object. The `what` argument selects
#' the type of measures to return.
#'
#' @param hg A hypergraph of class `net_hg`, such as one created by
#'   [text_hypergraph()].
#' @param what Character string specifying the table to return:
#'   \describe{
#'     \item{`"nodes"`}{Node measures (default). One row per node, with
#'       columns `hyperdegree`, `strength`, `max_edge_size` and
#'       `n_neighbors`. The latter is the number of distinct other nodes
#'       that share at least one hyperedge with the node.}
#'     \item{`"edges"`}{Hyperedge sizes. One row per hyperedge, with
#'       column `size`.}
#'     \item{`"overlap"`}{Pairwise hyperedge overlap. One row per
#'       pair of hyperedges, identified by `edge_1` and `edge_2`, with
#'       columns `overlap`, `overlap_coefficient` and `jaccard`.}
#'     \item{`"summary"`}{Measures of the whole hypergraph, in one row.
#'       `n_nodes` and `n_hyperedges` are the numbers of nodes and
#'       hyperedges. `density` is the number of hyperedges divided by the
#'       number of possible hyperedges of that size when all hyperedges
#'       have one size, and otherwise the mean share of the nodes that a
#'       hyperedge holds. `avg_edge_size` is the mean hyperedge size (`NA`
#'       without hyperedges). `pairwise_participation` is the share of the
#'       pairs of nodes that occur together in at least one hyperedge (`NA`
#'       for a sparse hypergraph of more than 5,000 nodes).}
#'     \item{`"distribution"`}{Empirical distribution of the measure
#'       specified by `measure`. Returns a table of class
#'       `hypergraphs_distribution`, with one row per distinct value.
#'       Its `plot()` method displays the complementary cumulative
#'       distribution.}
#'     \item{`"components"`}{Connected components defined by shared
#'       hyperedges. One row per component, with columns `n_nodes`,
#'       `n_edges`, `share` (proportion of all nodes in the component)
#'       and `diameter`.}
#'   }
#' @param measure Character string specifying the measure to use when
#'   `what = "distribution"`: `"hyperdegree"` (default), `"strength"`
#'   or `"n_neighbors"` for node measures, or `"size"` for hyperedge
#'   cardinality.
#' @details
#' Let \eqn{B = (b_{ij})} be the binary incidence matrix, where
#' \eqn{b_{ij} = 1} if node \eqn{i} belongs to hyperedge \eqn{j}, and
#' zero otherwise. The hyperdegree of a node is the corresponding row
#' sum of \eqn{B}, and the size of a hyperedge is the corresponding
#' column sum.
#'
#' The overlap between hyperedges \eqn{i} and \eqn{j} is the number of
#' nodes they share, given by entry \eqn{(i, j)} of the matrix
#' \eqn{B^\top B}. The overlap coefficient is the overlap divided by
#' the size of the smaller hyperedge. The Jaccard index is the overlap
#' divided by the size of the union of the two hyperedges.
#'
#' For a hypergraph with no hyperedges, measures are zero and the
#' corresponding empty tables contain no rows.
#'
#' @return A base `data.frame` with one row per node, hyperedge,
#'   hyperedge pair, distinct measure value or connected component,
#'   depending on `what`, or one row for the whole hypergraph with
#'   `what = "summary"`.
#' @seealso [hypergraph_cliques()], [hypergraph_membership()],
#'   [pairwise_network()].
#'
#' @examples
#' hg <- text_hypergraph(c(
#'   a = "salt and soup and onions",
#'   b = "soup and salt",
#'   c = "stars and sky"
#' ))
#' hg_measures(hg)
#' hg_measures(hg, what = "summary")
#' hg_measures(hg, what = "components")
#' @export
hg_measures <- function(hg, what = c("nodes", "edges", "overlap", "summary",
                                     "distribution", "components"),
                        measure = c("hyperdegree", "strength", "n_neighbors",
                                    "size")) {
  .thg_check_hg(hg)
  what <- .ho_match_what(what)
  measure <- match.arg(measure)
  if (identical(what, "distribution")) {
    values <- if (identical(measure, "size")) {
      hg_measures(hg, what = "edges")$size
    } else {
      hg_measures(hg, what = "nodes")[[measure]]
    }
    out <- .thg_distribution(values)
    class(out) <- c("hypergraphs_distribution", "data.frame")
    attr(out, "measure") <- measure
    return(out)
  }
  if (identical(what, "components")) return(.thg_component_table(hg))
  if (.thg_is_sparse(hg)) {
    return(.thg_sparse_measures(hg, what))
  }
  m <- .hg_measures_fit(hg, pairs = identical(what, "overlap"))
  # a hypergraph without hyperedges still returns the table's columns
  edges <- colnames(hg$incidence) %||% character(0)
  switch(what,
    nodes = data.frame(
      node = names(m$hyperdegree),
      hyperdegree = as.integer(m$hyperdegree),
      strength = as.numeric(m$node_strength),
      max_edge_size = as.integer(m$max_edge_size),
      n_neighbors = as.integer(rowSums(m$co_degree > 0)),
      row.names = NULL
    ),
    edges = data.frame(
      edge = edges,
      size = as.integer(m$edge_sizes),
      row.names = NULL
    ),
    overlap = {
      pair <- which(upper.tri(m$edge_pairwise_overlap), arr.ind = TRUE)
      data.frame(
        edge_1 = edges[pair[, "row"]],
        edge_2 = edges[pair[, "col"]],
        overlap = as.numeric(m$edge_pairwise_overlap[pair]),
        overlap_coefficient = as.numeric(m$overlap_coefficient[pair]),
        jaccard = as.numeric(m$jaccard[pair]),
        row.names = NULL
      )
    },
    summary = .hg_summary_row(m$n_nodes, m$n_hyperedges, m$density,
                              m$avg_edge_size, m$pairwise_participation)
  )
}

#' Hypergraph centralities
#'
#' The hypergraph method of [hg_centrality()] computes one or more
#' centrality measures for a [net_hg][hypergraph_cliques] object.
#' Clique-motif eigenvector centrality (CEC) measures node importance
#' through the pairwise clique expansion of the hypergraph, whereas
#' Z-eigenvector centrality (ZEC) and H-eigenvector centrality (HEC)
#' account for higher-order interactions directly.
#'
#' Other available measures include hypergraph PageRank, subhypergraph
#' centrality, and Katz centrality.
#'
#' @param x A hypergraph of class `net_hg`, such as one created by
#'   [text_hypergraph()].
#' @param type Character vector specifying the centrality measures to compute.
#'   Possible values are `"clique"` (default), `"Z"`, `"H"`, `"pagerank"`,
#'   `"subhypergraph"`, and `"katz"`. The `"Z"` and `"H"` measures require
#'   a uniform hypergraph.
#' @param sort_by Optional name of a centrality measure by which to sort
#'   the results in decreasing order, with ties broken by node name.
#'   By default, the original node order is preserved.
#' @param n Maximum number of rows to return after sorting. By default,
#'   all rows are returned. For example, `sort_by = "clique", n = 10`
#'   returns the ten nodes with the highest clique-motif centrality.
#' @param max_iter Maximum number of power iterations for the `"Z"` and
#'   `"H"` centralities. Defaults to `1000`. The `"clique"` centrality
#'   is computed directly from the Perron vector of each connected
#'   component and does not require iteration.
#' @param tol Convergence tolerance for the `"Z"` and `"H"` iterations,
#'   measured as the L1 distance between successive iterates.
#'   Defaults to `1e-8`. If convergence is not reached within
#'   `max_iter` iterations, a warning of class `hypergraphs_no_converge`
#'   is issued.
#' @param normalize Logical. If `TRUE` (default), each eigenvector
#'   centrality vector is scaled to have unit L2 norm. If `FALSE`,
#'   `"clique"` centrality is scaled to have a maximum of 1, as in
#'   `igraph::eigen_centrality()`. This argument does not affect
#'   `"pagerank"`, which always sums to 1, `"subhypergraph"`, which
#'   is returned on its natural logarithmic scale, or `"katz"`,
#'   which is returned on its original scale.
#' @param damping Numeric scalar strictly between 0 and 1 specifying
#'   the PageRank damping factor, i.e. the probability of following
#'   the random walk rather than teleporting. Defaults to `0.85`.
#'   Used only for `type = "pagerank"`.
#' @param edge_weights `NULL`, a positive numeric scalar recycled across
#'   all hyperedges, or a positive numeric vector with one element per
#'   hyperedge. Specifies the hyperedge weights of the random walk used
#'   to compute PageRank. A value of `1` assigns equal weight to all
#'   hyperedges. If `NULL`, the weights are the window counts for
#'   hypergraphs created by [hypergraph_window()], or are determined
#'   by a dispersion-based heuristic otherwise. The heuristic assigns
#'   unit weights when the incidence matrix is binary.
#'   Used only for `type = "pagerank"`.
#' @param alpha Numeric scalar specifying the attenuation factor for
#'   `type = "katz"`. Must lie in \eqn{(0, 1/\lambda_{max})},
#'   where \eqn{\lambda_{max}} is the largest eigenvalue of the
#'   hypergraph adjacency matrix. There is no default. Omitting
#'   `alpha` when requesting Katz centrality, or specifying a value
#'   at or above the upper bound, raises `hypergraphs_bad_input`.
#'   In the latter case, the error message reports the upper bound.
#'
#' @details
#' **Clique-motif eigenvector centrality (CEC)** (`"clique"`)
#' is the leading eigenvector of the weighted clique adjacency
#' matrix \eqn{W}, whose entries are
#' \eqn{W_{ij} = |\{e : i, j \in e\}|}, the number of hyperedges
#' containing both nodes. Incidence magnitudes are ignored.
#' With `normalize = FALSE`, the result agrees with
#' `igraph::eigen_centrality()` applied to the graph returned by
#' `pairwise_network(hg, weighted = FALSE)`.
#'
#' **Z-eigenvector centrality (ZEC)** (`"Z"`) is computed by shifted
#' power iteration on the hyperedge tensor, solving
#' \deqn{\lambda x_i = \sum_{e \ni i} \prod_{j \in e,\; j \neq i} x_j.}
#'
#' **H-eigenvector centrality (HEC)** (`"H"`) solves the equation
#' \deqn{\lambda x_i^{k-1} = \sum_{e \ni i} \prod_{j \in e,\; j \neq i} x_j,}
#' where \eqn{k} is the common hyperedge size.
#'
#' ZEC and HEC are defined only for uniform hypergraphs, in which
#' all hyperedges have the same size. Requesting either measure
#' for a nonuniform hypergraph raises
#' `hypergraphs_nonuniform_hypergraph`. Clique-motif centrality
#' or PageRank can be used instead.
#'
#' The Z-eigenvector need not be unique for a disconnected hypergraph.
#' Different iterations may converge to different solutions of the
#' eigen-equation. ZEC values should therefore be compared only within
#' a connected hypergraph.
#'
#' **Hypergraph PageRank** (`"pagerank"`) is the stationary distribution
#' of a damped random walk with edge-dependent vertex weights (EDVW).
#' From a node \eqn{v}, the walk selects an incident hyperedge
#' \eqn{e \ni v} with probability proportional to its weight
#' \eqn{w(e)}, then selects a node \eqn{u \in e} with probability
#' proportional to its edge-dependent vertex weight
#' \eqn{\gamma_e(u)}. These vertex weights are the entries of the
#' incidence matrix, corresponding to occurrence counts for
#' hypergraphs created by [hypergraph_window()].
#' With probability \eqn{1 - \mathrm{damping}}, the walk instead
#' teleports to a uniformly selected node.
#'
#' With edge-independent vertex weights, as in a binary incidence
#' matrix, the walk is equivalent to PageRank on the weighted clique
#' expansion with edge weights
#' \eqn{\sum_{e \ni u,v} w(e)/\delta(e)}.
#' Edge-dependent vertex weights are necessary, but not sufficient,
#' for the hypergraph walk to capture information beyond this
#' pairwise representation.
#'
#' Nodes that belong to no hyperedge, such as those remaining after
#' filtering by `min_weight` or `min_size`, teleport at every step
#' and receive only teleportation mass. The stationary distribution
#' of the corresponding undamped walk is returned in the `pi`
#' column of the result of [hg_cluster()].
#'
#' **Subhypergraph centrality** (`"subhypergraph"`) is the natural
#' logarithm of the diagonal entries of the matrix exponential of
#' the clique adjacency matrix \eqn{W},
#' \eqn{\log[\exp(W)]_{ii}}.
#' The adjacency matrix is constructed from binary incidence, so
#' its entries count shared hyperedges. The measure accounts for
#' closed walks starting and ending at each node, weighting walks
#' by the reciprocal of the factorial of their length.
#' This definition agrees with the HypergraphX 1.5 implementation
#' used in the analysis of legal hypergraphs.
#'
#' **Katz centrality** (`"katz"`) measures the weighted number of
#' walks originating at each node. It uses the hypergraph adjacency
#' matrix \eqn{A}, where \eqn{A_{ij}} is the number of hyperedges
#' containing both nodes \eqn{i} and \eqn{j}.
#' Walks of length \eqn{k} are discounted by \eqn{\alpha^k}:
#' \deqn{x = \sum_{k \ge 1} \alpha^k A^k \mathbf{1}
#' = (I - \alpha A)^{-1} \alpha A \mathbf{1},
#' \qquad 0 < \alpha < 1/\lambda_{max}(A).}
#'
#' Katz centrality is returned without normalization. Alpha centrality
#' with unit exogenous status also includes walks of length zero and
#' is therefore equal to `katz + 1`. This equivalence has been tested
#' against `igraph::alpha_centrality()` applied to the clique expansion.
#' With the fixed attenuation factor \eqn{\alpha = 2^{-n}},
#' rescaling the vector to sum to 1 gives the result of XGI's
#' `katz_centrality()`, as verified by testing.
#' Katz centrality is the only supported measure for hypergraphs
#' with sparse incidence matrices.
#'
#' @return A base `data.frame` with one row per node, or up to `n` rows
#'   if requested, and one column for each requested centrality measure.
#'
#' @section Conditions:
#' Invalid arguments raise `hypergraphs_bad_input`. Requesting a
#' centrality measure other than `"katz"` for a hypergraph stored
#' as a sparse matrix raises `hypergraphs_sparse_unsupported`.
#' If an eigenvector iteration fails to converge within `max_iter`
#' iterations, a warning of class `hypergraphs_no_converge` is issued
#' and the last iterate is returned.
#'
#' @seealso [hypergraph_cliques()], [pairwise_network()], [hg_measures()].
#'
#' @examples
#' hg <- text_hypergraph(c(
#'   a = "salt and soup and onions",
#'   b = "soup and salt",
#'   c = "stars and salt"
#' ))
#' hg_centrality(hg, type = "clique")
#' hg_centrality(hg, type = c("clique", "katz"), alpha = 0.1)
#' @param ... Must be empty. Supplying an argument supported only by
#'   the memory-network method raises `hypergraphs_bad_input`.
#' @export
hg_centrality.net_hg <- function(x, type = "clique",
                                 sort_by = NULL, n = Inf,
                                 max_iter = 1000L, tol = 1e-8,
                                 normalize = TRUE, damping = 0.85,
                                 edge_weights = NULL, alpha = NULL, ...) {
  .ho_no_dots(..., .for = "a hypergraph")
  hg <- x
  .thg_check_hg(hg)
  type <- match.arg(type, choices = c("clique", "Z", "H", "pagerank",
                                      "subhypergraph", "katz"),
                    several.ok = TRUE)
  if (anyDuplicated(type) > 0L) {
    .thg_bad_input("`type` must name each centrality once")
  }
  engine_types <- setdiff(type, "katz")
  if (.thg_is_sparse(hg) && length(engine_types) > 0L) {
    stop(errorCondition(
      sprintf(paste0(
        "type = %s needs the dense representation: only \"katz\" runs on ",
        "a sparse incidence; for PageRank at scale use hg_pagerank()"),
        paste(dQuote(engine_types, FALSE), collapse = ", ")),
      class = "hypergraphs_sparse_unsupported", call = NULL
    ))
  }
  n <- .ho_check_count(n, "n", allow_inf = TRUE)
  if ("katz" %in% type && is.null(alpha)) {
    stop(errorCondition(
      "`type = \"katz\"` needs `alpha` in (0, 1 / lambda_max)",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  out <- if (length(engine_types) > 0L) {
    .hg_centrality_fit(
      hg, type = engine_types, max_iter = max_iter, tol = tol,
      normalize = normalize, damping = damping, edge_weights = edge_weights
    )
  } else {
    # a hypergraph with no nodes still gives a typed `node` column, so the
    # empty Katz table binds to it
    data.frame(node = hg$nodes %||% rownames(hg$incidence) %||% character(0L),
               stringsAsFactors = FALSE)
  }
  if ("katz" %in% type) {
    out$katz <- .hg_katz_fit(hg, alpha = alpha)$katz
  }
  out <- out[, c("node", type), drop = FALSE]
  if (!is.null(sort_by)) {
    sort_by <- match.arg(sort_by, choices = type)
    out <- out[.ho_order(-out[[sort_by]], out$node), , drop = FALSE]
    rownames(out) <- NULL
  }
  if (is.finite(n) && n < nrow(out)) {
    out <- out[seq_len(n), , drop = FALSE]
  }
  out
}

#' Cluster hypergraph vertices
#'
#' Partitions the vertices of a hypergraph into `k` clusters using one of
#' two representative-digraph clustering algorithms: spectral clustering
#' (RDC-Spec) or symmetric non-negative matrix factorization (RDC-Sym).
#'
#' With `algorithm = "spectral"`, the eigenvectors corresponding to the
#' `k` smallest Laplacian eigenvalues are row-normalized and clustered
#' using k-means. With `algorithm = "symnmf"`, the normalized similarity
#' matrix `T = I - L` is approximated by a rank-`k` non-negative
#' factorization `T ~= U U'`. Each vertex is assigned to the cluster
#' corresponding to the largest entry in its row of `U`.
#'
#' The similarity matrix `T` is dense even when the incidence matrix is
#' sparse. For sparse hypergraphs, it is constructed from the sparse
#' Laplacian and factorized as a dense matrix, requiring 8 n^2 bytes
#' of storage (approximately 350 MB for 6,630 vertices). For sparse
#' hypergraphs with more than 15,000 vertices, this method raises a
#' `hypergraphs_sparse_too_large` error.
#'
#' With `type = "random_walk"`, edge-dependent vertex weights, such as
#' those supplied through the `weight` argument of
#' [hypergraph_membership()], change the resulting partition.
#' With edge-independent vertex weights, the hypergraph random walk
#' reduces to a graph random walk. The random-walk Laplacian is
#' particularly suitable for tf-idf-weighted text hypergraphs.
#'
#' Both algorithms are stochastic and use `nstart` initializations.
#' Supply a `seed` for reproducible results. For consequential results,
#' assess and report the stability of the partition across multiple
#' random seeds.
#'
#' The spectral embedding is uniquely defined as a subspace only if
#' the `k`-th and `(k + 1)`-th smallest Laplacian eigenvalues differ.
#' If these eigenvalues coincide within `sqrt(.Machine$double.eps)`,
#' the choice of eigenvectors is not unique and the resulting partition
#' depends on the eigensolver. In this case,
#' `algorithm = "spectral"` issues a `hypergraphs_tied_spectrum`
#' warning. No such warning is issued when `what = "eigenvalues"`,
#' because no partition is computed. Use the eigenvalues to identify
#' a suitable value of `k` followed by a spectral gap.
#'
#' The `what` argument controls whether the function returns the
#' cluster assignments, the spectral embedding, the Laplacian
#' eigenvalues or, for symmetric NMF, the graded cluster memberships.
#' All results are returned as tidy data frames.
#'
#' @param hg A hypergraph created by [text_hypergraph()], or another
#'   hypergraphs `net_hg` object.
#' @param k Number of clusters. Must be specified explicitly, as there
#'   is no universally appropriate default.
#' @param type Type of Laplacian, as in [hg_laplacian()]: `"zhou"` or
#'   `"random_walk"`.
#' @param n Maximum number of eigenvalues to return when
#'   `what = "eigenvalues"`, starting with the smallest. Defaults to
#'   `Inf`, which returns all available eigenvalues. The full spectrum
#'   contains one eigenvalue per vertex, but the smallest eigenvalues
#'   are typically sufficient to identify spectral gaps relevant to
#'   clustering. Ignored for other values of `what`.
#' @param algorithm Character string specifying the clustering algorithm:
#'   `"spectral"` (default; RDC-Spec) or `"symnmf"` (RDC-Sym).
#' @param edge_weights A positive number or a vector of positive numbers
#'   with one value per hyperedge. If `NULL` (default),
#'   [hg_laplacian()] uses window counts where available, and otherwise
#'   uses unit weights for `"zhou"` or dispersion-based weights for
#'   `"random_walk"`. For document hypergraphs created with
#'   `weight = "tfidf"`, use `"idf"` to reduce the contribution of
#'   words shared by many documents.
#' @param seed Random seed passed to the selected solver. Specify a
#'   value to obtain a reproducible partition.
#' @param nstart Number of independent solver initializations.
#'   Defaults to `25L`.
#' @param max_iter Maximum number of multiplicative-update iterations
#'   when `algorithm = "symnmf"`.
#' @param tol Relative tolerance for the objective function when
#'   `algorithm = "symnmf"`.
#' @param parallel Logical. When `algorithm = "symnmf"`, run the
#'   `nstart` initializations in parallel using `parallel::mclapply()`.
#'   Defaults to `FALSE`. On Windows, the initializations are run
#'   sequentially. Initial factors are generated in order before
#'   execution, ensuring that parallel and sequential execution
#'   produce the same result. Supplying `parallel` or `n_cores` when
#'   `algorithm = "spectral"` raises a `hypergraphs_bad_input` error.
#' @param n_cores Number of cores to use when `parallel = TRUE`.
#'   Defaults to 2.
#' @param what Character string specifying the result to return:
#'   \describe{
#'     \item{`"clusters"`}{The cluster assignment of each vertex
#'       (default).}
#'     \item{`"embedding"`}{The cluster assignments, the row-normalized
#'       spectral embedding used by k-means (`dim1` through `dimk`),
#'       and the stationary weight `pi`. The embedding coordinates
#'       can be used to visualize the corpus.}
#'     \item{`"eigenvalues"`}{The Laplacian eigenvalues in ascending
#'       order. Dense eigensolvers compute all `n` eigenvalues, where
#'       `n` is the number of vertices. The sparse eigensolver computes
#'       the smallest `min(k + 1, n - 1)` eigenvalues.}
#'     \item{`"membership"`}{Available only when
#'       `algorithm = "symnmf"`. Returns the graded membership of
#'       each vertex in every cluster, obtained by normalizing each
#'       row of the non-negative factor to sum to one.}
#'   }
#' @return A base `data.frame` with columns depending on `what`:
#'   \describe{
#'     \item{`"clusters"`}{One row per vertex, with columns `node`
#'       and `cluster`.}
#'     \item{`"embedding"`}{One row per vertex, with columns `node`,
#'       `cluster`, `pi`, and `dim1` through `dimk`.}
#'     \item{`"eigenvalues"`}{One row per eigenvalue, with columns
#'       `index`, `value` (in ascending order), and `gap`. The gap
#'       is the difference between the current and next eigenvalue,
#'       with `NA` in the last row. Large gaps indicate potential
#'       cluster counts supported by the hypergraph structure.}
#'     \item{`"membership"`}{One row per vertex and cluster, with
#'       columns `node`, `cluster`, and `membership`. Membership
#'       values sum to one across the clusters of each vertex.
#'       The cluster with the largest membership corresponds to
#'       the assignment returned by `what = "clusters"`.}
#'   }
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots",
#'   cooking_2 = "this soup recipe needs salt on a cold night",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars all night"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
#' hg_cluster(hg, k = 2, type = "random_walk", seed = 1)
#' hg_cluster(hg, k = 2, seed = 1, what = "embedding")
#' hg_cluster(hg, k = 2, seed = 1, what = "eigenvalues", n = 5)
#' @export
hg_cluster <- function(hg, k, type = c("zhou", "random_walk"),
                       edge_weights = NULL, seed = NULL, nstart = 25L,
                       what = c("clusters", "embedding", "eigenvalues",
                                "membership"),
                       n = Inf, algorithm = c("spectral", "symnmf"),
                       max_iter = 5000L, tol = 1e-6, parallel = FALSE,
                       n_cores = 2L) {
  .thg_check_hg(hg)
  n <- .ho_check_count(n, "n", allow_inf = TRUE)
  .ho_check_seed(seed)
  type <- match.arg(type)
  algorithm <- match.arg(algorithm)
  what <- .ho_match_what(what)
  edge_weights <- .thg_edge_weights(hg, edge_weights)
  if (identical(what, "membership") && !identical(algorithm, "symnmf")) {
    .thg_bad_input(paste0("`what = \"membership\"` needs ",
                          "`algorithm = \"symnmf\"`; for the spectral ",
                          "clustering use hg_membership()"))
  }
  if (!identical(algorithm, "symnmf") &&
      any(c("parallel", "n_cores") %in% names(match.call()))) {
    .thg_bad_input("`parallel` and `n_cores` apply to `algorithm = \"symnmf\"` only")
  }
  # for the eigenvalues the engine stops at the spectrum: no partition is
  # computed, so nothing is drawn from the random number stream and a tie at
  # k, which leaves the partition unidentified, raises no warning
  spectrum_only <- identical(what, "eigenvalues")
  fit <- if (.thg_is_sparse(hg) && algorithm == "symnmf") {
    .thg_sparse_symnmf(hg, k = k, type = type, edge_weights = edge_weights,
                       nstart = nstart, seed = seed, max_iter = max_iter,
                       tol = tol, parallel = parallel, n_cores = n_cores,
                       spectrum_only = spectrum_only)
  } else if (.thg_is_sparse(hg)) {
    .thg_sparse_cluster(hg, k = k, type = type, edge_weights = edge_weights,
                        nstart = nstart, seed = seed,
                        spectrum_only = spectrum_only)
  } else {
    .hg_cluster_fit(hg, k = k, type = type, edge_weights = edge_weights,
                    algorithm = algorithm, seed = seed, nstart = nstart,
                    max_iter = max_iter, tol = tol, parallel = parallel,
                    n_cores = n_cores, spectrum_only = spectrum_only)
  }
  if (identical(what, "eigenvalues")) {
    values <- as.numeric(fit$eigenvalues)
    out <- data.frame(index = seq_along(values), value = values,
                      gap = c(diff(values), NA_real_))
    # The spectrum has one eigenvalue per node, so a corpus of a few thousand
    # documents returns a few thousand rows -- and only the leading ones carry
    # the gap that decides how many groups the structure supports.
    return(utils::head(out, n))
  }
  out <- if (identical(what, "embedding")) {
    hg_get(fit)
  } else if (identical(what, "membership")) {
    .hl_symnmf_membership(fit)
  } else {
    fit$clusters
  }
  rownames(out) <- NULL
  out
}

# Resolve `edge_weights`: NULL, a numeric vector (one per hyperedge), or
# "idf" -- the tf-idf vocabulary's idf, aligned to the incidence columns.
.thg_edge_weights <- function(hg, edge_weights) {
  if (is.null(edge_weights)) {
    return(NULL)
  }
  if (identical(edge_weights, "idf")) {
    vocab <- hg$text$vocabulary
    ok <- !is.null(vocab) && "idf" %in% names(vocab) &&
      identical(hg$text$nodes, "doc")
    if (!ok) {
      stop(errorCondition(
        paste0("`edge_weights = \"idf\"` needs a text_hypergraph(weight = ",
               "\"tfidf\", nodes = \"doc\"), whose hyperedges are words"),
        class = "hypergraphs_bad_input", call = NULL
      ))
    }
    idf <- stats::setNames(vocab$idf, vocab$word)[colnames(hg$incidence)]
    stopifnot("internal: idf must cover every hyperedge" = !anyNA(idf))
    return(as.numeric(idf))
  }
  if (!is.numeric(edge_weights) || anyNA(edge_weights) ||
      any(edge_weights <= 0) ||
      !length(edge_weights) %in% c(1L, hg$n_hyperedges)) {
    stop(errorCondition(
      "`edge_weights` must be NULL, \"idf\", or positive numbers, one per hyperedge",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  rep_len(as.numeric(edge_weights), hg$n_hyperedges)
}

#' Characteristic words by cluster
#'
#' Identify the characteristic words of each cluster by ranking its
#' hyperedges (words in a [text_hypergraph()] with `nodes = "doc"`).
#' Words can be ranked using four scoring methods or scores supplied
#' from an external model. This allows clusters obtained with
#' [hg_cluster()] to be described in terms of their vocabulary.
#'
#' The following scoring methods are available:
#'
#' * `"mass"` (default): the sum of the incidence weights of a word
#'   across the documents in the cluster. These weights are tf-idf
#'   weights when `weight = "tfidf"` and token counts when
#'   `weight = "n"`. Applicable to any hypergraph.
#' * `"frequency"`: the total number of occurrences of a word in the
#'   documents in the cluster, regardless of the incidence weighting.
#' * `"ctfidf"`: class-based tf-idf, as used in BERTopic. The
#'   L1-normalized term frequency within the cluster is multiplied by
#'   `log(A / f_w + 1)`, where `f_w` is the frequency of the word in
#'   the corpus and `A` is the average number of tokens per cluster,
#'   truncated to an integer.
#' * `"centrality"`: the centrality of a word in the word hypergraph
#'   of the cluster, with words as nodes, documents as hyperedges,
#'   and the original incidence weights. Centrality is computed by
#'   [hg_centrality()] using the measure specified in `centrality`.
#'
#' The `"frequency"`, `"ctfidf"` and `"centrality"` methods require
#' token-level information, as stored in a bag-of-words document
#' hypergraph (`construction = "bag"`, `nodes = "doc"`). Sentence
#' hypergraphs are handled as described below. An error of class
#' `hypergraphs_bad_input` is raised if the required information is
#' unavailable.
#'
#' **Sentence scope.** When `hg` is a sentence hypergraph
#' (`construction = "sentence"`), cluster membership is still
#' specified at the document level, but scores are computed using
#' the sentences of the documents in each cluster. Word associations
#' are thus based on co-occurrence within sentences rather than
#' documents. The `"mass"` and `"frequency"` methods sum counts
#' within sentences, whereas `"centrality"` measures word centrality
#' in a hypergraph whose hyperedges are the sentences in the cluster.
#'
#' **External scores.** Scores obtained from another model can be
#' supplied as a data frame containing the columns `node`, `word`
#' and one numeric score column. Scores are summed for each word
#' within each cluster and returned as a separate score type named
#' after the numeric column.
#'
#' @param hg The hypergraph used to compute the clustering, or a
#'   sentence hypergraph of the same documents (see Sentence scope).
#' @param clusters Cluster membership specified as a table returned
#'   by [hg_cluster()] (with columns `node` and `cluster`), a named
#'   vector of cluster labels, or the name of a column in the
#'   hypergraph's document table. The latter allows characteristic
#'   words to be computed directly for groups defined by a document
#'   variable, such as `"period"`.
#' @param n Maximum number of keywords to return per cluster for each
#'   score type. Defaults to `10`. Use `Inf` to return all eligible
#'   words.
#' @param type Character vector specifying the scoring methods:
#'   `"mass"`, `"frequency"`, `"ctfidf"` or `"centrality"`. If several
#'   methods are specified, results are returned separately for each.
#'   Defaults to `"mass"`, or to no internal scoring method when only
#'   external `scores` are requested.
#' @param sort_by Ranking criterion. Use `"score"` (default) to
#'   identify words with the highest scores within each cluster, or
#'   `"share"` to identify words whose total score is concentrated
#'   in that cluster. Ties are broken using the other criterion and
#'   then alphabetical order.
#' @param min_docs Minimum number of documents in a cluster in which
#'   a word must occur to be included. Defaults to `1`. Increasing
#'   this value when `sort_by = "share"` helps exclude rare words
#'   that appear distinctive only because they occur once.
#' @param centrality Centrality measure passed to [hg_centrality()]
#'   when `type = "centrality"`: `"pagerank"` (default), `"clique"`,
#'   `"Z"` or `"H"`. PageRank uses incidence weights and, unlike
#'   clique centrality, does not assign tied scores to all words
#'   occurring in every document. The `"Z"` and `"H"` measures require
#'   the document-level word hypergraph of each cluster to be uniform;
#'   otherwise, an error of class `hypergraphs_nonuniform_hypergraph`
#'   is raised.
#' @param scores A data frame of external word scores with columns
#'   `node`, `word` and one numeric column containing finite values.
#'   Scores are summed within each cluster and returned as a
#'   separate score type. Multiple rows for the same document and
#'   word contribute to the summed score but count as a single
#'   document in `n_docs`.
#' @param collapse Logical. If `TRUE`, return one row per score type
#'   and cluster, with keywords combined into a comma-separated
#'   string for display. If `FALSE` (default), return one row per
#'   keyword within each score type and cluster.
#' @param x For `plot()` and `print()`, a table returned by
#'   `hg_keywords()`.
#' @param value For `plot()`, the variable represented by bar lengths:
#'   `"score"` (default) or `"share"`. Use the same variable as
#'   specified in `sort_by`.
#' @param label For `plot()`, logical indicating whether to display
#'   the value at the end of each bar. Defaults to `TRUE`.
#' @param ncol For `plot()`, the number of panels per row. By default,
#'   there is one column per score type and one row per cluster.
#'   When plotting a single score type for many clusters, several
#'   panels can be arranged in each row using, for example, `ncol = 4`.
#' @param ... Unused. Included for consistency with the S3 generics.
#' @return A base `data.frame` of class `hypergraphs_keywords`, with
#'   one row per score type, cluster and keyword, and the following
#'   columns:
#'
#'   * `type`: score type.
#'   * `cluster`: cluster label.
#'   * `size`: number of documents in the cluster.
#'   * `rank`: rank of the word within the score type and cluster,
#'     according to `sort_by`.
#'   * `word`: keyword.
#'   * `score`: score of the word within the cluster.
#'   * `share`: score of the word within the cluster divided by its
#'     total score across all clusters.
#'   * `n_docs`: number of documents in the cluster containing the
#'     word.
#'
#'   Only words with a positive score that occur in at least
#'   `min_docs` documents within the cluster are returned. Clusters
#'   without eligible words have no rows in either the long or
#'   collapsed result. If no cluster contains eligible words, an
#'   empty data frame with the same columns is returned.
#'
#'   With `collapse = TRUE`, the result contains one row per score
#'   type and cluster, with columns `type`, `cluster`, `size` and
#'   `words`. The print method displays this collapsed representation,
#'   truncated to the console width, without changing the underlying
#'   long-format data.
#'
#'   An error of class `hypergraphs_bad_input` is raised for unknown
#'   node names, scoring methods requiring unavailable token-level
#'   information, malformed external score tables, bag-of-words
#'   hypergraphs with `nodes = "word"` (whose hyperedges represent
#'   documents rather than words), and hypergraphs with
#'   `construction = "knn"` (whose hyperedges represent document
#'   neighborhoods).
#'
#'   `plot()` returns a ggplot object with horizontal bars representing
#'   `value` for each keyword. By default, panels are arranged by
#'   cluster in rows and score type in columns, with a separate word
#'   axis for each panel. Bars are colored by score type using the
#'   Okabe-Ito palette. The method requires a long-format table and
#'   raises an error of class `hypergraphs_bad_input` if given a
#'   collapsed table.
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots",
#'   cooking_2 = "this soup recipe needs salt on a cold night",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars all night"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
#' topics <- hg_cluster(hg, k = 2, seed = 1)
#' hg_keywords(hg, topics, n = 3)
#' hg_keywords(hg, topics, n = 3, type = "ctfidf")
#' words <- hg_keywords(hg, topics, n = 4,
#'                      type = c("frequency", "ctfidf", "centrality"))
#' plot(words)
#' # distinctive rather than heavy vocabulary: rank by share, with support
#' hg_keywords(hg, topics, n = 3, sort_by = "share", min_docs = 1)
#' @export
hg_keywords <- function(hg, clusters, n = 10L, type = NULL,
                        sort_by = c("score", "share"), min_docs = 1L,
                        centrality = c("pagerank", "clique", "Z", "H"),
                        scores = NULL, collapse = FALSE) {
  .thg_check_hg(hg)
  .thg_require_doc_nodes(hg, "hg_keywords")
  sort_by <- match.arg(sort_by)
  choices <- c("mass", "frequency", "ctfidf", "centrality")
  type <- type %||% (if (is.null(scores)) "mass" else character(0))
  if (!is.character(type) || !all(type %in% choices) ||
      anyDuplicated(type) > 0L) {
    stop(errorCondition(
      paste0("`type` must be distinct values from: ",
             paste(choices, collapse = ", ")),
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  centrality <- match.arg(centrality)
  n <- .ho_check_count(n, "n", allow_inf = TRUE)
  .ho_require(
    "`min_docs` must be a single number >= 1" =
      length(min_docs) == 1L && is.numeric(min_docs) && min_docs >= 1,
    "`collapse` must be TRUE or FALSE" =
      isTRUE(collapse) || isFALSE(collapse)
  )
  assignment <- .thg_resolve_labels(hg, clusters, arg = "clusters")
  .ho_require(
    "`clusters` must be a data.frame or a named vector" =
      !is.null(names(assignment))
  )
  scope <- .thg_kw_scope(hg)
  assignment <- .thg_known_assignment(assignment, scope$docs, hg)
  groups <- factor(as.character(assignment)[match(scope$docs,
                                                  names(assignment))])
  groups <- factor(groups, levels = .thg_kw_natural(levels(groups)))
  sizes <- table(groups)

  blocks <- lapply(type, \(one) {
    list(label = one,
         scores = switch(
           one,
           mass = .thg_kw_aggregate(groups, scope$mass),
           frequency = .thg_kw_aggregate(groups, .thg_kw_counts(hg, scope)),
           ctfidf = .thg_kw_ctfidf(.thg_kw_aggregate(groups,
                                                     .thg_kw_counts(hg, scope))),
           centrality = .thg_kw_centrality(hg, scope, groups, centrality)
         ),
         support = .thg_kw_aggregate(groups, (scope$mass != 0) * 1))
  })
  if (!is.null(scores)) {
    external <- .thg_kw_external(scope, groups, scores)
    blocks <- c(blocks, list(external))
  }
  if (length(blocks) == 0L) {
    stop(errorCondition(
      "nothing to rank: give at least one `type`, or `scores`",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }

  per_block <- lapply(blocks, \(block) {
    total <- colSums(block$scores)
    words <- colnames(block$scores)
    per_cluster <- lapply(rownames(block$scores), \(cl) {
      # rows read with drop = FALSE and renamed: a one-word vocabulary would
      # otherwise lose the word's name with the dropped dimension
      row <- stats::setNames(as.numeric(block$scores[cl, , drop = FALSE]),
                             words)
      share <- ifelse(total > 0, row / total, 0)
      support <- as.numeric(block$support[cl, words, drop = FALSE])
      ord <- if (identical(sort_by, "share")) {
        .ho_order(-share, -row, words)
      } else {
        .ho_order(-row, -share, words)
      }
      eligible <- row[ord] > 0 & support[ord] >= min_docs
      keep <- utils::head(ord[eligible], n)
      # a cluster with no eligible word contributes a typed zero-row block
      data.frame(
        type = rep(block$label, length(keep)),
        cluster = rep(cl, length(keep)),
        size = rep(as.integer(sizes[[cl]]), length(keep)),
        rank = seq_along(keep), word = words[keep],
        score = as.numeric(row[keep]), share = as.numeric(share[keep]),
        n_docs = as.numeric(support[keep]),
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, per_cluster)
  })
  out <- do.call(rbind, per_block)
  rownames(out) <- NULL
  if (isTRUE(collapse)) {
    out <- .thg_kw_collapse(out)
  }
  class(out) <- c("hypergraphs_keywords", "data.frame")
  out
}

# One row per type and cluster with the words joined, in the long form's
# order; the display table behind collapse = TRUE and the print method.
.thg_kw_collapse <- function(long) {
  key <- paste(long$type, long$cluster, sep = "\r")
  first <- !duplicated(key)
  words <- vapply(split(long$word, factor(key, levels = unique(key))),
                  paste, character(1), collapse = ", ")
  out <- data.frame(
    type = long$type[first], cluster = long$cluster[first],
    size = long$size[first], words = as.character(words),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

#' @rdname hg_keywords
#' @export
print.hypergraphs_keywords <- function(x, ...) {
  shown <- if ("words" %in% names(x)) .ho_plain(x) else
    .thg_kw_collapse(.ho_plain(x))
  # fit the words column to the console: the other columns plus separators
  # take a fixed width, the rest goes to the words, cut with a marker
  fixed <- max(nchar(shown$type), 4L) + max(nchar(shown$cluster), 7L) +
    max(nchar(shown$size), 4L) + 6L
  room <- max(20L, getOption("width", 80L) - fixed)
  long_words <- nchar(shown$words) > room
  shown$words[long_words] <- paste0(substr(shown$words[long_words], 1L,
                                           room - 3L), "...")
  print(shown, right = FALSE, row.names = FALSE)
  if (!"words" %in% names(x)) {
    .ho_cat(sprintf("%d rows in the returned long table (rank, score, share, n_docs)\n",
                    nrow(x)))
  }
  invisible(x)
}

#' @rdname hg_keywords
#' @export
plot.hypergraphs_keywords <- function(x, value = c("score", "share"),
                                 label = TRUE, ncol = NULL, ...) {
  value <- match.arg(value)
  .ho_require("`ncol` must be NULL or a single positive number" =
              is.null(ncol) || (length(ncol) == 1L && is.numeric(ncol) &&
                                  ncol >= 1))
  if (!all(c("type", "cluster", "rank", "word", "score", "share") %in%
           names(x))) {
    stop(errorCondition(
      "plot() needs the long form of hg_keywords() (collapse = FALSE)",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  .ho_require("`label` must be TRUE or FALSE" = isTRUE(label) || isFALSE(label))
  d <- .ho_plain(x)
  types <- unique(d$type)
  d$type <- factor(d$type, levels = types)
  d$cluster <- factor(d$cluster, levels = unique(d$cluster))
  # one bar per (type, cluster, word); the invisible suffix keeps the same
  # word orderable independently in every panel
  key <- paste(d$word, d$type, d$cluster, sep = "\r")
  ord <- .ho_order(d$type, d$cluster, -d$rank)
  d$key <- factor(key, levels = unique(key[ord]))
  d$value <- d[[value]]
  d$label <- format(signif(d$value, 3), scientific = FALSE, trim = TRUE,
                    drop0trailing = TRUE)
  # Okabe-Ito, yellow last: it is too faint on a white panel to lead with
  okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00",
                 "#CC79A7", "#999999", "#000000", "#F0E442")
  fill <- stats::setNames(okabe_ito[seq_along(types)], types)
  p <- ggplot2::ggplot(
    d, ggplot2::aes(x = .data$value, y = .data$key, fill = .data$type)
  ) +
    ggplot2::geom_col(width = 0.75) +
    # facet_wrap, not facet_grid: each panel needs its own word axis
    ggplot2::facet_wrap(ggplot2::vars(.data$cluster, .data$type),
                        scales = "free", ncol = ncol %||% length(types),
                        labeller = ggplot2::label_value) +
    ggplot2::scale_y_discrete(labels = \(k) sub("\r.*$", "", k)) +
    ggplot2::scale_fill_manual(values = fill, guide = "none") +
    # room for the value label at the end of the longest bar
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, .4))) +
    ggplot2::labs(x = value, y = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.spacing.x = ggplot2::unit(1.2, "lines"))
  if (isTRUE(label)) {
    p <- p + ggplot2::geom_text(ggplot2::aes(label = .data$label),
                                hjust = -0.15, size = 3)
  }
  p
}

# hg_keywords() reads a partition of NODES and ranks the hyperedges of each
# part, reporting them as `word`. On a bag-of-words text_hypergraph(nodes =
# "word") the hyperedges are documents, and on a knn text hypergraph they are
# document neighbourhoods named by their document, so it would rank document
# ids and label them words; refuse that instead of mislabelling. (Window and
# sentence hypergraphs keep word-bearing hyperedges or a document scope and
# pass.)
.thg_require_doc_nodes <- function(hg, fn) {
  layer <- hg$text
  if (identical(layer$construction, "knn")) {
    stop(errorCondition(
      sprintf(paste0("%s() ranks the words of document clusters, but `hg` is ",
                     "a knn text_hypergraph whose hyperedges are document ",
                     "neighborhoods, not words; build it with ",
                     "construction = \"bag\""), fn),
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  if (identical(layer$construction, "bag") && identical(layer$nodes, "word")) {
    stop(errorCondition(
      sprintf(paste0("%s() ranks the words of document clusters, but `hg` is ",
                     "a word-node text_hypergraph (nodes = \"word\") whose ",
                     "hyperedges are documents; build it with nodes = \"doc\""),
              fn),
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  invisible(hg)
}

# Cluster labels in natural order: by their number when every label carries
# one ("Cluster 2" before "Cluster 10"), alphabetically otherwise.
.thg_kw_natural <- function(labels) {
  numbers <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", labels)))
  if (length(labels) > 0L && !anyNA(numbers) && anyDuplicated(numbers) == 0L) {
    labels[.ho_order(numbers)]
  } else {
    .ho_sort(labels)
  }
}

# The document universe and the document x word mass matrix a keyword
# scope is computed on. A document hypergraph gives its own nodes and
# incidence; a sentence hypergraph gives its documents (from the sentences
# table) and the in-sentence counts summed per document. `edges` carries the
# per-hyperedge weights (edge, word, weight, doc) for centrality.
.thg_kw_scope <- function(hg) {
  layer <- hg$text
  if (!is.null(layer) && identical(layer$construction, "sentence")) {
    sentences <- layer$sentences
    weights <- layer$weights
    weights$doc <- sentences$doc[match(weights$edge, sentences$edge)]
    docs <- unique(sentences$doc)
    words <- .ho_sort(unique(weights$word))
    mass <- Matrix::sparseMatrix(
      i = match(weights$doc, docs), j = match(weights$word, words),
      x = as.numeric(weights$weight), dims = c(length(docs), length(words)),
      dimnames = list(docs, words)
    )
    return(list(docs = docs, mass = mass, token = weights,
                edges = weights[, c("edge", "word", "weight", "doc")],
                sentence = TRUE))
  }
  token <- NULL
  if (!is.null(layer) && identical(layer$construction, "bag") &&
      identical(layer$nodes, "doc") && is.data.frame(layer$weights) &&
      all(c("doc", "word", "count", "weight") %in% names(layer$weights))) {
    token <- layer$weights
  }
  list(docs = hg$nodes, mass = hg$incidence, token = token, edges = NULL,
       sentence = FALSE)
}

# cluster x hyperedge indicator-weighted sums of a node x hyperedge matrix;
# unassigned nodes (NA group) contribute nothing.
.thg_kw_aggregate <- function(groups, m) {
  assigned <- which(!is.na(groups))
  indicator <- Matrix::sparseMatrix(
    i = as.integer(groups[assigned]), j = assigned, x = 1,
    dims = c(nlevels(groups), nrow(m))
  )
  out <- as.matrix(indicator %*% m)
  dimnames(out) <- list(levels(groups), colnames(m))
  out
}

# document x word raw token counts (the token layer), or the in-sentence
# counts for a sentence scope
.thg_kw_counts <- function(hg, scope) {
  if (isTRUE(scope$sentence)) {
    return(scope$mass)
  }
  if (is.null(scope$token)) {
    stop(errorCondition(
      paste0("this `type` needs the token layer of a bag-of-words document ",
             "hypergraph (text_hypergraph(construction = \"bag\", ",
             "nodes = \"doc\")) or a sentence hypergraph; use type = \"mass\" otherwise"),
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  weights <- scope$token
  Matrix::sparseMatrix(
    i = match(weights$doc, scope$docs),
    j = match(weights$word, colnames(scope$mass)),
    x = as.numeric(weights$count),
    dims = dim(scope$mass), dimnames = dimnames(scope$mass)
  )
}

# Class-based tf-idf exactly as BERTopic's ClassTfidfTransformer computes it
# (Grootendorst 2022): rows L1-normalised, idf = log(A / f_w + 1) with A the
# integer-truncated mean class token count and f_w the word's total count.
.thg_kw_ctfidf <- function(counts) {
  class_total <- rowSums(counts)
  word_total <- colSums(counts)
  avg_tokens <- trunc(mean(class_total))
  tf <- counts / ifelse(class_total > 0, class_total, 1)
  idf <- ifelse(word_total > 0, log(avg_tokens / word_total + 1), 0)
  sweep(tf, 2L, idf, `*`)
}

# One word hypergraph per cluster (words = nodes; the cluster's documents,
# or its sentences under sentence scope, = hyperedges; stored weights =
# incidence); rank by .hg_centrality_fit().
.thg_kw_centrality <- function(hg, scope, groups, centrality) {
  edges <- if (isTRUE(scope$sentence)) {
    scope$edges
  } else {
    if (is.null(scope$token)) {
      stop(errorCondition(
        paste0("`type = \"centrality\"` needs the token layer of a ",
               "bag-of-words document hypergraph or a sentence hypergraph"),
        class = "hypergraphs_bad_input", call = NULL
      ))
    }
    data.frame(edge = scope$token$doc, word = scope$token$word,
               weight = scope$token$weight, doc = scope$token$doc,
               stringsAsFactors = FALSE)
  }
  words <- colnames(scope$mass)
  rows <- lapply(levels(groups), \(cl) {
    docs <- scope$docs[!is.na(groups) & groups == cl]
    sub <- edges[edges$doc %in% docs, , drop = FALSE]
    row <- stats::setNames(numeric(length(words)), words)
    if (nrow(sub) == 0L) {
      return(row)
    }
    word_hg <- hypergraph_membership(sub, node = "word", hyperedge = "edge",
                                weight = "weight")
    values <- .hg_centrality_fit(word_hg, type = centrality)
    row[values$node] <- values[[centrality]]
    row
  })
  out <- do.call(rbind, rows)
  dimnames(out) <- list(levels(groups), words)
  out
}

# An external (node, word, value) table summed per cluster, as its own
# block; support counts the cluster's documents with a row for the word.
.thg_kw_external <- function(scope, groups, scores) {
  ok <- is.data.frame(scores) && all(c("node", "word") %in% names(scores)) &&
    ncol(scores) >= 3L
  value_col <- if (ok) {
    setdiff(names(scores)[vapply(scores, is.numeric, logical(1))],
            c("node", "word"))
  } else {
    character(0)
  }
  if (!ok || length(value_col) == 0L) {
    stop(errorCondition(
      paste0("`scores` must be a data.frame with columns `node`, `word` and ",
             "one numeric score column"),
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  value_col <- value_col[[1L]]
  if (any(!is.finite(scores[[value_col]]))) {
    .thg_bad_input(sprintf(
      "the score column `%s` of `scores` must hold finite numbers", value_col))
  }
  scores <- scores[scores$node %in% scope$docs, , drop = FALSE]
  if (nrow(scores) == 0L) {
    stop(errorCondition(
      "no rows of `scores` refer to documents of `hg`",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  words <- .ho_sort(unique(as.character(scores$word)))
  cell <- function(values) {
    Matrix::sparseMatrix(
      i = match(scores$node, scope$docs), j = match(scores$word, words),
      x = values, dims = c(length(scope$docs), length(words)),
      dimnames = list(scope$docs, words)
    )
  }
  # repeated (node, word) rows add their scores, but a document supports a
  # word once however many rows it has for it
  present <- (cell(rep(1, nrow(scores))) > 0) * 1
  list(label = value_col,
       scores = .thg_kw_aggregate(groups, cell(as.numeric(scores[[value_col]]))),
       support = .thg_kw_aggregate(groups, present))
}

#' Network of topics
#'
#' Constructs a network of topics in a document hypergraph, with one node
#' per topic and an undirected, weighted edge between each pair of related
#' topics. Topics can be defined by a partition of the documents or by a
#' mixed-membership topic model.
#'
#' For a partition (`clusters`), edge weights measure word co-occurrence
#' across topics. For each pair of topics, the weight is the sum over all
#' words of the product of the number of documents in each topic containing
#' that word. This is the full-counting method used by bibnets for keyword
#' co-occurrence networks.
#'
#' For a topic model fitted with [hg_topics()] (`topics`), edge weights
#' measure how strongly topics co-occur across documents. If `threshold`
#' is `NULL`, the weight is the correlation between the two topics' shares
#' across documents. Only pairs with a correlation greater than `cutoff`
#' are retained, as in the simple correlation method of `stm::topicCorr()`.
#' If `threshold` is supplied, a topic is considered present in a document
#' when its share is at least `threshold`. The edge weight is then the
#' number of documents in which both topics are present.
#'
#' For count networks obtained from a partition or a thresholded topic
#' model, edge weights can be normalized using the similarity measures
#' implemented in bibnets' `normalize()`. The diagonal contains the
#' topic totals, based on document counts for words in a partition or
#' document counts for topics in a thresholded model. Let `D_i` denote
#' the diagonal entry for topic i and `A_ij` the raw count for topics
#' i and j. The available measures are:
#'
#' - `"association"`: `A_ij / (D_i D_j)`.
#' - `"cosine"`: `A_ij / sqrt(D_i D_j)`.
#' - `"jaccard"`: `A_ij / (D_i + D_j - A_ij)`.
#' - `"inclusion"`: `A_ij / min(D_i, D_j)`.
#' - `"equivalence"`: `A_ij^2 / (D_i D_j)`.
#'
#' The pairwise topic network is a projection of the topic combinations
#' constructed by [hypergraph_membership()] from the same topic model.
#' In the latter representation, each document connects all the topics
#' it contains through a single hyperedge.
#'
#' @param hg The document hypergraph from which the topics were obtained.
#' @param clusters A partition of the documents, specified as the tidy
#'   table returned by [hg_cluster()] (with columns `node` and `cluster`),
#'   a named vector of cluster labels, or the name of a column in the
#'   hypergraph's document table.
#' @param topics A mixed-membership topic model fitted to `hg` with
#'   [hg_topics()]. Supply exactly one of `clusters` and `topics`.
#' @param threshold Numeric value in `(0, 1]` specifying the minimum topic
#'   share required for a topic to be considered present in a document.
#'   Applies only to topic models. If `NULL` (the default), topics are
#'   related by the correlation of their shares across documents.
#' @param cutoff Minimum correlation that a pair of topics must exceed
#'   to be retained. Applies only to topic models when `threshold` is
#'   `NULL`. Defaults to `0.01`, as in `stm::topicCorr()`.
#' @param similarity Similarity measure for count networks: `"none"`
#'   (the default, retaining raw counts), `"association"`, `"cosine"`,
#'   `"jaccard"`, `"inclusion"` or `"equivalence"`.
#' @param what Output format: `"edges"` (the default) returns an edge
#'   list; `"network"` returns a `cograph_network` constructed with
#'   [cograph::as_cograph()], with topic sizes stored in the `size` column
#'   of the node table.
#' @return If `what = "edges"`, a base `data.frame` with columns `source`,
#'   `target` and `weight`, and one row per pair of topics with a positive
#'   edge weight. Pairs are represented in the natural order of the topics.
#'
#'   If `what = "network"`, a `cograph_network` with one node per topic
#'   (node columns `label`, `name` and `size`) and one undirected, weighted
#'   edge per connected pair of topics. Topics without edges are also
#'   included. The `size` column contains the number of documents in each
#'   cluster, the number of documents in which each topic is present, or,
#'   for a topic model without `threshold`, the expected number of
#'   documents per topic.
#'
#'   Raises a `hypergraphs_bad_input` error if node names are unknown,
#'   neither or both of `clusters` and `topics` are supplied, the topic
#'   model was not fitted to `hg`, `threshold` or `cutoff` is invalid, or
#'   a similarity measure is requested for a correlation network.
#'
#'   When constructing a correlation network, topics whose shares are
#'   constant across documents have undefined correlations with other
#'   topics. They are retained as isolated nodes, and a
#'   `hypergraphs_constant_topics` warning is issued.
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots",
#'   cooking_2 = "this soup recipe needs salt on a cold night",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars all night"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
#' topics <- hg_cluster(hg, k = 2, seed = 1)
#' topic_network(hg, clusters = topics)
#' topic_network(hg, clusters = topics, similarity = "cosine")
#'
#' corpus <- c(
#'   a = "soup salt onion soup broth", b = "salt soup broth onion",
#'   c = "stars sky moon night", d = "sky stars night moon moon",
#'   e = "soup stars salt sky night broth", f = "onion salt stars broth")
#' corpus_hg <- text_hypergraph(corpus)
#' model <- hg_topics(corpus_hg, k = 2, nstart = 2, seed = 1)
#' topic_network(corpus_hg, topics = model, threshold = 0.2)
#' @export
topic_network <- function(hg, clusters = NULL, topics = NULL, threshold = NULL,
                       cutoff = 0.01,
                       similarity = c("none", "association", "cosine",
                                      "jaccard", "inclusion",
                                      "equivalence"),
                       what = c("edges", "network")) {
  .thg_check_hg(hg)
  similarity <- match.arg(similarity)
  what <- .ho_match_what(what)
  if (is.null(clusters) == is.null(topics)) {
    .thg_bad_input("give `clusters` (a partition) or `topics` (a topic model)")
  }
  if (!is.null(topics)) {
    return(.thg_topic_network(hg, topics, threshold, cutoff, similarity,
                              what))
  }
  if (!is.null(threshold)) {
    .thg_bad_input("`threshold` applies to a topic model (`topics`)")
  }
  assignment <- .thg_resolve_labels(hg, clusters, arg = "clusters")
  .ho_require(
    "`clusters` must be a data.frame or a named vector" =
      !is.null(names(assignment))
  )
  assignment <- .thg_known_assignment(assignment, hg$nodes, hg)
  groups <- factor(as.character(assignment)[match(hg$nodes,
                                                  names(assignment))])
  groups <- factor(groups, levels = .thg_kw_natural(levels(groups)))
  # topic x word document counts (full counting), then the co-occurrence
  # sum over words
  counts <- .thg_kw_aggregate(groups, (hg$incidence != 0) * 1)
  co <- tcrossprod(counts)
  sizes <- table(groups)
  .thg_network_out(.thg_normalise_counts(co, similarity), levels(groups),
                   stats::setNames(as.integer(sizes), names(sizes)), what)
}

#' @rdname topic_network
#' @details `hg_relations()` is the earlier name of `topic_network()` for a
#'   clustering, with its earlier arguments `(hg, clusters, similarity,
#'   what)`, kept so that scripts using it run unchanged. It returns what
#'   `topic_network(hg, clusters = clusters, similarity = similarity, what =
#'   what)` returns.
#' @export
hg_relations <- function(hg, clusters,
                         similarity = c("none", "association", "cosine",
                                        "jaccard", "inclusion",
                                        "equivalence"),
                         what = c("edges", "network")) {
  topic_network(hg, clusters = clusters, similarity = similarity,
                what = what)
}

# Normalise a co-occurrence matrix by its diagonal (van Eck & Waltman 2009).
.thg_normalise_counts <- function(co, similarity) {
  total <- diag(co)
  total[total == 0] <- 1
  weight <- switch(
    similarity,
    none = co,
    association = co / outer(total, total),
    cosine = co / sqrt(outer(total, total)),
    jaccard = co / (outer(total, total, `+`) - co),
    inclusion = co / outer(total, total, pmin),
    equivalence = co^2 / outer(total, total)
  )
  weight[!is.finite(weight)] <- 0
  weight
}

# Edge list of the upper triangle (finite positive weights), or a cograph
# network built from the symmetric weight matrix, so that every topic is a
# node -- an isolated topic included -- and a network without edges is valid.
.thg_network_out <- function(weight, labels, sizes, what) {
  weight <- as.matrix(weight)
  weight[!is.finite(weight) | weight < 0] <- 0
  dimnames(weight) <- list(labels, labels)
  pairs <- which(upper.tri(weight), arr.ind = TRUE)
  pairs <- pairs[.ho_order(pairs[, 1L], pairs[, 2L]), , drop = FALSE]
  edges <- data.frame(
    source = labels[pairs[, 1L]],
    target = labels[pairs[, 2L]],
    weight = as.numeric(weight[pairs]),
    stringsAsFactors = FALSE
  )
  edges <- edges[edges$weight > 0, , drop = FALSE]
  rownames(edges) <- NULL
  if (identical(what, "edges")) {
    return(edges)
  }
  kept <- weight * upper.tri(weight)
  net <- cograph::as_cograph(kept + t(kept), directed = FALSE)
  net$nodes$size <- unname(sizes[net$nodes$name])
  net
}

# Topic network of a mixed-membership model: share correlations (stm's
# simple topicCorr) or thresholded co-occurrence counts (Abuhay et al. 2017).
.thg_topic_network <- function(hg, topics, threshold, cutoff, similarity,
                               what) {
  if (!inherits(topics, "net_hg_topics")) {
    .thg_bad_input("`topics` must be a topic model fitted by hg_topics()")
  }
  shares <- topics$shares
  docs <- unique(shares$node)
  if (!identical(length(docs), hg$n_nodes) || !all(docs %in% hg$nodes)) {
    .thg_bad_input("`topics` was not fitted on `hg`")
  }
  .tm_check_fitted_on(topics, hg)
  labels <- topics$topics$topic
  theta <- matrix(0, length(docs), length(labels),
                  dimnames = list(docs, labels))
  theta[cbind(match(shares$node, docs),
              match(shares$topic, labels))] <- shares$share
  if (is.null(threshold)) {
    if (!identical(similarity, "none")) {
      .thg_bad_input(paste0("`similarity` normalizes counts; give ",
                            "`threshold` for a count network"))
    }
    if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff) ||
        cutoff < 0 || cutoff >= 1) {
      .thg_bad_input("`cutoff` must be one number in [0, 1)")
    }
    # a topic whose share is the same in every document has no correlation
    # with any other: it stays in the network as an isolate, with a warning
    varying <- vapply(seq_along(labels), \(t) {
      isTRUE(stats::var(theta[, t]) > 0)
    }, logical(1L))
    if (!all(varying)) {
      warning(warningCondition(
        sprintf(paste0("topic(s) with the same share in every document have ",
                       "no correlation and are left without edges: %s"),
                paste(labels[!varying], collapse = ", ")),
        class = "hypergraphs_constant_topics", call = NULL))
    }
    correlation <- matrix(0, length(labels), length(labels),
                          dimnames = list(labels, labels))
    if (sum(varying) >= 2L) {
      correlation[varying, varying] <- stats::cor(theta[, varying,
                                                        drop = FALSE])
    }
    weight <- ifelse(correlation > cutoff, correlation, 0)
    return(.thg_network_out(weight, labels, colSums(theta), what))
  }
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      !is.finite(threshold) || threshold <= 0 || threshold > 1) {
    .thg_bad_input("`threshold` must be one number in (0, 1]")
  }
  present <- (theta >= threshold) * 1
  co <- crossprod(present)
  .thg_network_out(.thg_normalise_counts(co, similarity), labels,
                   stats::setNames(as.integer(colSums(present)), labels),
                   what)
}

#' Transductive label spreading on a hypergraph
#'
#' Performs semi-supervised classification of hypergraph nodes by
#' propagating known class labels through the hypergraph. Given labels
#' for a subset of nodes, the regularized label-spreading method computes
#' the class scores
#' `F = (1 - xi) * (I - xi * S)^{-1} Y`,
#' where `S = I - L` is the normalized similarity operator derived from
#' the chosen Laplacian and `Y` is the label indicator matrix. Each node
#' is assigned the class with the highest score.
#'
#' In a text hypergraph, documents can be represented as hyperedges
#' connecting words, or words as hyperedges connecting documents. In
#' either representation, label spreading can classify unlabeled nodes
#' using labels supplied for a small subset of nodes.
#'
#' The result contains one row per node, with its given and predicted
#' class labels.
#'
#' @param hg A hypergraph created with [text_hypergraph()], or any
#'   `net_hg` object from the hypergraphs package.
#' @param labels Known class labels, specified in one of the following
#'   forms:
#'
#'   - A named character vector whose names are node identifiers
#'     (document identifiers when `nodes = "doc"`) and whose values
#'     are class labels. A name that is no node of the hypergraph raises
#'     `hypergraphs_bad_input`.
#'   - An unnamed vector with one label per node, in the order of the
#'     nodes, with `NA` for a node whose label is unknown.
#'   - A tidy `data.frame` with a `node` column and a `label`, `cluster`
#'     or `predicted` column containing class labels.
#'   - The name of a column in the hypergraph's document table.
#'     [text_hypergraph()] populates this table with additional columns
#'     from the input, allowing labels to be specified, for example,
#'     as `labels = "period"`.
#' @param holdout Proportion of known labels to withhold for evaluation.
#'   If `NULL` (the default), all supplied labels are used and the
#'   predictions are returned. A numeric value in `(0, 1)` withholds
#'   that proportion of labels within each class and predicts them using
#'   the remaining labels. The number withheld in a class is
#'   `round(holdout * n)` of its `n` labels, at least one and at most
#'   `n - 1`, so in a small class the share withheld differs from
#'   `holdout`, and a class with one label keeps it; the printed output gives the share that was withheld. The
#'   result is an [hg_classification][hg_get.hg_classification] object
#'   whose printed output includes held-out accuracy and balanced accuracy.
#' @param seed A whole number that seeds the selection of held-out
#'   labels, or `NULL` (the default) to draw that number from the current
#'   random number stream, so that a session seeded with `set.seed()`
#'   withholds the same labels each time. Used only with `holdout`. With a
#'   seed supplied, the caller's random number stream is restored after
#'   sampling. With `NULL` it moves on by one draw.
#' @param xi Numeric value in `(0, 1)` specifying the label-spreading
#'   coefficient. Defaults to `0.99`. Larger values give greater weight
#'   to the hypergraph structure relative to the initial labels.
#' @inheritParams hg_laplacian
#' @param normalization Decision rule used to assign class labels from
#'   the propagated scores:
#'
#'   - `"none"` (the default): assign each node the class with the
#'     highest unadjusted score.
#'   - `"class_mass"`: divide the scores for each class by their total
#'     across all nodes before assigning the class with the highest
#'     adjusted score.
#'
#'   The `"class_mass"` method assumes equal class priors and computes
#'   class score totals over all nodes, rather than weighting classes
#'   by their prior probabilities and computing totals over unlabeled
#'   nodes only. This option is useful when the known labels are unevenly
#'   distributed across classes, as the unadjusted decision rule may
#'   otherwise assign every node to the majority class.
#' @return A base `data.frame` with one row per node and columns `node`,
#'   `label` (the given class label, or `NA` if unknown), `predicted`,
#'   `score` and `margin`.
#'
#'   If `holdout` is supplied, an `hg_classification` object containing
#'   the same table, with the true labels in `label` and additional
#'   columns `split` and `correct`. `split` is `"train"` for a label used
#'   in the fit, `"test"` for a withheld label and `"unlabeled"` for a
#'   node without a label. `correct` indicates whether the prediction for
#'   a withheld label is right, and is `NA` in the other rows.
#'   Evaluation results can be retrieved with [hg_get()] using
#'   `what = "accuracy"`, `"classes"` or `"confusion"`.
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots",
#'   cooking_2 = "this soup recipe needs salt on a cold night",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars all night"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
#' hg_classify(hg, labels = c(cooking_1 = "cooking", space_1 = "space"))
#' @export
hg_classify <- function(hg, labels, xi = 0.99,
                        type = c("zhou", "random_walk"),
                        normalization = c("none", "class_mass"),
                        edge_weights = NULL, holdout = NULL, seed = NULL) {
  .thg_check_hg(hg)
  type <- match.arg(type)
  normalization <- match.arg(normalization)
  labels <- .thg_resolve_labels(hg, labels)
  .thg_check_seed(seed)
  split <- if (!is.null(holdout)) {
    labels <- .thg_holdout_labels(labels, hg)
    .thg_holdout_split(labels, holdout, .ho_resolve_seed(seed))
  }
  known <- if (is.null(split)) labels else split$known
  fit <- if (.thg_is_sparse(hg)) {
    .thg_sparse_transduction(hg, labels = known, xi = xi, type = type,
                             edge_weights = edge_weights,
                             normalization = normalization)
  } else {
    .hg_transduction_fit(hg, labels = known, xi = xi, type = type,
                         edge_weights = edge_weights,
                         normalization = normalization)
  }
  out <- fit$predictions
  rownames(out) <- NULL
  if (is.null(split)) return(out)
  .thg_classification(out, labels, split$hidden, method = "hg_classify",
                      holdout = holdout)
}

# The labels a held-out evaluation is drawn from: the known label of each
# node of the hypergraph, by the node's name. An unnamed vector is aligned
# with the nodes, as the engine reads it, and its missing values are the
# unlabeled nodes. Names are checked against the nodes here, before any label
# is hidden: a label for no node is then refused whichever labels the split
# hides, and a label for a document that was dropped takes no part in it.
.thg_holdout_labels <- function(labels, hg) {
  if (!is.null(names(labels))) {
    return(.thg_known_assignment(labels, hg$nodes, hg, arg = "labels"))
  }
  if (length(labels) != length(hg$nodes)) {
    .thg_bad_input(sprintf(
      "Unnamed `labels` must have length n_nodes (= %d), got %d.",
      length(hg$nodes), length(labels)))
  }
  labels <- stats::setNames(labels, hg$nodes)
  labels[!is.na(labels)]
}

# Graded membership from the SymNMF factor: each node's row normalised to
# sum to one, the factor's columns labelled as the clusters they produce
# (the hard assignment is the row maximum), unused columns numbered after.
.hl_symnmf_membership <- function(fit) {
  factor <- fit$embedding
  k <- ncol(factor)
  first_seen <- unique(max.col(factor, ties.method = "first"))
  column_order <- c(first_seen, setdiff(seq_len(k), first_seen))
  labels <- character(k)
  labels[column_order] <- paste("Cluster", seq_len(k))
  totals <- rowSums(factor)
  shares <- factor / ifelse(totals > 0, totals, 1)
  nodes <- rownames(factor)
  out <- data.frame(node = rep(nodes, times = k),
                    cluster = rep(labels, each = length(nodes)),
                    membership = as.vector(shares),
                    stringsAsFactors = FALSE)
  out <- out[.ho_order(match(out$node, nodes),
                   match(out$cluster, paste("Cluster", seq_len(k)))), ]
  rownames(out) <- NULL
  out
}

# The labels of `clusters` restricted to the hypergraph's nodes. A label for
# a document that text_hypergraph() dropped as empty, or for a node that
# hg_subset() removed, is set aside with a `hypergraphs_dropped_documents`
# warning, so the table that built the hypergraph can be passed back whole;
# any other unknown name is an error.
.thg_known_assignment <- function(assignment, known, hg, arg = "clusters") {
  assignment <- .thg_check_assignment(assignment, arg)
  unknown <- setdiff(names(assignment), known)
  if (length(unknown) == 0L) return(assignment)
  dropped <- c(if (is.list(hg$text)) hg$text$dropped,
               hg$params$subset$removed)
  stray <- setdiff(unknown, dropped)
  if (length(stray) > 0L) {
    stop(errorCondition(
      paste0("Unknown node names in `", arg, "`: ",
             paste(stray, collapse = ", ")),
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  warning(warningCondition(
    sprintf(paste0("%d node(s) in `%s` are not in the hypergraph (dropped as ",
                   "empty or removed by hg_subset()) and are left out"),
            length(unknown), arg),
    class = "hypergraphs_dropped_documents", call = NULL
  ))
  assignment[!names(assignment) %in% unknown]
}
