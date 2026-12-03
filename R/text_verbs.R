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

#' Structural measures for a hypergraph
#'
#' Node, hyperedge and whole-hypergraph measures of a
#' [net_hg][hypergraph_cliques], read from its incidence matrix. `what`
#' selects the table.
#'
#' @param hg A [text_hypergraph()] (or any hypergraphs `net_hg`).
#' @param what Which table: `"nodes"` (default; one row per node with
#'   `hyperdegree`, `strength`, `max_edge_size` and `n_neighbors`, the
#'   distinct nodes it shares a hyperedge with), `"edges"` (one row per
#'   hyperedge with its `size`), `"overlap"` (one row per pair of hyperedges,
#'   `edge_1` and `edge_2`, with `overlap`, `overlap_coefficient` and
#'   `jaccard`), `"summary"` (one row per scalar `measure` with its `value`:
#'   `n_nodes`, `n_hyperedges`, `density`, `avg_edge_size` and
#'   `pairwise_participation`), `"distribution"` (the empirical distribution
#'   of `measure`, as a `hypergraphs_distribution` table whose `plot()` shows
#'   the complementary cumulative distribution), or `"components"` (one row
#'   per connected component through shared hyperedges, with its `n_nodes`,
#'   `n_edges`, `share` of nodes and `diameter`).
#' @param measure For `what = "distribution"`: `"hyperdegree"` (default),
#'   `"strength"`, `"n_neighbors"` (node measures) or `"size"` (hyperedge
#'   cardinality).
#' @details
#' Let \eqn{B = (b_{ij})} be the binary incidence matrix, with
#' \eqn{b_{ij} = 1} when node \eqn{i} is in hyperedge \eqn{j}. The
#' hyperdegree of a node is its row sum, and the size of a hyperedge is its
#' column sum. The overlap of hyperedges \eqn{i} and \eqn{j} is the
#' \eqn{(i, j)} entry of \eqn{B^\top B}; the overlap coefficient divides it
#' by the smaller of the two sizes, and the Jaccard index by the size of
#' their union.
#'
#' A hypergraph with no hyperedges gives zero measures and tables with no
#' rows.
#'
#' @return A base `data.frame`, one row per node, edge, edge pair, measure,
#'   distinct value, or component according to `what`.
#' @seealso [hypergraph_cliques()], [hypergraph_membership()],
#'   [pairwise_network()].
#'
#' @references
#' Lee, G., Bu, F., Eliassi-Rad, T., & Shin, K. (2025). A survey on
#' hypergraph mining: patterns, tools, and generators. \emph{ACM Computing
#' Surveys}, 57(8), 203. \doi{10.1145/3719002}
#'
#' Do, M. T., Yoon, S., Hooi, B., & Shin, K. (2020). Structural patterns
#' and generative models of real-world hypergraphs. arXiv:2006.07060.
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
  edges <- colnames(hg$incidence)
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
    summary = data.frame(
      measure = c("n_nodes", "n_hyperedges", "density", "avg_edge_size",
                  "pairwise_participation"),
      value = c(m$n_nodes, m$n_hyperedges, m$density, m$avg_edge_size,
                m$pairwise_participation),
      row.names = NULL
    )
  )
}

#' Hypergraph eigenvector centralities
#'
#' The hypergraph method of [hg_centrality()]. Computes one or more eigenvector-style centralities on a
#' [net_hg][hypergraph_cliques]: *clique-motif* (CEC),
#' *Z-eigenvector* (ZEC), and *H-eigenvector* (HEC). Each variant
#' captures influence differently - CEC flattens group structure via
#' clique expansion, while ZEC and HEC propagate through the
#' higher-order groups directly.
#'
#' `type` also accepts `"pagerank"` (EDVW hypergraph PageRank),
#' `"subhypergraph"` and `"katz"` (Katz centrality, which needs `alpha`);
#' the result is one row per node.
#' @param x A [text_hypergraph()] (or any hypergraphs `net_hg`).
#' @param type Centralities to compute; any of `"clique"` (default), `"Z"`,
#'   `"H"` (uniform hypergraphs only), `"pagerank"`, `"subhypergraph"`,
#'   `"katz"`.
#' @param sort_by Optional centrality name to sort by, descending (ties broken
#'   by node name); default keeps node order.
#' @param n Return only the first `n` rows after sorting (default all) --
#'   e.g. `sort_by = "clique", n = 10` for the ten most central nodes.
#' @param max_iter Maximum number of power-iteration steps of the `"Z"`
#'   and `"H"` tensor centralities. Default `1000`. The `"clique"`
#'   centrality is solved directly (the Perron vector of each connected
#'   component) and does not iterate.
#' @param tol Convergence tolerance of the `"Z"` and `"H"` iterations, on
#'   the L1 change between successive iterates. Default `1e-8`. An
#'   iteration that does not reach it within `max_iter` steps warns with
#'   class `hypergraphs_no_converge`.
#' @param normalize Logical. If `TRUE` (default), each returned
#'   centrality vector is L2-normalized to unit norm. With `FALSE` the
#'   vector of type `"clique"` is scaled to a maximum of 1, the scale of
#'   `igraph::eigen_centrality()`. Does not
#'   apply to `"pagerank"`, which always sums to 1, or
#'   `"subhypergraph"`, which is returned on its natural log scale.
#' @param damping Single numeric in (0, 1). PageRank damping factor
#'   (probability of following the walk rather than teleporting).
#'   Default `0.85`. Only used by `type = "pagerank"`.
#' @param edge_weights NULL, a single positive number (recycled to every
#'   hyperedge, e.g. `1` for unit weights), or a positive numeric vector,
#'   one per hyperedge. Hyperedge weights of the EDVW random walk behind
#'   `type = "pagerank"`; `NULL` defaults to the window counts for
#'   hypergraphs built by [hypergraph_window()], else the Hayashi et al.
#'   dispersion heuristic (unit weights on a binary incidence). Only used
#'   by `type = "pagerank"`.
#' @param alpha Attenuation factor of `type = "katz"`: a single number in
#'   \eqn{(0, 1/\lambda_{max})}, where \eqn{\lambda_{max}} is the largest
#'   eigenvalue of the hypergraph adjacency. There is no correct default;
#'   `type = "katz"` without `alpha` raises `hypergraphs_bad_input`, and so
#'   does an `alpha` at or above the bound (the message reports it).
#'
#' @details
#' **Clique-motif eigenvector centrality (CEC)**: forms the
#' clique-expanded pairwise graph \eqn{W} where
#' \eqn{W_{ij} = |\{e : i, j \in e\}|} and returns the leading
#' eigenvector of \eqn{W}. With `normalize = FALSE` it equals
#' `igraph::eigen_centrality()` on `pairwise_network(hg, weighted = FALSE)`
#' output. Incidence magnitudes are ignored by CEC.
#'
#' **Z-eigenvector centrality (ZEC)**: solves the linear
#' eigen-equation on the hyperedge tensor,
#' \deqn{\lambda\, x_i \;=\; \sum_{e \ni i}\; \prod_{j \in e,\; j \neq i} x_j,}
#' via shifted power iteration.
#'
#' **H-eigenvector centrality (HEC)**: solves the power-k-1
#' eigen-equation,
#' \deqn{\lambda\, x_i^{k-1} \;=\; \sum_{e \ni i}\; \prod_{j \in e,\; j \neq i} x_j.}
#'
#' Z and H are defined for uniform hypergraphs only (Benson 2019): on mixed
#' hyperedge sizes they raise `hypergraphs_nonuniform_hypergraph`. Use
#' `"clique"` or `"pagerank"` there.
#'
#' The Z-eigenvector is not unique when the hypergraph has several components:
#' different iterations can solve the equation with different vectors, so compare
#' `"Z"` values within one connected hypergraph only.
#'
#' **Hypergraph PageRank** (`"pagerank"`): the stationary distribution of
#' the damped EDVW random walk of Chitra & Raphael (2019): from node
#' \eqn{v}, pick a hyperedge \eqn{e \ni v} with probability proportional
#' to its weight \eqn{w(e)}, then a node \eqn{u \in e} with probability
#' proportional to its edge-dependent vertex weight \eqn{\gamma_e(u)}
#' (the incidence cell, i.e. occurrence totals for
#' [hypergraph_window()]); with probability \eqn{1 - damping} teleport
#' uniformly. Their collapse theorem: with edge-*independent* vertex
#' weights (a binary incidence) the walk is equivalent to PageRank on the
#' weighted clique expansion with edge weights
#' \eqn{\sum_{e \ni u,v} w(e)/\delta(e)} -- the hypergraph adds
#' information beyond this reduction only if \eqn{\gamma} is edge-dependent;
#' edge dependence alone is not sufficient. Nodes left in
#' no hyperedge (possible after `min_weight`/`min_size` filtering)
#' teleport from every step and receive only teleportation mass. The
#' undamped stationary distribution of the same walk is the `pi` column
#' reported by [hg_cluster()].
#'
#' **Subhypergraph centrality** (`"subhypergraph"`): the logarithm of the
#' diagonal of the matrix exponential of the clique adjacency derived from
#' binary incidence (so entries count shared hyperedges),
#' \eqn{\log[\exp(W)]_{ii}}. It counts closed walks based at each node with a
#' factorial penalty for length and matches the implementation used by
#' HypergraphX 1.5 in the legal-hypergraphs analysis.
#'
#' **Katz centrality** (`"katz"`): Katz's (1953) status index on the
#' hypergraph adjacency of Estrada & Rodriguez-Velazquez (2006),
#' \eqn{A_{ij}} = the number of hyperedges containing both \eqn{i} and
#' \eqn{j} (the weighted clique expansion),
#' \deqn{x = \sum_{k \ge 1} \alpha^k A^k \mathbf{1} = (I - \alpha A)^{-1}
#' \alpha A \mathbf{1},\qquad 0 < \alpha < 1/\lambda_{max}(A),}
#' the \eqn{\alpha}-discounted number of walks leaving each node (Battiston
#' et al. 2020, Sec. III.B.3). Returned on this natural scale, not
#' normalized; the alpha centrality of Bonacich & Lloyd (2001) with unit
#' exogenous status, which also counts the length-0 walk, is `katz + 1`
#' (tested against `igraph::alpha_centrality()` on the clique expansion).
#' XGI's `katz_centrality()` is the same vector for its fixed
#' \eqn{\alpha = 2^{-n}}, rescaled to sum to one (tested). It is the only
#' type that also runs on a sparse incidence.
#'
#' @return A base `data.frame`, one row per node (or the `n` requested rows),
#'   with one column per requested centrality.
#' @section Conditions: Raises `hypergraphs_bad_input` for a broken argument
#'   contract, and `hypergraphs_sparse_unsupported` for a type other than
#'   `"katz"` on a hypergraph stored as a sparse matrix. Warns with
#'   `hypergraphs_no_converge` when an eigenvector iteration stops at
#'   `max_iter`; the last iterate is returned.
#' @seealso [hypergraph_cliques()], [pairwise_network()],
#'   [hg_measures()].
#'
#' @references
#' Benson, A. R. (2019). Three hypergraph eigenvector centralities.
#' \emph{SIAM Journal on Mathematics of Data Science} 1(2), 293-312.
#' arXiv:1807.09644.
#'
#' Chitra, U., & Raphael, B. J. (2019). Random walks on hypergraphs with
#' edge-dependent vertex weights. \emph{Proceedings of the 36th
#' International Conference on Machine Learning}, PMLR 97, 1172-1181.
#'
#' Hayashi, K., Aksoy, S. G., Park, C. H., & Park, H. (2020). Hypergraph
#' random walks, Laplacians, and clustering. \emph{Proceedings of CIKM
#' 2020}, 495-504. \doi{10.1145/3340531.3412034}
#'
#' Estrada, E., & Rodriguez-Velazquez, J. A. (2005). Complex networks as
#' hypergraphs. *arXiv preprint physics/0505137*.
#'
#' Estrada, E., & Rodriguez-Velazquez, J. A. (2006). Subgraph centrality
#' and clustering in complex hyper-networks. \emph{Physica A}, 364,
#' 581-594. \doi{10.1016/j.physa.2005.12.002}
#'
#' Katz, L. (1953). A new status index derived from sociometric analysis.
#' \emph{Psychometrika}, 18(1), 39-43. \doi{10.1007/BF02289026}
#'
#' Bonacich, P., & Lloyd, P. (2001). Eigenvector-like measures of
#' centrality for asymmetric relations. \emph{Social Networks}, 23(3),
#' 191-201. \doi{10.1016/S0378-8733(01)00038-7}
#'
#' Battiston, F., Cencetti, G., Iacopini, I., Latora, V., Lucas, M.,
#' Patania, A., Young, J.-G., & Petri, G. (2020). Networks beyond pairwise
#' interactions: Structure and dynamics. \emph{Physics Reports}, 874,
#' 1-92. \doi{10.1016/j.physrep.2020.05.004}
#'
#' @examples
#' hg <- text_hypergraph(c(
#'   a = "salt and soup and onions",
#'   b = "soup and salt",
#'   c = "stars and salt"
#' ))
#' hg_centrality(hg, type = "clique")
#' hg_centrality(hg, type = c("clique", "katz"), alpha = 0.1)
#' @param ... Must be empty: an argument that only the memory-network
#'   method takes raises `hypergraphs_bad_input`.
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

#' Spectral or symmetric-NMF clustering of hypergraph vertices
#'
#' Partitions the nodes of a hypergraph into `k` clusters with either of
#' Hayashi et al.'s (2020) representative-digraph algorithms. `algorithm =
#' "spectral"` (RDC-Spec) row-normalizes the `k` smallest Laplacian
#' eigenvectors and applies k-means. `algorithm = "symnmf"` (RDC-Sym)
#' computes a rank-`k` non-negative factorization `T ~= U U'` of the
#' normalized similarity `T = I - L`, then assigns each vertex to the
#' largest entry in its row of `U`, exactly as Algorithm 2 specifies.
#' `T` is dense whatever the incidence, so on a sparse hypergraph it is
#' built from the sparse Laplacian and factorised dense (8 n^2 bytes:
#' 350 MB for 6,630 documents); beyond 15,000 nodes this raises
#' `hypergraphs_sparse_too_large`.
#' With `type = "random_walk"` and a weighted
#' incidence (e.g. from [hypergraph_membership()] with `weight =`), the
#' edge-dependent vertex weights genuinely change the partition - with
#' edge-independent weights the walk collapses to a graph random walk
#' (Chitra & Raphael 2019).
#'
#' Both solvers are stochastic: `nstart` initializations are used and a
#' `seed` fixes the result. Report stability across seeds for consequential
#' results.
#'
#' The spectral embedding is defined only when the `k`-th and `(k + 1)`-th
#' smallest Laplacian eigenvalues differ. When they coincide (to within
#' `sqrt(.Machine$double.eps)`), any basis of the tied eigenspace is
#' equally valid and the partition depends on the eigensolver, so
#' `algorithm = "spectral"` warns with `hypergraphs_tied_spectrum` (not with
#' `what = "eigenvalues"`, which returns no partition); inspect
#' `what = "eigenvalues"` and choose a `k` followed by a gap (von Luxburg
#' 2007).
#'
#' `type = "random_walk"` (Hayashi et al. 2020) is the natural choice for
#' tf-idf-weighted text hypergraphs. `what =` returns the cluster table,
#' the embedding or the leading eigenvalues as a tidy data.frame.
#' @param hg A [text_hypergraph()] (or any hypergraphs `net_hg`).
#' @param k Number of clusters (explicit by design; there is no correct
#'   default).
#' @param type The Laplacian, as in [hg_laplacian()]: `"zhou"` (Zhou et al.
#'   2007) or `"random_walk"` (Hayashi et al. 2020).
#' @param n For `what = "eigenvalues"`, how many rows to keep, leading first
#'   (default `Inf`, all of them). The spectrum carries one eigenvalue per
#'   node, so a corpus of a few thousand documents returns a few thousand
#'   rows, and only the leading ones carry the gap that decides how many
#'   groups the structure supports. Ignored for the other values of `what`.
#' @param algorithm Character. `"spectral"` (default; RDC-Spec) or
#'   `"symnmf"` (RDC-Sym).
#' @param edge_weights Hyperedge weights for the Laplacian: `NULL`
#'   (default, every hyperedge counts once), a positive numeric vector with
#'   one entry per hyperedge, or `"idf"` to weight each word hyperedge by
#'   its smoothed inverse document frequency (needs `weight = "tfidf"`), so
#'   a word used in most documents binds them less than a rare shared word.
#'   Note that the default `type = "zhou"` reads only which documents a
#'   hyperedge binds; the incidence cells (`weight =`) enter the
#'   `"random_walk"` type only.
#' @param seed Random seed passed to the selected solver; set it for a
#'   reproducible partition.
#' @param nstart Number of solver starts (default `25L`).
#' @param max_iter Maximum multiplicative-update iterations for
#'   `algorithm = "symnmf"`.
#' @param tol Relative objective tolerance for `algorithm = "symnmf"`.
#' @param parallel For `algorithm = "symnmf"`: run the `nstart` starts with
#'   `parallel::mclapply()` (not on Windows, where they run serially).
#'   Default `FALSE`. Every start's initial factor is drawn first, in order,
#'   so the result equals the serial one. Supplying it (or `n_cores`) with
#'   `algorithm = "spectral"` raises `hypergraphs_bad_input`.
#' @param n_cores Cores when `parallel = TRUE` (default 2).
#'
#' @param what What to return: `"clusters"` (default) for the partition,
#'   `"embedding"` for the partition plus the row-normalized spectral
#'   embedding used by k-means (`dim1..dimk` -- plot these to map the
#'   corpus) and the stationary weight `pi`, or `"eigenvalues"` for the
#'   Laplacian spectrum (dense engines return all `n` values; the sparse
#'   engine returns the `k + 1` it computed -- raise `k` for an eigengap
#'   scan), or, with `algorithm = "symnmf"`, `"membership"` for the graded
#'   membership of every node in every cluster: the node's row of the
#'   non-negative factor, normalised to sum to one (Kuang, Ding & Park
#'   2012).
#' @return A base `data.frame`. For `what = "clusters"`: one row per node,
#'   columns `node` and `cluster`. For `what = "embedding"`: `node`,
#'   `cluster`, `pi`, `dim1..dimk`. For `what = "eigenvalues"`: one row
#'   per eigenvalue, columns `index`, `value` (ascending) and `gap` (the
#'   distance to the next eigenvalue -- large gaps indicate supported
#'   cluster counts; `NA` on the last row). For `what = "membership"`: one
#'   row per node and cluster, columns `node`, `cluster` and `membership`
#'   (summing to one over a node's clusters); a node's largest membership
#'   is its cluster in `what = "clusters"`.
#' @references
#' Kuang, D., Ding, C., & Park, H. (2012). Symmetric nonnegative matrix
#' factorization for graph clustering. \emph{Proceedings of the 2012 SIAM
#' International Conference on Data Mining}, 106-117.
#' \doi{10.1137/1.9781611972825.10}
#'
#' Hayashi, K., Aksoy, S. G., Park, C. H., & Park, H. (2020). Hypergraph
#' random walks, Laplacians, and clustering. \emph{CIKM 2020}, 495-504.
#' \doi{10.1145/3340531.3412034}
#'
#' Chitra, U., & Raphael, B. J. (2019). Random walks on hypergraphs with
#' edge-dependent vertex weights. \emph{ICML 2019}.
#'
#' von Luxburg, U. (2007). A tutorial on spectral clustering.
#' \emph{Statistics and Computing}, 17(4), 395-416.
#' \doi{10.1007/s11222-007-9033-z}
#'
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
                       max_iter = 500L, tol = 1e-6, parallel = FALSE,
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
  fit_engine <- \() {
    if (.thg_is_sparse(hg) && algorithm == "symnmf") {
      .thg_sparse_symnmf(hg, k = k, type = type, edge_weights = edge_weights,
                         nstart = nstart, seed = seed, max_iter = max_iter,
                         tol = tol, parallel = parallel, n_cores = n_cores)
    } else if (.thg_is_sparse(hg)) {
      .thg_sparse_cluster(hg, k = k, type = type, edge_weights = edge_weights,
                          nstart = nstart, seed = seed)
    } else {
      .hg_cluster_fit(hg, k = k, type = type, edge_weights = edge_weights,
                      algorithm = algorithm, seed = seed, nstart = nstart,
                      max_iter = max_iter, tol = tol, parallel = parallel,
                      n_cores = n_cores)
    }
  }
  fit <- if (identical(what, "eigenvalues")) {
    # only the spectrum is returned, so a tie at k, which leaves the
    # partition unidentified, does not concern this call
    withCallingHandlers(fit_engine(), hypergraphs_tied_spectrum = \(w) {
      invokeRestart("muffleWarning")
    })
  } else {
    fit_engine()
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

#' Characteristic words (keywords) per cluster
#'
#' For a clustered hypergraph, ranks each cluster's hyperedges -- on a
#' `nodes = "doc"` [text_hypergraph()], its words -- by one of four scores
#' computed from the hypergraph, or by a score table supplied from another
#' fit. This is the topic-description step that turns a partition from
#' [hg_cluster()] into named topics.
#'
#' * `"mass"` (default): the summed incidence weight a cluster's documents
#'   place on the word (tf-idf mass under `weight = "tfidf"`, counts under
#'   `weight = "n"`). Works on any hypergraph.
#' * `"frequency"`: the raw token count of the word in the cluster's
#'   documents, whatever the incidence weighting.
#' * `"ctfidf"`: class-based tf-idf (Grootendorst 2022), the topic
#'   representation BERTopic uses: the cluster's L1-normalised term
#'   frequency times `log(A / f_w + 1)`, where `f_w` is the word's corpus
#'   count and `A` the average token count per cluster (truncated to an
#'   integer, as in the reference implementation).
#' * `"centrality"`: the word's centrality within the cluster's own word
#'   hypergraph (words as nodes, the cluster's documents as hyperedges,
#'   incidence = the stored weights), from [hg_centrality()] with
#'   the measure named in `centrality`.
#'
#' `"frequency"`, `"ctfidf"` and `"centrality"` need the token-level layer
#' of a bag-of-words document hypergraph (`construction = "bag"`,
#' `nodes = "doc"`); other hypergraphs raise `hypergraphs_bad_input`.
#'
#' **Sentence scope.** When `hg` is a `text_hypergraph(construction =
#' "sentence")` of the documents, `clusters` still names documents, and the
#' scores are computed over the cluster's *sentences*: two words are then
#' related by sharing a sentence rather than a document. `"mass"` and
#' `"frequency"` sum the in-sentence counts; `"centrality"` is the word's
#' centrality among the cluster's sentence hyperedges.
#'
#' **External scores.** `scores` takes a data.frame with columns `node`,
#' `word` and one numeric column (for instance word weights from a model
#' fitted elsewhere). Its values are summed per cluster
#' and reported as their own block, labelled by the numeric column's name.
#'
#' @param hg The hypergraph the clustering was computed on, or the
#'   sentence hypergraph of the same documents (see Sentence scope).
#' @param clusters The tidy table returned by [hg_cluster()] (columns
#'   `node`, `cluster`), a named vector of cluster labels, or the name of a
#'   column of the hypergraph's document table, so a group variable of the
#'   corpus such as `"period"` gives its words directly.
#' @param n Keywords per cluster (default `10`); `Inf` returns all.
#' @param type Which score ranks the words: any of `"mass"`,
#'   `"frequency"`, `"ctfidf"`, `"centrality"`. Several at once give one
#'   block of rows per score. Default `"mass"`, or none when only
#'   `scores` is wanted.
#' @param sort_by `"score"` (default) ranks a cluster's words by the
#'   selected score, the heavy vocabulary; `"share"` ranks them by the
#'   fraction of the word's total score that falls in the cluster, the
#'   distinctive vocabulary. Ties are broken by the other column, then
#'   alphabetically.
#' @param min_docs Keep only words that occur in at least this many of the
#'   cluster's documents (default `1`). The support floor that stops
#'   `sort_by = "share"` from surfacing words a cluster owns because they
#'   occur once.
#' @param centrality For `type = "centrality"`, the [hg_centrality()]
#'   measure: `"pagerank"` (default; it reads the incidence weights and does
#'   not tie on words present in every document, as the clique measure
#'   does), `"clique"`, `"Z"` or `"H"`. `"Z"` and `"H"` need every
#'   document-level word hypergraph to be uniform and otherwise raise
#'   `hypergraphs_nonuniform_hypergraph`.
#' @param scores An external score table (columns `node`, `word` and one
#'   numeric column of finite values), summed per cluster and added as its
#'   own block. Several rows for one document and word add their scores but
#'   count as one document in `n_docs`.
#' @param collapse If `TRUE`, return one row per type and cluster with the
#'   words joined into a single comma-separated string -- a display table,
#'   not tidy data. Default `FALSE`.
#' @param x For `plot()` and `print()`: a table returned by `hg_keywords()`.
#' @param value For `plot()`: which column the bars show, `"score"`
#'   (default) or `"share"`; match it to `sort_by`.
#' @param label For `plot()`: print each bar's value at its end
#'   (default `TRUE`).
#' @param ncol For `plot()`: panels per row; default one column per score
#'   type, so clusters run down and types across. With a single type and
#'   many clusters, pass e.g. `ncol = 4`.
#' @param ... Unused; for S3 consistency.
#' @return A base `data.frame` of class `hypergraphs_keywords`, one row per
#'   type-cluster-keyword triple, columns `type`, `cluster`, `size` (the
#'   cluster's documents), `rank`, `word`, `score` (the selected score),
#'   `share` (`score` divided by the word's summed score over all
#'   clusters) and `n_docs` (the cluster's documents containing the word),
#'   ranked by `sort_by` within type and cluster; only words with a
#'   positive score and at least `min_docs` documents appear, so a cluster
#'   with no such word has no rows (and no row in the collapsed view), and
#'   a table in which no cluster has one has zero rows and the same
#'   columns. With
#'   `collapse = TRUE`: one row per type and cluster, columns `type`,
#'   `cluster`, `size` and `words`. The print method shows the collapsed
#'   view, truncated to the console width; the returned table itself is
#'   the long form. Raises `hypergraphs_bad_input` for unknown node names, a `type` that
#'   needs the token layer on a hypergraph without one, a malformed
#'   `scores` table, a bag-of-words `text_hypergraph(nodes = "word")`,
#'   whose hyperedges are documents rather than words, or a
#'   `text_hypergraph(construction = "knn")`, whose hyperedges are document
#'   neighbourhoods.
#'
#'   `plot()` returns a ggplot: one panel per cluster (rows) and score type
#'   (columns), each with its own word axis, horizontal bars of `value` per
#'   word, Okabe-Ito fill by type. It needs the long form and raises
#'   `hypergraphs_bad_input` on a collapsed table.
#' @references
#' Grootendorst, M. (2022). BERTopic: Neural topic modeling with a
#' class-based TF-IDF procedure. arXiv:2203.05794.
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
  stopifnot(
    "`min_docs` must be a single number >= 1" =
      length(min_docs) == 1L && is.numeric(min_docs) && min_docs >= 1,
    "`collapse` must be TRUE or FALSE" =
      isTRUE(collapse) || isFALSE(collapse)
  )
  assignment <- .thg_resolve_labels(hg, clusters, arg = "clusters")
  stopifnot(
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
    cat(sprintf("%d rows in the returned long table (rank, score, share, n_docs)\n",
                nrow(x)))
  }
  invisible(x)
}

#' @rdname hg_keywords
#' @export
plot.hypergraphs_keywords <- function(x, value = c("score", "share"),
                                 label = TRUE, ncol = NULL, ...) {
  value <- match.arg(value)
  stopifnot("`ncol` must be NULL or a single positive number" =
              is.null(ncol) || (length(ncol) == 1L && is.numeric(ncol) &&
                                  ncol >= 1))
  if (!all(c("type", "cluster", "rank", "word", "score", "share") %in%
           names(x))) {
    stop(errorCondition(
      "plot() needs the long form of hg_keywords() (collapse = FALSE)",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  stopifnot("`label` must be TRUE or FALSE" = isTRUE(label) || isFALSE(label))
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
                     "neighbourhoods, not words; build it with ",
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
#' Builds the topic-by-topic network of a document hypergraph, one node per
#' topic and one undirected weighted edge per pair of related topics. The
#' topics come either from a partition of the documents or from a
#' mixed-membership topic model.
#'
#' For a partition (`clusters`), the network is the co-occurrence network of
#' the bibliometric kind: the strength between two topics is the sum, over
#' all words, of the product of the number of documents in each topic that
#' contain the word (full counting, the aggregation bibnets uses for keyword
#' co-occurrence).
#'
#' For a topic model fitted by [hg_topics()] (`topics`), two topics are
#' related when the same documents draw on both. Without `threshold`, the
#' weight is the correlation of the two topics' shares over the documents,
#' and the pairs with a correlation above `cutoff` are kept, the "simple"
#' topic correlation of `stm::topicCorr()` (Roberts et al. 2019). With
#' `threshold`, a topic counts as present in a document when its share is at
#' least `threshold`, and the weight of a pair is the number of documents in
#' which both are present (Abuhay et al. 2017; Cassi et al. 2017).
#'
#' A count network, from a partition or from a thresholded topic model, can
#' be normalised by the similarity measures of bibnets' `normalize()`, with
#' each topic's total on the diagonal (its documents with the word, or its
#' documents with the topic present). With `D_i` the diagonal entry of topic
#' i and `A_ij` the raw count: `"association"` is `A_ij / (D_i D_j)`,
#' `"cosine"` is `A_ij / sqrt(D_i D_j)`, `"jaccard"` is
#' `A_ij / (D_i + D_j - A_ij)`, `"inclusion"` is `A_ij / min(D_i, D_j)` and
#' `"equivalence"` is `A_ij^2 / (D_i D_j)` (van Eck & Waltman 2009).
#'
#' The pairwise network of topics is the projection of the topic
#' combinations that [hypergraph_membership()] builds from the same topic model,
#' in which every document binds all the topics it contains at once.
#'
#' @param hg The document hypergraph the topics were computed on.
#' @param clusters A partition: the tidy table returned by [hg_cluster()]
#'   (columns `node`, `cluster`), a named vector of cluster labels, or the
#'   name of a column of the hypergraph's document table.
#' @param topics A mixed-membership topic model of `hg` fitted by
#'   [hg_topics()]. Give `clusters` or `topics`.
#' @param threshold Topic model only: the share at which a topic counts as
#'   present in a document, one number in (0, 1]. `NULL` (default) relates
#'   topics by the correlation of their shares instead.
#' @param cutoff Topic model without `threshold` only: the correlation a pair
#'   must exceed to be kept (default `0.01`, as in `stm::topicCorr()`).
#' @param similarity `"none"` (default, the raw count), `"association"`,
#'   `"cosine"`, `"jaccard"`, `"inclusion"` or `"equivalence"`. Count
#'   networks only.
#' @param what `"edges"` (default) for the edge list, `"network"` for a
#'   `cograph_network` built from it with [cograph::as_cograph()], whose
#'   node table carries each topic's `size`.
#' @return For `what = "edges"`: a base `data.frame`, one row per pair of
#'   topics with a positive weight, columns `source`, `target`, `weight`,
#'   pairs in the topics' natural order. For `what = "network"`: a
#'   `cograph_network` with one node per topic (`label`, `name`, `size`),
#'   a topic without any edge included, and one undirected weighted edge per
#'   pair; `size` is the number of
#'   documents of a cluster, the documents in which a topic is present, or
#'   (without `threshold`) a topic's expected number of documents. Raises
#'   `hypergraphs_bad_input` for unknown node names, for neither or both of
#'   `clusters` and `topics`, for a topic model not fitted on `hg`, for an
#'   invalid `threshold` or `cutoff`, and for a similarity measure on a
#'   correlation network. A topic whose share is the same in every
#'   document has no correlation with any other: it is kept without edges,
#'   with a `hypergraphs_constant_topics` warning.
#' @references
#' van Eck, N. J., & Waltman, L. (2009). How to normalize cooccurrence
#' data? An analysis of some well-known similarity measures. *Journal of
#' the American Society for Information Science and Technology*, 60(8),
#' 1635--1651.
#'
#' Roberts, M. E., Stewart, B. M., & Tingley, D. (2019). stm: An R package
#' for structural topic models. \emph{Journal of Statistical Software},
#' 91(2), 1-40. \doi{10.18637/jss.v091.i02}
#'
#' Abuhay, T. M., Kovalchuk, S. V., Bochenina, K., Kampis, G.,
#' Krzhizhanovskaya, V. V., & Lees, M. H. (2017). Analysis of computational
#' science papers from ICCS 2001-2016 using topic modeling and graph theory.
#' \emph{Procedia Computer Science}, 108, 7-17.
#' \doi{10.1016/j.procs.2017.05.183}
#'
#' Cassi, L., Lahatte, A., Rafols, I., Sautier, P., & de Turckheim, E.
#' (2017). Improving fitness: Mapping research priorities against societal
#' needs on obesity. \emph{Journal of Informetrics}, 11(4), 1095-1113.
#' \doi{10.1016/j.joi.2017.09.010}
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
#' model <- hg_topics(corpus_hg, k = 2, nstart = 2)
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
  stopifnot(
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
      .thg_bad_input(paste0("`similarity` normalises counts; give ",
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
#' Semi-supervised classification of hypergraph nodes by the regularization
#' framework of Zhou et al. (2007): given labels for a subset of nodes, the
#' scores `F = (1 - xi) * (I - xi * S)^{-1} Y` spread the labels over the
#' hypergraph, where `S = I - L` is the normalized similarity operator of
#' the chosen Laplacian and `Y` is the label indicator matrix. Each node is
#' assigned the class with the highest score. With documents as hyperedges
#' over words, or words as hyperedges over documents, it classifies
#' unlabeled nodes from a few labeled ones.
#'
#' The result is one row per node with its given and predicted label.
#' @param hg A [text_hypergraph()] (or any hypergraphs `net_hg`).
#' @param labels The known labels: a named character vector (names are
#'   node identifiers -- documents under `nodes = "doc"` -- values their
#'   class labels), a tidy data.frame with a `node` column and a
#'   `label`, `cluster` or `predicted` column, or the name of a column of
#'   the hypergraph's document table, which a [text_hypergraph()] fills
#'   with the input's other columns (`labels = "period"`).
#' @param holdout `NULL` (default) uses every given label and returns the
#'   predictions. A share in `(0, 1)` hides that share of the labels, drawn
#'   within each class, predicts them from the rest, and returns an
#'   [hg_classification][hg_get.hg_classification] that prints the held-out
#'   accuracy and balanced accuracy.
#' @param seed Seed of the held-out draw (default `1`); the caller's
#'   random-number stream is restored.
#' @param xi Numeric in `(0, 1)`. Spreading coefficient (default `0.99`);
#'   larger values weight the hypergraph structure more relative to the
#'   initial labels.
#' @param type,edge_weights Passed to [hg_laplacian()].
#' @param normalization Decision rule for turning spread scores into
#'   predictions: `"none"` (default, the raw Zhou 2007 argmax) or
#'   `"class_mass"` (class-mass normalization, Zhu et al. 2003). Use
#'   `"class_mass"` when the labeled seeds are class-imbalanced -- the raw
#'   rule can collapse every prediction onto the majority class.
#' @return A base `data.frame`, one row per node, with columns `node`,
#'   `label` (the given label or `NA`), `predicted`, `score`, and `margin`.
#'   With `holdout`, an `hg_classification`: the same table with `label`
#'   holding the true label, `split` (`"train"` or `"test"`) and `correct`
#'   for the held-out documents; read its evaluation with [hg_get()]
#'   (`what = "accuracy"`, `"classes"`, `"confusion"`).
#' @references
#' Zhou, D., Huang, J., & Scholkopf, B. (2007). Learning with hypergraphs:
#' Clustering, classification, and embedding. \emph{NeurIPS 19}.
#' \doi{10.7551/mitpress/7503.003.0205}
#'
#' Zhu, X., Ghahramani, Z., & Lafferty, J. (2003). Semi-supervised learning
#' using Gaussian fields and harmonic functions. \emph{ICML 20}.
#'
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
                        edge_weights = NULL, holdout = NULL, seed = 1L) {
  .thg_check_hg(hg)
  type <- match.arg(type)
  normalization <- match.arg(normalization)
  labels <- .thg_resolve_labels(hg, labels)
  split <- if (!is.null(holdout)) .thg_holdout_split(labels, holdout, seed)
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
