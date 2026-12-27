# Hypergraph PageRank with edge-dependent vertex weights (Chitra & Raphael
# 2019), as a tidy verb with personalization and sparse support. The dense
# EDVW transition matrix is built here (verified at machine precision against
# the stationary distribution of the random-walk Laplacian in
# hypergraph_laplacian.R, itself HyperNetX-parity-tested) and against
# .hg_centrality_fit(type = "pagerank"); PageRank adds damping and
# personalization on top.

# EDVW transition matrix: from vertex v, pick an incident hyperedge e with
# probability proportional to omega(e), then land on w in e with
# probability proportional to the incidence weight gamma_e(w). Row-
# stochastic by construction, except for a vertex in no hyperedge, whose
# row is zero and which `dangling` flags (hg_pagerank() sends its mass to
# the teleport distribution).
.thg_transition <- function(hg, edge_weights = NULL) {
  incidence <- hg$incidence
  # Package-wide default (.hl_build, .hl_rw_transition): explicit weights
  # (one positive number recycles), else a window hypergraph's window
  # counts, else the Hayashi et al. (2020) heuristic, the HyperNetX default:
  # population SD of the edge's non-zero vertex weights, plus one (unit
  # weights on a binary incidence).
  edge_weights <- .hl_check_edge_weights(edge_weights, ncol(incidence)) %||%
    hg$window_counts %||% .hl_default_edge_weights(incidence)
  # Empty hyperedges (allowed by the random generators) can never be picked
  # by the walk: leave them out rather than divide by their zero size.
  keep <- .hl_nonempty(incidence)
  incidence <- incidence[, keep, drop = FALSE]
  membership <- (incidence > 0) * 1
  w_keep <- edge_weights[keep]
  delta <- colSums(incidence)
  vertex_degree <- as.numeric(membership %*% w_keep)
  dangling <- !(vertex_degree > 0)
  # a dangling vertex has an all-zero membership row; dividing it by 1
  # keeps its transition row zero
  vertex_degree[dangling] <- 1
  transition <- (membership %*% (t(incidence) * (w_keep / delta))) /
    vertex_degree
  dimnames(transition) <- list(rownames(hg$incidence), rownames(hg$incidence))
  list(transition = transition, edge_weights = edge_weights,
       dangling = dangling)
}

#' Hypergraph PageRank with edge-dependent vertex weights
#'
#' Computes PageRank scores for the vertices of a weighted hypergraph
#' using a random walk with edge-dependent vertex weights.
#'
#' At each step of the random walk, an incident hyperedge is selected
#' with probability proportional to its hyperedge weight. A member
#' vertex is then selected with probability proportional to its
#' incidence weight within that hyperedge. These incidence weights
#' may vary across hyperedges; for example, they may represent the
#' tf-idf weights of words in individual documents.
#'
#' With probability `damping`, the walker follows the hypergraph random
#' walk. With probability `1 - damping`, it moves directly to a vertex
#' sampled from the teleportation distribution, which may be uniform
#' or personalized. PageRank scores are given by the stationary
#' distribution of the resulting process.
#'
#' With edge-independent vertex weights, the hypergraph random walk
#' is equivalent to a random walk on a weighted clique-expansion
#' graph. Edge-dependent weights are therefore necessary, but not
#' sufficient, for the walk to capture information beyond that
#' represented by the clique expansion. The edge-independent case
#' has been tested against the corresponding graph stationary
#' distribution.
#'
#' With `damping = 1` and the default `edge_weights`, the result is
#' the stationary distribution of the edge-dependent vertex-weighted
#' random walk used by [hg_cluster()]. This equivalence has been
#' verified against [hg_laplacian()] to a tolerance of `1e-12`.
#' With uniform teleportation, the PageRank scores agree with those
#' returned by `hg_centrality(type = "pagerank")`.
#'
#' @param hg A `net_hg` hypergraph, such as one created by
#'   [text_hypergraph()] or [knn_hypergraph()]. The hypergraph must
#'   be connected when `damping = 1`. An isolated vertex, for example
#'   one retained through `nodes =` or filtering, redistributes its
#'   probability mass according to the teleportation distribution
#'   at every step and receives mass only through teleportation,
#'   as in `hg_centrality(type = "pagerank")`.
#' @param damping Probability of following the hypergraph random walk.
#'   A single number in `(0, 1]`, defaulting to `0.85`. The teleportation
#'   probability is `1 - damping`. Setting `damping = 1` gives the
#'   stationary distribution of the undamped random walk, which is
#'   unique only for a connected hypergraph.
#' @param personalized An optional specification of the teleportation
#'   distribution. A character vector of vertex names specifies
#'   uniform teleportation over the distinct vertices listed. A named
#'   numeric vector specifies finite, non-negative teleportation
#'   weights for some or all vertices, with each vertex name occurring
#'   at most once. Vertices not specified have zero teleportation
#'   probability. If `NULL` (the default), teleportation is uniform
#'   over all vertices.
#' @param edge_weights Positive numeric hyperedge weights, supplied
#'   either as one value per hyperedge or as a single value recycled
#'   across all hyperedges. If `NULL` (the default), window counts
#'   are used for window hypergraphs when available. Otherwise,
#'   the weight of each hyperedge is one plus the population standard
#'   deviation of its nonzero incidence weights, as in the Laplacian
#'   methods. This gives unit hyperedge weights for binary incidence
#'   matrices.
#' @param sort_by If `NULL` (the default), results are returned in
#'   vertex order. If `"pagerank"`, results are sorted by decreasing
#'   PageRank score, with ties broken by vertex name.
#' @param n Maximum number of rows to return after sorting. A single
#'   whole number of at least 1, or `Inf` (the default) to return
#'   all rows.
#' @param max_iter,tol Maximum number of power iterations and
#'   convergence tolerance in the L1 norm, respectively. `max_iter`
#'   must be a whole number of at least 1, and `tol` must be positive.
#'
#' @return A base `data.frame` with columns `node` and `pagerank`
#'   and one row per vertex, subject to `n`. PageRank scores are
#'   non-negative and sum to 1 across all vertices.
#'
#' @section Conditions:
#'   An error of class `hypergraphs_bad_input` is raised for invalid
#'   inputs, including non-finite teleportation weights, duplicated
#'   names in a named `personalized` vector, and unknown vertex names.
#'
#'   An error of class `hypergraphs_hypergraph_disconnected` is raised
#'   if `damping = 1` is used with a disconnected hypergraph.
#'
#'   If convergence to the specified tolerance is not achieved within
#'   `max_iter` iterations, a warning of class `hypergraphs_no_converge`
#'   is issued and the PageRank scores from the last iteration are
#'   returned.
#'
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots",
#'   cooking_2 = "this soup recipe needs salt on a cold night",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars all night"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"),
#'    weight = "tfidf")
#' hg_pagerank(hg, sort_by = "pagerank")
#' hg_pagerank(hg, personalized = c(cooking_1 = 1), sort_by = "pagerank")
#' @export
hg_pagerank <- function(hg, damping = 0.85, personalized = NULL,
                        edge_weights = NULL, sort_by = NULL, n = Inf,
                        max_iter = 1000L, tol = 1e-12) {
  .thg_check_hg(hg)
  damping <- .ho_check_number(damping, "damping", min = 0, max = 1)
  if (!(damping > 0)) .ho_input_error("`damping` must be in (0, 1]")
  n <- .ho_check_count(n, "n", allow_inf = TRUE)
  max_iter <- .ho_check_count(max_iter, "max_iter")
  tol <- .hg_check_tol(tol)
  # Undamped, the walk's stationary distribution is unique only on a
  # connected hypergraph; on a disconnected one the answer would depend on
  # where the iteration started.
  if (damping >= 1 && !.hl_connected(hg)) {
    stop(errorCondition(
      paste0("`damping = 1` needs a connected hypergraph: the walk has no ",
             "unique stationary distribution. Use `damping < 1` or analyze ",
             "components separately."),
      class = "hypergraphs_hypergraph_disconnected", call = NULL
    ))
  }

  if (.thg_is_sparse(hg)) {
    ops <- .thg_walk_operators(hg, edge_weights = edge_weights,
                               dangling = TRUE)
    walk_step <- ops$left
    dangling <- ops$dangling
  } else {
    walk <- .thg_transition(hg, edge_weights = edge_weights)
    walk_step <- function(v) as.numeric(v %*% walk$transition)
    dangling <- walk$dangling
  }
  ids <- rownames(hg$incidence)
  teleport <- .thg_teleport(personalized, ids)
  # A vertex in no hyperedge has nowhere to walk: its mass follows the
  # teleport distribution at every step (the standard dangling-node
  # correction), so the iterate stays a probability vector.
  step <- function(v) walk_step(v) + sum(v[dangling]) * teleport

  rank <- teleport
  converged <- FALSE
  iter <- 0L
  # power iteration: each step depends on the previous iterate, so the loop
  # cannot be vectorized away; bounded by max_iter with convergence surfaced
  while (iter < max_iter) {
    iter <- iter + 1L
    updated <- damping * step(rank) + (1 - damping) * teleport
    if (sum(abs(updated - rank)) < tol) {
      rank <- updated
      converged <- TRUE
      break
    }
    rank <- updated
  }
  if (!converged) {
    warning(warningCondition(
      sprintf("PageRank did not converge in %d iterations (returning the last iterate)",
              as.integer(max_iter)),
      class = "hypergraphs_no_converge"
    ))
  }

  out <- data.frame(node = ids, pagerank = rank / sum(rank),
                    row.names = NULL)
  if (!is.null(sort_by)) {
    sort_by <- match.arg(sort_by, choices = "pagerank")
    out <- out[.ho_order(-out$pagerank, out$node), , drop = FALSE]
    rownames(out) <- NULL
  }
  if (is.finite(n) && n < nrow(out)) {
    out <- out[seq_len(n), , drop = FALSE]
  }
  out
}

# Teleport distribution of hg_pagerank() over the vertex ids. NULL is
# uniform; a character vector is a set of vertices (uniform over them); a
# named numeric vector gives finite non-negative weights, one per vertex.
# Weights are divided by their maximum before summing, so finite weights
# near the double limit cannot overflow the normalizing sum.
.thg_teleport <- function(personalized, ids) {
  if (is.null(personalized)) return(rep(1 / length(ids), length(ids)))
  if (is.character(personalized)) {
    given <- .ho_check_ids(unique(personalized), "personalized")
    personalized <- stats::setNames(rep(1, length(given)), given)
  }
  if (!is.numeric(personalized) || is.factor(personalized) ||
      is.null(names(personalized)) || anyNA(personalized) ||
      any(!is.finite(personalized)) || any(personalized < 0) ||
      !any(personalized > 0)) {
    .ho_input_error(paste0(
      "`personalized` must be a named vector of finite non-negative ",
      "weights with a positive sum, over vertex names of `hg`"
    ))
  }
  given <- .ho_check_ids(names(personalized), "personalized")
  unknown <- setdiff(given, ids)
  if (length(unknown)) {
    .ho_input_error(sprintf(
      "`personalized` names vertices not in `hg`: %s",
      paste(utils::head(unknown, 5L), collapse = ", ")
    ))
  }
  teleport <- rep(0, length(ids))
  teleport[match(given, ids)] <- personalized / max(personalized)
  teleport / sum(teleport)
}
