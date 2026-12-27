# Degree assortativity of a hypergraph (ROADMAP Phase 2, item 3).
#   hg_assortativity()      Chodrow (2020), Sec. 4.2: the correlation of the
#                           degrees of two nodes chosen from each hyperedge by
#                           a choice function (uniform / top-2 / top-bottom)
#   hg_degree_correlation() Lotito et al. (2023): the Pearson correlation of
#                           the order-specific hyperdegree sequences
# Oracles (local_testing_and_equivalence/test-oracle-assortativity.R):
# XGI 0.10.2 degree_assortativity (exact top-2; exact uniform on uniform
# hypergraphs; its Monte Carlo sampler for uniform on non-uniform ones),
# igraph::assortativity_degree on a simple graph, an independent Python
# implementation of Chodrow's top-bottom definition, and hypergraphx 1.8.0
# degree_correlation.

# (node index, edge index) of every membership, dense or sparse.
.hg_membership_pairs <- function(membership) {
  if (methods::is(membership, "sparseMatrix")) {
    triplet <- Matrix::summary(methods::as(membership, "CsparseMatrix"))
    pairs <- data.frame(node = triplet$i, edge = triplet$j)
  } else {
    idx <- which(membership > 0, arr.ind = TRUE)
    pairs <- data.frame(node = idx[, 1L], edge = idx[, 2L])
  }
  pairs[.ho_order(pairs$edge, pairs$node), , drop = FALSE]
}

# Correlation of a pair distribution given its moments; NA when a marginal
# has zero variance (the coefficient is undefined, not 0). The callers pass
# standardised scores (.hg_standardise_scores()), so the threshold is
# relative to the spread of the scores, not to their raw magnitude.
.hg_moment_correlation <- function(mean_1, mean_2, second_1, second_2, cross) {
  var_1 <- second_1 - mean_1^2
  var_2 <- second_2 - mean_2^2
  scale <- max(abs(c(second_1, second_2)), 1)
  if (var_1 <= sqrt(.Machine$double.eps) * scale ||
      var_2 <= sqrt(.Machine$double.eps) * scale) {
    return(NA_real_)
  }
  (cross - mean_1 * mean_2) / sqrt(var_1 * var_2)
}

# Node scores centred on the mean over the nodes that enter (members of a
# hyperedge of size >= 2) and divided by their largest absolute deviation.
# A correlation is invariant to x -> (x - c) / s, so this changes no
# coefficient, but it keeps the moment formulas free of cancellation: on
# raw hyperdegrees of 10^4 that differ by 1, second moment minus squared
# mean is lost below the degeneracy threshold. A constant score stays all
# zero, so its coefficient stays NA.
.hg_standardise_scores <- function(x, members) {
  used <- unique(unlist(members, use.names = FALSE))
  centred <- x - mean(x[used])
  spread <- max(abs(centred[used]))
  if (spread > 0) centred / spread else centred
}

# One assortativity coefficient for one choice function. `x` is the per-node
# score (degree or degree rank); `members` a list of node-index vectors, one
# per hyperedge of size >= 2. Every hyperedge carries equal weight, as in
# Chodrow's averages over edges.
.hg_assort_one <- function(x, members, type) {
  if (identical(type, "uniform")) {
    # Uniform unordered pair per edge, both orders equally likely: per-edge
    # moments in closed form, E[XY] = (S1^2 - S2) / (m (m - 1)).
    m <- lengths(members)
    s1 <- vapply(members, \(v) sum(x[v]), numeric(1))
    s2 <- vapply(members, \(v) sum(x[v]^2), numeric(1))
    first <- mean(s1 / m)
    second <- mean(s2 / m)
    cross <- mean((s1^2 - s2) / (m * (m - 1)))
    return(.hg_moment_correlation(first, first, second, second, cross))
  }
  if (identical(type, "top_2")) {
    # The two largest scores of each edge, as an unordered pair.
    top <- vapply(members, \(v) .ho_sort(x[v], decreasing = TRUE)[seq_len(2L)],
                  numeric(2))
    a <- top[1L, ]
    b <- top[2L, ]
    first <- mean((a + b) / 2)
    second <- mean((a^2 + b^2) / 2)
    return(.hg_moment_correlation(first, first, second, second, mean(a * b)))
  }
  # top_bottom: the ordered pair (largest, smallest) score of each edge.
  high <- vapply(members, \(v) max(x[v]), numeric(1))
  low <- vapply(members, \(v) min(x[v]), numeric(1))
  .hg_moment_correlation(mean(high), mean(low), mean(high^2), mean(low^2),
                         mean(high * low))
}

#' Degree assortativity of a hypergraph
#'
#' Measure the tendency of nodes with similar hyperdegrees to belong to
#' the same hyperedges. The coefficient is calculated as the correlation
#' between the scores of two nodes selected from each hyperedge containing
#' at least two members. All eligible hyperedges receive equal weight.
#'
#' Three methods of selecting node pairs are available:
#'
#' * `"uniform"`: Select two distinct members uniformly at random.
#'   The coefficient is computed exactly by taking the expectation over
#'   all possible pairs. Pairs are unordered, with both orders receiving
#'   equal weight.
#' * `"top_2"`: Select the two members with the highest hyperdegrees.
#'   Pairs are unordered.
#' * `"top_bottom"`: Select the members with the highest and lowest
#'   hyperdegrees, in that order. Measures whether the least-connected
#'   members of hyperedges tend to be better connected when the
#'   most-connected members are better connected.
#'
#' @details
#' The hyperdegree of a node is the number of hyperedges containing it.
#' With `scale = "rank"` (default), node scores are their hyperdegree
#' ranks among all nodes, with ties assigned average ranks. This gives
#' a generalized Spearman correlation coefficient. With `scale = "degree"`,
#' node scores are their raw hyperdegrees, giving a Pearson correlation
#' coefficient.
#'
#' For ordinary graphs, where every hyperedge contains exactly two nodes,
#' all three methods select the same two members. With `type = "uniform"`
#' and `scale = "degree"`, the result is Newman's degree assortativity
#' coefficient, as verified against `igraph::assortativity_degree()`.
#'
#' The calculation differs from the exact
#' `degree_assortativity()` implementation in XGI 0.10.2 in three respects:
#'
#' * For `"uniform"`, each hyperedge receives equal weight rather than
#'   being weighted by its number of ordered member pairs,
#'   \eqn{m(m-1)}, where \eqn{m} is the hyperedge size. The exact
#'   calculations therefore agree only for uniform hypergraphs.
#'   The XGI Monte Carlo implementation (`exact = FALSE`) gives equal
#'   weight to hyperedges and agrees within sampling error.
#' * For `"top_bottom"`, pairs retain the order from highest to lowest
#'   hyperdegree, whereas XGI includes both orders for its `"top-bottom"`
#'   method.
#' * Undefined coefficients are returned as `NA` rather than 0.
#'
#' These differences have been verified by testing. The `"top_2"` method
#' agrees exactly with XGI when the coefficient is defined.
#'
#' The coefficient is undefined and returned as `NA` when either
#' selected score has zero variance across hyperedges, as occurs in
#' regular hypergraphs.
#'
#' Under random mixing, `"uniform"` has an expected value close to zero.
#' In contrast, `"top_2"` and `"top_bottom"` have positive expected
#' values because they correlate order statistics (the two highest scores,
#' or the highest and lowest scores), which are correlated even when
#' members are selected at random. Interpret these two coefficients
#' relative to those obtained from degree-matched random hypergraphs.
#'
#' @param hg A `net_hg` object with a dense or sparse incidence matrix.
#' @param type Character vector containing one or more of `"uniform"`
#'   (default), `"top_2"` and `"top_bottom"`.
#' @param scale Character string specifying the node scores: `"rank"`
#'   (default) for generalized Spearman correlation or `"degree"` for
#'   Pearson correlation of raw hyperdegrees.
#'
#' @return A `data.frame` with one row per requested `type` and columns
#'   `type`, `scale`, `assortativity` (a coefficient between -1 and 1,
#'   or `NA` if undefined) and `n_edges` (the number of hyperedges
#'   containing at least two members used in the calculation).
#'
#' @section Conditions:
#' Raises `hypergraphs_bad_input` if `hg` is not a `net_hg` object or
#' contains no hyperedges with at least two members.
#'
#' @seealso [hg_degree_correlation()], [hg_transitivity()].
#'
#' @examples
#' groups <- data.frame(
#'   member = c("a", "b", "c", "a", "d", "b", "d", "e", "c", "d", "e", "f"),
#'   group  = c("g1", "g1", "g1", "g2", "g2", "g3", "g3", "g3",
#'              "g4", "g4", "g4", "g4")
#' )
#' hg <- hypergraph_membership(groups, node = "member", hyperedge = "group")
#' hg_assortativity(hg, type = c("uniform", "top_2", "top_bottom"))
#' @export
hg_assortativity <- function(hg, type = "uniform",
                             scale = c("rank", "degree")) {
  .thg_check_hg(hg)
  type <- unique(match.arg(type, choices = c("uniform", "top_2",
                                             "top_bottom"),
                           several.ok = TRUE))
  scale <- match.arg(scale)
  membership <- .hg_membership(hg)
  degree <- as.numeric(Matrix::rowSums(membership))
  pairs <- .hg_membership_pairs(membership)
  members <- split(pairs$node, factor(pairs$edge,
                                      levels = seq_len(ncol(membership))))
  members <- members[lengths(members) >= 2L]
  if (length(members) == 0L) {
    stop(errorCondition(
      paste("degree assortativity needs at least one hyperedge",
            "with two or more members"),
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  x <- if (identical(scale, "rank")) {
    rank(degree, ties.method = "average")
  } else {
    degree
  }
  x <- .hg_standardise_scores(x, members)
  data.frame(
    type = type,
    scale = scale,
    assortativity = vapply(type, \(t) .hg_assort_one(x, members, t),
                           numeric(1)),
    n_edges = length(members),
    row.names = NULL
  )
}

#' Correlation of hyperdegrees across interaction orders
#'
#' Calculate the Pearson correlation between node hyperdegrees at different
#' hyperedge sizes. For each pair of distinct hyperedge sizes \eqn{s < t}
#' present in the hypergraph, correlate the number of hyperedges of size
#' \eqn{s} containing each node with the number of hyperedges of size
#' \eqn{t} containing that node.
#'
#' For example, the sizes 2, 3 and 4 give the correlations
#' \eqn{\rho_{2,3}}, \eqn{\rho_{2,4}} and \eqn{\rho_{3,4}}. A high positive correlation
#' indicates that nodes participating frequently in interactions of one
#' size also tend to participate frequently in interactions of another size.
#'
#' @details
#' All nodes are included in every correlation. Nodes that do not belong
#' to any hyperedges of a given size are assigned a hyperdegree of zero
#' for that size. Hyperedge sizes smaller than two are excluded.
#'
#' A correlation is undefined and returned as `NA` if either of the
#' two size-specific hyperdegree vectors is constant.
#'
#' Unlike `degree_correlation()` in hypergraphx 1.8.0, which returns a
#' square matrix of dimension `max_size - 1` and includes absent
#' hyperedge sizes with `NaN` entries, this function returns only pairs
#' of hyperedge sizes present in the hypergraph. The correlations have
#' been verified against hypergraphx with a tolerance of `1e-12`.
#'
#' @param hg A `net_hg` object with a dense or sparse incidence matrix.
#'
#' @return A `data.frame` with one row per pair of distinct hyperedge
#'   sizes present in the hypergraph, where `size_1 < size_2`, and the
#'   following columns:
#'
#'   * `size_1`: The smaller hyperedge size.
#'   * `size_2`: The larger hyperedge size.
#'   * `correlation`: The Pearson correlation coefficient, or `NA`
#'     if undefined.
#'   * `n_nodes`: The number of nodes included in the calculation.
#'
#' @section Conditions:
#' Raises `hypergraphs_bad_input` if `hg` is not a `net_hg` object or
#' contains fewer than two distinct hyperedge sizes of at least two.
#'
#' @seealso [hg_assortativity()].
#'
#' @examples
#' groups <- data.frame(
#'   member = c("a", "b", "a", "c", "b", "c", "a", "d",
#'              "a", "b", "c", "a", "b", "d", "c", "d", "e"),
#'   group  = c("p1", "p1", "p2", "p2", "p3", "p3", "p4", "p4",
#'              "t1", "t1", "t1", "t2", "t2", "t2", "t3", "t3", "t3")
#' )
#' hg <- hypergraph_membership(groups, node = "member", hyperedge = "group")
#' hg_degree_correlation(hg)
#' @export
hg_degree_correlation <- function(hg) {
  .thg_check_hg(hg)
  membership <- .hg_membership(hg)
  sizes <- as.numeric(Matrix::colSums(membership))
  present <- .ho_sort(unique(sizes[sizes >= 2]))
  if (length(present) < 2L) {
    stop(errorCondition(
      paste("cross-order degree correlation needs at least two distinct",
            "hyperedge sizes >= 2"),
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  by_size <- vapply(present, \(s) {
    as.numeric(membership %*% as.numeric(sizes == s))
  }, numeric(nrow(membership)))
  size_pairs <- utils::combn(length(present), 2L)
  correlation <- vapply(seq_len(ncol(size_pairs)), \(p) {
    a <- by_size[, size_pairs[1L, p]]
    b <- by_size[, size_pairs[2L, p]]
    if (length(unique(a)) < 2L || length(unique(b)) < 2L) return(NA_real_)
    stats::cor(a, b)
  }, numeric(1))
  data.frame(
    size_1 = as.integer(present[size_pairs[1L, ]]),
    size_2 = as.integer(present[size_pairs[2L, ]]),
    correlation = correlation,
    n_nodes = nrow(membership),
    row.names = NULL
  )
}
