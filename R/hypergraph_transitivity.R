# Local clustering coefficients of a hypergraph (ROADMAP Phase 2, item 3).
# Three published families, each named after its definition:
#   projection      Watts & Strogatz (1998) on the unweighted clique expansion
#                   (Battiston et al. 2020, Sec. III.C: paths through
#                   hyperedges, triangles closed by any hyperedge)
#   extra_overlap   Zhou & Nakhleh (2011) as stated by Klimm et al. (2021)
#   two_node_*      Latapy, Magnien & Del Vecchio (2008), the two-mode
#                   clustering cc(u, v) with union / min / max denominators,
#                   averaged over the node's hypergraph neighbours; applied to
#                   hypernetworks by Gallagher & Goldberg (2013)
# Oracle: XGI 0.10.2 clustering_coefficient / local_clustering_coefficient /
# two_node_clustering_coefficient (local_testing_and_equivalence/
# test-oracle-transitivity-xgi.R). XGI returns 0 where the coefficient is
# undefined; hypergraphs returns NA (see @details).
#
# Estrada & Rodriguez-Velazquez's (2006) global C2(H) (hyper-triangles over
# 2-paths) is NOT implemented: it has no independent oracle, and the worked
# example in the paper (its Fig. 1, value 0.25 "of the 18 triples") cannot be
# reproduced from the text alone.

# Binary membership (node x hyperedge) as a numeric matrix, dense or
# dgCMatrix according to the stored incidence.
.hg_membership <- function(hg) {
  incidence <- hg$incidence
  if (.thg_is_sparse(hg)) {
    membership <- methods::as(incidence > 0, "CsparseMatrix") * 1
  } else {
    membership <- (incidence > 0) * 1
  }
  dimnames(membership) <- dimnames(incidence)
  membership
}

# Unweighted clique-expansion adjacency (zero diagonal) from a membership.
.hg_projection_adjacency <- function(membership) {
  co <- Matrix::tcrossprod(membership)
  adjacency <- (co > 0) * 1
  Matrix::diag(adjacency) <- 0
  adjacency
}

# Watts-Strogatz local clustering on the unweighted projection:
# closed 2-paths / C(k, 2); NA for k < 2.
.hg_trans_projection <- function(membership) {
  adjacency <- .hg_projection_adjacency(membership)
  k <- as.numeric(Matrix::rowSums(adjacency))
  two_step <- adjacency %*% adjacency
  closed <- as.numeric(Matrix::rowSums(two_step * adjacency)) / 2
  out <- rep(NA_real_, length(k))
  defined <- k >= 2
  out[defined] <- closed[defined] / choose(k[defined], 2)
  out
}

# Extra overlap EO(e, f) for every pair of intersecting hyperedges
# (Klimm et al. 2021, eq. for EO): with D1 = e \ f and D2 = f \ e,
#   EO = (|N(D1) & D2| + |N(D2) & D1|) / (|D1| + |D2|),  EO = 0 when e = f.
# Returned as a symmetric edge x edge matrix with zero diagonal (dense: the
# node-level sum needs every intersecting pair).
.hg_extra_overlap <- function(membership) {
  adjacency <- .hg_projection_adjacency(membership)
  n_edges <- ncol(membership)
  eo <- matrix(0, n_edges, n_edges)
  overlap <- as.matrix(Matrix::crossprod(membership))
  pairs <- which(overlap > 0 & upper.tri(overlap), arr.ind = TRUE)
  if (nrow(pairs) == 0L) return(eo)
  values <- vapply(seq_len(nrow(pairs)), \(p) {
    in_e <- as.numeric(membership[, pairs[p, 1L]]) > 0
    in_f <- as.numeric(membership[, pairs[p, 2L]]) > 0
    d1 <- in_e & !in_f
    d2 <- in_f & !in_e
    size <- sum(d1) + sum(d2)
    if (size == 0) return(0)
    reach_1 <- as.numeric(adjacency %*% d1) > 0
    reach_2 <- as.numeric(adjacency %*% d2) > 0
    (sum(reach_1 & d2) + sum(reach_2 & d1)) / size
  }, numeric(1))
  eo[pairs] <- values
  eo + t(eo)
}

# Node-level extra-overlap clustering: the mean EO over unordered pairs of
# hyperedges containing the node; 0 for hyperdegree 1, NA for hyperdegree 0.
.hg_trans_extra_overlap <- function(membership) {
  eo <- .hg_extra_overlap(membership)
  dense <- as.matrix(membership)
  k <- rowSums(dense)
  # b_i' EO b_i sums EO over ordered pairs of incident hyperedges
  pair_sum <- rowSums((dense %*% eo) * dense)
  out <- rep(NA_real_, length(k))
  out[k == 1] <- 0
  many <- k >= 2
  out[many] <- pair_sum[many] / (k[many] * (k[many] - 1))
  out
}

# Two-node clustering averaged over hypergraph neighbours:
#   cc(u, v) = |M(u) & M(v)| / denom(|M(u)|, |M(v)|), denom = union/min/max
# NA for a node with no neighbour.
.hg_trans_two_node <- function(membership, kind) {
  shared <- Matrix::tcrossprod(membership)
  neighbour <- (shared > 0) * 1
  Matrix::diag(neighbour) <- 0
  shared <- as.matrix(shared)
  neighbour <- as.matrix(neighbour)
  degree <- diag(shared)
  denom <- switch(kind,
    union = outer(degree, degree, `+`) - shared,
    min = outer(degree, degree, pmin),
    max = outer(degree, degree, pmax)
  )
  ratio <- ifelse(neighbour > 0, shared / denom, 0)
  n_neighbour <- rowSums(neighbour)
  out <- rep(NA_real_, length(degree))
  has <- n_neighbour > 0
  out[has] <- rowSums(ratio)[has] / n_neighbour[has]
  out
}

#' Local clustering coefficients of a hypergraph
#'
#' Computes one or more local clustering coefficients for each node of
#' a [net_hg][hypergraph_cliques] object.
#'
#' The available coefficients differ in how they measure clustering:
#'
#' * `"projection"`: The ordinary local clustering coefficient of the
#'   unweighted clique expansion. It is the proportion of unordered
#'   pairs of a node's neighbours that are themselves neighbours.
#'   Any hyperedge can connect a pair of neighbours, so a single
#'   hyperedge with three members is sufficient to form a triangle.
#'
#' * `"extra_overlap"`: Measures clustering between pairs of hyperedges
#'   containing a node. For an unordered pair of hyperedges \eqn{e, f},
#'   their extra overlap is defined as
#'   \deqn{EO(e, f) = \frac{|N(D_{e,f}) \cap D_{f,e}| + |N(D_{f,e}) \cap
#'   D_{e,f}|}{|D_{e,f}| + |D_{f,e}|},\qquad D_{e,f} = e \setminus f,}
#'   where \eqn{N(S)} is the union of the hypergraph neighbourhoods
#'   of the nodes in \eqn{S}. Extra overlap is the proportion of members
#'   belonging to exactly one of the two hyperedges that are connected
#'   to non-shared members of the other hyperedge through a third
#'   hyperedge. If \eqn{e = f}, extra overlap is defined as zero.
#'   For a node belonging to \eqn{k} hyperedges, the local coefficient
#'   is the mean extra overlap over all \eqn{k(k-1)/2} unordered
#'   hyperedge pairs. This coefficient reduces to the ordinary local
#'   clustering coefficient for graphs and does not count triangles
#'   contained within a single hyperedge.
#'
#' * `"two_node_union"`, `"two_node_min"` and `"two_node_max"`:
#'   Two-mode clustering coefficients based on shared hyperedge
#'   memberships. Let \eqn{M(u)} and \eqn{M(v)} be the sets of
#'   hyperedges containing nodes \eqn{u} and \eqn{v}, respectively.
#'   The pairwise coefficient is defined as
#'   \deqn{cc(u, v) = \frac{|M(u) \cap M(v)|}{|M(u) \cup M(v)|}}
#'   for `"two_node_union"`. For `"two_node_min"` and
#'   `"two_node_max"`, the denominator is replaced by
#'   \eqn{\min(|M(u)|, |M(v)|)} and \eqn{\max(|M(u)|, |M(v)|)},
#'   respectively. The local coefficient of node \eqn{u} is the
#'   mean of the pairwise coefficients over all its hypergraph
#'   neighbours \eqn{v}.
#'
#' @details
#' Undefined coefficients are returned as `NA`:
#'
#' * `"projection"` is undefined for nodes with fewer than two
#'   neighbours in the clique expansion.
#' * `"extra_overlap"` is undefined for nodes belonging to no hyperedges.
#'   For nodes belonging to exactly one hyperedge, the coefficient
#'   is zero.
#' * `"two_node_union"`, `"two_node_min"` and `"two_node_max"` are
#'   undefined for nodes without neighbours.
#'
#' XGI 0.10.2 returns zero instead of `NA` for undefined coefficients.
#' The results agree otherwise. Validation tests replace `NA` with zero
#' before comparing results with XGI.
#'
#' The global clustering coefficient \eqn{C_2(H)} is not implemented
#' because no independent reference implementation is available for
#' validation.
#'
#' Duplicate hyperedges are treated as distinct hyperedges, as in XGI.
#' They increase the hyperdegree of their members and contribute pairs
#' with zero extra overlap to `"extra_overlap"`.
#'
#' Computing `"extra_overlap"` requires a dense hyperedge-by-hyperedge
#' matrix and examines every pair of intersecting hyperedges. It is
#' therefore intended for hypergraphs with at most a few thousand
#' hyperedges. The other coefficients use sparse matrix products when
#' the incidence matrix is sparse.
#'
#' @param hg A `net_hg` object, such as one created by
#'   [hypergraph_cliques()], [hypergraph_membership()] or
#'   [text_hypergraph()]. Both dense and sparse representations
#'   are supported.
#' @param type A character vector specifying one or more coefficients:
#'   `"projection"` (default), `"extra_overlap"`, `"two_node_union"`,
#'   `"two_node_min"` or `"two_node_max"`.
#' @param what Output format. `"nodes"` (default) returns one row per
#'   node. `"summary"` returns one row per requested coefficient,
#'   containing the mean local clustering coefficient over nodes
#'   for which it is defined and the number of nodes for which it
#'   is undefined.
#' @param sort_by For `what = "nodes"`, an optional coefficient type
#'   by which to sort the rows in decreasing order. Ties are broken
#'   by node name, and `NA` values are placed last.
#' @param n Maximum number of node rows to return after sorting.
#'   A positive whole number or `Inf` (default) to return all rows.
#'
#' @return A base `data.frame` with the following columns:
#'
#' * For `what = "nodes"`, one row per node, with a `node` column
#'   and one numeric column per requested coefficient type.
#'   Coefficients range from 0 to 1, with `NA` for undefined values.
#' * For `what = "summary"`, one row per requested coefficient type,
#'   with columns `type`, `mean_local` and `n_undefined`.
#'
#' @section Conditions:
#' Raises `hypergraphs_bad_input` if `hg` is not a `net_hg` object
#' or `n` is not a valid count.
#'
#' @seealso [hg_assortativity()], [hg_measures()], [pairwise_network()].
#'
#' @examples
#' groups <- data.frame(
#'   member = c("a", "b", "c", "a", "d", "b", "d", "c", "d", "e"),
#'   group  = c("g1", "g1", "g1", "g2", "g2", "g3", "g3", "g4", "g4", "g4")
#' )
#' hg <- hypergraph_membership(groups, node = "member", hyperedge = "group")
#' hg_transitivity(hg, type = c("projection", "extra_overlap"))
#' hg_transitivity(hg, type = "two_node_union", what = "summary")
#' @export
hg_transitivity <- function(hg,
                            type = "projection",
                            what = c("nodes", "summary"),
                            sort_by = NULL, n = Inf) {
  .thg_check_hg(hg)
  type <- match.arg(type, choices = c("projection", "extra_overlap",
                                      "two_node_union", "two_node_min",
                                      "two_node_max"), several.ok = TRUE)
  type <- unique(type)
  what <- .ho_match_what(what)
  n <- .ho_check_count(n, "n", allow_inf = TRUE)
  membership <- .hg_membership(hg)
  values <- lapply(type, \(t) {
    switch(t,
      projection = .hg_trans_projection(membership),
      extra_overlap = .hg_trans_extra_overlap(membership),
      two_node_union = .hg_trans_two_node(membership, "union"),
      two_node_min = .hg_trans_two_node(membership, "min"),
      two_node_max = .hg_trans_two_node(membership, "max")
    )
  })
  names(values) <- type

  if (identical(what, "summary")) {
    return(data.frame(
      type = type,
      mean_local = vapply(values, \(v) {
        if (all(is.na(v))) NA_real_ else mean(v[!is.na(v)])
      }, numeric(1)),
      n_undefined = vapply(values, \(v) sum(is.na(v)), integer(1)),
      row.names = NULL
    ))
  }

  out <- data.frame(node = rownames(hg$incidence), values,
                    row.names = NULL, check.names = FALSE,
                    stringsAsFactors = FALSE)
  if (!is.null(sort_by)) {
    sort_by <- match.arg(sort_by, choices = type)
    out <- out[.ho_order(-out[[sort_by]], out$node, na.last = TRUE), ,
               drop = FALSE]
    rownames(out) <- NULL
  }
  if (is.finite(n) && n < nrow(out)) out <- out[seq_len(n), , drop = FALSE]
  out
}
