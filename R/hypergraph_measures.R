# ---- Hypergraph structural measures (HON-9) ------------------------------
# Node-level, hyperedge-level, and global statistics for a net_hg.
# All measures are fast matrix operations on the incidence matrix B.

# Global measure definitions, shared by the dense engine below, the sparse
# engine (.thg_sparse_measures()) and the null-model statistics
# (.thg_null_statistics()), so all three report the same number.

# Density from the hyperedge sizes (distinct members) and the vertex count:
# m / choose(n, k) when every hyperedge has the same size k (0 when k > n),
# otherwise the mean fraction of vertices per hyperedge, sum(|e|) / (n * m).
# A hypergraph without hyperedges has density 0.
.hg_density <- function(edge_sizes, n) {
  m <- length(edge_sizes)
  if (m == 0L) return(0)
  if (length(unique(edge_sizes)) == 1L) {
    k <- edge_sizes[[1L]]
    return(if (k > n) 0 else m / choose(n, k))
  }
  # n * m in double: two integer counts of a field-sized hypergraph (150,000
  # vertices, 200,000 hyperedges) pass the integer limit and would give NA
  sum(edge_sizes) / (as.numeric(n) * m)
}

# Share of the choose(n, 2) vertex pairs that co-occur in at least one
# hyperedge; 0 when there are fewer than two vertices (no pair exists).
.hg_pairwise_participation <- function(n_sharing_pairs, n) {
  if (n < 2L) return(0)
  n_sharing_pairs / choose(n, 2L)
}

#' Structural measures for a hypergraph
#'
#' Computes a comprehensive structural-statistics suite for a
#' [net_hg][hypergraph_cliques]: node-level, hyperedge-level, and
#' global measures. All measures are derived in a few BLAS calls on the
#' incidence matrix.
#'
#' @param hg A `net_hg` (from [hypergraph_cliques()] or
#'   [hypergraph_membership()]).
#'
#' @return An object of class `hg_measures` (a named list) with
#'   components:
#'
#' \describe{
#'   \item{**Node-level (length `n_nodes`)**}{}
#'   \item{`hyperdegree`}{Number of hyperedges containing each node.}
#'   \item{`node_strength`}{Total participation: for node \eqn{i},
#'     \eqn{\sum_{e \ni i} |e|}. A node in many large hyperedges has
#'     high strength.}
#'   \item{`max_edge_size`}{Size of the largest hyperedge containing
#'     each node.}
#'   \item{`co_degree`}{`n_nodes` x `n_nodes` matrix:
#'     `co_degree[i, j] = |{e : i, j in e}|` (number of hyperedges
#'     co-containing nodes \eqn{i} and \eqn{j}). Diagonal is zero.}
#'   \item{**Hyperedge-level (length `n_hyperedges` or m x m)**}{}
#'   \item{`edge_sizes`}{Hyperedge sizes \eqn{|e|}.}
#'   \item{`edge_pairwise_overlap`}{`m` x `m` matrix:
#'     `|e_i intersect e_j|`. Diagonal is zero.}
#'   \item{`overlap_coefficient`}{`m` x `m`:
#'     `|e_i and e_j| / min(|e_i|, |e_j|)`. Measures how much the
#'     smaller hyperedge is contained in the larger.}
#'   \item{`jaccard`}{`m` x `m`: symmetric overlap index
#'     `|e_i and e_j| / |e_i union e_j|`.}
#'   \item{**Global (scalars)**}{}
#'   \item{`density`}{For `k`-uniform hypergraphs: `m / choose(n, k)`.
#'     For mixed sizes: `sum(|e|) / (n * m)` (mean fraction of nodes
#'     per hyperedge).}
#'   \item{`avg_edge_size`}{Mean of `edge_sizes`.}
#'   \item{`size_distribution`}{Tabulation of hyperedge sizes (passed
#'     through from `hg`).}
#'   \item{`intersection_profile`}{Distribution of pairwise hyperedge
#'     intersection sizes - useful for spotting whether hyperedges
#'     overlap mostly trivially or share substantial cores
#'     (Do et al. 2020).}
#'   \item{`pairwise_participation`}{Fraction of node pairs co-appearing
#'     in at least one hyperedge.}
#'   \item{`n_nodes`, `n_hyperedges`}{Convenience scalars.}
#' }
#'
#' @details
#' All measures are computed via standard matrix operations on the binary
#' incidence \eqn{B = (b_{ij})} where \eqn{b_{ij} = 1} iff node \eqn{i}
#' is in hyperedge \eqn{j}:
#' \itemize{
#'   \item `hyperdegree = rowSums(B)`,
#'         `edge_sizes = colSums(B)`
#'   \item `co_degree = tcrossprod(B)` (with zero diagonal)
#'   \item `edge_pairwise_overlap = crossprod(B)` (with zero diagonal)
#'   \item `overlap_coefficient[i, j] = overlap[i, j] /
#'         min(edge_sizes[i], edge_sizes[j])`
#'   \item `jaccard[i, j] = overlap[i, j] /
#'         (edge_sizes[i] + edge_sizes[j] - overlap[i, j])`
#' }
#'
#' Empty hypergraph (`n_hyperedges == 0`) returns trivial zeros and
#' empty matrices.
#'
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
#' @noRd
.hg_measures_fit <- function(hg, pairs = TRUE) {
  stopifnot(inherits(hg, "net_hg"))

  B <- hg$incidence
  n <- hg$n_nodes
  m <- hg$n_hyperedges

  if (m == 0L) {
    zeros_n <- stats::setNames(numeric(n), hg$nodes)
    empty_mm <- matrix(0, 0L, 0L)
    return(structure(
      list(
        hyperdegree            = stats::setNames(integer(n), hg$nodes),
        node_strength          = zeros_n,
        max_edge_size          = stats::setNames(integer(n), hg$nodes),
        co_degree              = matrix(0, n, n,
                                        dimnames = list(hg$nodes, hg$nodes)),
        edge_sizes             = stats::setNames(integer(0),
                                                 character(0)),
        edge_pairwise_overlap  = empty_mm,
        overlap_coefficient    = empty_mm,
        jaccard                = empty_mm,
        density                = .hg_density(integer(0), n),
        avg_edge_size          = NA_real_,
        size_distribution      = hg$size_distribution,
        intersection_profile   = integer(0),
        pairwise_participation = .hg_pairwise_participation(0, n),
        n_nodes                = n,
        n_hyperedges           = 0L
      ),
      class = "net_hg_measures"
    ))
  }

  B_bin <- (B > 0) * 1.0
  edge_names <- colnames(B) %||% paste0("h", seq_len(m))
  edge_sizes <- stats::setNames(as.integer(colSums(B_bin)), edge_names)

  # ---- Node-level ----
  hyperdegree <- stats::setNames(as.integer(rowSums(B_bin)), hg$nodes)
  node_strength <- stats::setNames(as.numeric(B_bin %*% edge_sizes), hg$nodes)
  max_edge_size <- stats::setNames(
    vapply(seq_len(n), function(i) {
      mem <- B_bin[i, ] > 0
      if (any(mem)) max(edge_sizes[mem]) else 0L
    }, integer(1L)),
    hg$nodes
  )

  # ---- Pairwise co-degree (n x n) ----
  co_degree <- tcrossprod(B_bin)
  diag(co_degree) <- 0
  dimnames(co_degree) <- list(hg$nodes, hg$nodes)

  # ---- Edge-level pairwise overlap (m x m) ----
  # Three dense m x m matrices: built only when the hyperedge pairs are asked
  # for, since a hypergraph of 20,000 hyperedges needs over 10 GB for them.
  if (pairs) {
    edge_pairwise_overlap <- crossprod(B_bin)
    diag(edge_pairwise_overlap) <- 0
    dimnames(edge_pairwise_overlap) <- list(edge_names, edge_names)

    # ---- Overlap coefficient & Jaccard (m x m) ----
    size_min   <- outer(edge_sizes, edge_sizes, pmin)
    size_union <- outer(edge_sizes, edge_sizes, `+`) - edge_pairwise_overlap
    overlap_coefficient <- ifelse(size_min > 0,
                                  edge_pairwise_overlap / size_min, 0)
    jaccard <- ifelse(size_union > 0,
                      edge_pairwise_overlap / size_union, 0)
    diag(overlap_coefficient) <- 0
    diag(jaccard) <- 0
    dimnames(overlap_coefficient) <- list(edge_names, edge_names)
    dimnames(jaccard) <- list(edge_names, edge_names)
  } else {
    edge_pairwise_overlap <- overlap_coefficient <- jaccard <- NULL
  }

  # ---- Global ----
  density <- .hg_density(edge_sizes, n)
  avg_edge_size <- mean(edge_sizes)

  intersection_profile <- if (pairs && m >= 2L) {
    upper <- edge_pairwise_overlap[upper.tri(edge_pairwise_overlap)]
    tab <- table(upper)
    out <- as.integer(tab)
    names(out) <- paste0("overlap_", names(tab))
    out
  } else if (pairs) {
    integer(0L)
  }

  pairwise_participation <- .hg_pairwise_participation(
    sum(co_degree[upper.tri(co_degree)] > 0), n
  )

  structure(
    list(
      hyperdegree            = hyperdegree,
      node_strength          = node_strength,
      max_edge_size          = max_edge_size,
      co_degree              = co_degree,
      edge_sizes             = edge_sizes,
      edge_pairwise_overlap  = edge_pairwise_overlap,
      overlap_coefficient    = overlap_coefficient,
      jaccard                = jaccard,
      density                = density,
      avg_edge_size          = avg_edge_size,
      size_distribution      = hg$size_distribution,
      intersection_profile   = intersection_profile,
      pairwise_participation = pairwise_participation,
      n_nodes                = n,
      n_hyperedges           = m
    ),
    class = "net_hg_measures"
  )
}

#' @param x A `hg_measures` object.
#' @param ... Additional arguments (ignored).
#' @return The input `x` invisibly.
#' @noRd
#' @export
print.net_hg_measures <- function(x, ...) {
  cat(sprintf("Hypergraph measures: %d nodes, %d hyperedges\n",
              x$n_nodes, x$n_hyperedges))
  cat(sprintf("  Density:                %.4f\n", x$density))
  cat(sprintf("  Mean edge size:         %.2f\n",
              if (length(x$avg_edge_size)) x$avg_edge_size else NA))
  cat(sprintf("  Pairwise participation: %.4f\n",
              x$pairwise_participation))
  if (length(x$hyperdegree)) {
    cat(sprintf("\n  Hyperdegree:    min=%d  med=%.1f  max=%d\n",
                min(x$hyperdegree),
                stats::median(x$hyperdegree),
                max(x$hyperdegree)))
    cat(sprintf("  Node strength:  min=%.1f  med=%.1f  max=%.1f\n",
                min(x$node_strength),
                stats::median(x$node_strength),
                max(x$node_strength)))
  }
  if (length(x$edge_sizes)) {
    cat(sprintf("  Edge sizes:     min=%d  med=%.1f  max=%d\n",
                min(x$edge_sizes),
                stats::median(x$edge_sizes),
                max(x$edge_sizes)))
  }
  if (length(x$intersection_profile)) {
    cat("\nIntersection profile (pair counts by overlap size):\n")
    cat(sprintf("  %-12s: %d\n", names(x$intersection_profile),
                as.integer(x$intersection_profile)), sep = "")
  }
  invisible(x)
}

#' Tables of a hypergraph measures fit
#'
#' @param x A `net_hg_measures` object.
#' @param ... Additional arguments (ignored).
#' @param what `"nodes"` (default) for the per-node measures, `"edges"` for
#'   the per-hyperedge measures, or `"global"` for the whole-hypergraph
#'   summary.
#' @param sort_by `NULL` (node/edge order, default), or a column name to
#'   sort by, largest first. Ignored when `what = "global"`.
#' @return A data.frame. For `what = "nodes"`, one row per node: `node`,
#'   `hyperdegree`, `node_strength`, `max_edge_size`. For `what = "edges"`,
#'   one row per hyperedge: `hyperedge`, `size`. For `what = "global"`, one
#'   row per statistic: `measure`, `value`.
#' @param top Integer or `NULL`. Return only the first `top` rows,
#'   applied after any filter and after `sort_by`, so `sort_by` and
#'   `top` compose. Default `NULL` returns every row.
#' @noRd
#' @export
hg_get.net_hg_measures <- function(
    x, what = c("nodes", "edges", "global"), ..., sort_by = NULL,
    top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_hg_measures`")
  what <- .ho_match_what(what)
  out <- switch(
    what,
    nodes = data.frame(
      node          = names(x$hyperdegree) %||%
                        as.character(seq_along(x$hyperdegree)),
      hyperdegree   = as.integer(x$hyperdegree),
      node_strength = as.numeric(x$node_strength),
      max_edge_size = as.integer(x$max_edge_size),
      stringsAsFactors = FALSE
    ),
    edges = data.frame(
      hyperedge = names(x$edge_sizes) %||%
                    paste0("h", seq_along(x$edge_sizes)),
      size      = as.integer(x$edge_sizes),
      stringsAsFactors = FALSE
    ),
    global = data.frame(
      measure = c("n_nodes", "n_hyperedges", "density", "avg_edge_size",
                  "pairwise_participation"),
      value   = c(x$n_nodes, x$n_hyperedges, x$density, x$avg_edge_size,
                  x$pairwise_participation),
      stringsAsFactors = FALSE
    )
  )
  if (!is.null(sort_by) && what != "global") {
    sort_by <- match.arg(sort_by, setdiff(names(out), c("node", "hyperedge")))
    key <- if (what == "nodes") out$node else out$hyperedge
    out <- out[.ho_order(-out[[sort_by]], key), , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}
