# ---- Higher-order centralities with first-order projection ---------------
#
# Centralities computed on the higher-order topology of a net_hon and
# projected back to first-order states (Scholtes, Wider & Garas 2016).
#
# Semantics follow pathpy 2.2.0 (Scholtes' own reference implementation,
# pathpy/algorithms/centralities.py), generalized from its fixed-order
# networks to the variable-order networks hon() produces:
#
#   * a higher-order node "a -> b" stands for the first-order path
#     (a, b); its ORDER is the number of states in that path.
#   * a higher-order path (v1, ..., vl) maps to the first-order path
#     "full path of v1, then the last state of each subsequent node"
#     (pathpy: higher_order_path_to_first_order).
#   * first-order distance between states = higher-order hop count plus
#     (order of the source node - 1). pathpy adds the constant `k - 1`
#     because all its nodes share one order; with mixed orders the term
#     is per-node, which reduces to pathpy's formula when the orders
#     coincide.
#
# Graph traversal (BFS, shortest-path enumeration) is inherently
# sequential, so the loops in this file are the justified exception to
# the vectorize-everything rule.

# ---------------------------------------------------------------------------
# Topology helpers
# ---------------------------------------------------------------------------

#' Split higher-order node names into their first-order state paths
#'
#' @param nodes Character vector of node names ("a", "a -> b", ...).
#' @return List of character vectors, one per node.
#' @noRd
.hoc_node_paths <- function(nodes) {
  strsplit(nodes, " -> ", fixed = TRUE)
}

#' Successor adjacency list of a higher-order network
#'
#' @param mat Square weight matrix of the HON.
#' @return List of integer vectors, one per node.
#' @noRd
.hoc_succ <- function(mat) {
  lapply(seq_len(nrow(mat)), function(i) which(mat[i, ] != 0))
}

#' BFS distances from one source over an adjacency list
#'
#' Expands one whole frontier per step, so the loop runs once per BFS
#' level rather than once per node.
#'
#' @param succ Successor list.
#' @param s Integer source index.
#' @param n Integer node count.
#' @return Numeric vector of hop distances (`Inf` when unreachable).
#' @noRd
.hoc_bfs_dist <- function(succ, s, n) {
  dist <- rep(Inf, n)
  dist[s] <- 0
  frontier <- s
  d <- 0
  while (length(frontier) > 0L) {
    d <- d + 1
    nxt <- unique(unlist(succ[frontier], use.names = FALSE))
    nxt <- nxt[is.infinite(dist[nxt])]
    dist[nxt] <- d
    frontier <- nxt
  }
  dist
}

#' All shortest paths from one source, as lists of node-index vectors
#'
#' BFS layering gives the shortest-path predecessor DAG; paths are then
#' expanded from it. The expansion is bounded by `max_paths`: exceeding
#' it raises a classed error rather than silently truncating.
#'
#' @param succ Successor list.
#' @param s Integer source index.
#' @param n Integer node count.
#' @param max_paths Integer cap on enumerated paths.
#' @return List indexed by target node; each element a list of integer
#'   vectors (the shortest paths), or NULL when unreachable.
#' @noRd
.hoc_shortest_paths_from <- function(succ, s, n, max_paths) {
  dist <- .hoc_bfs_dist(succ, s, n)
  reach <- which(is.finite(dist))
  # predecessors on shortest paths: u -> v with dist[v] == dist[u] + 1
  pred <- vector("list", n)
  lapply(reach, function(u) {
    vs <- succ[[u]]
    vs <- vs[is.finite(dist[vs]) & dist[vs] == dist[u] + 1]
    lapply(vs, function(v) pred[[v]] <<- c(pred[[v]], u))
    NULL
  })

  paths <- vector("list", n)
  paths[[s]] <- list(s)
  # targets in increasing distance: every predecessor is already expanded
  ord <- reach[.ho_order(dist[reach])]
  n_paths <- 0L
  for (v in ord) {
    # sequential by construction: paths to v are built from paths to its
    # shortest-path predecessors
    if (v == s) next
    ps <- unlist(lapply(pred[[v]], function(u) {
      lapply(paths[[u]], function(p) c(p, v))
    }), recursive = FALSE)
    n_paths <- n_paths + length(ps)
    if (n_paths > max_paths) {
      stop(errorCondition(
        paste0("Shortest-path enumeration exceeded `max_paths` (",
               max_paths, "). The higher-order topology has too many ",
               "equally short paths; raise `max_paths` or reduce the ",
               "network (higher `min_freq`, lower `max_order`)."),
        class = "hypergraphs_too_many_paths", call = NULL))
    }
    paths[[v]] <- ps
  }
  paths
}

# ---------------------------------------------------------------------------
# PageRank on the higher-order topology
# ---------------------------------------------------------------------------

#' PageRank of a directed (optionally weighted) adjacency matrix
#'
#' @param mat Square weight matrix.
#' @param damping Damping factor.
#' @param weighted Logical. Use edge weights instead of the binary pattern.
#' @param max_iter,tol Power-iteration controls.
#' @return Named numeric vector summing to 1.
#' @noRd
.hoc_pagerank <- function(mat, damping, weighted, max_iter, tol) {
  n <- nrow(mat)
  a <- if (weighted) mat * 1.0 else (mat != 0) * 1.0
  out <- rowSums(a)
  dangling <- out == 0
  # dangling nodes redistribute uniformly (standard PageRank convention)
  a[dangling, ] <- 1
  out[dangling] <- n
  p <- a / out
  x <- rep(1 / n, n)
  converged <- FALSE
  for (iter in seq_len(max_iter)) {
    # power iteration: a sequential fixed-point loop
    y <- damping * as.numeric(crossprod(p, x)) + (1 - damping) / n
    if (sum(abs(y - x)) < tol) {
      x <- y
      converged <- TRUE
      break
    }
    x <- y
  }
  if (!converged) {
    warning(warningCondition(
      sprintf("PageRank did not converge in %d iterations (L1 change > %g).",
              as.integer(max_iter), tol),
      class = "hypergraphs_no_converge"))
  }
  stats::setNames(x, rownames(mat))
}

# ---------------------------------------------------------------------------
# First-order projection
# ---------------------------------------------------------------------------

#' Project higher-order node values onto first-order states
#'
#' @param values Numeric vector, one per higher-order node.
#' @param node_paths List of first-order state paths, one per node.
#' @param states Character vector of first-order states (output order).
#' @param projection "scaled", "last", "first", or "all" (pathpy's
#'   vocabulary).
#' @return Named numeric vector, one entry per state.
#' @noRd
.hoc_project <- function(values, node_paths, states, projection) {
  contrib <- switch(
    projection,
    scaled = lapply(seq_along(values), function(i) {
      p <- node_paths[[i]]
      list(state = p, value = rep(values[i] / length(p), length(p)))
    }),
    last = lapply(seq_along(values), function(i) {
      p <- node_paths[[i]]
      list(state = p[length(p)], value = values[i])
    }),
    first = lapply(seq_along(values), function(i) {
      list(state = node_paths[[i]][1L], value = values[i])
    }),
    all = lapply(seq_along(values), function(i) {
      p <- node_paths[[i]]
      list(state = p, value = rep(values[i], length(p)))
    })
  )
  st <- unlist(lapply(contrib, `[[`, "state"), use.names = FALSE)
  va <- unlist(lapply(contrib, `[[`, "value"), use.names = FALSE)
  keep <- st %in% states
  agg <- rowsum(va[keep], st[keep], reorder = FALSE)
  out <- stats::setNames(rep(0, length(states)), states)
  out[rownames(agg)] <- as.numeric(agg[, 1L])
  out
}

#' First-order distance matrix implied by a higher-order topology
#'
#' pathpy's projection (distance_matrix for HigherOrderNetwork) with the
#' per-node order generalization described at the top of this file.
#'
#' @param dist_ho Higher-order hop-distance matrix (nodes x nodes).
#' @param node_paths List of first-order paths, one per node.
#' @param states Character vector of first-order states.
#' @return Numeric matrix of first-order distances (states x states),
#'   zero on the diagonal, `Inf` where unreachable.
#' @noRd
.hoc_dist_first <- function(dist_ho, node_paths, states) {
  ns <- length(states)
  first_state <- vapply(node_paths, `[[`, character(1L), 1L)
  last_state <- vapply(node_paths, function(p) p[length(p)], character(1L))
  order_minus <- vapply(node_paths, length, integer(1L)) - 1L
  i_of <- match(first_state, states)
  j_of <- match(last_state, states)

  # Every finite higher-order hop count v -> w realizes a first-order
  # path from the first state of v to the last state of w, of length
  # dist_ho[v, w] + (order of v - 1). The diagonal of dist_ho is 0, so
  # this also covers what a node realizes on its own.
  idx <- which(is.finite(dist_ho), arr.ind = TRUE)
  i <- i_of[idx[, 1L]]
  j <- j_of[idx[, 2L]]
  d <- dist_ho[idx] + order_minus[idx[, 1L]]
  keep <- !is.na(i) & !is.na(j)

  out <- matrix(Inf, ns, ns, dimnames = list(states, states))
  if (any(keep)) {
    # aggregate per cell in one pass: assigning into duplicated matrix
    # indices would keep the last value written, not the smallest
    cell <- (j[keep] - 1L) * ns + i[keep]
    best <- tapply(d[keep], cell, min)
    out[as.integer(names(best))] <- as.numeric(best)
  }
  diag(out) <- 0
  out
}

# ---------------------------------------------------------------------------
# Betweenness on first-order states (pathpy's higher-order algorithm)
# ---------------------------------------------------------------------------

#' First-order betweenness from higher-order shortest paths
#'
#' Enumerates the shortest paths of the higher-order topology, maps each
#' to its first-order path, keeps the first-order-shortest ones per
#' (source, target) state pair (distinct paths only, as pathpy's set
#' semantics require), and credits intermediate states with the inverse
#' of the number of such paths.
#'
#' @param succ Successor list of the higher-order topology.
#' @param node_paths List of first-order paths, one per node.
#' @param states Character vector of first-order states.
#' @param max_paths Integer cap passed to the enumeration.
#' @return Named numeric vector, one entry per state.
#' @noRd
.hoc_betweenness_first <- function(succ, node_paths, states, max_paths) {
  n <- length(node_paths)
  best <- new.env(hash = TRUE, parent = emptyenv())

  register <- function(p1) {
    s1 <- p1[1L]
    d1 <- p1[length(p1)]
    key <- paste(s1, d1, sep = "\x02")
    l <- length(p1) - 1L
    cur <- best[[key]]
    path_key <- paste(p1, collapse = "\x01")
    if (is.null(cur) || l < cur$len) {
      best[[key]] <- list(len = l, paths = path_key)
    } else if (l == cur$len && !(path_key %in% cur$paths)) {
      cur$paths <- c(cur$paths, path_key)
      best[[key]] <- cur
    }
    NULL
  }

  lapply(seq_len(n), function(s) {
    # one BFS per source: sequential graph traversal
    paths <- .hoc_shortest_paths_from(succ, s, n, max_paths)
    lapply(paths, function(pl) {
      if (is.null(pl)) return(NULL)
      lapply(pl, function(p) {
        # higher_order_path_to_first_order: full first node, then the
        # last state of every subsequent node
        p1 <- c(node_paths[[p[1L]]],
                vapply(p[-1L], function(v) {
                  q <- node_paths[[v]]
                  q[length(q)]
                }, character(1L)))
        register(p1)
      })
      NULL
    })
    NULL
  })

  out <- stats::setNames(rep(0, length(states)), states)
  lapply(ls(best), function(key) {
    entry <- best[[key]]
    ends <- strsplit(key, "\x02", fixed = TRUE)[[1L]]
    share <- 1 / length(entry$paths)
    lapply(entry$paths, function(pk) {
      p1 <- strsplit(pk, "\x01", fixed = TRUE)[[1L]]
      if (length(p1) <= 2L) return(NULL)
      mid <- p1[-c(1L, length(p1))]
      mid <- mid[mid != ends[1L] & mid != ends[2L]]
      mid <- mid[mid %in% states]
      if (length(mid) == 0L) return(NULL)
      tab <- table(mid)
      out[names(tab)] <<- out[names(tab)] + as.integer(tab) * share
      NULL
    })
    NULL
  })
  out
}

# ---------------------------------------------------------------------------
# Public verb
# ---------------------------------------------------------------------------

#' Higher-order centralities with first-order projection
#'
#' The memory-network method of [hg_centrality()] computes centrality
#' measures on the higher-order topology of a [hon()] network and, by
#' default, projects them onto its first-order states.
#'
#' Higher-order nodes encode the context in which a state was reached.
#' Consequently, centralities computed on a higher-order network may rank
#' states differently from those computed on the first-order transition
#' network. Such differences indicate that memory affects the structure
#' of flow as well as the prediction of transitions.
#'
#' The centrality measures follow the conventions of pathpy 2.2.0,
#' generalized to the variable-order networks produced by [hon()].
#' The order of a higher-order node is the number of states in the path
#' it represents. A first-order distance is obtained from the corresponding
#' higher-order hop count by adding the order of the starting node minus
#' one. For networks of uniform order, this generalization reduces to
#' the original fixed-order formulas.
#'
#' @param x A `net_hon` object returned by [hon()].
#' @param type Character vector specifying the centrality measures to
#'   compute. Any subset of `c("pagerank", "betweenness", "closeness")`.
#'   By default, all three measures are computed.
#' @param project Logical. If `TRUE` (the default), return one row per
#'   first-order state. If `FALSE`, return one row per higher-order node,
#'   with centralities computed directly on the directed higher-order
#'   topology. The latter identifies central contexts rather than
#'   individual states.
#' @param projection Character string specifying how a higher-order
#'   node's PageRank is distributed among the states of its path when
#'   `project = TRUE`. Possible values are:
#'   \describe{
#'     \item{`"scaled"`}{Divide the PageRank equally among the states of
#'       the path. This is the default and preserves a total PageRank
#'       of one.}
#'     \item{`"last"`}{Assign the entire PageRank to the last state of
#'       the path, representing the currently occupied state.}
#'     \item{`"first"`}{Assign the entire PageRank to the first state
#'       of the path.}
#'     \item{`"all"`}{Assign the full PageRank to every state in the
#'       path. The projected values no longer sum to one.}
#'   }
#'   This argument is ignored for betweenness and closeness, whose
#'   projected values are defined directly on first-order states.
#' @param damping Numeric PageRank damping factor strictly between
#'   zero and one. Defaults to `0.85`.
#' @param weighted Logical. If `FALSE` (the default), compute PageRank
#'   on the unweighted higher-order topology. If `TRUE`, use the edge
#'   weights in `hon$matrix`.
#' @param max_iter Maximum number of PageRank iterations.
#'   Defaults to `1000`.
#' @param tol Positive convergence tolerance for PageRank. Iteration
#'   stops when the sum of absolute changes in PageRank falls below
#'   this value. Defaults to `1e-12`.
#' @param max_paths Integer specifying the maximum number of shortest
#'   paths that may be enumerated when computing betweenness.
#'   If this limit is exceeded, a `hypergraphs_too_many_paths` error
#'   is raised rather than truncating the enumeration.
#'   Defaults to `1e6`.
#' @param sort_by `NULL` (the default) or one of the centrality measures
#'   specified in `type`. If `NULL`, rows are ordered alphabetically
#'   by state or node. Otherwise, rows are ordered by decreasing
#'   centrality, with ties broken alphabetically by state or node.
#'
#' @return A `data.frame` with one row per first-order state when
#'   `project = TRUE`, or one row per higher-order node when
#'   `project = FALSE`. The columns include the identifiers and
#'   the requested centrality measures:
#'   \describe{
#'     \item{state}{First-order state (when `project = TRUE`).}
#'     \item{node, order}{Higher-order node and its order (when
#'       `project = FALSE`).}
#'     \item{pagerank}{PageRank computed on the higher-order topology
#'       and, if requested, projected onto first-order states.}
#'     \item{betweenness}{Fraction of shortest paths passing through
#'       the state or node. For first-order states, shortest paths
#'       are determined by the higher-order topology.}
#'     \item{closeness}{Incoming harmonic closeness, defined as the
#'       sum of inverse distances to the state or node. For
#'       first-order states, distances are those implied by the
#'       higher-order topology.}
#'   }
#'   Row ordering is deterministic and is controlled by `sort_by`.
#'
#' @param top Integer or `NULL`. Maximum number of rows to return.
#'   Applied after filtering and sorting, allowing the highest-ranked
#'   rows to be selected using `sort_by`. Defaults to `NULL`, which
#'   returns all rows.
#' @param ... Must be empty. Supplying an argument specific to the
#'   hypergraph method raises a `hypergraphs_bad_input` error.
#'
#' @examples
#' seqs <- c(
#'   replicate(6, rep(c("a", "b", "c"), 4), simplify = FALSE),
#'   replicate(6, rep(c("x", "b", "d"), 4), simplify = FALSE)
#' )
#' hon <- hon(seqs, max_order = 2)
#' hg_centrality(hon)
#'
#' # Which contexts, rather than which states, carry the flow?
#' hg_centrality(hon, type = "pagerank", project = FALSE)

#'
#' @seealso [hon()], [hg_bootstrap()], [memory()]
#'
#' @export
hg_centrality.net_hon <- function(x,
                                  type = c("pagerank", "betweenness",
                                           "closeness"),
                                  project = TRUE,
                                  projection = c("scaled", "last", "first",
                                                 "all"),
                                  damping = 0.85,
                                  weighted = FALSE,
                                  max_iter = 1000L,
                                  tol = 1e-12,
                                  max_paths = 1e6,
                                  sort_by = NULL,
                                  top = NULL, ...) {
  .ho_no_dots(..., .for = "a memory network")
  hon <- x
  .ho_require(
    "`x` must be a net_hon object from hon()" =
      inherits(hon, "net_hon"),
    "`project` must be TRUE or FALSE" =
      is.logical(project) && length(project) == 1L && !is.na(project),
    "`damping` must be a single number strictly between 0 and 1" =
      is.numeric(damping) && length(damping) == 1L && is.finite(damping) &&
      damping > 0 && damping < 1,
    "`weighted` must be TRUE or FALSE" =
      is.logical(weighted) && length(weighted) == 1L && !is.na(weighted)
  )
  if (!(is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0)) {
    .ho_input_error("`tol` must be a single positive finite number")
  }
  max_iter <- .ho_check_count(max_iter, "max_iter")
  # Inf lifts the cap on enumerated shortest paths
  max_paths <- .ho_check_count(max_paths, "max_paths", allow_inf = TRUE)
  type <- match.arg(type, several.ok = TRUE)
  projection <- match.arg(projection)
  # a memory node is split at " -> " into its states, so a state label
  # holding the arrow would be read as a history
  .hon_check_states(hon$first_order_states)

  mat <- hon$matrix
  nodes <- rownames(mat)
  node_paths <- .hoc_node_paths(nodes)
  states <- hon$first_order_states
  n <- length(nodes)
  succ <- .hoc_succ(mat)

  out <- if (project) {
    data.frame(state = states, stringsAsFactors = FALSE)
  } else {
    data.frame(node = nodes,
               order = vapply(node_paths, length, integer(1L)),
               stringsAsFactors = FALSE)
  }

  if ("pagerank" %in% type) {
    pr <- .hoc_pagerank(mat, damping = damping, weighted = weighted,
                        max_iter = max_iter, tol = tol)
    out$pagerank <- if (project) {
      as.numeric(.hoc_project(pr, node_paths, states, projection))
    } else {
      as.numeric(pr)
    }
  }

  if ("betweenness" %in% type) {
    out$betweenness <- if (project) {
      as.numeric(.hoc_betweenness_first(succ, node_paths, states, max_paths))
    } else {
      # ordinary directed-graph betweenness of the higher-order topology
      bw <- stats::setNames(rep(0, n), nodes)
      lapply(seq_len(n), function(s) {
        paths <- .hoc_shortest_paths_from(succ, s, n, max_paths)
        lapply(seq_len(n), function(t) {
          pl <- paths[[t]]
          if (is.null(pl) || t == s) return(NULL)
          share <- 1 / length(pl)
          lapply(pl, function(p) {
            if (length(p) <= 2L) return(NULL)
            mid <- p[-c(1L, length(p))]
            bw[mid] <<- bw[mid] + share
            NULL
          })
          NULL
        })
        NULL
      })
      as.numeric(bw)
    }
  }

  if ("closeness" %in% type) {
    dist_ho <- do.call(rbind, lapply(seq_len(n), function(s) {
      .hoc_bfs_dist(succ, s, n)
    }))
    out$closeness <- if (project) {
      d1 <- .hoc_dist_first(dist_ho, node_paths, states)
      # harmonic closeness over incoming distances (pathpy's formula)
      vapply(seq_along(states), function(j) {
        d <- d1[, j]
        d <- d[-j]
        sum(1 / d[is.finite(d) & d > 0])
      }, numeric(1L))
    } else {
      vapply(seq_len(n), function(j) {
        d <- dist_ho[, j]
        d <- d[-j]
        sum(1 / d[is.finite(d) & d > 0])
      }, numeric(1L))
    }
  }

  key <- if (project) out$state else out$node
  out <- if (is.null(sort_by)) {
    out[.ho_order(key), , drop = FALSE]
  } else {
    sort_by <- match.arg(sort_by, type)
    out[.ho_order(-out[[sort_by]], key), , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}
