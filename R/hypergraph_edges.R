# The hyperedge-level tier. Everything else in the package is keyed on
# vertices; these are the measures that describe the hyperedges themselves.

#' Hyperedge-level structural measures
#'
#' Compute structural measures for individual hyperedges or summarize their
#' distributions across a hypergraph. Whereas `hg_measures(what = "edges")`
#' reports only hyperedge cardinality, this function also computes the
#' total incidence weight, the number of incident hyperedges and the size
#' of the vertex neighbourhood. The latter two measures are the
#' hyperedge-level counterparts of vertex degree and neighbourhood size.
#'
#' For temporal hypergraphs, measures are computed separately for each
#' snapshot. This allows distributions and individual hyperedge measures
#' to be examined over time.
#'
#' @param hg A `net_hg` object, including objects created by
#'   [text_hypergraph()] or [knn_hypergraph()], or a
#'   [hypergraph_temporal()] object.
#' @param what The type of output: `"edges"` (the default) for individual
#'   hyperedge measures, `"distribution"` for the empirical distribution
#'   of the selected measure, or `"summary"` for descriptive statistics,
#'   including the mean, standard deviation and quartiles.
#' @param measure The measure to describe when `what = "distribution"` or
#'   `what = "summary"`. One of `"size"` (the default), `"weight"`,
#'   `"n_incident_edges"` or `"n_neighbors"`.
#' @param s The minimum number of shared vertices required for two
#'   hyperedges to be considered incident. The default, `1`, corresponds
#'   to ordinary incidence. Larger values correspond to the intersection
#'   thresholds used by [hg_edge_centrality()]. If multiple values are
#'   supplied, results are returned separately for each threshold and
#'   include an `s` column.
#' @inheritParams hg_snapshots
#' @param snapshot_mode For temporal hypergraphs, include only memberships
#'   active within each snapshot window (`"active"`, the default) or also
#'   include earlier memberships (`"cumulative"`). The arguments `start`,
#'   `end`, `step`, `window` and `at` are interpreted as in [hg_snapshots()].
#'   Omit the time arguments for static hypergraphs.
#' @return The return value depends on `what`:
#'   * `"edges"`: A base `data.frame` with one row per hyperedge and the
#'     following columns:
#'     * `edge`: Hyperedge name.
#'     * `size`: Number of vertices in the hyperedge (integer).
#'     * `weight`: Sum of the hyperedge's incidence weights (numeric).
#'     * `n_incident_edges`: Number of other hyperedges sharing at least
#'       `s` vertices with the hyperedge (integer).
#'     * `n_neighbors`: Number of vertices adjacent to at least one member
#'       of the hyperedge, excluding the members themselves (integer).
#'   * `"distribution"`: A `hypergraphs_distribution` table with one row
#'     per distinct observed value of `measure`, sorted in ascending
#'     order. The columns are `value`, `n` (frequency), `proportion`
#'     (relative frequency) and `ccdf` (complementary cumulative
#'     distribution, \eqn{P(X \ge value)}). The first `ccdf` value is
#'     always 1. The `plot()` method displays the CCDF.
#'   * `"summary"`: A one-row table with columns `n_edges`, `mean`, `sd`,
#'     `min`, `q25`, `median`, `q75` and `max`.
#'
#'   When multiple values of `s` are supplied, the output includes an
#'   additional `s` column. For temporal hypergraphs, the output includes
#'   a leading `time` column identifying each snapshot. In this case,
#'   the summary is a `hypergraphs_series` object whose `plot()` method
#'   displays each statistic over time.
#' @seealso [hg_measures()] for vertex-level measures and
#'   [hg_line_graph()] for the line graph whose vertex degrees correspond
#'   to `n_incident_edges`.
#' @examples
#' hg <- text_hypergraph(c(a = "salt and soup", b = "soup and stars",
#'                         c = "stars and salt"))
#' hg_edges(hg)
#' hg_edges(hg, what = "distribution")
#' hg_edges(hg, what = "summary", measure = "n_neighbors")
#' @export
hg_edges <- function(hg, what = c("edges", "distribution", "summary"),
                     measure = c("size", "weight", "n_incident_edges",
                                 "n_neighbors"), s = 1L, start = NULL,
                     end = NULL, step = NULL, window = NULL, at = NULL,
                     snapshot_mode = c("active", "cumulative"),
                     multiedges = TRUE) {
  what <- .ho_match_what(what)
  measure <- match.arg(measure)
  snapshot_mode <- .thg_check_mode(snapshot_mode, "hg_edges", "snapshot_mode")
  if (!is.numeric(s) || length(s) < 1L || any(!is.finite(s)) || any(s < 1) ||
      any(abs(s - round(s)) > sqrt(.Machine$double.eps))) {
    .thg_bad_input("`s` must contain positive whole numbers")
  }
  s <- as.integer(round(s))

  if (inherits(hg, "net_temporal_hypergraph")) {
    snaps <- hg_snapshots(hg, start = start, end = end, step = step,
                                  window = window, mode = snapshot_mode, at = at,
                                  multiedges = multiedges)
    # a snapshot with no hyperedge contributes its zero-row table, so a grid
    # of empty snapshots still returns the typed columns of a non-empty one
    rows <- lapply(seq_along(snaps), function(i) {
      ans <- hg_edges(snaps[[i]], what = what, measure = measure, s = s)
      time <- snaps[[i]]$params$at %||% names(snaps)[i]
      data.frame(time = rep(time, nrow(ans)), .ho_plain(ans),
                 row.names = NULL, stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out <- .thg_edges_class(out, what, measure)
    attr(out, "time_unit") <- hg$time_unit
    attr(out, "origin") <- hg$origin
    return(out)
  }

  .thg_check_hg(hg)
  # `n_neighbors` costs two products over the node-by-node adjacency, which
  # densifies on a hub-heavy network; compute it only when it is asked for.
  blocks <- .thg_edge_tables(hg, s, neighbors = identical(what, "edges") ||
                                                identical(measure, "n_neighbors"))
  if (length(s) > 1L) {
    blocks <- lapply(seq_along(s), function(i) {
      data.frame(s = rep(s[i], nrow(blocks[[i]])), blocks[[i]],
                 stringsAsFactors = FALSE)
    })
  }
  edges <- do.call(rbind, blocks)
  rownames(edges) <- NULL
  if (identical(what, "edges")) return(edges)
  groups <- if (length(s) > 1L) split(edges, edges$s) else list(edges)
  out <- do.call(rbind, lapply(seq_along(groups), function(i) {
    values <- groups[[i]][[measure]]
    tab <- if (identical(what, "distribution")) .thg_distribution(values) else
      .thg_summary_row(values)
    if (length(s) > 1L) tab <- data.frame(s = rep(s[i], nrow(tab)), tab)
    tab
  }))
  rownames(out) <- NULL
  .thg_edges_class(out, what, measure)
}

# One row per hyperedge for one intersection threshold `s`.
# One edge table per value of `s`. Everything except `n_incident_edges` is
# invariant in `s`, so the products are taken once and only the threshold is
# swept -- an `s` sweep used to recompute them all per value.
.thg_edge_tables <- function(hg, s, neighbors = TRUE) {
  incidence <- hg$incidence
  b <- .thg_binary(incidence)
  size <- as.integer(Matrix::colSums(b))
  overlap <- crossprod(b)
  diag(overlap) <- 0
  weight <- as.numeric(Matrix::colSums(incidence))

  n_neighbors <- if (isTRUE(neighbors)) {
    # A vertex is a neighbour of hyperedge e when it shares some other
    # hyperedge with a member of e without being a member itself. Members of a
    # hyperedge of size >= 2 are adjacent to each other, so they always appear
    # in the reach and are subtracted back out.
    adjacency <- tcrossprod(b)
    diag(adjacency) <- 0
    reach <- as.integer(Matrix::colSums((adjacency %*% b) > 0))
    as.integer(reach - ifelse(size >= 2L, size, 0L))
  } else {
    rep(NA_integer_, length(size))
  }

  lapply(s, function(ss) {
    data.frame(
      edge = colnames(incidence) %||% sprintf("h%d", seq_len(ncol(incidence))),
      size = size,
      weight = weight,
      n_incident_edges = as.integer(Matrix::colSums(overlap >= ss)),
      n_neighbors = n_neighbors,
      row.names = NULL
    )
  })
}

.thg_edge_table <- function(hg, s) {
  .thg_edge_tables(hg, s, neighbors = TRUE)[[1L]]
}

.thg_edges_class <- function(out, what, measure) {
  if (identical(what, "distribution")) {
    class(out) <- c("hypergraphs_distribution", "data.frame")
    attr(out, "measure") <- measure
  } else if (identical(what, "summary") && "time" %in% names(out)) {
    class(out) <- c("hypergraphs_series", "data.frame")
  }
  out
}

# Empirical distribution of a numeric vector: one row per distinct value,
# ascending, with the complementary cumulative P(X >= value).
.thg_distribution <- function(x) {
  counts <- table(x)
  value <- as.numeric(names(counts))
  n <- as.integer(counts)
  data.frame(
    value = value,
    n = n,
    proportion = n / length(x),
    ccdf = rev(cumsum(rev(n))) / length(x),
    row.names = NULL
  )
}

# Mean, spread and quartiles of a numeric vector as one row; with no value
# (a snapshot without hyperedges) every statistic is missing and `n_edges`
# is 0.
.thg_summary_row <- function(x) {
  if (!length(x)) {
    return(data.frame(n_edges = 0L, mean = NA_real_, sd = NA_real_,
                      min = NA_real_, q25 = NA_real_, median = NA_real_,
                      q75 = NA_real_, max = NA_real_))
  }
  q <- stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
  data.frame(
    n_edges = length(x), mean = mean(x), sd = stats::sd(x),
    min = min(x), q25 = q[1L], median = q[2L], q75 = q[3L], max = max(x),
    row.names = NULL
  )
}
