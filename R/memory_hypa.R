# ---- hg_get() for net_hypa ----
#
# hypa() on sequences returns the path-anomaly object of the HYPA builder
# unchanged; its tables are read here.

#' Extract tables from a HYPA fit
#'
#' @param x A `net_hypa` object returned by [hypa()] for sequence data.
#' @param what Character string specifying the table to return:
#'   `"anomalies"` (the default) returns the anomalous paths selected by
#'   `type`; `"scores"` returns all scored paths; `"over"` and `"under"`
#'   return the paths flagged as over- and under-represented, respectively,
#'   with all their columns; and `"pathways"` returns the anomalous paths
#'   in pathway notation (`"a b -> c"`, where the context states precede
#'   the next state), as accepted by [simplicial()] for conversion into
#'   simplices.
#' @param ... For objects returned by [hypa()], the accepted arguments
#'   are `what`, `type`, `order_by` and `top`, as described here. The
#'   `net_hypa` method raises a `hypergraphs_bad_input` error if any other
#'   arguments are supplied.
#' @param type Character string specifying which anomalous paths to
#'   include: `"all"`, `"over"` or `"under"`. Applies only when `what`
#'   is `"anomalies"` or `"pathways"`. Defaults to the value supplied to
#'   [hypa()], or `"all"` if none was supplied. Specifying `type` for
#'   any other table raises a `hypergraphs_bad_input` error.
#' @param order_by Character string specifying the sort order:
#'   `"sig"` (increasing adjusted tail score for the flagged direction),
#'   `"ratio"` (decreasing deviation from the expected count: decreasing
#'   ratio for over-represented paths, increasing ratio for
#'   under-represented paths, or decreasing absolute log ratio when both
#'   directions are included), `"freq"` (decreasing observed count) or
#'   `"path"` (alphabetical order). Defaults to the value supplied to
#'   [hypa()], or `"sig"` if none was supplied. For `what = "scores"`,
#'   `"sig"` sorts by the smaller of the two unadjusted tail scores,
#'   `p_under` and `p_over`, placing the paths with the strongest
#'   departures from the null model in either direction first.
#'   Specifying `order_by` with `what = "pathways"` raises a
#'   `hypergraphs_bad_input` error.
#' @param top Integer or `NULL`. Maximum number of rows to return after
#'   filtering and sorting. The default, `NULL`, returns all rows.
#' @return A data frame whose structure depends on `what`:
#'   \describe{
#'     \item{`"anomalies"`}{One row per selected anomalous path, with
#'       columns `path`, `count`, `expected`, `ratio`, `p_adj`
#'       (the adjusted tail score for the path's flagged direction),
#'       `direction` and, if multiple path orders were scored, `order`.}
#'     \item{`"scores"`, `"over"`, `"under"`}{One row per selected path,
#'       with all columns of the fit: `path`, `from`, `to`, `count`,
#'       `expected`, `ratio`, `p_value` (an alias for `p_under`, the
#'       lower-tail probability \eqn{P(X \le f)}), `p_over` (the strict
#'       upper-tail probability \eqn{P(X > f)}), `p_adj_under`,
#'       `p_adj_over`, `direction` (`"over"`, `"under"` or `"normal"`)
#'       and `order`. The `"scores"` table includes all observed paths
#'       and all unobserved paths permitted by the observed transitions
#'       (with `count` equal to zero).}
#'     \item{`"pathways"`}{One row per selected anomalous path, with
#'       a single column, `pathway`.}
#'   }
#'   The strict upper-tail probability excludes the observed count.
#'   Over-representation flags should be used for screening, as discussed
#'   in [hypa.default()].
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' fit <- hypa(seqs, order = 2, min_count = 1)
#' hg_get(fit, type = "over", order_by = "ratio", top = 5)
#' @export
hg_get.net_hypa <- function(x, what = c("anomalies", "scores", "over",
                                        "under", "pathways"), ...,
                            type = NULL, order_by = NULL, top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_hypa`")
  what <- .ho_match_what(what)
  applies <- switch(what, anomalies = c("type", "order_by"),
                    pathways = "type", "order_by")
  given <- c(type = !is.null(type), order_by = !is.null(order_by))
  .hon_refuse_args(given[setdiff(names(given), applies)], what, "net_hypa")
  view <- attr(x, "hypa_view")
  type <- match.arg(type %||% view$type %||% "all",
                    c("all", "over", "under"))
  order_by <- match.arg(order_by %||% view$order_by %||% "sig",
                        c("sig", "ratio", "freq", "path"))
  if (what == "pathways") {
    return(.ho_top(.ho_pathway_table(Nestimate::pathways(x, type = type)),
                   top))
  }
  if (what %in% c("over", "under")) {
    out <- .hypa_rename(.hypa_sort(x[[what]], what, order_by))
    rownames(out) <- NULL
    return(.ho_top(out, top))
  }
  if (what == "scores") {
    out <- x$scores
    key <- switch(order_by,
                  sig = .ho_order(pmin(out$p_under, out$p_over), out$path),
                  ratio = .ho_order(-abs(log(out$ratio)), out$path),
                  freq = .ho_order(-out$observed, out$path),
                  path = .ho_order(out$path))
    out <- .hypa_rename(out[key, , drop = FALSE])
    rownames(out) <- NULL
    return(.ho_top(out, top))
  }
  directions <- switch(type, all = c("over", "under"), over = "over",
                       under = "under")
  parts <- lapply(directions, \(dir) {
    d <- .hypa_sort(x[[dir]], dir, order_by)
    if (is.null(d) || !nrow(d)) return(NULL)
    p_adj <- if (dir == "over") d$p_adjusted_over else d$p_adjusted_under
    cols <- intersect(c("order", "path", "observed", "expected", "ratio"),
                      names(d))
    cbind(.hypa_rename(d[cols]), p_adj = p_adj, direction = dir,
          stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, Filter(Negate(is.null), parts))
  if (is.null(out)) {
    out <- data.frame(path = character(0L), count = numeric(0L),
                      expected = numeric(0L), ratio = numeric(0L),
                      p_adj = numeric(0L), direction = character(0L),
                      stringsAsFactors = FALSE)
  } else if (type == "all") {
    key <- switch(order_by,
                  sig = .ho_order(out$p_adj, out$path),
                  ratio = .ho_order(-abs(log(out$ratio)), out$path),
                  freq = .ho_order(-out$count, out$path),
                  path = .ho_order(out$path))
    out <- out[key, , drop = FALSE]
  }
  if (length(unique(out$order)) <= 1L) out$order <- NULL
  rownames(out) <- NULL
  .ho_top(out, top)
}

# The estimator's column names in the package vocabulary.
.hypa_rename <- function(d) {
  if (is.null(d)) return(d)
  .ho_rename(d, c(observed = "count", anomaly = "direction",
                  p_adjusted_under = "p_adj_under",
                  p_adjusted_over = "p_adj_over"))
}

# Sort one direction's table as the HYPA summary does: significance and
# ratio are read in that direction's own tail.
.hypa_sort <- function(d, dir, order_by) {
  if (is.null(d) || !nrow(d)) return(d)
  key <- switch(order_by,
                # the adjusted tail is the one reported: with several orders
                # the correction is not monotone in the raw tail
                sig = if (dir == "over") {
                  .ho_order(d$p_adjusted_over %||% d$p_over, d$p_over, d$path)
                } else {
                  .ho_order(d$p_adjusted_under %||% d$p_under, d$p_under,
                            d$path)
                },
                ratio = if (dir == "over") .ho_order(-d$ratio, d$path) else
                  .ho_order(d$ratio, d$path),
                freq = .ho_order(-d$observed, d$path),
                path = .ho_order(d$path))
  d[key, , drop = FALSE]
}

#' Wrap a character vector of pathways as a one-column table
#'
#' @param pathways Character vector, as the pathway extractors return it.
#' @return A data.frame with one row per pathway and the column `pathway`.
#' @noRd
.ho_pathway_table <- function(pathways) {
  data.frame(pathway = as.character(pathways), stringsAsFactors = FALSE)
}
