# ---- hg_get() for net_path_dependence ----
#
# memory() wraps the Nestimate estimator and returns its object
# unchanged; its per-context table is read here.

#' Extract context-level statistics from a path-dependence analysis
#'
#' @param x A `net_path_dependence` object returned by [memory()].
#' @param what Character string specifying the table to return.
#'   Currently, only `"contexts"` is supported.
#' @param ... Must be empty. Unknown arguments raise `hypergraphs_bad_input`.
#' @param min_count Integer specifying the minimum number of observations
#'   required to include a context, or `NULL` to impose no minimum.
#' @param flips Logical or `NULL`. If `TRUE`, retain only contexts for
#'   which the most probable next state differs from the first-order
#'   prediction. If `FALSE`, retain only contexts for which the
#'   predictions agree. The default, `NULL`, retains all contexts.
#' @param sort_by If `"kl"` (the default), sort contexts by decreasing
#'   Kullback-Leibler divergence between the order-k and first-order
#'   distributions. If `NULL`, retain the construction order.
#' @param top Integer specifying the maximum number of rows to return
#'   after filtering and sorting. The default, `NULL`, returns all rows.
#'   Invalid values of `min_count`, `flips`, `sort_by` or `top` raise
#'   `hypergraphs_bad_input`.
#' @return A `data.frame` with one row per context and the following
#'   columns:
#'   \describe{
#'     \item{`context`}{The sequence of states defining the context.}
#'     \item{`count`}{The number of times the context was observed.}
#'     \item{`entropy_first_order`}{The entropy of the next-state
#'       distribution conditional on the last state of the context.}
#'     \item{`entropy_order_k`}{The entropy of the next-state
#'       distribution conditional on the entire context.}
#'     \item{`entropy_drop`}{The difference between `entropy_first_order`
#'       and `entropy_order_k`.}
#'     \item{`kl`}{The Kullback-Leibler divergence of the order-k
#'       next-state distribution from the first-order distribution.}
#'     \item{`top_first_order`}{The most probable next state under
#'       the first-order distribution.}
#'     \item{`top_order_k`}{The most probable next state under
#'       the order-k distribution.}
#'     \item{`flips`}{Logical indicating whether `top_first_order`
#'       and `top_order_k` differ.}
#'   }
#' @examples
#' # one sequence per row
#' wide <- data.frame(t1 = c("a", "x", "a", "x"), t2 = c("b", "b", "b", "b"),
#'                    t3 = c("c", "d", "c", "d"), t4 = c("a", "x", "a", "x"),
#'                    t5 = c("b", "b", "b", "b"), t6 = c("c", "d", "c", "d"))
#' pd <- memory(wide, order = 2, min_count = 1)
#' hg_get(pd)
#' hg_get(pd, flips = TRUE)
#' @export
hg_get.net_path_dependence <- function(x, what = "contexts", ...,
                                       min_count = NULL, flips = NULL,
                                       sort_by = "kl", top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_path_dependence`")
  .ho_match_what(what, "contexts")
  out <- .ho_rename(x$contexts,
                    c(n = "count", H_order1 = "entropy_first_order",
                      H_orderk = "entropy_order_k", H_drop = "entropy_drop",
                      KL = "kl", top_o1 = "top_first_order",
                      top_ok = "top_order_k"))
  if (!is.null(min_count)) {
    min_count <- .ho_check_count(min_count, "min_count")
    out <- out[out$count >= min_count, , drop = FALSE]
  }
  if (!is.null(flips)) {
    flips <- .hon_check_flag(flips, "flips")
    out <- out[out$flips %in% flips, , drop = FALSE]
  }
  if (!is.null(sort_by)) {
    sort_by <- .hon_check_choice(sort_by, "kl", "sort_by")
    out <- out[.ho_order(-out[[sort_by]], out$context), , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}
