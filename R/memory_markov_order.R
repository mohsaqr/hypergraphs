# ---- hg_get() for the Markov order test ----
#
# markov_order() wraps the Nestimate estimator and returns its object
# unchanged (a net_markov_order, or a net_markov_order_group for a
# netobject_group); their tables are read here.

#' Extract tables from a grouped Markov order test
#'
#' @description
#' Combines the test tables from all groups into a single data frame,
#' with a `group` column identifying the group to which each row belongs.
#' This is the supported method for extracting results from a
#' `net_markov_order_group` object. Unlike the print method, which
#' displays each group separately, it provides a single table suitable
#' for comparisons across groups.
#'
#' @param x A `net_markov_order_group` object returned by [markov_order()]
#'   when applied to a `netobject_group` object.
#' @param what Character string specifying the table to return.
#'   `"orders"` (the default) returns one row per group and order.
#'   `"null"` returns the permutation null draws, with one row per
#'   group, order and replicate.
#' @param ... Must be empty. Unrecognized arguments raise a
#'   `hypergraphs_bad_input` error.
#' @param top Number of rows to retain from the beginning of the
#'   resulting table. Applied after all other processing.
#' @return A base `data.frame`. For `what = "orders"`, the data frame
#'   contains one row per group and order, with `group` as the first
#'   column, followed by the columns described in
#'   [hg_get.net_markov_order()]. For `what = "null"`, it contains one
#'   row per group, order and replicate, with columns `group`, `order`,
#'   `replicate` and `g2`. If the group is empty, a zero-row data frame
#'   with the corresponding columns is returned.
#' @examples
#' seqs <- list(c("a", "b", "a", "c"), c("b", "a", "c", "a"))
#' fit <- markov_order(seqs, max_order = 2L, n_perm = 20L, seed = 1L)
#' hg_get(fit)
#' @export
hg_get.net_markov_order_group <- function(x, what = c("orders", "null"),
                                          ..., top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_markov_order_group`")
  what <- .ho_match_what(what)
  groups <- names(x) %||% as.character(seq_along(x))
  parts <- Map(function(fit, label) {
    tab <- hg_get(fit, what = what)
    if (nrow(tab) == 0L) return(NULL)
    cbind(group = rep.int(label, nrow(tab)), tab, stringsAsFactors = FALSE)
  }, x, groups)
  out <- do.call(rbind, parts)
  if (is.null(out)) {
    # the full schema of the per-group tables, with no rows
    out <- if (identical(what, "orders")) {
      data.frame(group = character(0), order = integer(0),
                 log_likelihood = numeric(0), aic = numeric(0),
                 bic = numeric(0), df = integer(0), g2 = numeric(0),
                 p_value = numeric(0), p_asymptotic = numeric(0),
                 significant = logical(0), stringsAsFactors = FALSE)
    } else {
      data.frame(group = character(0), order = integer(0),
                 replicate = integer(0), g2 = numeric(0),
                 stringsAsFactors = FALSE)
    }
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}

#' Extract tables from a Markov order test
#'
#' @param x A `net_markov_order` object returned by [markov_order()].
#' @param ... Must be empty. Unrecognized arguments raise a
#'   `hypergraphs_bad_input` error.
#' @param what Character string specifying the table to return.
#'   `"orders"` (the default) returns the test results for each candidate
#'   order. `"null"` returns the corresponding permutation null
#'   distribution.
#' @return A data frame. For `what = "orders"`, the data frame contains
#'   one row per candidate order and the following columns:
#'   `order`, `log_likelihood`, `aic`, `bic`, `df`, `g2` (the
#'   likelihood-ratio statistic comparing the candidate order with the
#'   preceding order), `p_value` (the permutation p-value),
#'   `p_asymptotic` (the chi-squared p-value) and `significant`.
#'   For `what = "null"`, the data frame contains one row per
#'   permutation replicate and the columns `order`, `replicate` and
#'   `g2` (the likelihood-ratio statistic for the replicate under the
#'   null hypothesis).
#' @param top Integer or `NULL`. Number of rows to retain from the
#'   beginning of the table. Defaults to `NULL`, which retains all rows.
#' @examples
#' seqs <- list(c("a", "b", "a", "c", "a", "b"), c("b", "a", "c", "a", "b", "a"))
#' fit <- markov_order(seqs, max_order = 2L, n_perm = 20L, seed = 1L)
#' hg_get(fit)
#' hg_get(fit, what = "null", top = 5)
#' @export
hg_get.net_markov_order <- function(x, what = c("orders", "null"), ...,
                                    top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_markov_order`")
  what <- .ho_match_what(what)
  if (what == "orders") {
    out <- .ho_rename(x$test_table,
                      c(loglik = "log_likelihood", AIC = "aic", BIC = "bic",
                        p_permutation = "p_value"))
    rownames(out) <- NULL
    return(.ho_top(out, top))
  }
  nulls <- x$permutation_null
  if (!length(nulls)) {
    return(data.frame(order = integer(0), replicate = integer(0),
                      g2 = numeric(0), stringsAsFactors = FALSE))
  }
  # Null draws are named by order ("order_1", "order_2", ...); otherwise
  # fall back to position.
  numbered <- !is.null(names(nulls)) &&
    all(grepl("^(order_)?[0-9]+$", names(nulls)))
  ord <- if (numbered) {
    as.integer(sub("^order_", "", names(nulls)))
  } else {
    seq_along(nulls)
  }
  out <- do.call(rbind, Map(function(v, k) {
    data.frame(order = rep.int(k, length(v)),
               replicate = seq_along(v),
               g2 = as.numeric(v),
               stringsAsFactors = FALSE)
  }, nulls, ord))
  rownames(out) <- NULL
  .ho_top(out, top)
}
