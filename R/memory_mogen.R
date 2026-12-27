# ---- hg_get() for net_mogen ----
#
# mogen() returns the multi-order generative model unchanged; its tables are
# read here. "paths" replaces a raw-data path counter: the k-step path counts
# are the counts the fitted order-(k - 1) layer already holds, so they are
# read off the model rather than recomputed from the sequences.

#' Extract tables from a multi-order generative model
#'
#' @param x A `net_mogen` object returned by [mogen()].
#' @param what Character string specifying the table to return:
#'   `"orders"` (the default) for model selection statistics by order,
#'   `"transitions"` for fitted transition probabilities in a model
#'   layer, `"paths"` for observed path frequencies, or `"pathways"`
#'   for layer transitions represented as pathways (e.g., `"a b -> c"`).
#'   Pathways can be converted to simplices using [simplicial()].
#' @param ... For `what = "pathways"`, `min_prob` specifies the minimum
#'   transition probability to include (default `0`). Other additional
#'   arguments raise `hypergraphs_bad_input`.
#' @param order Integer specifying the model layer to extract when
#'   `what = "transitions"` or `"pathways"`. Must be between `0` and the
#'   highest order of the model, inclusive. The default, `NULL`, uses
#'   the selected order. Both tables are empty for order `0`, as this
#'   layer has no memory or transitions. Supplying `order`, `k` or
#'   `min_count` for a table to which the argument does not apply
#'   raises `hypergraphs_bad_input`.
#' @param k Integer vector specifying the path lengths, measured in
#'   states, when `what = "paths"`. Each length must be between `2`
#'   and one more than the highest order of the model, inclusive.
#'   For example, use `k = 3` for paths of three states or `k = 2:4`
#'   for paths of two to four states. The default, `2`, corresponds
#'   to single transitions.
#' @param min_count Integer specifying the minimum number of
#'   observations required to include a transition when
#'   `what = "transitions"` or `"pathways"`. Defaults to `1`.
#' @param top Integer specifying the maximum number of rows to return
#'   after filtering. The default, `NULL`, returns all rows.
#' @return A `data.frame` with columns depending on `what`:
#'   \describe{
#'     \item{`"orders"`}{One row per candidate model order, with columns
#'       `order`, `log_likelihood`, `aic`, `bic`, `df`, `layer_df`,
#'       `p_value` and `optimal`. The logical column `optimal` is `TRUE`
#'       for the selected order.}
#'     \item{`"transitions"`}{One row per transition, with columns
#'       `path`, `count`, `probability`, `from` and `to`.}
#'     \item{`"paths"`}{One row per distinct observed path of each
#'       length specified by `k`, with columns `k`, `path`, `count`
#'       and `proportion`. The proportion is the fraction of all
#'       observed paths of length `k` accounted for by that path,
#'       rounded to four decimal places. Rows are grouped by path
#'       length and sorted by decreasing frequency, with ties
#'       resolved alphabetically. The `top` argument applies separately
#'       to each path length.}
#'     \item{`"pathways"`}{One row per transition, with a single
#'       column, `pathway`.}
#'   }
#'
#'   In the model selection table, `layer_df` is the number of free
#'   parameters in the layer of the given order. It is calculated as
#'   the number of paths of `order` transitions allowed by the observed
#'   first-order network, minus the number of rows in the layer's
#'   transition matrix. For a complete network, this reduces to the
#'   number of free parameters in a Markov chain of order \eqn{k},
#'   \eqn{|V|^k (|V| - 1)}{|V|^k (|V| - 1)}. The column `df` gives
#'   the sum of `layer_df` over all layers from order 0 to `order`.
#'
#'   The column `p_value` contains the p-value of the likelihood-ratio
#'   test comparing the model of highest order `order` with the model
#'   of highest order `order - 1`, using `layer_df` degrees of freedom.
#'   It is `NA` at orders 0 and 1, where the models are not nested,
#'   or when the test statistic or `layer_df` is non-positive.
#'
#'   When `criterion = "lrt"`, the selected order is the highest order
#'   with a `p_value` below `lrt_alpha`, or 1 if no such order exists.
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' mg <- mogen(seqs, max_order = 2)
#' hg_get(mg)
#' hg_get(mg, what = "transitions", top = 5)
#' hg_get(mg, what = "paths", k = 3)
#' @export
hg_get.net_mogen <- function(x, what = c("orders", "transitions", "paths",
                                         "pathways"), ...,
                             order = NULL, k = 2L, min_count = 1L,
                             top = NULL) {
  what <- .ho_match_what(what)
  applies <- switch(what, orders = character(0L), paths = "k",
                    c("order", "min_count"))
  given <- c(order = !is.null(order), k = !missing(k),
             min_count = !missing(min_count))
  .hon_refuse_args(given[setdiff(names(given), applies)], what, "net_mogen")
  if (what == "pathways") {
    .hon_allowed_dots(list(...), "min_prob",
                      "hg_get(what = \"pathways\") on a `net_mogen`")
  } else {
    .ho_no_dots(..., .for = sprintf("hg_get(what = \"%s\") on a `net_mogen`", what))
  }
  if (what %in% c("transitions", "pathways")) {
    order <- .hmg_layer(x, order)
    min_count <- .ho_check_count(min_count, "min_count")
  }
  if (what == "transitions") {
    if (order == 0L) {
      # the order-0 layer is the state distribution: it has no transitions
      return(.ho_top(data.frame(path = character(0L), count = integer(0L),
                                probability = numeric(0L),
                                from = character(0L), to = character(0L),
                                stringsAsFactors = FALSE), top))
    }
    return(.ho_top(Nestimate::mogen_transitions(
      x, order = order, min_count = min_count), top))
  }
  if (what == "pathways") {
    return(.ho_top(.ho_pathway_table(Nestimate::pathways(
      x, order = order, min_count = min_count, ...)), top))
  }
  if (what == "paths") {
    if (!is.numeric(k) || !length(k) || anyNA(k)) {
      .ho_bad_input("`k` must be a non-empty numeric vector of path lengths")
    }
    tables <- lapply(unique(k), \(kk) {
      counts <- .ho_top(.hmg_path_counts(x, kk), top)
      data.frame(k = rep(as.integer(kk), nrow(counts)), counts,
                 stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, tables)
    rownames(out) <- NULL
    return(out)
  }
  out <- data.frame(
    order          = as.integer(x$orders),
    log_likelihood = as.numeric(x$log_likelihood),
    aic            = as.numeric(x$aic),
    bic            = as.numeric(x$bic),
    df             = as.integer(x$dof),
    layer_df       = as.integer(x$layer_dof),
    p_value        = as.numeric(x$lrt_p),
    stringsAsFactors = FALSE
  )
  out$optimal <- out$order == x$optimal_order
  rownames(out) <- NULL
  .ho_top(out, top)
}

#' The layer of a multi-order model to read: the selected order, or a
#' validated whole number from 0 to the highest fitted order
#' @noRd
.hmg_layer <- function(x, order) {
  if (is.null(order)) return(as.integer(x$optimal_order))
  max_order <- max(x$orders)
  if (!is.numeric(order) || length(order) != 1L || !is.finite(order) ||
      abs(order - round(order)) > sqrt(.Machine$double.eps) || order < 0 ||
      order > max_order) {
    .ho_bad_input(sprintf(paste0(
      "`order` must be one whole number from 0 to %d (the orders the ",
      "model fitted)"), max_order))
  }
  as.integer(order)
}

#' Path counts of length k read off a fitted multi-order model
#'
#' The order-(k - 1) layer of a MOGen model counts every transition between
#' overlapping (k - 1)-grams, i.e. every observed path of k states. The table
#' is laid out as a raw-data k-gram count: most frequent first, ties in
#' sorted path order, proportion of all k-state paths rounded to 4 decimals.
#'
#' @param x A `net_mogen`.
#' @param k Integer path length in states.
#' @return data.frame: path, count, proportion.
#' @noRd
.hmg_path_counts <- function(x, k) {
  max_k <- max(x$orders) + 1L
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k != round(k) ||
      k < 2L || k > max_k) {
    stop(errorCondition(
      sprintf(paste0("`k` must be a single whole number from 2 to %d (the ",
                     "model's highest order plus one); refit mogen() with a ",
                     "larger `max_order` for longer paths."), max_k),
      class = "hypergraphs_bad_input", call = NULL))
  }
  tr <- Nestimate::mogen_transitions(x, order = as.integer(k) - 1L,
                                     min_count = 1L)
  if (!nrow(tr)) {
    return(data.frame(path = character(0), count = integer(0),
                      proportion = numeric(0), stringsAsFactors = FALSE))
  }
  counts <- tapply(as.integer(tr$count), tr$path, sum)
  counts <- counts[.ho_sort(names(counts))]
  counts <- counts[.ho_order(as.integer(counts), decreasing = TRUE)]
  out <- data.frame(path = names(counts), count = as.integer(counts),
                    proportion = round(as.numeric(counts) / sum(counts), 4),
                    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}
