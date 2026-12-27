# ---- hg_get() for net_markov_stability ----
#
# hg_markov_stability() wraps the Nestimate estimator and returns its object
# unchanged: list(stability = <rounded per-state table>, mpt = <net_mpt:
# matrix, stationary, return_times, states>). The "passage_time" and
# "stationary" tables are read from the unrounded `mpt` component; the
# "states" table is the estimator's, which rounds its columns (4 / 2
# decimals).

#' Extract tables from a Markov stability analysis
#'
#' @param x A `net_markov_stability` object returned by
#'   [hg_markov_stability()], or a `net_markov_stability_group` object
#'   returned when the input is a `netobject_group`.
#' @param ... Must be empty. Unknown arguments raise `hypergraphs_bad_input`.
#' @param what Character string specifying the table to return:
#'   `"states"` (the default) for state-level statistics,
#'   `"passage_time"` for passage times between ordered pairs of states, or
#'   `"stationary"` for the stationary distribution and return times.
#' @param sort_by A column name of the selected table by which to sort the
#'   rows, or `NULL` (the default) to retain their construction order.
#' @param decreasing Logical. If `TRUE` (the default), sort in decreasing
#'   order; otherwise, sort in increasing order. Ties are resolved by
#'   sorting in ascending order of `state`, or of `from` followed by `to`
#'   for the passage time table, whichever direction `decreasing` sets.
#' @param from,to Character vectors specifying the origin and destination
#'   states, respectively, when `what = "passage_time"`.
#'   The default, `NULL`, includes all states. Supplying either argument
#'   for another table, or specifying a state not present in the chain,
#'   raises `hypergraphs_bad_input`.
#' @param top Integer specifying the maximum number of rows to return,
#'   or `NULL` to return all rows. Applied after table selection,
#'   filtering and sorting.
#' @return A base `data.frame` with columns depending on `what`:
#'   \describe{
#'     \item{`"states"`}{One row per state, with columns `state`,
#'       `persistence`, `stationary`, `return_time`, `sojourn_time`,
#'       `avg_time_to_others` and `avg_time_from_others`. Values are
#'       returned as stored by the estimator, with probabilities rounded
#'       to four decimal places and times to two.}
#'     \item{`"passage_time"`}{One row per ordered pair of states,
#'       with columns `from`, `to` and `steps`.}
#'     \item{`"stationary"`}{One row per state, with columns `state`,
#'       `stationary` and `return_time`.}
#'   }
#'   Values in the passage time and stationary distribution tables are
#'   unrounded.
#'
#'   For a `net_markov_stability_group` object, the tables for individual
#'   groups are combined row-wise, with `group` as the first column.
#'   Filtering by `from` and `to` and sorting by `sort_by` are performed
#'   within each group. The `top` argument applies to the combined table.
#' @examples
#' P <- matrix(c(0.5, 0.3, 0.2,
#'               0.2, 0.5, 0.3,
#'               0.1, 0.4, 0.5), 3, 3, byrow = TRUE,
#'             dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
#' ms <- hg_markov_stability(P)
#' hg_get(ms, sort_by = "stationary")
#' hg_get(ms, what = "passage_time", from = "A")
#' hg_get(ms, what = "stationary")
#' @export
hg_get.net_markov_stability <- function(x, what = c("states",
                                                    "passage_time",
                                                    "stationary"), ...,
                                        sort_by = NULL,
                                               decreasing = TRUE,
                                               from = NULL, to = NULL,
                                               top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_markov_stability`")
  what <- .ho_match_what(what)
  .hon_check_flag(decreasing, "decreasing")
  if (!identical(what, "passage_time") && (!is.null(from) || !is.null(to))) {
    stop(errorCondition(
      sprintf(paste0("`from` and `to` filter the passage table; ",
                     "what = \"%s\" has no from/to columns. ",
                     "Use what = \"passage_time\"."), what),
      class = "hypergraphs_bad_input", call = NULL))
  }
  mpt <- x$mpt
  .hms_check_states(from, "from", mpt$states)
  .hms_check_states(to, "to", mpt$states)

  out <- switch(
    what,
    states = .ho_rename(x$stability, c(stationary_prob = "stationary")),
    stationary = data.frame(
      state           = mpt$states,
      stationary      = unname(mpt$stationary),
      return_time     = unname(mpt$return_times),
      stringsAsFactors = FALSE
    ),
    passage_time = {
      M <- mpt$matrix
      data.frame(
        from  = rep(rownames(M), times = ncol(M)),
        to    = rep(colnames(M), each  = nrow(M)),
        steps = as.vector(M),
        stringsAsFactors = FALSE
      )
    }
  )
  if (!is.null(from)) out <- out[out$from %in% from, , drop = FALSE]
  if (!is.null(to))   out <- out[out$to %in% to, , drop = FALSE]

  if (!is.null(sort_by)) {
    if (!(is.character(sort_by) && length(sort_by) == 1L &&
          sort_by %in% names(out))) {
      .ho_bad_input(sprintf("`sort_by` must be one column of the table: %s",
                            paste(names(out), collapse = ", ")))
    }
    # Primary key signed so one ascending order() serves both directions;
    # xtfrm() makes a character column sortable the same way. The row key
    # breaks ties deterministically and stays ascending either way.
    primary <- xtfrm(out[[sort_by]])
    if (decreasing) primary <- -primary
    keys <- if (identical(what, "passage_time")) {
      list(out$from, out$to)
    } else {
      list(out$state)
    }
    out <- out[do.call(.ho_order, c(list(primary), keys)), , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}

#' Validate a from/to state filter against the chain's states
#'
#' @param states `NULL` or the character vector the caller passed.
#' @param arg Argument name, for the message.
#' @param known Character vector of the chain's states.
#' @return `NULL`, invisibly; raises `hypergraphs_bad_input` on bad input.
#' @noRd
.hms_check_states <- function(states, arg, known) {
  if (is.null(states)) return(invisible(NULL))
  if (!is.character(states) || !length(states) || anyNA(states)) {
    stop(errorCondition(
      sprintf("`%s` must be a non-empty character vector of states.", arg),
      class = "hypergraphs_bad_input", call = NULL))
  }
  unknown <- setdiff(states, known)
  if (length(unknown)) {
    stop(errorCondition(
      sprintf("`%s` names state(s) the chain does not have: %s.", arg,
              paste(unknown, collapse = ", ")),
      class = "hypergraphs_bad_input", call = NULL))
  }
  invisible(NULL)
}

# A netobject_group gives one analysis per group; its tables are the
# per-group tables stacked under a `group` column.
#' @rdname hg_get.net_markov_stability
#' @export
hg_get.net_markov_stability_group <- function(x, what = c("states",
                                                          "passage_time",
                                                          "stationary"),
                                              ..., sort_by = NULL,
                                              decreasing = TRUE,
                                              from = NULL, to = NULL,
                                              top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_markov_stability_group`")
  what <- .ho_match_what(what)
  groups <- names(x) %||% as.character(seq_along(x))
  parts <- Map(\(fit, label) {
    tab <- hg_get.net_markov_stability(fit, what = what, sort_by = sort_by,
                                       decreasing = decreasing, from = from,
                                       to = to)
    cbind(group = rep.int(label, nrow(tab)), tab, stringsAsFactors = FALSE)
  }, x, groups)
  out <- do.call(rbind, unname(parts))
  rownames(out) <- NULL
  .ho_top(out, top)
}
