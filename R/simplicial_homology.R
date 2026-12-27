# ---- hg_get() for persistent_homology ----
#
# hg_homology() wraps the Nestimate estimator and returns its object
# unchanged; its tables are read here.

#' Extract tables from a persistent homology result
#'
#' @param x A `persistent_homology` object returned by [hg_homology()].
#' @param ... Unused. Unknown arguments raise `hypergraphs_bad_input`.
#' @param what The table to extract: `"persistence"` (the default) for
#'   the persistence diagram, or `"betti"` for the Betti curves across
#'   the filtration.
#' @param dimension Integer specifying the homological dimension to
#'   retain, or `NULL` to retain all dimensions.
#' @param sort_by The order of features in the persistence diagram.
#'   The default, `NULL`, preserves the construction order.
#'   Use `"persistence"` to place the longest-lived features first.
#'   Only applicable when `what = "persistence"`.
#' @param top Integer specifying the maximum number of rows to return.
#'   Applied after filtering and sorting, so it can be combined with
#'   `sort_by` to select the longest-lived features. The default,
#'   `NULL`, returns all remaining rows.
#' @return A data frame whose structure depends on `what`:
#'   \describe{
#'     \item{`"persistence"`}{One row per feature, with columns
#'       `dimension`, `birth`, `death`, and `persistence`.}
#'     \item{`"betti"`}{One row per filtration threshold and homological
#'       dimension, with columns `threshold`, `dimension`, and `betti`.}
#'   }
#'
#' @examples
#' set.seed(1)
#' w <- matrix(runif(36), 6, 6, dimnames = list(letters[1:6], letters[1:6]))
#' w <- (w + t(w)) / 2
#' diag(w) <- 0
#' ph <- hg_homology(w, n_steps = 10)
#' hg_get(ph, sort_by = "persistence")
#' hg_get(ph, what = "betti", dimension = 0)
#' @export
hg_get.persistent_homology <- function(
    x, what = c("persistence", "betti"), ..., dimension = NULL,
    sort_by = NULL, top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `persistent_homology`")
  what <- .ho_match_what(what)
  out <- if (what == "betti") x$betti_curve else x$persistence
  if (!is.null(dimension)) {
    dimension <- .ho_check_count(dimension, "dimension", min = 0)
    out <- out[out$dimension == dimension, , drop = FALSE]
  }
  if (!is.null(sort_by)) {
    sort_by <- .sc_choice(sort_by, "persistence", "sort_by")
    if (what == "betti") {
      stop(errorCondition(
        "`sort_by` applies only to what = \"persistence\"",
        class = "hypergraphs_bad_input", call = NULL))
    }
    out <- out[.ho_order(-out$persistence, out$dimension, out$birth), ,
               drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}
