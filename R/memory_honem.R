# ---- hg_get() for net_honem ----
#
# honem() returns the embedding object of the HONEM builder unchanged; its
# tables are read here.

#' Extract tables from a higher-order network embedding
#'
#' @param x A `net_honem` object created by [honem()].
#' @param what Character string specifying the table to return:
#'   `"embeddings"` (default) for node coordinates or `"variance"`
#'   for the singular values of the embedding dimensions.
#' @param ... Must be empty. Unknown arguments cause a
#'   `hypergraphs_bad_input` error.
#' @param top Integer or `NULL`. Maximum number of rows to return.
#'   Defaults to `NULL`, which returns all rows.
#' @return A data frame whose structure depends on `what`:
#'   - `"embeddings"`: one row per higher-order node, with column `node`
#'     followed by one coordinate column per embedding dimension (`dim1`,
#'     `dim2`, ...).
#'   - `"variance"`: one row per embedding dimension, with columns
#'     `dimension`, `singular_value` and `proportion`. The proportion is
#'     the squared singular value of the dimension divided by the sum of
#'     the squared singular values of the `dim` retained dimensions.
#'     The proportions therefore sum to 1 regardless of how much of the
#'     full spectrum is retained, unless all retained singular values
#'     are zero. In that case, as for a network without edges, all
#'     proportions are zero and the embedding contains no variance.
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' emb <- honem(hon(seqs, max_order = 2), dim = 2)
#' hg_get(emb)
#' hg_get(emb, what = "variance")
#' @export
hg_get.net_honem <- function(x, what = c("embeddings", "variance"), ...,
                             top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_honem`")
  what <- .ho_match_what(what)
  if (what == "variance") {
    energy <- x$singular_values^2
    total <- sum(energy)
    # a zero spectrum has no variance to share out: every share is 0
    proportion <- if (total > 0) energy / total else energy * 0
    return(.ho_top(data.frame(
      dimension      = seq_along(x$singular_values),
      singular_value = as.numeric(x$singular_values),
      proportion     = as.numeric(proportion),
      stringsAsFactors = FALSE
    ), top))
  }
  emb <- x$embeddings
  out <- data.frame(node = x$nodes, stringsAsFactors = FALSE)
  emb_df <- as.data.frame(emb, stringsAsFactors = FALSE)
  names(emb_df) <- paste0("dim", seq_len(ncol(emb)))
  out <- cbind(out, emb_df)
  rownames(out) <- NULL
  .ho_top(out, top)
}
