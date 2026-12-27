# Dual hypergraph: swap the vertex and hyperedge roles. For a bag text
# hypergraph this is exactly the nodes = "doc"/"word" flip, available on a
# fitted object without re-tokenizing.

#' Dual of a hypergraph
#'
#' Returns the dual of a hypergraph by interchanging vertices and hyperedges
#' and transposing the weighted incidence matrix.
#'
#' For a bag-based [text_hypergraph()], taking the dual is identical to
#' constructing the hypergraph with the opposite `nodes` setting. This
#' identity is verified by tests and allows document-level and word-level
#' analyses to use the same constructed hypergraph.
#'
#' Duals of window-based and k-nearest neighbour hypergraphs are returned as
#' plain `net_hg` objects because their corpus bookkeeping does not have a
#' meaningful interpretation in the dual.
#'
#' @param hg A hypergraph created by [text_hypergraph()] or
#'   [knn_hypergraph()], or any `net_hg` object.
#' @return A hypergraph with the transposed incidence matrix of `hg`.
#'   Sparsity and all rows and columns are preserved. Isolated vertices become
#'   empty hyperedges, and empty hyperedges become isolated vertices.
#'   Consequently, taking the dual twice recovers the original incidence
#'   matrix.
#'
#'   For bag-based text hypergraphs (dense or sparse), the result is a
#'   `text_hypergraph` with the opposite `nodes` setting. Otherwise, the
#'   result is a `net_hg` object.
#'
#'   Hyperedge metadata (`edge_data` and window counts) is not retained
#'   because it describes hyperedges that become vertices in the dual.
#'   The result can be used with all `hg_*` functions.
#' @examples
#' hg <- text_hypergraph(c(a = "salt and soup", b = "soup and stars"))
#' dual <- dual_hypergraph(hg)
#' dual
#' hg_measures(dual, what = "edges")
#' @export
dual_hypergraph <- function(hg) {
  .thg_check_hg(hg)
  sparse <- .thg_is_sparse(hg)
  # The dual is the transpose of the whole incidence, so an isolated vertex
  # becomes an empty hyperedge and an empty hyperedge an isolated vertex;
  # every other field is derived from that transpose, on both storages.
  incidence <- if (sparse) Matrix::t(hg$incidence) else t(hg$incidence)
  dual <- .thg_from_incidence(
    incidence,
    params = list(source = "dual_hypergraph", sparse = sparse)
  )
  if (inherits(hg, "text_hypergraph") &&
      identical(hg$text$construction, "bag")) {
    dual$text <- hg$text
    dual$text$nodes <- if (identical(hg$text$nodes, "doc")) "word" else "doc"
    class(dual) <- c("text_hypergraph", class(dual))
  }
  dual
}
