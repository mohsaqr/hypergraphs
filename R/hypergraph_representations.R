# The representation table of Coupette et al. (2024, Table 2): the same data
# read as a binary graph, a multi-graph, a binary hypergraph and a
# multi-hypergraph, with the edge count and degree statistics of each.

#' Compare graph and hypergraph representations
#'
#' Compares four representations of the same data:
#'
#' - `bg`: a binary graph with distinct edges.
#' - `mg`: a multigraph retaining edge multiplicities.
#' - `bh`: a binary hypergraph with distinct hyperedge member sets.
#' - `mh`: a multihypergraph retaining repeated hyperedge member sets as
#'   separate hyperedges.
#'
#' The graph representations are obtained by projecting the hypergraph onto
#' a graph. For collaboration data, the clique expansion connects every
#' pair of nodes belonging to the same hyperedge, such as members of a
#' tribunal. For citation data with hyperedge sources, the citation graph
#' connects each citing decision to every cited decision in its citation
#' block.
#'
#' The resulting degree statistics allow comparisons of node connectivity
#' across the four representations.
#'
#' In the citation multigraph (`mg`), each cited decision is counted once
#' per citation block because repeated citations within a block correspond
#' to a single hyperedge membership. For [gfcc_citations], this results in
#' 77,279 edges from 77,284 citation rows. Use the original citation rows
#' when individual citation occurrences need to be counted.
#'
#' @param hg A static hypergraph of class `net_hg`, typically a snapshot
#'   of a temporal hypergraph created by [hypergraph_temporal()].
#' @param graph Graph projection to use for the comparison. Either
#'   `"clique"` (default) or `"citation"`. The latter requires hyperedge
#'   sources. See [pairwise_network()].
#' @param edge_source For `graph = "citation"`, the source nodes of the
#'   hyperedges. Specify a hyperedge attribute name, a vector of source
#'   nodes in hyperedge order or named by hyperedge, or a data frame with
#'   `edge` and `source` columns. The default, `NULL`, uses the `source`
#'   hyperedge attribute. See [pairwise_network()].
#' @return A base data frame with one row per representation, in the order
#'   `bg`, `mg`, `bh`, `mh`, and the following columns:
#'
#'   - `representation`: representation identifier.
#'   - `type`: either `"graph"` or `"hypergraph"`.
#'   - `n_nodes`: number of nodes.
#'   - `n_edges`: number of edges or hyperedges.
#'   - `mean_degree`: mean node degree.
#'   - `median_degree`: median node degree.
#'
#'   For a directed citation graph, the data frame also includes
#'   `median_out_degree` and `median_in_degree`. The `mean_degree` column
#'   gives the mean out-degree, which equals the mean in-degree.
#'
#'   In a hypergraph, the degree of a node is the number of hyperedges
#'   containing it. Degree statistics include all nodes of the hypergraph,
#'   including those that do not belong to any hyperedge.
#' @examples
#' tribunals <- data.frame(
#'   member = c("p1", "a1", "a2", "p2", "a1", "a3", "p1", "a1", "a2"),
#'   case = rep(c("A", "B", "C"), each = 3)
#' )
#' hg <- hypergraph_membership(tribunals, node = "member", hyperedge = "case")
#' hg_representations(hg)
#' @export
hg_representations <- function(hg, graph = c("clique", "citation"),
                               edge_source = NULL) {
  .thg_check_hg(hg)
  graph <- match.arg(graph)
  b <- .thg_binary(hg$incidence)
  n <- hg$n_nodes

  multi_degree <- as.numeric(Matrix::rowSums(b))
  collapsed <- .thg_collapse_duplicate_edges(hg)
  binary_degree <- as.numeric(Matrix::rowSums(.thg_binary(collapsed$incidence)))
  hyper_rows <- data.frame(
    representation = c("bh", "mh"), type = "hypergraph", n_nodes = n,
    n_edges = c(collapsed$n_hyperedges, hg$n_hyperedges),
    mean_degree = c(mean(binary_degree), mean(multi_degree)),
    median_degree = c(stats::median(binary_degree), stats::median(multi_degree)),
    stringsAsFactors = FALSE
  )

  if (identical(graph, "clique")) {
    weighted <- .hg_projection(hg, type = "clique", weighted = FALSE,
                               what = "matrix")
    binary <- (weighted != 0) * 1
    graph_rows <- data.frame(
      representation = c("bg", "mg"), type = "graph", n_nodes = n,
      n_edges = c(sum(binary[upper.tri(binary)]), sum(weighted[upper.tri(weighted)])),
      mean_degree = c(mean(Matrix::rowSums(binary)), mean(Matrix::rowSums(weighted))),
      median_degree = c(stats::median(as.numeric(Matrix::rowSums(binary))),
                        stats::median(as.numeric(Matrix::rowSums(weighted)))),
      stringsAsFactors = FALSE
    )
  } else {
    directed <- lapply(c("collapse", "count"), function(dup) {
      .hg_projection(hg, type = "citation", what = "matrix",
                     duplicate_edges = dup, edge_source = edge_source,
                     directed = TRUE)
    })
    out_degree <- lapply(directed, function(w) as.numeric(Matrix::rowSums(w)))
    in_degree <- lapply(directed, function(w) as.numeric(Matrix::colSums(w)))
    graph_rows <- data.frame(
      representation = c("bg", "mg"), type = "graph",
      n_nodes = nrow(directed[[1L]]),
      n_edges = vapply(directed, function(w) sum(w), numeric(1L)),
      mean_degree = vapply(out_degree, mean, numeric(1L)),
      median_degree = vapply(seq_along(directed), function(i) {
        stats::median(out_degree[[i]] + in_degree[[i]])
      }, numeric(1L)),
      median_out_degree = vapply(out_degree, stats::median, numeric(1L)),
      median_in_degree = vapply(in_degree, stats::median, numeric(1L)),
      stringsAsFactors = FALSE
    )
    hyper_rows$median_out_degree <- NA_real_
    hyper_rows$median_in_degree <- NA_real_
  }
  out <- rbind(graph_rows, hyper_rows)
  out$n_edges <- as.integer(round(out$n_edges))
  rownames(out) <- NULL
  out
}
