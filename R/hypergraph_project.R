# The projection tier: hypergraph -> weighted graph, and hypergraph ->
# s-line graph. Both are pure incidence algebra. Results expose graph-shaped
# matrices and edge lists at the cograph boundary: hypergraphs owns these
# hypergraph transformations; cograph owns downstream graph analysis and
# plotting.

# Membership pattern of an incidence matrix, sparse or dense, weights dropped.
.thg_binary <- function(x) (x != 0) * 1

# Scale columns of an incidence matrix by `coef`, sparse or dense. The dense
# product is taken cell by cell: a matrix product with diag(coef) gives the
# same cells but builds a square matrix of the hyperedge count (3.4 GB for
# 20,000 hyperedges). The column names are dropped, as that product drops
# them.
.thg_scale_cols <- function(x, coef) {
  if (methods::is(x, "sparseMatrix")) {
    x %*% Matrix::Diagonal(x = coef)
  } else {
    scaled <- x * rep(as.numeric(coef), each = nrow(x))
    colnames(scaled) <- NULL
    scaled
  }
}

# Upper triangle of a symmetric weight matrix as a tidy edge list, sorted by
# (from, to) so the row order never depends on storage or input order. A
# sparse matrix is read through .thg_general_triplet(), which expands
# symmetric storage: a symmetric matrix stored as its lower triangle holds no
# cell with i < j, so reading its own triplets returned no pairs at all.
.thg_tidy_pairs <- function(w, labels) {
  labels <- as.character(labels %||% character(0L))
  if (methods::is(w, "sparseMatrix")) {
    triplet <- .thg_general_triplet(w)
    keep <- triplet@i < triplet@j & triplet@x != 0
    from <- labels[triplet@i[keep] + 1L]
    to <- labels[triplet@j[keep] + 1L]
    weight <- triplet@x[keep]
  } else {
    nz <- which(w != 0 & upper.tri(w), arr.ind = TRUE)
    from <- labels[nz[, "row"]]
    to <- labels[nz[, "col"]]
    weight <- as.numeric(w[nz])
  }
  out <- data.frame(from = from, to = to, weight = as.numeric(weight),
                    row.names = NULL)
  out <- out[.ho_order(out$from, out$to), , drop = FALSE]
  row.names(out) <- NULL
  out
}

#' Pairwise network projection of a hypergraph
#'
#' Projects a hypergraph onto a network of its nodes. Two nodes are joined
#' when they belong to a common hyperedge, and the weight of the edge is
#' determined by `type`.
#'
#' With `type = "clique"`, each hyperedge of size \eqn{|e|} joins all
#' \eqn{|e|(|e|-1)/2} unordered pairs of its members. The contribution of
#' a hyperedge to a pair is the product of the two members' incidence
#' weights. In an unweighted hypergraph, or with `weighted = FALSE`, every
#' contribution is one, and the weight of an edge is the number of
#' hyperedges containing both nodes.
#'
#' With `type = "association"`, the contribution of each hyperedge is
#' divided by its size minus one. The weight of an edge between nodes
#' \eqn{u} and \eqn{v} is
#'
#' \deqn{w(\{u,v\}) = \sum_{e \supseteq \{u,v\}} \frac{1}{|e| - 1}}
#'
#' Each hyperedge of size at least two contributes a total weight of one
#' to the edges incident on each of its members. Consequently, the weighted
#' degree of a node equals the number of such hyperedges containing it.
#' Hyperedges of size one contain no pairs and make no contribution.
#'
#' With `type = "citation"`, each hyperedge defines an edge from its source
#' node to each of its members. This converts a hypergraph of citation
#' blocks into an ordinary citation network. Repeated edges are either
#' counted to obtain edge weights (`duplicate_edges = "count"`) or
#' collapsed to obtain a binary network (`duplicate_edges = "collapse"`).
#' The network is undirected by default; set `directed = TRUE` to retain
#' the direction from source to member. In the undirected network, two
#' nodes that cite each other are joined by the sum of both counts with
#' `"count"` and by a weight of one with `"collapse"`.
#'
#' The resulting network can be plotted with cograph. It can also be passed
#' to [hypergraph()] to construct hyperedges from its cliques. Use
#' `hg_get()` to extract its edges.
#'
#' @param hg A hypergraph of class `net_hg`, such as one created by
#'   [hypergraph()] or [text_hypergraph()].
#' @param type Projection method: `"clique"` (default), `"association"`,
#'   or `"citation"`.
#' @param weighted Logical. For `type = "clique"` only, use the incidence
#'   weights (`TRUE`, the default) or the binary membership pattern
#'   (`FALSE`). Specifying this argument for another projection method
#'   is an error, as the other methods are based on membership.
#' @param duplicate_edges For `type = "association"` or `"citation"`,
#'   how to handle repeated hyperedges. With `"count"` (default), each
#'   occurrence contributes separately (a multi-hypergraph). With
#'   `"collapse"`, each distinct member set contributes once
#'   (a binary hypergraph).
#' @param self_association Logical. For `type = "association"`, include an
#'   additional source-to-member association term. This requires a source
#'   node for each hyperedge, supplied through `edge_source` or the `source`
#'   column of the hyperedge attributes
#'   (`hg_get(hg, what = "edge_data")`). For a source node `u`, each
#'   occurrence of a target node `v` in a hyperedge sourced by `u`
#'   contributes `1 / sum_e |e|`, where the sum of hyperedge sizes is
#'   taken over all hyperedges sourced by `u`.
#' @param edge_source Source node of each hyperedge. Specify the name of
#'   a hyperedge attribute column, a vector of length `n_hyperedges`,
#'   a named vector indexed by hyperedge, or a data frame with columns
#'   `edge` and `source`. Assigning different sources to the same hyperedge
#'   in a data frame raises a `hypergraphs_bad_input` error. If `NULL`, the
#'   hyperedge attribute column named `source` is used. Applies when
#'   `self_association = TRUE` or `type = "citation"`.
#' @param directed Logical. For `type = "citation"`, retain the direction
#'   from source to member. Defaults to `FALSE`.
#' @return An object of class `net_hg_pairwise`, which also inherits from
#'   `netobject` and `cograph_network`. It contains the weighted adjacency
#'   matrix (`weights`), nodes, and edges of the projection. The matrix has
#'   a zero diagonal and is symmetric unless `directed = TRUE`.
#'   `hg_get(x)` returns a data frame with one row per pair with non-zero
#'   weight and columns `from`, `to`, and `weight`, sorted by `from` and
#'   then by `to`.
#' @section Conditions:
#' A `hypergraphs_bad_input` error is raised if an argument does not apply
#' to the selected projection method or if a source node is missing for
#' any hyperedge when `self_association = TRUE` or `type = "citation"`.
#' @seealso [hg_line_graph()] for a projection onto hyperedges.
#' @examples
#' meetings <- data.frame(
#'   person = c("Alice", "Bob", "Carol", "Alice", "Bob", "Dave", "Eve"),
#'   meeting = c("m1", "m1", "m1", "m2", "m2", "m3", "m3"))
#' meeting_hg <- hypergraph(meetings, node = "person", hyperedge = "meeting")
#' meeting_network <- pairwise_network(meeting_hg)
#' hg_get(meeting_network)
#' association_network <- pairwise_network(meeting_hg, type = "association")
#' hg_get(association_network)
#' @export
pairwise_network <- function(hg, type = c("clique", "association", "citation"),
                             weighted = NULL,
                             duplicate_edges = c("count", "collapse"),
                             self_association = FALSE, edge_source = NULL,
                             directed = FALSE) {
  .thg_check_hg(hg)
  type <- match.arg(type)
  duplicate_edges <- match.arg(duplicate_edges)
  if (length(hg$nodes) == 0L) {
    stop(errorCondition(
      "the hypergraph has no nodes, so it has no pairwise network",
      class = c("hypergraphs_empty_result", "hypergraphs_bad_input"),
      call = NULL))
  }
  weights <- .hg_projection(hg, type = type, weighted = weighted,
                            what = "matrix", duplicate_edges = duplicate_edges,
                            self_association = self_association,
                            edge_source = edge_source, directed = directed)
  weights <- as.matrix(weights)
  storage.mode(weights) <- "double"
  net <- .wrap_netobject(weights, method = "pairwise_network",
                         directed = isTRUE(directed))
  net$params <- list(
    source = "pairwise_network",
    type = type,
    weighted = weighted %||% TRUE,
    duplicate_edges = duplicate_edges,
    self_association = self_association,
    n_hyperedges = hg$n_hyperedges,
    hypergraph_size_distribution = hg$size_distribution
  )
  # the distinct sets of two or more nodes, most frequent first, so plot()
  # can draw the sets the pairs came from over the network
  distinct <- .hg_distinct_sets(hg)
  shared <- lengths(distinct$sets) >= 2L
  net$hyperedge_sets <- lapply(distinct$sets[shared], \(s) hg$nodes[s])
  net$hyperedge_counts <- distinct$count[shared]
  class(net) <- unique(c("net_hg_pairwise", class(net)))
  net
}

# The distinct sets of nodes held by the hyperedges of a hypergraph, as
# sorted integer node indices, with the number of hyperedges holding exactly
# each set (its window counts summed for a hypergraph_window()). Most
# frequent first; ties by the set's node indices.
.hg_distinct_sets <- function(hg) {
  if (length(hg$hyperedges) == 0L) return(list(sets = list(), count = numeric(0)))
  sets <- lapply(hg$hyperedges, \(e) .ho_sort(as.integer(e)))
  keys <- vapply(sets, paste, character(1L), collapse = ",")
  weights <- if (length(hg$window_counts) == length(sets)) {
    as.numeric(hg$window_counts)
  } else {
    rep(1, length(sets))
  }
  counts <- tapply(weights, factor(keys, levels = unique(keys)), sum)
  order_by <- .ho_order(-as.numeric(counts), names(counts))
  list(sets = sets[match(names(counts), keys)][order_by],
       count = as.numeric(counts)[order_by])
}

#' @rdname hg_get
#' @export
hg_get.net_hg_pairwise <- function(x, what = c("edges", "nodes"), ...,
                                  sort_by = NULL, top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_hg_pairwise`")
  what <- .ho_match_what(what)
  labels <- rownames(x$weights)
  if (identical(what, "nodes")) {
    out <- data.frame(node = labels,
                      degree = as.integer(rowSums(x$weights != 0)),
                      strength = as.numeric(rowSums(x$weights)),
                      stringsAsFactors = FALSE)
    if (!is.null(sort_by)) {
      sort_by <- match.arg(sort_by, c("degree", "strength"))
      out <- out[.ho_order(-out[[sort_by]], out$node), , drop = FALSE]
    }
    rownames(out) <- NULL
    return(.ho_top(out, top))
  }
  out <- if (isTRUE(x$directed)) {
    nz <- which(x$weights != 0, arr.ind = TRUE)
    edges <- data.frame(from = labels[nz[, "row"]], to = labels[nz[, "col"]],
                        weight = as.numeric(x$weights[nz]),
                        stringsAsFactors = FALSE)
    edges[.ho_order(edges$from, edges$to), , drop = FALSE]
  } else {
    .thg_tidy_pairs(x$weights, labels)
  }
  if (!is.null(sort_by)) {
    sort_by <- match.arg(sort_by, "weight")
    out <- out[.ho_order(-out$weight, out$from, out$to), , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}

#' Print a pairwise hypergraph network
#'
#' Prints a summary of a network created by [pairwise_network()], including
#' the number of nodes and edges, the range of edge weights, and the edges
#' with the highest weights.
#'
#' @param x An object of class `net_hg_pairwise`, created by
#'   [pairwise_network()].
#' @param n Number of highest-weight edges to display. Defaults to `10`.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @examples
#' meetings <- data.frame(
#'   person = c("Alice", "Bob", "Carol", "Alice", "Bob", "Dave", "Eve"),
#'   meeting = c("m1", "m1", "m1", "m2", "m2", "m3", "m3"))
#' meeting_network <- pairwise_network(hypergraph(meetings, node = "person",
#'                                          hyperedge = "meeting"))
#' meeting_network
#' @export
print.net_hg_pairwise <- function(x, n = 10L, ...) {
  edges <- hg_get(x, sort_by = "weight")
  .ho_cat(sprintf("Pairwise network of a hypergraph: %s, %s (%s)\n",
                  .ho_n(nrow(x$weights), "node"), .ho_n(nrow(edges), "edge"),
                  if (isTRUE(x$directed)) "directed" else "undirected"))
  if (nrow(edges)) {
    .ho_cat(sprintf("Weights: %s to %s\n", .thg_comma(min(edges$weight)),
                    .thg_comma(max(edges$weight))))
    shown <- utils::head(edges, n)
    .ho_cat(sprintf("Strongest edges (%d of %d):\n", nrow(shown), nrow(edges)))
    print(shown, row.names = FALSE)
  }
  .ho_cat("hg_get() lists every edge; hg_get(what = \"nodes\") the nodes.\n")
  invisible(x)
}

#' Plot a pairwise hypergraph network
#'
#' Plots a network created by [pairwise_network()] using [cograph::splot()]
#' and the hypergraphs theme for pairwise networks.
#'
#' By default, nodes are arranged on an oval and drawn in opaque pale blue
#' (Okabe-Ito sky blue mixed with white), with subtle borders and node
#' names surrounded by white halos. Edges are gray, with widths scaled
#' by the square root of their weights.
#'
#' The order of nodes around the oval is determined by their angles in a
#' two-dimensional classical multidimensional scaling of the distances
#' \eqn{1 / \sqrt{w / \max w}}, where \eqn{w} denotes the edge weight.
#' This places nodes that share many hyperedges close together and reduces
#' crossings of high-weight edges.
#'
#' With `overlay = TRUE`, the most frequent hyperedge member sets are
#' displayed as shaded regions using [cograph::overlay_communities()].
#' A legend shows the number of hyperedges whose members are exactly
#' those in each displayed set.
#'
#' @param x An object of class `net_hg_pairwise`, created by
#'   [pairwise_network()].
#' @param overlay Logical. Overlay the most frequent hyperedge member
#'   sets on the network. Defaults to `FALSE`.
#' @param top Number of member sets to display when `overlay = TRUE`, in
#'   decreasing order of frequency. Defaults to `4`.
#' @param ... Named arguments overriding the plotting defaults described
#'   below. See [cograph::splot()] for additional plotting options. When
#'   `overlay = TRUE`, the plotting method supplies the overlay regions,
#'   colors, and outlines.
#'
#'   **Node and edge styles**
#'   \describe{
#'     \item{`label_cex`}{Size multiplier for node labels with white halos
#'       (default `0.8`).}
#'     \item{`labels`}{With `FALSE` (default), node labels are drawn by
#'       hypergraphs with white halos. Set to `TRUE` to use the default
#'       labels provided by [cograph::splot()].}
#'     \item{`layout`}{Node layout (default `"oval"`).}
#'     \item{`node_fill`}{Node fill color (default `"#B3DDF5"`).}
#'     \item{`node_size`}{Node size (default `7.5`).}
#'     \item{`edge_color`}{Edge color (default `"#5A5A5A"`).}
#'     \item{`edge_alpha`}{Edge opacity (default `0.55`).}
#'     \item{`edge_width_range`}{Minimum and maximum edge widths
#'       (default `c(0.4, 6)`). With the default
#'       `edge_scale_mode = "sqrt"`, edge widths are scaled by the
#'       square root of their weights.}
#'   }
#' @return `x`, invisibly. The plot is drawn using base graphics via
#'   cograph.
#' @examples
#' meetings <- data.frame(
#'   person = c("Alice", "Bob", "Carol", "Alice", "Bob", "Dave", "Eve"),
#'   meeting = c("m1", "m1", "m1", "m2", "m2", "m3", "m3"))
#' meeting_network <- pairwise_network(hypergraph(meetings, node = "person",
#'                                          hyperedge = "meeting"))
#' plot(meeting_network)
#' @export
plot.net_hg_pairwise <- function(x, overlay = FALSE, top = 4L, ...) {
  .sc_flag(overlay, "overlay")
  top <- .ho_check_count(top, "top")
  sets <- if (overlay) utils::head(x$hyperedge_sets, top) else list()
  if (length(sets) == 0L) {
    .hg_pairwise_draw(x$weights, directed = isTRUE(x$directed), ...)
    return(invisible(x))
  }
  counts <- utils::head(x$hyperedge_counts, top)
  names(sets) <- sprintf("%s: %s", .thg_comma(counts),
                         vapply(sets, paste, character(1L), collapse = ", "))
  .hg_pairwise_draw(x$weights, directed = isTRUE(x$directed), regions = sets,
                    key_title = "Most frequent sets (hyperedges holding exactly the set)",
                    ...)
  invisible(x)
}

# The hypergraphs theme for pairwise networks, as splot() arguments: an
# oval, pale blue nodes with a faint border, names drawn separately with a
# halo (labels = FALSE here), grey edges scaled by the square root of the
# weight. The colours are also registered with cograph as the theme
# "hypergraphs" (.onLoad), which splot() reads through `theme =`.
.hg_pairwise_theme <- function(directed = FALSE) {
  list(theme = "hypergraphs", layout = "oval", directed = directed,
       labels = FALSE, edge_label_style = "none",
       node_fill = "#B3DDF5", node_border_color = "#9CCBEA",
       node_border_width = 0.6, node_size = 7.5,
       edge_color = "#5A5A5A", edge_alpha = 0.55, edge_scale_mode = "sqrt",
       edge_width_range = c(0.4, 6), layout_margin = 0.2)
}

# The cograph theme carrying the colours of .hg_pairwise_theme().
.hg_cograph_theme <- function() {
  theme <- cograph::CographTheme$new(
    name = "hypergraphs", background = "white",
    node_fill = "#B3DDF5", node_border = "#9CCBEA",
    node_border_width = 0.6, edge_color = "#5A5A5A",
    edge_positive_color = "#5A5A5A", edge_negative_color = "#D55E00",
    edge_width = 1, label_color = "#1A1A1A", label_size = 10,
    title_color = "#1A1A1A", title_size = 14, legend_background = "white")
  # splot() reads the border as node_border_color
  theme$set("node_border_color", theme$get("node_border"))
  theme
}

# Draw a weight matrix in the pairwise theme: nodes reordered around the
# oval, optional shaded regions (named list of node-name vectors) with a key
# in a strip below, and haloed labels on top of everything.
.hg_pairwise_draw <- function(weights, directed = FALSE, regions = NULL,
                              key_title = NULL, label_cex = 0.8, ...) {
  weights <- as.matrix(weights)
  ring <- .hg_ring_order(weights)
  weights <- weights[ring, ring, drop = FALSE]
  args <- c(list(weights), utils::modifyList(
    .hg_pairwise_theme(directed = directed), list(...)))
  if (is.null(regions)) {
    drawn <- do.call(cograph::splot, args)
  } else {
    colours <- rep_len(.thg_okabe_ito, length(regions))
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par), add = TRUE, after = FALSE)
    graphics::layout(matrix(1:2, ncol = 1L),
                     heights = c(6, 0.6 + 0.3 * length(regions)))
    drawn <- do.call(cograph::overlay_communities,
                     c(args, list(communities = regions, blob_colors = colours,
                                  blob_alpha = 0.1, blob_linewidth = 1.2,
                                  blob_line_alpha = 0.9)))
  }
  if (isFALSE(args$labels)) {
    .hg_halo_text(drawn$nodes$plot_x, drawn$nodes$plot_y, drawn$nodes$label,
                  cex = label_cex)
  }
  if (!is.null(regions)) {
    graphics::par(mar = c(0, 0, 0, 0))
    graphics::plot.new()
    graphics::legend("top", legend = names(regions), bty = "n", cex = 0.8,
                     fill = grDevices::adjustcolor(colours, alpha.f = 0.3),
                     border = colours, title = key_title)
  }
  invisible(drawn)
}

# The order of the nodes around the oval: their angle in a two-dimensional
# classical scaling of 1 / sqrt(w / max w) (Gower 1966), ties by name. A
# network with fewer than three nodes, or no edges, keeps its order.
.hg_ring_order <- function(weights) {
  n <- nrow(weights)
  w <- abs(weights)
  w <- pmax(w, t(w))
  if (n < 3L || max(w) <= 0) return(seq_len(n))
  distance <- 1 / sqrt(pmax(w, min(w[w > 0])) / max(w))
  diag(distance) <- 0
  coords <- stats::cmdscale(distance, k = 2L)
  angle <- atan2(coords[, 2L], coords[, 1L])
  .ho_order(round(angle, 10), rownames(weights) %||% seq_len(n))
}

# Text with a halo: the labels drawn in the halo colour at 16 offsets
# around each position, then once on top.
.hg_halo_text <- function(x, y, labels, cex = 0.8, col = "#1A1A1A",
                          halo = "white", width = 0.12) {
  radius <- width * graphics::strheight("M", cex = cex)
  angles <- seq(0, 2 * pi, length.out = 17L)[-17L]
  graphics::text(rep(x, each = 16L) + radius * cos(angles),
                 rep(y, each = 16L) + radius * sin(angles),
                 rep(labels, each = 16L), cex = cex, col = halo)
  graphics::text(x, y, labels, cex = cex, col = col)
}

# The projection itself, shared by pairwise_network() and the internal callers (communities, temporal layers, representations,
# plots). `weighted = NULL` is the clique default (TRUE); a non-NULL value
# with another type is refused.
.hg_projection <- function(hg, type = c("clique", "association", "citation"),
                           weighted = NULL, what = c("matrix", "edges"),
                           duplicate_edges = c("count", "collapse"),
                           self_association = FALSE, edge_source = NULL,
                           directed = FALSE) {
  method <- match.arg(type)
  what <- .ho_match_what(what)
  duplicate_edges <- match.arg(duplicate_edges)
  if (!is.null(weighted) && !identical(method, "clique")) {
    stop(errorCondition(
      "`weighted` applies to `type = \"clique\"` only; the association and citation weightings are defined on membership, not on incidence weights",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  weighted <- weighted %||% TRUE
  flags <- list(weighted = weighted, self_association = self_association,
                directed = directed)
  bad_flag <- !vapply(flags, \(v) {
    is.logical(v) && length(v) == 1L && !is.na(v)
  }, logical(1L))
  if (any(bad_flag)) {
    .thg_bad_input(sprintf("`%s` must be TRUE or FALSE",
                           names(flags)[bad_flag][[1L]]))
  }
  if (identical(method, "clique") && !identical(duplicate_edges, "count")) {
    .thg_bad_input("`duplicate_edges` applies to `type = \"association\"` or `\"citation\"` only")
  }
  if (!identical(method, "association") && self_association) {
    .thg_bad_input("`self_association` requires `type = \"association\"`")
  }
  if (!identical(method, "citation") && directed) {
    .thg_bad_input("`directed` applies to `type = \"citation\"` only")
  }
  if (identical(method, "citation")) {
    return(.thg_citation_projection(hg, edge_source, duplicate_edges,
                                    directed, what))
  }
  incidence <- hg$incidence
  w <- if (identical(method, "clique")) {
    tcrossprod(if (weighted) incidence else .thg_binary(incidence))
  } else {
    b <- .thg_binary(incidence)
    b_projection <- b
    if (identical(duplicate_edges, "collapse") && ncol(b) > 1L) {
      signatures <- vapply(.thg_edge_members(b), paste, character(1L),
                            collapse = ",")
      b_projection <- b[, !duplicated(signatures), drop = FALSE]
    }
    cardinality <- Matrix::colSums(b_projection)
    # A singleton hyperedge has no pairs: contribute 0 rather than divide by 0.
    coef <- ifelse(cardinality > 1, 1 / (cardinality - 1), 0)
    tcrossprod(.thg_scale_cols(b_projection, coef), b_projection)
  }
  diag(w) <- 0
  nodes <- rownames(incidence)
  dimnames(w) <- list(nodes, nodes)

  if (self_association) {
    sources <- .thg_resolve_edge_source(hg, edge_source)
    all_nodes <- union(nodes, unique(sources))
    node_index <- match(nodes, all_nodes)
    source_index <- match(sources, all_nodes)
    b_original <- .thg_binary(incidence)
    if (methods::is(b_original, "sparseMatrix")) {
      nz <- Matrix::which(b_original != 0, arr.ind = TRUE)
    } else {
      nz <- which(b_original != 0, arr.ind = TRUE)
    }
    from <- source_index[nz[, "col"]]
    to <- match(nodes[nz[, "row"]], all_nodes)
    keep <- from != to
    from <- from[keep]
    to <- to[keep]
    source_total <- rowsum(rep(1, nrow(nz)), sources[nz[, "col"]],
                           reorder = FALSE)
    denom <- stats::setNames(source_total[, 1L], rownames(source_total))
    contribution <- 1 / unname(denom[sources[nz[, "col"]][keep]])

    sparse_result <- methods::is(w, "sparseMatrix")
    full <- Matrix::Matrix(0, nrow = length(all_nodes), ncol = length(all_nodes),
                           sparse = TRUE,
                           dimnames = list(all_nodes, all_nodes))
    full[node_index, node_index] <- w
    if (length(from)) {
      self_w <- Matrix::sparseMatrix(
        i = c(from, to), j = c(to, from),
        x = c(contribution, contribution),
        dims = c(length(all_nodes), length(all_nodes)),
        dimnames = list(all_nodes, all_nodes)
      )
      full <- full + self_w
    }
    w <- if (sparse_result) full else as.matrix(full)
    nodes <- all_nodes
  }

  diag(w) <- 0
  dimnames(w) <- list(nodes, nodes)
  if (identical(what, "matrix")) return(w)
  .thg_tidy_pairs(w, nodes)
}

# Source-to-member graph of a hypergraph with sources. Rows cite columns in
# the directed matrix; the undirected matrix is its symmetrisation, so a
# pair cited in both directions sums its counts. A collapsed network is
# binary, so it is made binary again after the two directions are added.
.thg_citation_projection <- function(hg, edge_source, duplicate_edges,
                                     directed, what) {
  sources <- .thg_resolve_edge_source(hg, edge_source)
  nodes <- rownames(hg$incidence)
  all_nodes <- .ho_sort(union(nodes, unique(sources)))
  b <- .thg_binary(hg$incidence)
  if (methods::is(b, "sparseMatrix")) {
    triplet <- methods::as(methods::as(b, "generalMatrix"), "TsparseMatrix")
    nz <- triplet@x != 0
    row <- triplet@i[nz] + 1L
    col <- triplet@j[nz] + 1L
  } else {
    idx <- which(b != 0, arr.ind = TRUE)
    row <- idx[, 1L]
    col <- idx[, 2L]
  }
  from <- match(sources[col], all_nodes)
  to <- match(nodes[row], all_nodes)
  keep <- from != to
  from <- from[keep]
  to <- to[keep]
  n <- length(all_nodes)
  w <- Matrix::sparseMatrix(i = from, j = to, x = rep(1, length(from)),
                            dims = c(n, n), dimnames = list(all_nodes, all_nodes))
  if (identical(duplicate_edges, "collapse")) w <- (w != 0) * 1
  if (!directed) {
    w <- w + Matrix::t(w)
    if (identical(duplicate_edges, "collapse")) w <- (w != 0) * 1
  }
  w <- Matrix::drop0(w)
  if (!methods::is(hg$incidence, "sparseMatrix")) w <- as.matrix(w)
  if (identical(what, "matrix")) return(w)
  if (directed) {
    triplet <- methods::as(methods::as(w, "sparseMatrix"), "TsparseMatrix")
    out <- data.frame(from = all_nodes[triplet@i + 1L], to = all_nodes[triplet@j + 1L],
                      weight = as.numeric(triplet@x), stringsAsFactors = FALSE)
    out <- out[.ho_order(out$from, out$to), , drop = FALSE]
    rownames(out) <- NULL
    return(out)
  }
  .thg_tidy_pairs(w, all_nodes)
}

# The hyperedge attribute columns `edge_source` can name, for a message.
.thg_source_columns <- function(columns) {
  if (length(columns) == 0L) {
    return("this hypergraph has no hyperedge attribute columns")
  }
  sprintf("its hyperedge attribute columns are %s",
          paste0("\"", columns, "\"", collapse = ", "))
}

.thg_resolve_edge_source <- function(hg, edge_source) {
  edges <- colnames(hg$incidence) %||% paste0("h", seq_len(hg$n_hyperedges))
  source <- edge_source
  # A single string names an attribute column of the hyperedges.
  if (is.character(source) && length(source) == 1L && is.null(names(source)) &&
      !is.null(hg$edge_data) && source %in% names(hg$edge_data)) {
    source <- stats::setNames(as.character(hg$edge_data[[source]]),
                              as.character(hg$edge_data$edge))
  }
  if (is.null(source) && !is.null(hg$edge_data) &&
      all(c("edge", "source") %in% names(hg$edge_data))) {
    source <- stats::setNames(as.character(hg$edge_data$source),
                              as.character(hg$edge_data$edge))
  }
  if (is.data.frame(source)) {
    if (!all(c("edge", "source") %in% names(source))) {
      .thg_bad_input("an `edge_source` data.frame needs `edge` and `source` columns")
    }
    source <- stats::setNames(as.character(source$source),
                              as.character(source$edge))
  }
  attribute_columns <- setdiff(names(hg$edge_data), "edge")
  if (is.character(source) && length(source) == 1L && is.null(names(source)) &&
      length(edges) != 1L) {
    .thg_bad_input(sprintf(
      "`edge_source = \"%s\"` is not a hyperedge attribute column; %s",
      source, .thg_source_columns(attribute_columns)))
  }
  if (is.null(source)) {
    .thg_bad_input(paste0(
      "`self_association = TRUE` and `type = \"citation\"` need one source ",
      "node per hyperedge: pass `edge_source` (a vector or named vector ",
      "keyed by hyperedge, a data frame with `edge` and `source` columns, or ",
      "the name of a hyperedge attribute column), or give the hyperedges a ",
      "`source` attribute column; ", .thg_source_columns(attribute_columns)))
  }
  if (!is.atomic(source)) .thg_bad_input("`edge_source` must be a vector or data.frame")
  if (!is.null(names(source))) {
    # one source per hyperedge: a hyperedge named twice with different
    # sources is refused rather than resolved by position
    source <- .thg_unique_assignment(source, "edge_source")
    missing_edges <- setdiff(edges, names(source))
    if (length(missing_edges)) {
      .thg_bad_input("the named `edge_source` vector does not cover every hyperedge")
    }
    source <- source[edges]
  } else if (length(source) != length(edges)) {
    .thg_bad_input("an unnamed `edge_source` must have one value per hyperedge")
  }
  source <- as.character(source)
  if (anyNA(source) || any(!nzchar(source))) {
    .thg_bad_input("every hyperedge must have a non-missing source")
  }
  unname(source)
}

#' The s-line graph of a hypergraph
#'
#' Constructs a graph whose vertices are the hyperedges of a hypergraph.
#' Two vertices are adjacent if the corresponding hyperedges share at least
#' `s` vertices. The weight of each graph edge is the number of shared
#' vertices.
#'
#' With `s = 1`, the result is the ordinary line graph. Larger values of `s`
#' require greater overlap between hyperedges and can be used to parametrize
#' walk-based measures on hyperedges.
#'
#' The ordinary line graph is the pairwise projection of the dual hypergraph.
#' Thus, `hg_line_graph(hg, s = 1)` returns the same pairs as
#' `pairwise_network(dual_hypergraph(hg), weighted = FALSE)`.
#'
#' @param hg A hypergraph of class `net_hg`, such as one created by
#'   [text_hypergraph()] or [knn_hypergraph()].
#' @param s A single integer of at least 1 specifying the minimum number of
#'   vertices that two hyperedges must share to be adjacent. The default, `1`,
#'   produces the ordinary line graph.
#' @param what Output format. Either `"edges"` (default) for an edge list
#'   or `"matrix"` for a symmetric overlap matrix suitable for graph analysis.
#' @return If `what = "edges"`, a base data frame with one row per unordered
#'   pair of hyperedges sharing at least `s` vertices. The columns are `from`
#'   and `to` (hyperedge names) and `weight` (the number of shared vertices).
#'   Rows are sorted by `from` and then by `to`. If no pair meets the overlap
#'   threshold, a zero-row data frame with the same columns is returned.
#'
#'   If `what = "matrix"`, a symmetric matrix with one row and column per
#'   hyperedge. Diagonal entries and overlaps below `s` are set to zero.
#'   The matrix is sparse if the incidence matrix of `hg` is sparse.
#' @seealso [pairwise_network()] for the projection onto vertices and
#'   [dual_hypergraph()] for interchanging vertices and hyperedges.
#' @examples
#' hg <- text_hypergraph(c(a = "salt and soup", b = "soup and stars",
#'                         c = "stars and salt"))
#' hg_line_graph(hg)
#' hg_line_graph(hg, s = 2)
#' @export
hg_line_graph <- function(hg, s = 1, what = c("edges", "matrix")) {
  .thg_check_hg(hg)
  what <- .ho_match_what(what)
  s <- .ho_check_count(s, "s")
  b <- .thg_binary(hg$incidence)
  overlap <- crossprod(b)
  diag(overlap) <- 0
  # Multiply by the threshold mask rather than index-assigning, which would
  # densify a sparse overlap matrix.
  overlap <- overlap * (overlap >= s)
  if (methods::is(overlap, "sparseMatrix")) overlap <- Matrix::drop0(overlap)
  edges <- colnames(hg$incidence) %||% character(0L)
  dimnames(overlap) <- list(edges, edges)
  if (identical(what, "matrix")) return(overlap)
  .thg_tidy_pairs(overlap, edges)
}
