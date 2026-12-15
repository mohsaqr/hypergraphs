# ---- Hypergraph construction (EG-4) -------------------------------------
# Build a hypergraph from a network's clique structure, optionally retaining
# pairwise edges. Foundation for higher-order analyses (centrality, walks,
# contagion, public-goods games).

#' Build a hypergraph from the cliques of a network
#'
#' @description
#' `hypergraph(type = "cliques")`, or for short `hypergraph_cliques()`,
#' builds a hypergraph from a pairwise network by promoting its k-cliques
#' (k >= 3) to k-hyperedges. Each k-clique is independently included as a k-hyperedge
#' with probability `p`. Optionally retains the underlying pairwise edges as
#' 2-hyperedges. Foundation for higher-order analyses.
#'
#' @param net A `netobject`, `cograph_network`, `tna` model,
#'   `simplicial_complex`, or numeric adjacency / weight matrix (dense, or a
#'   sparse `Matrix`). Directed inputs are symmetrised by the underlying
#'   clique enumerator.
#' @param p Probability in `[0, 1]` that each k-clique with k >= 3 becomes a
#'   k-hyperedge. Default `1` (deterministic - every found clique is
#'   included).
#' @param type Hyperedge enumeration. `"clique"` (default) promotes
#'   k-cliques in the binarised adjacency to k-hyperedges. A metric
#'   Vietoris-Rips construction is \strong{not implemented}; `"vr"` /
#'   `"rips"` are accepted by `match.arg` but raise an error rather than
#'   silently aliasing `"clique"`.
#' @param include_pairwise Logical. Include 2-edges from the input network as
#'   2-hyperedges. Default `TRUE`. Set `FALSE` for a "fully higher-order"
#'   hypergraph containing only k-hyperedges with k >= 3.
#' @param max_size One whole number >= 2. Maximum hyperedge size to extract.
#'   Default `3L` (triangles only). `4L` also includes 4-cliques as
#'   4-hyperedges, etc. A fraction is refused, not truncated.
#' @param threshold Numeric. Edge weight cutoff used to binarise the
#'   adjacency for clique enumeration. Default `0` (any non-zero weight is
#'   an edge).
#' @param seed Optional integer for reproducible Bernoulli sampling when
#'   `0 < p < 1`.
#'
#' @return A `net_hg` with `print`, `summary` and `plot` methods.
#'   An argument out of range, or an input of a class the constructor does
#'   not read, raises `hypergraphs_bad_input`.
#'   [hg_get()] returns one row per hyperedge (named `h1`, `h2`, ...), and
#'   `what = "nodes"` and `what = "memberships"` return the nodes and the
#'   node-hyperedge pairs; [hg_measures()] gives the distribution of
#'   hyperedge sizes.
#'
#' @details
#' The construction follows Burgio, Matamalas, Gomez & Arenas (2020) on
#' simplicial / hypergraph contagion. For each k-clique with k >= 3 found in
#' the underlying graph (via [simplicial()]), an independent
#' Bernoulli(`p`) trial decides whether that clique becomes a k-hyperedge.
#' Underlying pairwise edges are always retained when
#' `include_pairwise = TRUE`, so the resulting hypergraph contains both the
#' original 2-edge structure and the sampled higher-order interactions.
#'
#' At the limits:
#' \itemize{
#'   \item `p = 0` with `include_pairwise = TRUE` reproduces the input
#'     pairwise network as a hypergraph of size-2 edges.
#'   \item `p = 1` with `include_pairwise = FALSE` returns a fully
#'     higher-order hypergraph containing only the k-hyperedges (k >= 3)
#'     found in the network's clique complex.
#' }
#'
#' @seealso [simplicial()] (underlying clique enumeration).
#'
#' @examples
#' set.seed(1)
#' people <- c("A", "B", "C", "D", "E", "F", "G", "H")
#' adj <- matrix(stats::rbinom(64, 1, 0.5), 8, 8,
#'               dimnames = list(people, people))
#' diag(adj) <- 0
#' adj <- (adj + t(adj)) > 0
#' hg <- hypergraph_cliques(adj, p = 1, max_size = 3L)
#' print(hg)
#' summary(hg)
#'
#' @references
#' Burgio, G., Matamalas, J. T., Gomez, S., & Arenas, A. (2020). Evolution
#' of cooperation in the presence of higher-order interactions: from
#' networks to hypergraphs. \emph{Entropy} 22(7), 744.
#' \doi{10.3390/e22070744}
#'
#' @export
hypergraph_cliques <- function(net,
                              p = 1,
                              type = c("clique", "vr", "rips"),
                              include_pairwise = TRUE,
                              max_size = 3L,
                              threshold = 0,
                              seed = NULL) {
  type <- match.arg(type)
  if (type == "vr" || type == "rips") {
    .thg_bad_input(paste0(
      "hypergraph_cliques() builds hyperedges from the cliques of a ",
      "network (type = \"clique\"). A Vietoris-Rips complex is built from ",
      "points or distances by simplicial(type = \"vr\")."))
  }
  p <- .ho_check_number(p, "p", min = 0, max = 1)
  if (!is.logical(include_pairwise) || length(include_pairwise) != 1L ||
      is.na(include_pairwise)) {
    .thg_bad_input("`include_pairwise` must be TRUE or FALSE")
  }
  max_size <- .ho_check_count(max_size, "max_size", min = 2)
  threshold <- .ho_check_number(threshold, "threshold")
  if (!is.null(seed)) .ho_local_seed(seed)

  # ---- Get adjacency + node names from any supported input ------------
  parsed <- .hg_extract_adj(net)
  adj    <- parsed$adj
  nodes  <- parsed$nodes
  n      <- length(nodes)

  # ---- Find all simplices (cliques) up to max_size --------------------
  sc <- simplicial(adj, type = type, threshold = threshold,
                         max_dim = max_size - 1L)
  simplices <- sc$simplices

  sizes   <- vapply(simplices, length, integer(1L))
  edges_2 <- simplices[sizes == 2L]

  # k>=3 simplices: sampled with prob p
  hi_simp <- simplices[sizes >= 3L & sizes <= max_size]
  sampled_hi <- if (length(hi_simp) == 0L || p <= 0) {
    list()
  } else if (p >= 1) {
    hi_simp
  } else {
    keep <- as.logical(stats::rbinom(length(hi_simp), 1L, p))
    hi_simp[keep]
  }

  hyperedges <- if (include_pairwise) c(edges_2, sampled_hi) else sampled_hi
  m <- length(hyperedges)

  # ---- Build incidence matrix [n_nodes x n_hyperedges] ----------------
  if (m == 0L) {
    incidence <- matrix(0L, nrow = n, ncol = 0L,
                        dimnames = list(nodes, NULL))
  } else {
    incidence <- matrix(0L, nrow = n, ncol = m,
                        dimnames = list(nodes, paste0("h", seq_len(m))))
    # One (node, hyperedge) cell per membership. Hyperedges hold sorted
    # distinct node indices, so no cell is written twice.
    incidence[cbind(unlist(hyperedges, use.names = FALSE),
                    rep.int(seq_len(m), lengths(hyperedges)))] <- 1L
  }

  # ---- Size distribution ----------------------------------------------
  he_sizes <- vapply(hyperedges, length, integer(1L))
  size_dist <- if (length(he_sizes)) {
    tab <- table(he_sizes)
    out <- as.integer(tab)
    names(out) <- paste0("size_", names(tab))
    out
  } else {
    integer(0L)
  }

  structure(
    list(
      hyperedges        = hyperedges,
      incidence         = incidence,
      nodes             = nodes,
      n_nodes           = n,
      n_hyperedges      = m,
      size_distribution = size_dist,
      params = list(
        source           = "hypergraph_cliques",
        type             = type,
        p                = p,
        include_pairwise = include_pairwise,
        max_size         = max_size,
        threshold        = threshold,
        seed             = seed
      )
    ),
    class = "net_hg"
  )
}

# ---- Internal helpers --------------------------------------------------

#' Extract symmetric numeric adjacency + node names from any supported input
#' @noRd
.hg_extract_adj <- function(net) {
  if (inherits(net, "simplicial_complex")) {
    nodes <- net$nodes
    n     <- length(nodes)
    adj   <- matrix(0, n, n, dimnames = list(nodes, nodes))
    edge_simp <- Filter(function(s) length(s) == 2L, net$simplices)
    if (length(edge_simp)) {
      ends <- do.call(rbind, edge_simp)
      adj[rbind(ends, ends[, 2:1, drop = FALSE])] <- 1
    }
    return(list(adj = adj, nodes = nodes))
  }

  if (inherits(net, c("netobject", "cograph_network", "tna"))) {
    w <- .hg_aligned_matrix(net$weights)
    nm <- if (!is.null(net$nodes$name)) {
      net$nodes$name
    } else if (!is.null(net$nodes$label)) {
      net$nodes$label
    } else if (!is.null(net$nodes$id)) {
      as.character(net$nodes$id)
    } else if (!is.null(rownames(w))) {
      rownames(w)
    } else {
      sprintf("V%d", seq_len(nrow(w)))
    }
    nm <- as.character(nm)
    if (length(nm) != nrow(w)) {
      .thg_bad_input(sprintf(
        "the network names %d nodes but its weight matrix has %d rows",
        length(nm), nrow(w)))
    }
    nm <- .ho_check_ids(nm, "node names")
    rownames(w) <- colnames(w) <- nm
    return(list(adj = w, nodes = nm))
  }

  if (methods::is(net, "Matrix")) net <- as.matrix(net)
  if (is.matrix(net) && (is.numeric(net) || is.logical(net))) {
    net <- .hg_aligned_matrix(net)
    nm <- rownames(net) %||% sprintf("V%d", seq_len(nrow(net)))
    storage.mode(net) <- "double"
    rownames(net) <- colnames(net) <- nm
    return(list(adj = net, nodes = nm))
  }

  .thg_bad_input(sprintf(paste0(
    "`net` must be a netobject, cograph_network, tna model, ",
    "simplicial_complex, or numeric matrix, not an object of class %s"),
    paste(class(net), collapse = "/")))
}

# A square adjacency whose row and column labels name the same nodes in the
# same order. Labels are identities: columns labelled as a permutation of the
# rows are reordered to match them, never relabelled, and labels that are
# missing, empty, repeated or name different nodes on the two sides are
# refused. One side labelled lends its labels to the other. Values must be
# finite (or logical).
.hg_aligned_matrix <- function(w) {
  if (!is.matrix(w) && !methods::is(w, "Matrix")) {
    .thg_bad_input("a network's weights must be a matrix")
  }
  w <- as.matrix(w)
  if (nrow(w) != ncol(w)) {
    .thg_bad_input(sprintf("the adjacency matrix must be square, not %d x %d",
                           nrow(w), ncol(w)))
  }
  if (is.numeric(w) && any(!is.finite(w))) {
    .thg_bad_input("the adjacency matrix must hold finite values")
  }
  rows <- rownames(w)
  cols <- colnames(w)
  if (!is.null(rows)) rows <- .ho_check_ids(rows, "row names")
  if (!is.null(cols)) cols <- .ho_check_ids(cols, "column names")
  if (!is.null(rows) && !is.null(cols) && !identical(rows, cols)) {
    if (!setequal(rows, cols)) {
      .thg_bad_input(paste0("the row and column names of the adjacency ",
                            "matrix name different nodes"))
    }
    w <- w[, match(rows, cols), drop = FALSE]
  }
  labels <- rows %||% cols
  if (!is.null(labels)) dimnames(w) <- list(labels, labels)
  w
}

# ---- S3 methods ---------------------------------------------------------

#' @param x A `net_hg` object (for `print`).
#' @param object A `net_hg` object (for `summary`).
#' @param n Number of rows of the default table to print. Default `10`.
#' @param ... Additional arguments (ignored).
#' @return The input `x` invisibly.
#' @rdname hypergraph_cliques
#' @export
print.net_hg <- function(x, n = 10L, ...) {
  sizes <- sub("^size_", "", names(x$size_distribution))
  cat(sprintf("Hypergraph: %d nodes, %d hyperedges%s\n",
              x$n_nodes, x$n_hyperedges,
              if (length(sizes)) {
                sprintf(" (sizes %s)",
                        paste(sprintf("%s: %d", sizes, x$size_distribution),
                              collapse = ", "))
              } else ""))
  if (identical(x$params$source, "hypergraph_window") &&
      !is.null(x$params$mode)) {
    cat(sprintf(
      "Source: windows of rows, window = %d, %s (%d windows from %d sequences)\n",
      x$params$window, x$params$mode,
      x$params$n_windows, x$params$n_sequences))
  } else if (identical(x$params$source, "hypergraph_window")) {
    cat(sprintf(
      "Source: windowed sequences, window = %d, step = %d (%d windows from %d sequences)\n",
      x$params$window, x$params$step,
      x$params$n_windows, x$params$n_sequences))
  } else if (identical(x$params$source, "hypergraph_membership")) {
    cat(sprintf("Source: group membership (node = %s, hyperedge = %s)\n",
                x$params$node, x$params$hyperedge))
  } else if (identical(x$params$source, "clustered_sequences")) {
    cat(sprintf("Source: state sets of clustered sequences (%s per group)\n",
                .thg_set_rule(x$params)))
  } else if (identical(x$params$source, "frame_sets")) {
    cat(sprintf(paste0("Source: sets of %s per %s, counted %s ",
                       "(%s per group)\n"),
                x$params$node, x$params$hyperedge,
                if (is.null(x$params$group)) "over all of them" else
                  paste("within each", x$params$group),
                .thg_set_rule(x$params)))
  } else if (identical(x$params$source, "topic_sets")) {
    cat(sprintf(paste0("Source: topic combinations of %d documents ",
                       "(share >= %g; at least %d topic%s; %s per ",
                       "group%s)\n"),
                sum(x$group_sizes$sequences), x$params$threshold,
                x$params$min_size,
                if (x$params$min_size == 1L) "" else "s",
                .thg_set_rule(x$params),
                if (is.null(x$params$group)) "" else
                  sprintf(", within each %s", x$params$group)))
  } else if (identical(x$params$source, "random_hypergraph")) {
    cat(sprintf("Source: random %s model\n", x$params$model))
  } else if (identical(x$params$source, "dual_hypergraph")) {
    cat("Source: dual of a hypergraph (nodes and hyperedges swapped)\n")
  } else if (identical(x$params$source, "hypergraph_cliques")) {
    cat(sprintf(
      "Source: network %ss (p = %.2f, include_pairwise = %s, max_size = %d)\n",
      x$params$type, x$params$p,
      x$params$include_pairwise, x$params$max_size))
  }
  .ho_print_table(x, n)
  invisible(x)
}

#' Tables of a hypergraph
#'
#' One row per hyperedge: its identifier, size (number of distinct member
#' states), the member states, and its weight (for hypergraphs built by
#' [hypergraph_window()], the number of windows collapsed into the
#' hyperedge; `NA` for the other constructors, whose hyperedges are
#' unweighted).
#'
#' @param x A `net_hg` object.
#' @param ... Leave empty. Unknown arguments raise `hypergraphs_bad_input`.
#' @param sort_by Rank from largest to smallest by `"size"` or `"weight"`
#'   on `"edges"`, `"degree"` on `"nodes"`, or `"weight"` on `"memberships"`.
#'   `NULL` keeps construction order. The `"sets"`, `"state_counts"` and
#'   `"edge_data"` tables have a fixed order.
#' @param what `"edges"` (default) for one row per hyperedge, `"nodes"`
#'   for one row per node, or `"memberships"` for one row per node-in-
#'   hyperedge cell of the incidence matrix. A hypergraph of clustered
#'   sequences ([hypergraph_membership()] on a clustering of sequences) also has
#'   `"sets"` and `"state_counts"`. `"edge_data"` returns the per-hyperedge
#'   attribute table a constructor attached.
#' @return A data.frame. For `what = "edges"`, one row per hyperedge with
#'   columns `hyperedge` (character id), `size` (integer), `members`
#'   (the member nodes, comma separated), and, for a hypergraph of windows
#'   ([hypergraph_window()]), `weight` (the number of windows with that
#'   member set). `sort_by` is `"size"`, or `"weight"` where it exists. For `what = "nodes"`, one row per node with columns `node`
#'   and `degree` (the number of hyperedges it belongs to), plus `block`
#'   for a hypergraph with planted blocks ([random_hypergraph()] with `type = "sbm"`); `sort_by =
#'   "degree"` orders it. For `what = "memberships"`, one row per non-zero
#'   incidence cell with columns `node`, `hyperedge` and `weight` (the
#'   incidence value: 1 for a binary hypergraph, the summed weight for a
#'   weighted one), in hyperedge order; `sort_by = "weight"` orders it.
#'   For `what = "sets"`, one row per hyperedge with `group`, `hyperedge`,
#'   `set` (the states joined by `" + "`), `size`, `count` (sequences of the
#'   group with exactly that set) and `share` (`count` over the group's
#'   sequences), in group order and decreasing count. For
#'   `what = "state_counts"`, one row per group and state with `group`,
#'   `node`, `count` (sequences of the group containing the state) and
#'   `share`. For `what = "edge_data"`, one row per hyperedge with `edge`
#'   and its attributes; asking for it of a hypergraph without an attribute
#'   table raises `hypergraphs_bad_input`.
#' @param top Integer or `NULL`. Return only the first `top` rows,
#'   applied after any filter and after `sort_by`, so `sort_by` and
#'   `top` compose. Default `NULL` returns every row.
#' @examples
#' hg <- hypergraph_window(list(s1 = c("a", "b", "a", "c")), window = 2L)
#' hg_get(hg)
#' hg_get(hg, sort_by = "weight")
#' hg_get(hg, sort_by = "weight", top = 3)
#' hg_get(hg, what = "nodes", sort_by = "degree")
#' hg_get(hg, what = "memberships")
#' @export
hg_get.net_hg <- function(x, what = c("edges", "nodes", "memberships",
                                      "sets", "state_counts", "edge_data"),
                          ...,
                          sort_by = NULL, top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_hg`")
  what <- .ho_match_what(what)
  if (identical(what, "edge_data")) {
    if (is.null(x[[what]])) {
      .thg_bad_input(sprintf(
        "`what = \"%s\"`: this hypergraph carries no %s table", what, what))
    }
    out <- as.data.frame(x[[what]], stringsAsFactors = FALSE)
    rownames(out) <- NULL
    return(.ho_top(out, top))
  }
  if (what %in% c("sets", "state_counts")) {
    if (is.null(x$group_sizes)) {
      .thg_bad_input(sprintf(
        "`what = \"%s\"` needs a hypergraph of clustered sequences (hypergraph_membership() on a net_mmm, net_clustering or netobject_group)",
        what))
    }
    sequences <- stats::setNames(x$group_sizes$sequences, x$group_sizes$group)
    group_rank <- stats::setNames(seq_along(sequences), names(sequences))
    if (identical(what, "state_counts")) {
      out <- x$state_counts
      out$share <- out$count / sequences[out$group]
      out <- out[.ho_order(group_rank[out$group], -out$count, out$node), , drop = FALSE]
    } else {
      edge_data <- x$edge_data
      out <- data.frame(
        group = edge_data$group,
        hyperedge = as.character(edge_data$edge),
        set = edge_data$set,
        size = lengths(x$hyperedges)[match(edge_data$edge, colnames(x$incidence))],
        count = edge_data$count,
        stringsAsFactors = FALSE
      )
      out$share <- out$count / sequences[out$group]
      out <- out[.ho_order(group_rank[out$group], -out$count, out$set), , drop = FALSE]
    }
    out$share <- unname(out$share)
    rownames(out) <- NULL
    return(.ho_top(out, top))
  }
  if (identical(what, "memberships")) {
    nodes <- x$nodes %||% rownames(x$incidence) %||%
      sprintf("n%d", seq_len(x$n_nodes))
    hyperedges <- colnames(x$incidence) %||%
      sprintf("h%d", seq_len(x$n_hyperedges))
    cells <- Matrix::which(x$incidence != 0, arr.ind = TRUE)
    out <- data.frame(
      node = as.character(nodes[cells[, 1L]]),
      hyperedge = as.character(hyperedges[cells[, 2L]]),
      weight = as.numeric(x$incidence[cells]),
      stringsAsFactors = FALSE
    )
    out <- out[.ho_order(cells[, 2L], cells[, 1L]), , drop = FALSE]
    if (!is.null(sort_by)) {
      .hg_check_sort_by(sort_by, "weight")
      out <- out[.ho_order(-out$weight, out$hyperedge, out$node), , drop = FALSE]
    }
    rownames(out) <- NULL
    return(.ho_top(out, top))
  }
  if (identical(what, "nodes")) {
    # sprintf(), not paste0(): paste0("n", integer(0)) is "n", a node that an
    # empty hypergraph does not have
    nodes <- x$nodes %||% rownames(x$incidence) %||%
      sprintf("n%d", seq_len(x$n_nodes))
    degree <- if (x$n_hyperedges > 0L) {
      as.integer(Matrix::rowSums(x$incidence > 0))
    } else {
      rep(0L, x$n_nodes)
    }
    out <- data.frame(node = as.character(nodes), degree = degree,
                      stringsAsFactors = FALSE)
    if (!is.null(x$blocks)) out$block <- as.integer(x$blocks)
    if (!is.null(sort_by)) {
      .hg_check_sort_by(sort_by, "degree")
      out <- out[.ho_order(-out$degree, out$node), , drop = FALSE]
      rownames(out) <- NULL
    }
    return(.ho_top(out, top))
  }
  out <- data.frame(
    hyperedge = colnames(x$incidence) %||%
      sprintf("h%d", seq_len(x$n_hyperedges)),
    size = lengths(x$hyperedges),
    members = vapply(x$hyperedges,
                     function(idx) paste(x$nodes[idx], collapse = ", "),
                     character(1L)),
    stringsAsFactors = FALSE
  )
  # a hyperedge weight exists only where windows were counted; a hypergraph
  # of observed groups has none, and a column of NA would say nothing
  if (!is.null(x$window_counts)) out$weight <- as.numeric(x$window_counts)
  if (!is.null(sort_by)) {
    .hg_check_sort_by(sort_by, intersect(c("weight", "size"), names(out)))
    out <- out[.ho_order(-out[[sort_by]], out$hyperedge), , drop = FALSE]
    rownames(out) <- NULL
  }
  .ho_top(out, top)
}

# `sort_by` must name one of the sortable columns of the table asked for.
.hg_check_sort_by <- function(sort_by, sortable) {
  if (!is.character(sort_by) || length(sort_by) != 1L ||
      !sort_by %in% sortable) {
    .thg_bad_input(sprintf("`sort_by` must be one of %s for this table",
                           paste(sprintf("\"%s\"", sortable), collapse = ", ")))
  }
  invisible(sort_by)
}

#' @return A data.frame, one row per node: `node`, `degree` (the number of
#'   hyperedges the node belongs to), returned invisibly. The printed
#'   summary gives the number of nodes, of hyperedges and of distinct sets
#'   of nodes among them, and the mean and largest size: `summary(x)`
#'   prints the summary and nothing else; assign the result to keep the table.
#' @rdname hypergraph_cliques
#' @export
summary.net_hg <- function(object, ...) {
  he_sizes <- vapply(object$hyperedges, length, integer(1L))
  cat("Hypergraph summary\n")
  cat(sprintf("  Nodes:         %d\n", object$n_nodes))
  cat(sprintf("  Hyperedges:    %d\n", object$n_hyperedges))
  # hyperedges holding the same set of nodes count once here
  cat(sprintf("  Distinct sets: %d\n",
              length(.hg_distinct_sets(object)$sets)))
  if (length(he_sizes)) {
    cat(sprintf("  Mean size:     %.2f\n", mean(he_sizes)))
    cat(sprintf("  Max size:      %d\n", max(he_sizes)))
  }

  nodes <- if (!is.null(object$nodes)) object$nodes else
    rownames(object$incidence)
  if (is.null(nodes)) nodes <- sprintf("n%d", seq_len(object$n_nodes))
  if (object$n_hyperedges > 0L) {
    deg <- as.integer(Matrix::rowSums(object$incidence > 0))
  } else {
    deg <- rep(0L, object$n_nodes)
  }
  invisible(data.frame(node = as.character(nodes), degree = deg,
                       stringsAsFactors = FALSE, row.names = NULL))
}

# The rule that kept the counted sets, for print(): the `top` count, the
# minimum support `min_share`, both, or every set.
.thg_set_rule <- function(params) {
  top <- params$top %||% Inf
  share <- params$min_share
  support <- if (is.null(share)) NULL else
    sprintf("sets of at least %s%%", format(100 * share, trim = TRUE))
  if (top < 1) {
    coverage <- sprintf("cumulative %s%% coverage",
                        format(100 * top, trim = TRUE))
    if (is.null(support)) coverage else paste(coverage, support, sep = "; ")
  } else if (is.finite(top) && !is.null(support)) {
    sprintf("top %d %s", as.integer(top), support)
  } else if (is.finite(top)) {
    sprintf("top %d", as.integer(top))
  } else {
    support %||% "all sets"
  }
}
