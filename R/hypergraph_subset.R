# Sub-hypergraphs: keep chosen hyperedges, the hyperedges inside a node set,
# or the hyperedges of one source (the citation blocks of one decision).

# Rebuild the derived fields of a net_hg from a new incidence matrix
# (dense or sparse), keeping edge-level metadata aligned with the columns.
.thg_rebuild <- function(hg, incidence, keep_edges) {
  edge_names <- colnames(incidence)
  old_nodes <- hg$nodes
  hg$incidence <- incidence
  hg$nodes <- rownames(incidence)
  hg$n_nodes <- nrow(incidence)
  hg$n_hyperedges <- ncol(incidence)
  hg$hyperedges <- .thg_edge_members(incidence)
  hg$size_distribution <- .thg_size_distribution(hg$hyperedges)
  # node-aligned fields follow the kept rows by name: the planted blocks of a
  # random_hypergraph(type = "sbm") must describe the surviving nodes only
  if (!is.null(hg$blocks)) {
    hg$blocks <- stats::setNames(
      unname(hg$blocks)[match(hg$nodes, old_nodes)], hg$nodes
    )
  }
  if (!is.null(hg$edge_multiplicity)) {
    hg$edge_multiplicity <- hg$edge_multiplicity[keep_edges]
  }
  # the window counts of a window hypergraph are its hyperedge weights
  if (!is.null(hg$window_counts)) {
    hg$window_counts <- hg$window_counts[keep_edges]
  }
  if (!is.null(hg$edge_data)) {
    hg$edge_data <- hg$edge_data[
      match(edge_names, as.character(hg$edge_data$edge)), , drop = FALSE
    ]
    rownames(hg$edge_data) <- NULL
  }
  .thg_drop_backbone(hg)
}

# The description lengths of a backbone belong to the backbone as it was
# found, so a subset of one is a plain hypergraph, also when the subset
# holds every hyperedge.
.thg_drop_backbone <- function(hg) {
  if (inherits(hg, "net_hg_backbone")) {
    hg$backbone <- NULL
    class(hg) <- setdiff(class(hg), "net_hg_backbone")
  }
  hg
}

# Size distribution of a hyperedge member list, named "size_<k>" as every
# constructor names it; integer(0) when there are no hyperedges.
.thg_size_distribution <- function(hyperedges) {
  sizes <- lengths(hyperedges)
  if (!length(sizes)) return(integer(0L))
  size_tab <- table(sizes)
  stats::setNames(as.integer(size_tab), paste0("size_", names(size_tab)))
}

# A bare net_hg from an incidence matrix (dense or sparse), with every field
# the object contract requires derived from the matrix itself, so no row or
# column (isolated vertex, empty hyperedge) can be lost on the way.
.thg_from_incidence <- function(incidence, params) {
  hyperedges <- .thg_edge_members(incidence)
  structure(
    list(
      hyperedges = hyperedges,
      incidence = incidence,
      nodes = rownames(incidence) %||% character(0L),
      n_nodes = nrow(incidence),
      n_hyperedges = ncol(incidence),
      size_distribution = .thg_size_distribution(hyperedges),
      params = params
    ),
    class = "net_hg"
  )
}

# Member index vectors of every column, without touching one column at a
# time (which is slow on a sparse matrix with tens of thousands of columns).
.thg_edge_members <- function(incidence) {
  m <- ncol(incidence)
  if (m == 0L) return(list())
  if (methods::is(incidence, "sparseMatrix")) {
    triplet <- methods::as(methods::as(incidence, "generalMatrix"),
                           "TsparseMatrix")
    nz <- triplet@x != 0
    i <- triplet@i[nz] + 1L
    j <- triplet@j[nz] + 1L
  } else {
    nz <- which(incidence != 0, arr.ind = TRUE)
    i <- unname(nz[, 1L])
    j <- unname(nz[, 2L])
  }
  # sorted and distinct within each column by one sort of the cells, in
  # place of one sort per hyperedge
  in_order <- .ho_order(j, i)
  i <- i[in_order]
  j <- j[in_order]
  n <- length(i)
  if (n > 1L) {
    repeated <- c(FALSE, i[-1L] == i[-n] & j[-1L] == j[-n])
    i <- i[!repeated]
    j <- j[!repeated]
  }
  unname(split(i, factor(j, levels = seq_len(m))))
}

#' Subset a hypergraph
#'
#' Extracts a sub-hypergraph while preserving incidence weights, hyperedge
#' metadata, and multiplicities. Hyperedges can be selected by name,
#' member nodes, attribute values, or size.
#'
#' The `edges`, `nodes`, and `where` selectors can be used together. Only
#' hyperedges satisfying all supplied conditions are retained. The `nodes`
#' selector produces a node-induced sub-hypergraph by retaining only
#' hyperedges whose members are all in the specified node set. The `where`
#' selector filters hyperedges by their metadata. For example, in a
#' citation-block hypergraph, `where = c(citing = "153-001")` retains
#' the hyperedges associated with a single citing decision.
#'
#' @param hg A `net_hg` object, such as one returned by
#'   [hypergraph_membership()], [hg_snapshot()], or [text_hypergraph()].
#' @param edges Hyperedges to retain, specified as a character vector of
#'   hyperedge names or a data frame containing an `edge` column.
#'   This allows results from functions such as [hg_edge_centrality()]
#'   and [hg_edges()] to be supplied directly.
#' @param nodes Character vector of node names. Only hyperedges whose
#'   members are all in this vector are retained. The resulting node set
#'   consists of exactly the specified nodes.
#' @param where A named vector or list of hyperedge attribute values to
#'   retain. Each element corresponds to a column of the hyperedge
#'   metadata and specifies one or more acceptable values.
#'   [hypergraph_temporal()] retains attributes that are constant
#'   within each hyperedge.
#' @param size Numeric vector of hyperedge sizes to retain, measured by
#'   the number of distinct members. For example, `size = 3` retains
#'   hyperedges with exactly three members, producing the 3-uniform
#'   hypergraph required by [hg_motifs()].
#' @param component Character string specifying which connected components
#'   to retain. `"all"` (the default) retains every component;
#'   `"largest"` retains only the largest connected component.
#'   Two nodes are connected if they are joined by a chain of shared
#'   hyperedges. This option is useful for spectral clustering and label
#'   spreading, which require a connected hypergraph, or for text corpora
#'   containing documents that share no words with the remaining documents.
#'   Component selection is applied after the other filters.
#' @param drop_isolated Logical. If `TRUE` (the default), remove nodes
#'   that belong to no retained hyperedge. Ignored when `nodes` is supplied.
#' @return A `net_hg` object whose incidence matrix is the selected
#'   submatrix of the original incidence matrix. The result remains
#'   sparse if the original incidence matrix is sparse. Hyperedge
#'   metadata (`edge_data`), the multiplicities recorded by
#'   [hg_snapshot()], and window counts from [hypergraph_window()]
#'   are subset accordingly.
#'
#'   For a text hypergraph, the weight, document, sentence and vocabulary
#'   tables are subset as well. With the bag and sentence constructions
#'   their token counts (`n_tokens`, `n_types`, `count`, `doc_freq`) are
#'   taken again over the retained memberships, so they describe the
#'   subset. The window and nearest-neighbor constructions do not record
#'   the tokens of a document, and their tables keep the counts of the
#'   corpus as it was tokenized.
#'
#'   When labels for removed nodes are subsequently supplied to
#'   [hg_classify()], [hg_keywords()], or other functions that accept
#'   labels, those labels are set aside and a
#'   `hypergraphs_dropped_documents` warning is issued. This allows
#'   the original input table to be reused without manually removing
#'   entries for excluded nodes.
#' @examples
#' dat <- data.frame(
#'   member = c("a", "b", "c", "b", "c", "d", "d", "e"),
#'   event = c("e1", "e1", "e1", "e2", "e2", "e2", "e3", "e3"),
#'   kind = c("x", "x", "x", "x", "x", "x", "y", "y")
#' )
#' hg <- hypergraph_membership(dat, node = "member", hyperedge = "event")
#' hg_subset(hg, edges = c("e1", "e2"))
#' hg_subset(hg, nodes = c("b", "c", "d", "e"))
#' hg_subset(hg, where = c(kind = "y"))
#' hg_subset(hg, edges = c("e1", "e3"), component = "largest")
#' @export
hg_subset <- function(hg, edges = NULL, nodes = NULL, where = NULL,
                      size = NULL, component = c("all", "largest"),
                      drop_isolated = TRUE) {
  .thg_check_hg(hg)
  .ho_require(
    "`drop_isolated` must be TRUE or FALSE" =
      is.logical(drop_isolated) && length(drop_isolated) == 1L &&
      !is.na(drop_isolated)
  )
  if (!is.character(component) || !all(component %in% c("all", "largest"))) {
    .thg_bad_input("`component` must be \"all\" or \"largest\"")
  }
  component <- match.arg(component)
  no_filter <- is.null(edges) && is.null(nodes) && is.null(where) &&
    is.null(size)
  if (no_filter && identical(component, "all")) {
    .thg_bad_input(paste0("supply at least one of `edges`, `nodes`, `where`, ",
                          "`size` or `component = \"largest\"`"))
  }
  if (no_filter) return(.thg_largest_component(hg))
  if (!is.null(size) && (!is.numeric(size) || !length(size) ||
                          any(!is.finite(size)) || any(size < 1) ||
                          any(abs(size - round(size)) > sqrt(.Machine$double.eps)))) {
    .thg_bad_input("`size` must be a vector of positive whole member counts")
  }
  edge_names <- colnames(hg$incidence)
  keep_edge <- rep(TRUE, hg$n_hyperedges)

  if (!is.null(edges)) {
    if (is.data.frame(edges)) {
      if (!"edge" %in% names(edges)) {
        .thg_bad_input("an `edges` data.frame needs an `edge` column")
      }
      edges <- edges$edge
    }
    edges <- unique(as.character(edges))
    unknown <- setdiff(edges, edge_names)
    if (length(unknown)) {
      .thg_bad_input(sprintf("unknown hyperedge(s): %s",
                             paste(utils::head(unknown, 5L), collapse = ", ")))
    }
    keep_edge <- keep_edge & edge_names %in% edges
  }
  if (!is.null(where)) {
    where <- as.list(where)
    if (is.null(names(where)) || any(!nzchar(names(where)))) {
      .thg_bad_input("`where` must be named by hyperedge attribute")
    }
    unknown <- setdiff(names(where), setdiff(names(hg$edge_data), "edge"))
    if (length(unknown)) {
      .thg_bad_input(sprintf("no hyperedge attribute named %s",
                             paste(unknown, collapse = ", ")))
    }
    row <- match(edge_names, as.character(hg$edge_data$edge))
    matches <- lapply(names(where), function(attribute) {
      values <- hg$edge_data[[attribute]][row]
      wanted <- where[[attribute]]
      # a value no hyperedge takes would return an empty hypergraph that
      # reads like a real result; a misspelt value is an error
      absent <- wanted[!wanted %in% values]
      if (length(absent)) .thg_bad_input(.thg_where_absent(attribute, absent, values))
      !is.na(values) & values %in% wanted
    })
    keep_edge <- Reduce(`&`, matches, keep_edge)
  }
  if (!is.null(size)) {
    members <- as.numeric(Matrix::colSums(.thg_binary(hg$incidence)))
    keep_edge <- keep_edge & members %in% size
  }
  if (!is.null(nodes)) {
    nodes <- as.character(nodes)
    unknown <- setdiff(nodes, hg$nodes)
    if (length(unknown)) {
      .thg_bad_input(sprintf("unknown node(s): %s",
                             paste(utils::head(unknown, 5L), collapse = ", ")))
    }
    inside <- hg$nodes %in% nodes
    b <- .thg_binary(hg$incidence)
    outside_count <- as.numeric(Matrix::colSums(b[!inside, , drop = FALSE]))
    keep_edge <- keep_edge & outside_count == 0
  }

  incidence <- hg$incidence[, keep_edge, drop = FALSE]
  keep_node <- if (!is.null(nodes)) {
    hg$nodes %in% nodes
  } else if (drop_isolated) {
    as.numeric(Matrix::rowSums(.thg_binary(incidence))) > 0
  } else {
    rep(TRUE, hg$n_nodes)
  }
  incidence <- incidence[keep_node, , drop = FALSE]
  out <- .thg_rebuild(hg, incidence, keep_edge)
  out$params$subset <- list(edges = edges, nodes = nodes, where = where,
                            size = size, drop_isolated = drop_isolated,
                            removed = c(hg$params$subset$removed,
                                        setdiff(hg$nodes, out$nodes)))
  if (is.list(hg$text)) out$text <- .thg_subset_text(hg$text, out)
  if (identical(component, "largest")) out <- .thg_largest_component(out)
  out
}

# The text layer of a subset text hypergraph: the weight table keeps the rows
# whose node and hyperedge survive, and the document, sentence and vocabulary
# tables follow. Their counts are taken again over the kept rows wherever the
# weight table records tokens (the bag and sentence constructions), so the
# layer describes the incidence matrix it travels with. The window and
# nearest-neighbor constructions record no tokens per document, and their
# tables keep the counts of the corpus as it was tokenized.
.thg_subset_text <- function(text, out) {
  columns <- switch(
    text$construction,
    bag = if (identical(text$nodes, "word")) c(node = "word", edge = "doc")
          else c(node = "doc", edge = "word"),
    knn = c(node = "doc", edge = "edge"),
    c(node = "word", edge = "edge")
  )
  weights <- text$weights
  keep <- weights[[columns[["node"]]]] %in% out$nodes &
    weights[[columns[["edge"]]]] %in% colnames(out$incidence)
  text$weights <- weights[keep, , drop = FALSE]
  rownames(text$weights) <- NULL
  if (is.data.frame(text$sentences)) {
    text$sentences <- text$sentences[text$sentences$edge %in%
                                       colnames(out$incidence), , drop = FALSE]
    rownames(text$sentences) <- NULL
  }
  # a document that is a node stays in the table as long as the node does,
  # with no tokens when none of its words is kept
  kept_docs <- if (identical(columns[["node"]], "doc")) {
    out$nodes
  } else if ("doc" %in% names(text$weights)) {
    unique(text$weights$doc)
  } else if (is.data.frame(text$sentences)) {
    unique(text$sentences$doc)
  }
  if (!is.null(kept_docs) && is.data.frame(text$documents)) {
    text$documents <- text$documents[text$documents$doc %in% kept_docs, ,
                                     drop = FALSE]
    rownames(text$documents) <- NULL
  }
  if (is.data.frame(text$vocabulary) && nrow(text$vocabulary) > 0L &&
      "word" %in% names(text$weights)) {
    text$vocabulary <- text$vocabulary[text$vocabulary$word %in%
                                         text$weights$word, , drop = FALSE]
    rownames(text$vocabulary) <- NULL
  }
  .thg_recount_text(text)
}

# The token counts of a text layer, taken over its weight table: the tokens
# and types of each document, the tokens of each sentence, and the count and
# document frequency of each word. A bag records the count of a word in a
# document, a sentence hypergraph the count of a word in a sentence of a
# document. A text layer whose weights record neither is returned unchanged.
.thg_recount_text <- function(text) {
  weights <- text$weights
  tokens <- if (all(c("doc", "word", "count") %in% names(weights))) {
    weights[c("doc", "word", "count")]
  } else if (is.data.frame(text$sentences) &&
             all(c("edge", "word", "weight") %in% names(weights))) {
    data.frame(
      doc = text$sentences$doc[match(weights$edge, text$sentences$edge)],
      word = weights$word, count = weights$weight, stringsAsFactors = FALSE
    )
  }
  if (is.null(tokens)) return(text)
  # a count of the rows of `by`, 0 where a key has no row
  total <- function(value, by, keys, fun = sum) {
    if (!length(value)) return(integer(length(keys)))
    found <- tapply(value, by, fun)[as.character(keys)]
    as.integer(ifelse(is.na(found), 0, found))
  }
  n_distinct <- function(v) length(unique(v))
  if (is.data.frame(text$documents) &&
      all(c("n_tokens", "n_types") %in% names(text$documents))) {
    docs <- text$documents$doc
    text$documents$n_tokens <- total(tokens$count, tokens$doc, docs)
    text$documents$n_types <- total(tokens$word, tokens$doc, docs, n_distinct)
  }
  if (is.data.frame(text$sentences) &&
      "n_tokens" %in% names(text$sentences)) {
    text$sentences$n_tokens <- total(weights$weight, weights$edge,
                                     text$sentences$edge)
  }
  if (is.data.frame(text$vocabulary) &&
      all(c("count", "doc_freq") %in% names(text$vocabulary))) {
    words <- text$vocabulary$word
    text$vocabulary$count <- total(tokens$count, tokens$word, words)
    text$vocabulary$doc_freq <- total(tokens$doc, tokens$word, words,
                                      n_distinct)
  }
  text
}

# The largest connected component: nodes joined by a chain of shared
# hyperedges. A connected hypergraph is returned unchanged.
.thg_largest_component <- function(hg) {
  membership <- .thg_binary(hg$incidence)
  adjacency <- Matrix::tcrossprod(membership) > 0
  labels <- .thg_components(adjacency)
  largest <- which.max(tabulate(labels))
  if (all(labels == largest)) return(.thg_drop_backbone(hg))
  hg_subset(hg, nodes = hg$nodes[labels == largest])
}

# Message for `where` values that no hyperedge takes: the closest values of
# the attribute (approximate matching, as for a misspelt name), else the
# first few in sorted order.
.thg_where_absent <- function(attribute, absent, values) {
  pool <- .ho_sort(unique(as.character(values[!is.na(values)])))
  close <- unique(unlist(lapply(as.character(absent), \(a) {
    agrep(a, pool, value = TRUE, ignore.case = TRUE, max.distance = 0.2)
  })))
  hint <- utils::head(if (length(close)) close else pool, 5L)
  sprintf("no hyperedge has %s = %s; %s %s",
          attribute,
          paste0("\"", absent, "\"", collapse = ", "),
          if (length(close)) "did you mean" else "values include",
          paste0("\"", hint, "\"", collapse = ", "))
}
