# ---- Bipartite group hypergraph (EG-6) -----------------------------------
# Direct constructor: long-format event data with member + group columns
# becomes a net_hg where each group is a hyperedge spanning all
# members that appeared in it.

# Explode a delimited membership column into one row per member. Bibliographic
# exports ship reference lists and descriptor sets as ";"-joined strings
# (EUR-Lex `citationcelex` / `eurovoc`, Scopus and WoS reference fields), so
# the split, the trim and the drop-empties belong here rather than in every
# caller's preamble.
.thg_expand_delimited <- function(data, column, separator) {
  if (!is.character(separator) || length(separator) != 1L ||
      is.na(separator) || !nzchar(separator)) {
    .thg_bad_input("`separator` must be a single non-empty string")
  }
  if (!is.character(column) || length(column) != 1L ||
      !column %in% names(data)) {
    .thg_bad_input(
      "`separator` needs `node` to name a column of `data` to split"
    )
  }
  parts <- strsplit(as.character(data[[column]]), separator, fixed = TRUE)
  parts <- lapply(parts, \(x) {
    x <- trimws(x)
    x[nzchar(x)]
  })
  kept <- lengths(parts)
  if (sum(kept) == 0L) {
    .thg_bad_input("no member remains after splitting on `separator`")
  }
  out <- data[rep(seq_len(nrow(data)), kept), , drop = FALSE]
  out[[column]] <- unlist(parts, use.names = FALSE)
  rownames(out) <- NULL
  out
}

# Keep the membership rows whose (node, hyperedge) pair reaches `threshold`.
# The pair's value is its `weight` summed over its rows, the same sum the
# weighted incidence matrix holds; a pair below the threshold is no
# membership, as a topic below `threshold` is absent from a document in
# `.thg_topic_set_hypergraph()`. Rows with a missing node or hyperedge are
# left for the caller's own missing-value handling.
.thg_threshold_rows <- function(data, member, hyperedge, weight, threshold) {
  if (!.thg_is_column(weight, data)) {
    .thg_bad_input("`weight` must name one column of `data`")
  }
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      !is.finite(threshold) || threshold <= 0) {
    .thg_bad_input("`threshold` must be one positive number")
  }
  value <- data[[weight]]
  keyed <- !is.na(data[[member]]) & !is.na(data[[hyperedge]])
  unweighted <- keyed & is.na(value)
  if (any(unweighted)) {
    warning(warningCondition(sprintf(
      "dropped %d of %d rows with a missing value in `%s`",
      sum(unweighted), nrow(data), weight),
      class = "hypergraphs_dropped_rows", call = NULL))
  }
  scored <- keyed & !unweighted
  value[scored] <- .ho_check_weights(value[scored], "weight")
  pair <- paste(data[[member]], data[[hyperedge]], sep = .HON_SEP)
  total <- rep(NA_real_, nrow(data))
  total[scored] <- stats::ave(value[scored], pair[scored], FUN = sum)
  kept <- !keyed | (scored & total >= threshold)
  if (!any(scored & kept)) {
    stop(errorCondition(sprintf(
      "no (node, hyperedge) pair has a `%s` of at least %s", weight,
      format(threshold)),
      class = c("hypergraphs_empty_result", "hypergraphs_bad_input"),
      call = NULL))
  }
  data[kept, , drop = FALSE]
}

#' Build a hypergraph from membership data
#'
#' @description
#' `hypergraph(type = "membership")`, or for short `hypergraph_membership()`,
#' builds a hypergraph from membership data, one row per member of a
#' hyperedge. Every node sharing one value of `hyperedge` belongs to one
#' hyperedge, so the authors of a paper, the members of a team or the
#' decisions of a citation block are bound as a unit. An **edge
#' list** names `from` and `to`, and every row is a hyperedge of size two.
#' An optional `weight` column produces a weighted incidence matrix.
#'
#' @param data Data frame in long format, one row per node in a hyperedge or per
#'   edge; or a clustering of sequences -- a mixture Markov
#'   fit (`net_mmm`), a distance clustering (`net_clustering`), or the
#'   per-cluster networks built from either (`netobject_group`). See
#'   "Clustered sequences" below.
#' @param node Character. Name of the column whose values become the
#'   hypergraph's nodes (people, events, words, items).
#' @param hyperedge Character. Name of the column whose shared values bind
#'   nodes into one hyperedge (sessions, trials, teams, citation blocks).
#'   Column names give no role: name `node` and `hyperedge`, or `from` and
#'   `to`; otherwise it raises `hypergraphs_bad_input`.
#' @param weight Character or `NULL`. If supplied, the column is summed per
#'   `(node, hyperedge)` pair to produce a weighted incidence matrix. Default
#'   `NULL` produces a 0/1 binary incidence matrix.
#' @param nodes Optional vector giving the complete node universe. This keeps
#'   nodes with no observed group memberships as zero-incidence rows, which is
#'   needed for representations such as citation hypergraphs where every
#'   decision is a node but some decisions are never cited.
#' @param separator Split the `node` column on this string, one row per
#'   member, before building. Bibliographic exports ship a hyperedge's members
#'   as a single delimited cell -- EUR-Lex `citationcelex` and `eurovoc`,
#'   Scopus and Web of Science reference and keyword fields -- so
#'   `separator = ";"` replaces the caller's own split, trim and
#'   drop-empties. Members empty after trimming are dropped, and a row left
#'   with no member contributes no hyperedge.
#' @param sparse Logical. Store incidence as a sparse `Matrix`? Use this for
#'   large, sparse event data such as the full GFCC citation-block corpus.
#' @param from,to Column names of a pairwise edge list, as an alternative to
#'   `node` and `hyperedge`.
#' @param top A positive whole number keeps that many most frequent sets.
#'   A fraction in (0, 1), such as `0.95`, keeps the smallest ranked prefix
#'   whose combined counts cover at least that fraction of eligible
#'   transactions. Selection is within each value of `group`, or over all
#'   hyperedges without `group`; `Inf` keeps every eligible set. `top = 1`
#'   keeps one set. Eligibility is determined by `states`, `min_size` and
#'   `min_share` before selection; returned shares still use all transactions
#'   as their denominator. Ties are resolved by set name. For a
#'   data frame, giving `top`, `group` or `min_share` counts sets (see
#'   "Frequent sets within groups"), and with none of them every value of
#'   `hyperedge` becomes one hyperedge. Clustered sequences and topic models
#'   keep `8` by default.
#' @param min_share For counted sets: the minimum support, the smallest share
#'   of a group's sets that a set must reach to be kept, one number in
#'   (0, 1]. Giving it counts sets like `top`; with no `top`, every set that
#'   reaches the share is kept (Agrawal & Srikant 1994). `NULL` (default)
#'   applies no minimum.
#' @param states For counted sets: the states to keep, such as the
#'   events of interest. Every other state is removed from each sequence's
#'   set before counting, and a sequence left with no state is not counted.
#'   `NULL` (default) keeps every state. For a topic model, the topics to
#'   keep.
#' @param threshold The value at which a node counts as a member of a
#'   hyperedge. For a topic model, the share at which a topic counts as
#'   present in a document, one number in (0, 1], and required. For a data
#'   frame, one positive number compared with the `weight` column, which it
#'   needs: a (node, hyperedge) pair whose summed `weight` is below
#'   `threshold` is dropped before the hypergraph is built, and with `group`,
#'   `top` or `min_share` the sets are then counted from the pairs kept (a
#'   table of topic shares per document with `threshold = 0.2` gives the
#'   sets the topic model gives). Refused for clustered sequences.
#' @param group The comparison variable: count frequent sets separately
#'   within each value of this column, which must be constant within each
#'   `hyperedge` (an outcome, a cluster, a year). Each value of `hyperedge`
#'   is then one set, the `node` values it holds, and the `top` most frequent
#'   sets within each value of `group` become hyperedges (see "Frequent sets
#'   within groups"). For a topic model, a column of the documents table of
#'   the fitted hypergraph.
#' @param min_size For counted sets (`group`, `top`, `min_share` or a topic model): the smallest set
#'   counted (default `1`); `2` keeps only the sets of two or more. The share
#'   of a set is still taken over all sets of its group.
#'
#' @return A `net_hg`, as from [hypergraph_cliques()]. [hg_get()] returns
#'   one row per hyperedge; `what = "edge_data"` returns the hyperedge
#'   attributes when `data` carries them (see Details), and for counted sets
#'   `what = "sets"` and `what = "state_counts"` return the counts.
#'
#' @details
#' The bipartite representation preserves the full group structure without
#' projecting to a pairwise network. A group of three members A, B, C
#' produces a single 3-hyperedge containing all three, not three pairwise
#' edges AB, AC, BC. This avoids information loss when group interactions are
#' the primary unit of analysis (Perc et al. 2013).
#'
#' Unlike [hypergraph_cliques()] (which derives hyperedges from a network's
#' clique structure), `hypergraph_membership()` takes group memberships
#' directly. The two functions are complementary:
#' \itemize{
#'   \item `hypergraph_membership()` - when group membership is observed
#'     (sessions, transactions, co-authorships).
#'   \item `hypergraph_cliques()` - when only pairwise interactions are
#'     observed and triadic structure must be inferred from triangles.
#' }
#'
#' Rows with `NA` in the node, hyperedge or weight column (and, for counted
#' sets, the `group` column) are dropped with a `hypergraphs_dropped_rows`
#' warning that counts them; when every row has one, `hypergraphs_bad_input`
#' is raised. An argument that does not apply to the input (`weight`,
#' `nodes` or `sparse` when sets are counted; any column, weight or storage
#' argument for a topic model or a clustering) raises
#' `hypergraphs_bad_input` rather than being ignored.
#'
#' @section Frequent sets within groups:
#' With `group`, `top` or `min_share`, a data frame is read as transactions.
#' Each value of `hyperedge` (a trial, a session, a basket) is one set, the
#' distinct `node` values it holds, and the sets are counted within each value
#' of `group`, which must be constant within a `hyperedge`. The `top` most
#' frequent sets of each value of `group` become hyperedges, counted exactly as for clustered sequences below,
#' and `hg_get(hg, what = "sets")` reads them with their `count` and `share`
#' of the value's sets. Without `group`, the sets are counted over all
#' hyperedges together, under one value named after `hyperedge`
#' (`"All sessions"`).
#' `plot(hg, group = )` plots the sets of one value, every node sized by the
#' sets that contain it. `states` keeps only
#' the listed `node` values, and `min_size` the sets of at least that many.
#'
#' @section Topic combinations:
#' Given a mixed-membership topic model fitted by [hg_topics()], every
#' document is reduced to the set of topics whose share in it is at least
#' `threshold`, the thresholded topic presence used to build topic
#' co-occurrence networks (Abuhay et al. 2017; Cassi et al. 2017). A
#' document on love, hate and romance gives the set of those three topics.
#' The `top` most frequent sets become hyperedges, counted exactly as for
#' clustered sequences below, with each document as one transaction, and the
#' topics are the nodes. `top = Inf` keeps every set, and `min_size = 2`
#' keeps only the sets that combine two or more topics. `group` names a column of the documents table of
#' the fitted hypergraph, such as a publication year or an author, and the
#' sets are then counted within each of its values; `NULL` (default) counts
#' them over all documents. A document with no topic at the threshold is not
#' counted. Read the sets with `hg_get(hg, what = "sets")`; `count` is the
#' number of documents with exactly that set and `share` its proportion of
#' the group's documents.
#'
#' @section Clustered sequences:
#' Given a clustering of sequences, every sequence of every group is reduced to
#' the set of its distinct states (order and repetition dropped; `NA` and
#' empty cells ignored), and the `top` most frequent sets of each group
#' become hyperedges -- frequent-itemset support counting with each sequence
#' as one transaction (Agrawal & Srikant 1994), restricted to the sets that
#' occur exactly. Sets of equal count are ranked by their name (states
#' sorted and joined by `" + "`). Groups are named `"Cluster 1"`,
#' `"Cluster 2"`, ... for a `net_mmm` or `net_clustering`, and by the list
#' names of a `netobject_group`, so renamed groups carry through.
#' Numeric model states are literal values. Integer-coded data are decoded
#' only when their `labels` or `alphabet` attribute declares the encoding.
#' The objects are read by their structure; the package that fitted them
#' is not needed.
#'
#' The hyperedges are named `"<group>: <set>"` and carry `group`, `set` and
#' `count` (sequences with exactly that set) as hyperedge attributes, so
#' `plot()` colours and titles them by `count` in `"sequences"`, and
#' `plot(hg, group = "Cluster 1")` plots one group's sets with each node
#' sized by the sequences of that group containing the state. Read the
#' tables with `hg_get(hg, what = "sets")` (one row per hyperedge:
#' its group, set, size, count and share of the group's sequences) and
#' `hg_get(hg, what = "state_counts")` (one row per group and
#' state). A malformed clustering (no `$data`, assignments that do not match
#' it, unnamed networks) raises `hypergraphs_bad_input`.
#'
#' Every other column of `data` that is constant within a hyperedge (a
#' session's date, a team's department) is kept as a hyperedge attribute in
#' the result's `edge_data` table, one row per hyperedge, where
#' [hg_subset()]'s `where` argument and [pairwise_network()]'s `edge_source` can
#' use it. Columns that vary within a hyperedge describe memberships, not
#' hyperedges, and are left out.
#'
#' @seealso [hypergraph_cliques()] for the clique-based constructor,
#'   [hypergraph_temporal()] for the same inputs with a clock.
#'
#' @examples
#' df <- data.frame(
#'   person = c("Alice", "Bob", "Carol", "Alice", "Bob",
#'              "Dave", "Carol", "Dave", "Eve"),
#'   session = c("S1", "S1", "S1", "S2", "S2",
#'               "S3", "S3", "S3", "S3")
#' )
#' hg <- hypergraph_membership(df, node = "person", hyperedge = "session")
#' print(hg)
#' summary(hg)
#'
#' contacts <- data.frame(from = c("a", "b"), to = c("b", "c"))
#' hypergraph_membership(contacts, from = "from", to = "to")
#'
#' # a clustering of sequences, shaped as a mixture Markov fit (net_mmm)
#' fit <- structure(list(
#'   data = data.frame(V1 = c("a", "a", "b", "a", "c"),
#'                     V2 = c("b", "b", "c", "c", "a"),
#'                     V3 = c("a", NA, "a", "b", "b")),
#'   assignments = c(1L, 1L, 2L, 1L, 2L), k = 2L
#' ), class = "net_mmm")
#' sets <- hypergraph_membership(fit, top = 3)
#' hg_get(sets, what = "sets")
#' plot(sets, group = "Cluster 1")
#'
#' @references
#' Agrawal, R., & Srikant, R. (1994). Fast algorithms for mining association
#' rules in large databases. In \emph{Proceedings of the 20th International
#' Conference on Very Large Data Bases (VLDB)} (pp. 487-499). Morgan
#' Kaufmann.
#'
#' Abuhay, T. M., Kovalchuk, S. V., Bochenina, K., Kampis, G.,
#' Krzhizhanovskaya, V. V., & Lees, M. H. (2017). Analysis of computational
#' science papers from ICCS 2001-2016 using topic modeling and graph theory.
#' \emph{Procedia Computer Science}, 108, 7-17.
#' \doi{10.1016/j.procs.2017.05.183}
#'
#' Cassi, L., Lahatte, A., Rafols, I., Sautier, P., & de Turckheim, E.
#' (2017). Improving fitness: Mapping research priorities against societal
#' needs on obesity. \emph{Journal of Informetrics}, 11(4), 1095-1113.
#' \doi{10.1016/j.joi.2017.09.010}
#'
#' Perc, M., Gomez-Gardenes, J., Szolnoki, A., Floria, L. M., & Moreno, Y.
#' (2013). Evolutionary dynamics of group interactions on structured
#' populations: a review. \emph{Journal of the Royal Society Interface}
#' 10(80), 20120997. \doi{10.1098/rsif.2012.0997}
#'
#' @note Dense and sparse paths are tested for exact equality. The sparse
#'   path is additionally exercised by the full GFCC reproduction from the
#'   Legal Hypergraphs Zenodo archive (3,618 nodes, 46,165 hyperedges and
#'   77,187 nonzero incidences).
#'
#'   A dense incidence with more than `.Machine$integer.max` cells cannot be
#'   addressed by the flat cell index, and would exhaust memory well before
#'   that. It raises the classed error `hypergraphs_dense_too_large` rather than
#'   attempting the allocation; pass `sparse = TRUE` for data at that scale.
#'
#' @export
hypergraph_membership <- function(data, node = NULL, hyperedge = NULL,
                             weight = NULL,
                             nodes = NULL, sparse = FALSE, separator = NULL,
                             from = NULL, to = NULL,
                             top = NULL, states = NULL, threshold = NULL,
                             min_size = 1L, group = NULL, min_share = NULL) {
  if (!is.null(top)) .thg_check_set_top(top)
  if (!is.null(min_share) &&
      (!is.numeric(min_share) || length(min_share) != 1L ||
       !is.finite(min_share) || min_share <= 0 || min_share > 1)) {
    .thg_bad_input("`min_share` must be one number in (0, 1]")
  }
  # with a minimum share and no `top`, every set reaching the share is kept
  default_top <- if (is.null(min_share)) 8L else Inf
  # the columns, weights, node universe and storage of a membership table
  # have no counterpart in a topic model or a clustering: refused, never
  # ignored
  frame_only <- c(node = !is.null(node), hyperedge = !is.null(hyperedge),
                  weight = !is.null(weight), nodes = !is.null(nodes),
                  sparse = !identical(sparse, FALSE),
                  separator = !is.null(separator), from = !is.null(from),
                  to = !is.null(to))
  if (inherits(data, c("net_hg_topics", "net_mmm", "net_clustering",
                       "netobject_group")) && any(frame_only)) {
    .thg_bad_input(sprintf(
      "%s appl%s to a data frame, not to a %s",
      paste0("`", names(frame_only)[frame_only], "`", collapse = ", "),
      if (sum(frame_only) == 1L) "ies" else "y", class(data)[1L]))
  }
  if (inherits(data, "net_hg_topics")) {
    return(.thg_topic_set_hypergraph(data, threshold = threshold,
                                     group = group, top = top %||% default_top,
                                     states = states, min_size = min_size,
                                     min_share = min_share))
  }
  if (!is.null(threshold) &&
      inherits(data, c("net_mmm", "net_clustering", "netobject_group"))) {
    .thg_bad_input(paste0("`threshold` applies to a topic model or to a ",
                          "data frame with `weight`, not to a ", class(data)[1L]))
  }
  if (!is.null(threshold) && is.null(weight)) {
    .thg_bad_input(paste0("`threshold` on a data frame needs `weight`, the ",
                          "column of each node's value in its hyperedge (a ",
                          "share, a count) that is compared with it"))
  }
  if (inherits(data, c("net_mmm", "net_clustering", "netobject_group"))) {
    if (!is.null(group) || !identical(min_size, 1L)) {
      .thg_bad_input(paste0("`group` and `min_size` apply to a data.frame or a ",
                            "topic model; clustered sequences are counted ",
                            "within their clusters"))
    }
    return(.thg_sequence_set_hypergraph(data, top = top %||% default_top,
                                        states = states,
                                        min_share = min_share))
  }
  counted <- !is.null(group) || !is.null(top) || !is.null(min_share)
  if (!counted && (!is.null(states) || !identical(min_size, 1L))) {
    .thg_bad_input(paste0("`states` and `min_size` apply when sets are ",
                          "counted: give `group`, `top` or `min_share`, a topic model, or ",
                          "clustered sequences"))
  }
  if (!is.data.frame(data)) {
    .thg_bad_input(sprintf(paste0(
      "`data` must be a data frame, a topic model or a clustering of ",
      "sequences, not an object of class %s"),
      paste(class(data), collapse = "/")))
  }
  if (counted && ((!is.null(weight) && is.null(threshold)) ||
                  !is.null(nodes) || !identical(sparse, FALSE))) {
    .thg_bad_input(paste0("`weight` (without `threshold`), `nodes` and ",
                          "`sparse` do not apply when sets are counted ",
                          "(`group`, `top` or `min_share`)"))
  }
  if (!is.null(separator)) {
    data <- .thg_expand_delimited(data, node, separator)
  }
  member <- node
  labels <- NULL
  # the row of `data` each membership row comes from, for the dropped-row
  # count: an edge list row becomes two memberships
  source_row <- seq_len(nrow(data))
  n_source <- nrow(data)
  reported <- NULL
  if (is.null(member) && is.null(hyperedge) && is.null(from) && is.null(to)) {
    .thg_bad_input("name `node` and `hyperedge`, or `from` and `to`: column names are not read")
  }
  if (!is.null(from) || !is.null(to)) {
    if (!is.null(member) || !is.null(hyperedge)) {
      .thg_bad_input("name either `from` and `to` or `node` and `hyperedge`, not both")
    }
    if (!.thg_is_column(from, data) || !.thg_is_column(to, data)) {
      .thg_bad_input("`from` and `to` must both name columns of `data`")
    }
    if (!is.null(weight) && !.thg_is_column(weight, data)) {
      .thg_bad_input("`weight` must name one column of `data`")
    }
    # the remaining columns ride along as candidate edge attributes, under
    # their own names; the structural columns take names no metadata column
    # holds, so a column called `actor`, `edge` or `weight` cannot replace them
    metadata <- setdiff(names(data), c(from, to, weight))
    member <- .thg_free_name("actor", metadata)
    hyperedge <- .thg_free_name("edge", c(metadata, member))
    weight_column <- if (!is.null(weight)) {
      .thg_free_name("weight", c(metadata, member, hyperedge))
    }
    rows <- c(seq_len(nrow(data)), seq_len(nrow(data)))
    long <- data[rows, metadata, drop = FALSE]
    long[[member]] <- c(as.character(data[[from]]), as.character(data[[to]]))
    # an edge with a missing end is no relation: both of its memberships go,
    # never a hyperedge of the one end that is known
    broken <- is.na(data[[from]]) | is.na(data[[to]])
    long[[member]][rep(broken, 2L)] <- NA_character_
    source_row <- rows
    long[[hyperedge]] <- paste0("e", rows)
    if (!is.null(weight)) long[[weight_column]] <- data[[weight]][rows]
    rownames(long) <- NULL
    data <- long[, c(member, hyperedge, weight_column, metadata), drop = FALSE]
    reported <- c(from, to, weight)
    weight <- weight_column
    labels <- list(node = "actor", hyperedge = "edge",
                   weight = if (!is.null(weight)) "weight")
  }
  if (!.thg_is_column(member, data)) {
    .thg_bad_input("`node` must name one column of `data`")
  }
  if (!.thg_is_column(hyperedge, data)) {
    .thg_bad_input("`hyperedge` must name one column of `data`")
  }
  if (!is.null(threshold)) {
    data <- .thg_threshold_rows(data, member, hyperedge, weight, threshold)
  }
  if (counted) {
    out <- .thg_frame_set_hypergraph(data, member, hyperedge, group,
                                     top %||% default_top, states, min_size,
                                     min_share)
    if (!is.null(threshold)) {
      out$params$threshold <- threshold
      out$params$weight <- weight
    }
    return(out)
  }
  if (!is.null(weight) && !.thg_is_column(weight, data)) {
    .thg_bad_input("`weight` must name one column of `data`")
  }
  if (!is.null(nodes) && !is.atomic(nodes)) {
    .thg_bad_input("`nodes` must be a vector of node names")
  }
  if (!is.logical(sparse) || length(sparse) != 1L || is.na(sparse)) {
    .thg_bad_input("`sparse` must be TRUE or FALSE")
  }

  cols <- c(member, hyperedge, weight)
  candidates <- setdiff(names(data), cols)
  d <- data[, c(cols, candidates), drop = FALSE]
  complete <- stats::complete.cases(d[, cols, drop = FALSE])
  if (!any(complete)) {
    .ho_bad_input(sprintf("every row has a missing value in %s",
                          paste0("`", cols, "`", collapse = ", ")))
  }
  if (!all(complete)) {
    warning(warningCondition(sprintf(
      "dropped %d of %d rows with a missing value in %s",
      length(unique(source_row[!complete])), n_source,
      paste0("`", reported %||% cols, "`", collapse = ", ")),
      class = "hypergraphs_dropped_rows", call = NULL))
  }
  d <- d[complete, , drop = FALSE]

  d[[member]] <- as.character(d[[member]])
  d[[hyperedge]]  <- as.character(d[[hyperedge]])
  # membership weights are numbers, finite and non-negative; a weight of
  # zero is no membership, so its cell is dropped like any other zero
  if (!is.null(weight)) {
    d[[weight]] <- .ho_check_weights(d[[weight]], "weight")
  }

  if (!is.null(nodes)) {
    nodes <- as.character(nodes)
    if (anyNA(nodes) || any(!nzchar(nodes)) || anyDuplicated(nodes)) {
      .thg_bad_input("`nodes` must contain unique, non-missing node names.")
    }
    missing_members <- setdiff(unique(d[[member]]), nodes)
    if (length(missing_members)) {
      .thg_bad_input(sprintf(
        "Every observed member must occur in `nodes`; missing: %s",
        paste(utils::head(missing_members, 5L), collapse = ", ")))
    }
  }
  member_levels <- .ho_sort(if (is.null(nodes)) unique(d[[member]]) else nodes)
  group_levels  <- .ho_sort(unique(d[[hyperedge]]))
  n_members <- length(member_levels)
  n_groups  <- length(group_levels)

  # Map values to row/col indices, then accumulate into the flat cell index.
  # A (member, hyperedge) pair may repeat across rows, so duplicated cells must be
  # summed BEFORE assignment -- assigning group an index vector keeps the last
  # write, not the total.
  mi <- match(d[[member]], member_levels)
  gj <- match(d[[hyperedge]],  group_levels)
  if (sparse) {
    incidence <- Matrix::sparseMatrix(
      i = mi, j = gj,
      x = if (is.null(weight)) rep.int(1, length(mi)) else d[[weight]],
      dims = c(n_members, n_groups),
      dimnames = list(member_levels, group_levels)
    )
    if (is.null(weight) && length(incidence@x)) incidence@x[] <- 1
    incidence <- Matrix::drop0(incidence)
  } else {
    # The flat cell index is integer arithmetic, so a dense incidence with more
    # than .Machine$integer.max cells cannot be addressed at all -- and would
    # need >16 Gb before it got that far. Refuse with a pointer to the sparse
    # path rather than overflow to NA indices or exhaust memory.
    if (as.double(n_members) * n_groups > .Machine$integer.max) {
      stop(errorCondition(
        sprintf(
          "a dense incidence of %d members x %d groups (%.3g cells) cannot be built; use `sparse = TRUE`",
          n_members, n_groups, as.double(n_members) * n_groups
        ),
        class = "hypergraphs_dense_too_large", call = NULL
      ))
    }
    cell <- (gj - 1L) * n_members + mi
    if (is.null(weight)) {
      counts <- tabulate(cell, nbins = n_members * n_groups)
      incidence <- matrix(as.integer(counts > 0L), n_members, n_groups,
                          dimnames = list(member_levels, group_levels))
    } else {
      incidence <- matrix(0, n_members, n_groups,
                          dimnames = list(member_levels, group_levels))
      acc <- rowsum(d[[weight]], cell, reorder = FALSE)
      incidence[as.integer(rownames(acc))] <- acc[, 1L]
    }
  }
  if (!is.null(weight) && any(!is.finite(if (sparse) incidence@x else incidence))) {
    .thg_bad_input("the summed membership weights overflow; rescale `weight`")
  }

  # Drop hyperedges that ended up empty (e.g. all-zero weight)
  he_sizes_pre <- if (sparse) Matrix::colSums(incidence > 0) else
    colSums(incidence > 0)
  keep <- he_sizes_pre > 0
  incidence <- incidence[, keep, drop = FALSE]
  group_levels <- group_levels[keep]
  n_groups <- length(group_levels)

  # Every other column that is constant within a hyperedge describes that
  # hyperedge (as in hypergraph_temporal()) and is kept as an attribute;
  # a column that varies within a hyperedge describes memberships and is left
  # out. Without such columns the object keeps its original layout.
  attributes <- Filter(function(column) {
    by_group <- split(d[[column]], d[[hyperedge]])
    !any(vapply(by_group, function(x) length(unique(x[!is.na(x)])) > 1L,
                logical(1L)))
  }, candidates)
  edge_data <- NULL
  if (length(attributes)) {
    edge_data <- .thg_edge_attributes(d[attributes], d[[hyperedge]],
                                      group_levels, reserved = "edge")
  }

  # Member indices of every column from the non-zero cells at once; reading
  # a sparse matrix one column at a time is slow with tens of thousands of
  # hyperedges.
  hyperedges <- .thg_edge_members(incidence)

  he_sizes <- vapply(hyperedges, length, integer(1L))
  size_dist <- if (length(he_sizes)) {
    tab <- table(he_sizes)
    out <- as.integer(tab)
    names(out) <- paste0("size_", names(tab))
    out
  } else {
    integer(0L)
  }

  out <- list(
    hyperedges        = hyperedges,
    incidence         = incidence,
    nodes             = member_levels,
    n_nodes           = n_members,
    n_hyperedges      = n_groups,
    size_distribution = size_dist,
    params = list(
      source         = "hypergraph_membership",
      node           = labels$node %||% member,
      hyperedge      = labels$hyperedge %||% hyperedge,
      weight         = if (is.null(labels)) weight else labels$weight,
      nodes          = nodes,
      sparse         = sparse,
      n_observations = nrow(d)
    )
  )
  if (!is.null(threshold)) out$params$threshold <- threshold
  if (!is.null(edge_data)) out$edge_data <- edge_data
  structure(out, class = "net_hg")
}

#' @rdname hypergraph_membership
#' @details `group_hypergraph()` is another name for `hypergraph_membership()`:
#'   the same function, with the same arguments and result.
#' @export
group_hypergraph <- hypergraph_membership

# Does `name` name exactly one column of `data`?
.thg_is_column <- function(name, data) {
  is.character(name) && length(name) == 1L && !is.na(name) &&
    name %in% names(data)
}

# `base`, or base_1, base_2, ... when `base` is among `taken`: the name of a
# structural column that no column of the caller's data can replace.
.thg_free_name <- function(base, taken) {
  if (!base %in% taken) return(base)
  make.unique(c(taken, base), sep = "_")[length(taken) + 1L]
}

# The attribute table of the hyperedges: one row per value of `edge_levels`,
# keyed by `edge`, with each column of `values` (one row per membership,
# `edge` giving its hyperedge) reduced to the value of that hyperedge. The
# value is the first non-missing one, so a row whose attribute is missing
# never decides it, whatever the row order; a hyperedge whose rows are all
# missing gets a missing value of the column's own class. A column whose
# name is a key column of the table (`reserved`) keeps its values under a
# suffixed name (`edge_1`).
.thg_edge_attributes <- function(values, edge, edge_levels, reserved = "edge") {
  columns <- lapply(values, \(v) {
    known <- which(!is.na(v))
    v[known[match(edge_levels, edge[known])]]
  })
  out <- data.frame(edge = edge_levels, stringsAsFactors = FALSE)
  out[make.unique(c(reserved, names(values)), sep = "_")[-seq_along(reserved)]] <-
    columns
  rownames(out) <- NULL
  out
}

# ---- Frequent state sets of clustered sequences --------------------------
# Each sequence of each group reduces to the set of its distinct states; the
# `top` most frequent sets of a group become hyperedges carrying the group and
# the number of sequences with exactly that set. This is support counting of
# itemsets (Agrawal & Srikant 1994) with each sequence as one transaction,
# restricted to the observed transactions themselves.
.thg_check_set_top <- function(top) {
  invalid <- "`top` must be a positive whole number, a fraction in (0, 1), or Inf"
  if (is.complex(top)) .thg_bad_input(invalid)
  fraction <- is.numeric(top) && length(top) == 1L && is.finite(top) &&
    top > 0 && top < 1
  if (!fraction) {
    .ho_check_count(top, "top", allow_inf = TRUE)
    # Counts retain their exact whole-number contract rather than being
    # truncated by head() after a nearly integral value passes validation.
    if (is.finite(top) && top != round(top)) .thg_bad_input(invalid)
  }
  invisible(top)
}

.thg_sequence_set_hypergraph <- function(x, top = 8L, states = NULL,
                                         min_share = NULL) {
  if (!is.null(states) && (!is.character(states) || !length(states) ||
                           anyNA(states))) {
    .thg_bad_input("`states` must be a character vector of state names to keep")
  }
  out <- .thg_set_hypergraph(.coerce_grouped_sequences(x), top, states,
                             item_order = .ho_sort, min_share = min_share)
  out$params <- c(out$params, list(
    min_share = min_share,
    source = "clustered_sequences",
    input = class(x)[1L],
    top = if (is.finite(top) && top >= 1) as.integer(top) else top,
    states = states,
    unit = "sequences"
  ))
  out$params <- out$params[!duplicated(names(out$params), fromLast = TRUE)]
  out
}

# The shared core: `grouped` is a named list of groups, each a list of
# transactions (character vectors of items). Each transaction reduces to the
# set of its distinct items, ordered by `item_order`, and the `top` most
# frequent sets of each group become hyperedges.
.thg_set_hypergraph <- function(grouped, top, states, item_order,
                                min_size = 1L, prefix = TRUE,
                                min_share = NULL) {
  labels <- names(grouped)
  vocabulary <- .ho_sort(unique(unlist(grouped, use.names = FALSE)))
  per_group <- lapply(labels, \(g) {
    sets <- lapply(grouped[[g]], \(v) {
      v <- unique(v)
      if (!is.null(states)) v <- v[v %in% states]
      item_order(v)
    })
    sets <- sets[lengths(sets) >= min_size]
    # Integer member codes have an unambiguous separator even when names
    # themselves contain control characters or the display separator.
    keys <- vapply(sets, \(v) paste(match(v, vocabulary), collapse = ","),
                    character(1L))
    unique_keys <- unique(keys)
    count_of <- tabulate(match(keys, unique_keys), length(unique_keys))
    display <- vapply(sets[match(unique_keys, keys)], paste, character(1L),
                      collapse = " + ")
    # sets of equal count are ranked by their label in table()'s (locale)
    # order, as before; two sets that share a label fall back on their key
    ranked <- .ho_order(-count_of, match(display, .ho_sort(unique(display))),
                    unique_keys)
    # minimum support: the share of the group's transactions holding the set
    if (!is.null(min_share)) {
      ranked <- ranked[count_of[ranked] / length(grouped[[g]]) >= min_share]
    }
    n_keep <- if (top < 1 && length(ranked)) {
      cumulative <- cumsum(as.double(count_of[ranked]))
      target <- top * utils::tail(cumulative, 1L)
      # Allow the rounding error in multiplying the requested fraction by
      # the total count, so an exact decimal boundary keeps no extra set.
      which(cumulative >= target - .Machine$double.eps * max(1, target))[1L]
    } else {
      min(top, length(ranked))
    }
    kept <- utils::head(ranked, n_keep)
    counts <- count_of[kept]
    members <- sets[match(unique_keys[kept], keys)]
    in_state <- table(unlist(sets, use.names = FALSE))
    list(
      members = if (length(kept)) data.frame(
        state = unlist(members, use.names = FALSE),
        edge = rep(if (prefix) paste0(g, ": ", display[kept]) else display[kept],
                   lengths(members)),
        group = g,
        set = rep(display[kept], lengths(members)),
        count = rep(counts, lengths(members)),
        key = rep(paste0(match(g, labels), "\x02", unique_keys[kept]),
                  lengths(members)),
        stringsAsFactors = FALSE
      ),
      sizes = data.frame(group = g, sequences = length(grouped[[g]]),
                         with_states = length(sets), sets = length(unique_keys),
                         stringsAsFactors = FALSE),
      nodes = data.frame(group = rep(g, length(in_state)),
                         node = names(in_state),
                         count = as.integer(in_state),
                         stringsAsFactors = FALSE)
    )
  })
  members <- do.call(rbind, lapply(per_group, `[[`, "members"))
  if (is.null(members) || !nrow(members)) {
    .thg_bad_input(paste0("no sequence or document keeps a state or topic: ",
                          "nothing to build a hyperedge from"))
  }
  # the hyperedge names come from the labels, which two sets can share (a
  # set label equal to another's, or a group name holding ": "); each
  # distinct (group, set) keeps a name of its own
  first <- !duplicated(members$key)
  names_of <- make.unique(members$edge[first], sep = " #")
  members$edge <- names_of[match(members$key, members$key[first])]
  members$key <- NULL
  out <- hypergraph_membership(members, node = "state", hyperedge = "edge")
  out$group_sizes <- do.call(rbind, lapply(per_group, `[[`, "sizes"))
  out$state_counts <- do.call(rbind, lapply(per_group, `[[`, "nodes"))
  rownames(out$state_counts) <- NULL
  out
}

# The plural noun a figure uses for the hyperedges of a membership table,
# from the name of its hyperedge column: an identifier suffix is dropped
# ("session_id", "sessionId", "UserID"), separators become spaces and the
# noun is pluralised, so "session_id" reads "sessions" and "trial" "trials".
# A column that is only an identifier ("id") keeps its name.
.thg_unit_name <- function(column) {
  base <- sub("(?:[_. ]+[Ii][Dd]|(?<=[a-z])I[Dd])$", "", column, perl = TRUE)
  if (!nzchar(base)) base <- column
  base <- tolower(gsub("[_.]+", " ", base))
  if (endsWith(base, "s")) base else paste0(base, "s")
}

# ---- Frequent sets of a data frame, counted within groups -----------------
# Each value of `hyperedge` (a trial, a session, a basket) is one transaction,
# the set of `node` values it holds; the transactions are counted within the
# values of `group` (an outcome, a cluster, a year), as for clustered sequences.
.thg_frame_set_hypergraph <- function(data, node, hyperedge, group, top, states,
                                      min_size, min_share = NULL) {
  if (!is.null(group) &&
      (!is.character(group) || length(group) != 1L || !group %in% names(data))) {
    .thg_bad_input("`group` must name one column of `data`")
  }
  if (!is.numeric(min_size) || length(min_size) != 1L ||
      !is.finite(min_size) || min_size < 1 || min_size != round(min_size)) {
    .thg_bad_input("`min_size` must be one whole number of at least 1")
  }
  if (!is.null(states) && (!is.character(states) || !length(states) ||
                           anyNA(states))) {
    .thg_bad_input("`states` must be a character vector of values to keep")
  }
  cols <- c(node, hyperedge, group)
  complete <- stats::complete.cases(data[, cols, drop = FALSE])
  if (!any(complete)) {
    .thg_bad_input("no complete row of `node`, `hyperedge` and `group`")
  }
  if (!all(complete)) {
    warning(warningCondition(sprintf(
      "dropped %d of %d rows with a missing value in %s",
      sum(!complete), length(complete),
      paste0("`", cols, "`", collapse = ", ")),
      class = "hypergraphs_dropped_rows", call = NULL))
  }
  d <- data[complete, cols, drop = FALSE]
  items <- as.character(d[[node]])
  transaction <- as.character(d[[hyperedge]])
  # without `group`, the sets are counted over every hyperedge together
  label <- if (is.null(group)) {
    rep(sprintf("All %ss", hyperedge), nrow(d))
  } else {
    as.character(d[[group]])
  }
  spread <- tapply(label, transaction, \(v) length(unique(v)))
  if (any(spread > 1L)) {
    .thg_bad_input(sprintf(paste0(
      "`%s` must be constant within each `%s`; %d of them have more than one ",
      "value"), group, hyperedge, sum(spread > 1L)))
  }
  transactions <- split(items, factor(transaction, levels = unique(transaction)))
  of_transaction <- label[match(names(transactions), transaction)]
  levels <- .thg_kw_natural(unique(of_transaction))
  grouped <- lapply(stats::setNames(levels, levels),
                    \(g) unname(transactions[of_transaction == g]))
  out <- .thg_set_hypergraph(grouped, top, states, item_order = .ho_sort,
                             min_size = as.integer(min_size),
                             prefix = !is.null(group), min_share = min_share)
  out$params <- c(out$params, list(
    min_share = min_share,
    source = "frame_sets",
    node = node,
    hyperedge = hyperedge,
    group = group,
    top = top,
    min_size = as.integer(min_size),
    states = states,
    unit = .thg_unit_name(hyperedge),
    item = node
  ))
  out$params <- out$params[!duplicated(names(out$params), fromLast = TRUE)]
  out
}

# ---- Topic combinations of a mixed-membership topic model -----------------
# Each document is a transaction whose items are the topics with a share of
# at least `threshold` (the thresholded topic presence of Abuhay et al. 2017
# and Cassi et al. 2017); the frequent sets are counted as for sequences.
.thg_topic_set_hypergraph <- function(x, threshold, group, top, states,
                                      min_size, min_share = NULL) {
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      !is.finite(threshold) || threshold <= 0 || threshold > 1) {
    .thg_bad_input(paste0("a topic model needs `threshold`, the share at ",
                          "which a topic counts as present in a document, ",
                          "one number in (0, 1]"))
  }
  if (!is.numeric(min_size) || length(min_size) != 1L ||
      !is.finite(min_size) || min_size < 1 || min_size != round(min_size)) {
    .thg_bad_input("`min_size` must be one whole number of at least 1")
  }
  if (!is.null(states) && (!is.character(states) || !length(states) ||
                           anyNA(states))) {
    .thg_bad_input("`states` must be a character vector of topics to keep")
  }
  shares <- x$shares
  present <- shares[shares$share >= threshold, , drop = FALSE]
  documents <- unique(shares$node)
  topics_of <- split(present$topic, factor(present$node, levels = documents))
  labels <- if (is.null(group)) {
    rep("All documents", length(documents))
  } else {
    meta <- x$documents_table
    if (!is.character(group) || length(group) != 1L || is.null(meta) ||
        !group %in% names(meta)) {
      .thg_bad_input(sprintf(paste0(
        "`group` must name a column of the documents table of the fitted ",
        "hypergraph (%s)"),
        if (is.null(meta)) "none was kept" else
          paste(setdiff(names(meta), "doc"), collapse = ", ")))
    }
    value <- meta[[group]][match(documents, meta$doc)]
    if (anyNA(value)) {
      .thg_bad_input(sprintf("`%s` is missing for some documents", group))
    }
    as.character(value)
  }
  levels <- .thg_kw_natural(unique(labels))
  grouped <- lapply(stats::setNames(levels, levels),
                    \(g) unname(topics_of[labels == g]))
  natural <- \(v) v[.ho_order(as.integer(sub("^Topic ", "", v)))]
  # ungrouped sets are named group their topics alone
  out <- .thg_set_hypergraph(grouped, top, states, item_order = natural,
                             min_size = as.integer(min_size),
                             prefix = !is.null(group), min_share = min_share)
  out$params <- c(out$params, list(
    min_share = min_share,
    source = "topic_sets",
    input = "net_hg_topics",
    threshold = threshold,
    group = group,
    top = top,
    min_size = as.integer(min_size),
    states = states,
    unit = "documents",
    item = "topic"
  ))
  out$params <- out$params[!duplicated(names(out$params), fromLast = TRUE)]
  out
}
