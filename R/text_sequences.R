# ---------------------------------------------------------------------------
# hg_sequences(): the text family -> memory family bridge.
#
# A clustered corpus is already a sequence: each document carries the actor
# who produced it and the moment it was produced, and clustering gives it a
# state. This verb performs the join, the ordering and the reshaping that the
# caller would otherwise write by hand, and returns the canonical long
# sequence table (`actor` / `time` / `action`) that the memory family reads.
# ---------------------------------------------------------------------------

#' Construct actor-level state sequences from documents
#'
#' Convert document-level state assignments into a long-format event table
#' suitable for memory-network analysis. States can be obtained from a
#' clustering, a mixed-membership topic model or an existing column of the
#' documents table.
#'
#' `hg_sequences()` combines state assignments with document metadata,
#' groups documents by actor and orders them within each group. The result
#' contains one row per document and three columns: `actor`, `time` and
#' `action`.
#'
#' The resulting table can be used directly with [hon()], [mogen()],
#' [hypa()], [markov_order()], [hg_bootstrap()], [hg_compare()] and
#' [hypergraph_window()]. For example:
#'
#' ```r
#' seqs <- hg_sequences(hg, topics, actor = "student", order_by = "turn")
#' hon(seqs, action = "action", actor = "actor", time = "time")
#' ```
#'
#' The output column names are fixed. When passing the table to these
#' functions, specify the `action`, `actor` and `time` arguments explicitly.
#' Column roles are not inferred from their names. Omitting
#' `actor = "actor"` combines documents from all actors into a single
#' sequence.
#'
#' This function provides a direct way to use document states in
#' memory-network analysis without manually constructing a sequence table.
#' Pathway tables extracted with `hg_get(x, what = "pathways")` connect
#' memory-network representations to other hypergraph representations,
#' while [hypergraph_window()] constructs hypergraphs from sequences.
#'
#' @param hg A [text_hypergraph()] object, or any `net_hg` object with a
#'   documents table accessible through `hg_get(hg, what = "documents")`.
#' @param clusters A partition of the documents, such as that returned by
#'   [hg_cluster()]: a `data.frame` with one row per node, a `node`
#'   column containing document identifiers and a state column. The state
#'   column is named `"cluster"` by default or specified by `state`.
#'   If `NULL` (the default), states are taken from the documents table
#'   unless `topics` is supplied. When using the documents table, `state`
#'   must be specified.
#' @param actor Name of the column in the documents table that identifies
#'   sequences, such as an author, participant, course or year. One
#'   sequence is constructed for each distinct value.
#' @param order_by Name of the column in the documents table that determines
#'   the order of documents within each sequence, such as a turn number,
#'   index, date or timestamp. Any values that `order()` can sort are
#'   accepted. The original values are retained in the `time` column.
#' @param topics A mixed-membership topic model of `hg` fitted by
#'   [hg_topics()]. Each document is assigned its main topic, defined
#'   as the topic with the largest share in
#'   `hg_get(topics, what = "documents")`. Supply `topics` instead of
#'   `clusters` and `state`. A model fitted to a different corpus raises
#'   `hypergraphs_bad_input`.
#' @param state Name of the column containing document states. If
#'   `clusters` is supplied, this refers to a column of `clusters` and
#'   defaults to `"cluster"`. If states are taken from the documents
#'   table, this refers to a column of that table and has no default.
#'
#' @return A base `data.frame` with one row per document of `hg`, sorted
#'   by `actor` and then by `time`, with the following columns:
#'   \describe{
#'     \item{actor}{Character. Sequence identifier obtained from the column
#'       specified by `actor`.}
#'     \item{time}{Value of the column specified by `order_by`, preserving
#'       its original type. For example, numeric values remain numeric
#'       and `Date` values remain dates.}
#'     \item{action}{Character. Document state obtained from the supplied
#'       partition, the main topic of the supplied topic model or the
#'       specified column of the documents table.}
#'   }
#'
#' @section Conditions:
#' A `hypergraphs_bad_input` error is raised if:
#' - `hg` is not a hypergraph or has no documents table.
#' - `actor`, `order_by` or `state` identifies a nonexistent column in
#'   the corresponding table.
#' - `clusters` has no `node` column or assigns more than one state to
#'   a document.
#' - Any document in `hg` has no corresponding row in `clusters`.
#' - Any actor, time or state value is `NA`. Missing values are rejected
#'   to prevent sequences from being silently shortened.
#' - `topics` was fitted to a different corpus.
#'
#' @seealso [hg_cluster()] for obtaining document partitions, [hon()] and
#'   [hg_bootstrap()] for analyzing state sequences, and
#'   [hypergraph_window()] for constructing hypergraphs from sequences.
#'
#' @examples
#' posts <- data.frame(
#'   student = rep(c("ana", "bo"), each = 4),
#'   turn = rep(1:4, times = 2),
#'   phase = rep(c("early", "early", "late", "late"), times = 2),
#'   text = c(
#'     "simmer the soup with onions and carrots",
#'     "this soup recipe needs salt on a cold night",
#'     "the telescope revealed a distant galaxy and stars",
#'     "astronomers aimed the telescope at the stars all night",
#'     "a galaxy of stars seen through the telescope",
#'     "salt and onions make the soup",
#'     "the soup simmered all night with carrots",
#'     "astronomers watched the distant galaxy"
#'   ),
#'   stringsAsFactors = FALSE
#' )
#' hg <- text_hypergraph(posts, column = "text",
#'                       stop_words = c("the", "with", "and", "a", "this",
#'                                      "at", "on", "all", "of", "through"))
#' topics <- hg_cluster(hg, k = 2, seed = 1)
#' hg_sequences(hg, topics, actor = "student", order_by = "turn")
#'
#' # A state that is already a column of the corpus needs no clustering.
#' hg_sequences(hg, actor = "student", order_by = "turn", state = "phase")
#'
#' # Into the memory family: every memory verb reads the long table.
#' seqs <- hg_sequences(hg, topics, actor = "student", order_by = "turn")
#' hon(seqs, action = "action", actor = "actor", time = "time", max_order = 2L)
#' @export
hg_sequences <- function(hg, clusters = NULL, actor, order_by, state = NULL,
                         topics = NULL) {
  .thg_check_hg(hg)
  if (!is.null(topics)) {
    if (!inherits(topics, "net_hg_topics")) {
      .thg_bad_input("`topics` must be a topic model fitted by hg_topics()")
    }
    if (!is.null(clusters) || !is.null(state)) {
      .thg_bad_input("give `topics` alone, without `clusters` or `state`")
    }
    .tm_check_fitted_on(topics, hg)
    clusters <- hg_get(topics, what = "documents")
    state <- "topic"
  }
  .ho_require(
    "`actor` must be a single column name" =
      is.character(actor) && length(actor) == 1L && !is.na(actor),
    "`order_by` must be a single column name" =
      is.character(order_by) && length(order_by) == 1L && !is.na(order_by),
    "`state` must be NULL or a single column name" =
      is.null(state) ||
      (is.character(state) && length(state) == 1L && !is.na(state)),
    "`clusters` must be NULL or a data.frame (the result of `hg_cluster()`)" =
      is.null(clusters) || is.data.frame(clusters)
  )

  docs <- .thg_documents(hg)
  .thg_require_columns(docs, c(actor, order_by), "the documents table")

  action <- if (is.null(clusters)) {
    if (is.null(state)) {
      .thg_bad_input(paste0(
        "`state` must name a column of the documents table when `clusters` ",
        "is NULL; supply `clusters` (from `hg_cluster()`) or `state`"
      ))
    }
    .thg_require_columns(docs, state, "the documents table")
    as.character(docs[[state]])
  } else {
    .thg_cluster_states(docs, clusters, state = state %||% "cluster")
  }

  actor_values <- as.character(docs[[actor]])
  time_values <- docs[[order_by]]
  if (!is.atomic(time_values)) {
    .thg_bad_input(sprintf(
      "`order_by` must name a sortable column; `%s` is a %s",
      order_by, class(time_values)[1L]
    ))
  }
  .thg_no_missing(actor_values, sprintf("`actor` column \"%s\"", actor))
  .thg_no_missing(time_values, sprintf("`order_by` column \"%s\"", order_by))
  .thg_no_missing(action, "the state column")

  # The document identifier is the deterministic tie-break, so two documents
  # by the same actor at the same time never depend on input order.
  tie <- as.character(docs[["doc"]] %||% seq_len(nrow(docs)))
  ord <- .ho_order(actor_values, time_values, tie)
  out <- data.frame(
    actor = actor_values[ord],
    time = time_values[ord],
    action = action[ord],
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  .ho_require(
    "internal: `hg_sequences()` must return one row per document" =
      nrow(out) == nrow(docs)
  )
  out
}

# The documents table of a hypergraph, or a classed error saying it has none.
.thg_documents <- function(hg) {
  docs <- hg[["text"]][["documents"]]
  if (!is.data.frame(docs) || nrow(docs) == 0L) {
    .thg_bad_input(paste0(
      "`hg` carries no documents table; `hg_sequences()` needs a ",
      "text_hypergraph() built from a data.frame whose columns identify the ",
      "actor and the order of each document"
    ))
  }
  docs
}

# Every name in `cols` must be a column of `df`; otherwise a classed error
# naming the missing column and what is on offer.
.thg_require_columns <- function(df, cols, what) {
  missing_cols <- setdiff(cols, names(df))
  if (length(missing_cols) > 0L) {
    .thg_bad_input(sprintf(
      "%s has no column %s; it has: %s",
      what, paste0("\"", missing_cols, "\"", collapse = ", "),
      paste(names(df), collapse = ", ")
    ))
  }
  invisible(df)
}

# `NA` in an actor, a time or a state would silently shorten or reorder a
# sequence, so it is refused rather than dropped.
.thg_no_missing <- function(x, what) {
  if (anyNA(x)) {
    .thg_bad_input(sprintf(
      "%s contains %d missing value(s); drop or impute those documents first",
      what, sum(is.na(x))
    ))
  }
  invisible(x)
}

# Align an `hg_cluster()` partition onto the documents table, by document id.
.thg_cluster_states <- function(docs, clusters, state) {
  .thg_require_columns(clusters, c("node", state), "`clusters`")
  .thg_require_columns(docs, "doc", "the documents table")
  nodes <- as.character(clusters[["node"]])
  if (anyDuplicated(nodes) > 0L) {
    .thg_bad_input(
      "`clusters` must have one row per node; `node` has duplicates"
    )
  }
  idx <- match(as.character(docs[["doc"]]), nodes)
  if (anyNA(idx)) {
    .thg_bad_input(sprintf(
      paste0("`clusters` covers %d of the %d documents; it must assign a ",
             "state to every document of `hg` (is it a partition of the ",
             "words rather than the documents?)"),
      sum(!is.na(idx)), nrow(docs)
    ))
  }
  as.character(clusters[[state]][idx])
}
