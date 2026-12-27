# ---- hypergraph(): the main constructor ------------------------------------
# One verb for every input. Each method hands its input to the constructor of
# that kind of data and returns that constructor's result unchanged.

#' Construct a hypergraph from different data structures
#'
#' @description
#' `hypergraph()` constructs a hypergraph from a supported data structure. A
#' hypergraph consists of a set of nodes and a collection of hyperedges, where
#' each hyperedge can contain any number of nodes. Unlike an ordinary network,
#' which represents relationships between pairs of nodes, a hypergraph
#' preserves relationships involving multiple nodes as a single unit.
#'
#' For example, a paper and its authors can be represented as one hyperedge
#' containing all contributing authors. Similarly, a trial and the different
#' types of events observed during that trial can form a single hyperedge.
#' Representing these relationships as an ordinary network would require
#' converting them into pairs, thereby losing the information that the nodes
#' originally belonged to the same group.
#'
#' The `hypergraph()` function provides a unified interface for constructing
#' hypergraphs from different types of data. Depending on the input and
#' supplied arguments, it selects one of four construction methods:
#' membership, temporal, window-based, or clique-based construction.
#' Alternatively, the construction method can be specified explicitly through
#' `type`.
#'
#' The function delegates construction to [hypergraph_membership()],
#' [hypergraph_temporal()], [hypergraph_window()], or [hypergraph_cliques()],
#' and returns their result unchanged.
#'
#' @aliases hypergraph.Matrix hypergraph.cograph_network
#' @aliases hypergraph.data.frame hypergraph.default
#' @aliases hypergraph.list hypergraph.matrix
#' @aliases hypergraph.net_clustering hypergraph.net_hg_topics
#' @aliases hypergraph.net_mmm hypergraph.netobject
#' @aliases hypergraph.netobject_group hypergraph.tna
#' @param data An object containing the information from which the
#'   hypergraph is constructed. Supported inputs include:
#'   * A data frame in long format, with one row per membership or event.
#'   * A list of character vectors, where each vector represents a sequence.
#'   * A square numeric matrix containing edge weights.
#'   * A network object of class `netobject`, `cograph_network`, or `tna`.
#'   * A topic model created with [hg_topics()], where documents are
#'     represented as hyperedges over their topics.
#'   * A clustered sequence object of class `net_clustering`, `net_mmm`, or
#'     `netobject_group`, where sets are counted within each cluster.
#' @param type An optional character string specifying the construction
#'   method. Supported values are `"membership"`, `"temporal"`, `"window"`,
#'   and `"cliques"`. When `NULL`, the construction method is inferred from
#'   the input class and supplied arguments.
#'
#'   If the requested construction is incompatible with the input, the
#'   function raises an error indicating the construction types supported by
#'   that input.
#' @param ... Additional arguments passed to the selected construction
#'   function. These arguments specify the node and hyperedge identifiers,
#'   temporal information, sequence windows, edge thresholds, counting rules,
#'   and other construction-specific options.
#' @details
#' # Construction methods
#'
#' The function supports four methods for defining hyperedges. Each method
#' represents a different interpretation of what constitutes a group of
#' nodes.
#'
#' ## Membership hypergraphs
#'
#' Membership construction creates one hyperedge for each distinct group
#' identified in the data. It is appropriate when the input explicitly records
#' which nodes belong to which group.
#'
#' For a data frame, the `node` argument identifies the column containing node
#' names, while `hyperedge` identifies the column containing group
#' identifiers. Each distinct hyperedge identifier defines one hyperedge
#' containing all associated nodes.
#'
#' For example, an authorship table can represent papers as hyperedges and
#' authors as nodes. All authors associated with the same paper belong to one
#' hyperedge.
#'
#' Membership construction can also use an edge list. In this case, `from` and
#' `to` identify the endpoint columns, and each row defines a hyperedge.
#'
#' When multiple members are stored in a single cell, `separator` specifies
#' the literal character separating their names. Surrounding whitespace and
#' empty entries are removed.
#'
#' Membership data can optionally include weights through `weight`. By
#' default, membership is binary. When weights are supplied, repeated entries
#' for the same node within a hyperedge are summed.
#'
#' ## Temporal hypergraphs
#'
#' Temporal construction represents memberships together with their associated
#' times. It is used when the presence of nodes within hyperedges changes over
#' time.
#'
#' The `time` argument identifies the instant at which a membership occurs.
#' Alternatively, `start` and `end` identify the beginning and end of a
#' membership interval. Both interval endpoints are included. A missing end
#' value indicates that the membership remains active until the end of the
#' observation period. Supplying only `start` represents instantaneous
#' contacts.
#'
#' The temporal scale can be specified through `time_unit`, which accepts
#' `"auto"`, `"seconds"`, `"minutes"`, `"hours"`, `"days"`, or `"weeks"`.
#' Numeric times retain their original scale.
#'
#' The observation period can be restricted using `observation_start` and
#' `observation_end`. If these values are omitted, the observation boundaries
#' are inferred from the data.
#'
#' Temporal construction returns an object of class
#' `net_temporal_hypergraph`. The resulting object can be examined at a
#' particular instant or over a period using [hg_snapshot()].
#'
#' ## Window-based hypergraphs
#'
#' Window construction identifies hyperedges from consecutive events or states
#' in a sequence. It is appropriate when the relationship between nodes is
#' determined by their proximity in an observed sequence rather than by an
#' explicitly recorded group.
#'
#' The `window` argument determines the number of consecutive positions or
#' message rows included in each window. Its default value is three, and it
#' must be an integer of at least two.
#'
#' The `step` argument specifies the distance between the starting positions
#' of successive windows. Its default value is one, producing overlapping
#' windows. Setting `step` equal to `window` produces non-overlapping blocks.
#'
#' When a sequence contains repeated states, each state occupies its original
#' position in the window but appears only once in the resulting hyperedge.
#'
#' The `time` argument can specify the ordering of events within each
#' sequence. When it is omitted, the original row order is used. If a time
#' column is supplied, `time_threshold` determines the maximum permitted gap
#' between consecutive events before a new sequence is started. Its default
#' value is 900 seconds. Setting it to `FALSE` disables this splitting
#' behavior.
#'
#' By default, identical hyperedges generated from different windows are
#' collapsed into one hyperedge, with their frequency recorded as a weight.
#' Setting `collapse = FALSE` retains individual windows and records their
#' corresponding sequence and positions.
#'
#' The `min_size` argument specifies the minimum number of distinct states
#' required in a window. The `min_weight` argument specifies the minimum
#' number of windows in which an identical set must occur. Values greater than
#' one for `min_weight` require `collapse = TRUE`.
#'
#' Window construction also supports numeric or logical code columns through
#' `codes`. Positive numeric values and `TRUE` indicate active codes, while
#' zero and `NA` indicate inactive codes. In this case, `mode` determines
#' whether windows are overlapping or non-overlapping.
#'
#' ## Clique-based hypergraphs
#'
#' Clique construction derives hyperedges from a pairwise network. Each clique
#' becomes a hyperedge containing all nodes in that clique.
#'
#' A clique represents a set of nodes in which every pair of nodes is
#' connected. Consequently, clique-based construction provides a way of
#' deriving higher-order structures from an existing network.
#'
#' The `threshold` argument specifies the minimum absolute edge weight
#' required for two nodes to be considered connected. Its default value is
#' zero, retaining nonzero edges.
#'
#' By default, qualifying pairs are also included as hyperedges. Setting
#' `include_pairwise = FALSE` retains only cliques containing three or more
#' nodes.
#'
#' The `max_size` argument determines the largest clique size considered. Its
#' default value is three, and it must be an integer of at least two.
#'
#' For cliques of size three or greater, `p` specifies the probability of
#' retaining each clique. Its default value is one, meaning that all eligible
#' cliques are retained. When sampling is used, `seed` can specify an integer
#' random seed.
#'
#' An important distinction is that a clique-derived hyperedge represents a
#' structural property of the network. It indicates that all pairs of nodes
#' are connected, but does not establish that these nodes were observed
#' participating together in an actual group or event.
#'
#' # Automatic construction
#'
#' When `type = NULL`, `hypergraph()` determines the construction method from
#' the input and its arguments.
#'
#' For data frames, the following rules are applied in order:
#'
#' 1. If any of `window`, `step`, `time_threshold`, `min_weight`, `codes`, or
#'    `mode` is supplied, window construction is selected.
#' 2. Otherwise, if `action` is supplied, unordered event-set construction is
#'    selected.
#' 3. Otherwise, if any of `time`, `start`, `end`, `time_unit`,
#'    `observation_start`, or `observation_end` is supplied, temporal
#'    construction is selected.
#' 4. Otherwise, membership construction is selected.
#'
#' A wide data frame containing one sequence per row does not automatically
#' trigger window construction. In this case, specify `type = "window"`
#' explicitly.
#'
#' A list of character vectors always produces a window-based hypergraph. A
#' matrix or network object produces a clique-based hypergraph unless a window
#' argument is supplied and the input contains the required sequence
#' information. Sparse matrices are converted to dense matrices before clique
#' construction.
#'
#' Topic models and clustered sequences use membership construction.
#'
#' # Counting unordered event sets
#'
#' When `type = NULL`, an event log can be interpreted as a collection of
#' unordered event sets by supplying `action` together with `session`,
#' `actor`, or both.
#'
#' The `action` argument identifies the column containing the event or state
#' observed at each row. The `session` argument identifies the sequence to
#' which an event belongs, while `actor` identifies the entity associated with
#' the events.
#'
#' When only `actor` is supplied, each actor contributes one set. When both
#' `actor` and `session` are supplied, session identifiers are interpreted
#' separately for each actor.
#'
#' Unlike window construction, unordered event-set construction does not
#' preserve event order or require consecutive observations. It creates one
#' set of distinct events for each identified actor or session.
#'
#' The resulting sets can be counted and filtered using `top`, `min_share`,
#' `group`, and `min_size`. Identical sets are counted separately within their
#' respective groups. The resulting frequencies and proportions can be
#' retrieved using `hg_get(x, what = "sets")`.
#'
#' # Set-counting arguments
#'
#' The following arguments control the selection and counting of identical
#' sets in membership data, unordered event logs, topic models, and clustered
#' sequences.
#'
#' * `group`: A column used to count sets separately within different
#'   groups. Its value must remain constant within each original hyperedge.
#'   For example, specifying `group = "outcome"` and `top = 6` produces a
#'   separate ranking of up to six sets for each outcome.
#' * `top`: A positive integer specifying the maximum number of the
#'   most frequent sets to retain. A value between zero and one specifies
#'   the proportion of eligible observations that the retained sets must
#'   cover. For example, `top = 0.95` retains the shortest ranked list of
#'   sets covering at least 95 percent of eligible observations. Setting
#'   `top = 1` retains only the most frequent set, while `top = Inf`
#'   retains all eligible sets.
#'
#'   When counting is performed, the default is eight sets per group unless
#'   `min_share` is supplied. Ties are resolved by set name.
#' * `min_share`: The minimum proportion of observations in a group
#'   that must contain an identical set for it to be retained. Values must
#'   be in the interval `(0, 1]`. For example, `min_share = 0.01` retains
#'   sets occurring in at least one percent of observations in the group.
#'   When `top` is not supplied, all sets satisfying this criterion are
#'   retained.
#' * `states`: A vector of state or topic names to retain before
#'   counting. By default, all available states are included.
#' * `min_size`: The minimum number of distinct nodes required in a
#'   counted set. Its default value is one. When calculating shares, all
#'   observations in the group are used as the denominator, including
#'   observations excluded by filtering.
#' * `threshold`: For weighted membership data, specifies the minimum
#'   summed weight required for a node to belong to a hyperedge. The
#'   threshold is applied before counting. For topic models, it specifies
#'   the minimum topic share within a document and must be between zero
#'   and one.
#'
#' Counted tables accept `weight` only when `threshold` is supplied. They do
#' not support a custom `nodes` vector or sparse storage.
#'
#' # Additional arguments
#'
#' \describe{
#'   \item{`nodes`}{A vector containing all node names to include in the
#'     hypergraph, including nodes without memberships. For temporal data,
#'     this argument can also be a data frame containing node names in its
#'     first column and entry times in a column named `start`.}
#'   \item{`sparse`}{Logical. If `TRUE`, the incidence matrix, or the
#'     incidence matrices of temporal snapshots, are stored in sparse form.
#'     The default is `FALSE`.}
#'   \item{`timezone`}{The time zone used for timestamps without an
#'     explicitly specified time zone. The default is `"UTC"`.}
#' }
#' @return A hypergraph object of class `net_hg`, or an object of class
#'   `net_temporal_hypergraph` when temporal information is included.
#'
#'   The returned object contains the nodes, hyperedges, and their membership
#'   information. Depending on the construction method, it may also contain
#'   temporal information, weights, frequencies, or sequence positions.
#'
#'   Printing the object displays its hyperedges, their sizes, and their
#'   members.
#'
#'   The resulting hypergraph can be examined using [hg_get()], which
#'   retrieves hyperedges, nodes, or memberships as a data frame. The generic
#'   `plot()` method visualizes each hyperedge as a region surrounding its
#'   member nodes.
#'
#'   For temporal hypergraphs, [hg_snapshot()] extracts a static hypergraph
#'   at a specified instant or over a specified period.
#' @seealso [hypergraph_membership()], [hypergraph_temporal()],
#'   [hypergraph_window()], and [hypergraph_cliques()] for the individual
#'   construction methods.
#'
#'   [hg_snapshot()] for extracting temporal snapshots; [hg_get()] for
#'   retrieving hypergraph data; [hg_measures()] for describing hypergraph
#'   structure; [pairwise_network()] for deriving a pairwise network from a
#'   hypergraph; and [text_hypergraph()] for constructing hypergraphs from a
#'   text corpus.
#' @examples
#' # ---- Membership construction ----
#' # Each paper is represented as a hyperedge containing its authors.
#' authorships <- data.frame(
#'   paper = c("p1", "p1", "p1", "p2", "p2",
#'             "p3", "p3", "p3", "p3"),
#'   author = c("Ana", "Ben", "Cai", "Ana", "Dee",
#'              "Ben", "Cai", "Dee", "Eli")
#' )
#'
#' papers <- hypergraph(
#'   authorships,
#'   node = "author",
#'   hyperedge = "paper"
#' )
#'
#' papers
#'
#' # The same information can be represented with multiple authors stored in
#' # a single cell.
#' records <- data.frame(
#'   paper = c("p1", "p2", "p3"),
#'   authors = c(
#'     "Ana; Ben; Cai",
#'     "Ana; Dee",
#'     "Ben; Cai; Dee; Eli"
#'   )
#' )
#'
#' hypergraph(
#'   records,
#'   node = "authors",
#'   hyperedge = "paper",
#'   separator = ";"
#' )
#'
#' # ---- Unordered event sets ----
#' # An event log can be converted into hyperedges representing the distinct
#' # event types observed in each trial. The `top` argument retains the four
#' # most frequent sets. The first 8,000 events keep the example short.
#' events <- head(tutoring_events, 8000)
#' trial_sets <- hypergraph(
#'   events,
#'   action = "event",
#'   session = "trial",
#'   top = 4
#' )
#'
#' hg_get(trial_sets, what = "sets")
#'
#' # ---- Window construction ----
#' # Hyperedges from windows of three consecutive events within each trial.
#' # Only sets occurring in at least 100 windows are retained.
#' hypergraph(
#'   events,
#'   action = "event",
#'   session = "trial",
#'   time = "position",
#'   window = 3,
#'   min_weight = 100
#' )
#'
#' # A list of sequences can also be supplied directly. Each sequence
#' # produces windows of two consecutive positions.
#' hypergraph(
#'   list(
#'     c("a", "b", "c", "a"),
#'     c("b", "c", "d")
#'   ),
#'   window = 2
#' )
#'
#' # ---- Temporal construction ----
#' # Website visits as temporal memberships. Each visit is a hyperedge
#' # containing the pages opened during that visit.
#' visits <- data.frame(
#'   visit = c("u1.1", "u1.1", "u1.2",
#'             "u1.2", "u2.1", "u2.1"),
#'   page = c("home", "cart", "home",
#'            "help", "home", "cart"),
#'   position = c(1, 2, 1, 2, 1, 2)
#' )
#'
#' timed <- hypergraph(
#'   visits,
#'   node = "page",
#'   hyperedge = "visit",
#'   time = "position"
#' )
#'
#' hg_snapshot(
#'   timed,
#'   at = 2,
#'   mode = "cumulative"
#' )
#'
#' # ---- Clique construction ----
#' # A pairwise network can be converted into a hypergraph by identifying its
#' # cliques.
#' weights <- matrix(
#'   c(0, 1, 1,
#'     1, 0, 1,
#'     1, 1, 0),
#'   3, 3,
#'   dimnames = list(
#'     c("x", "y", "z"),
#'     c("x", "y", "z")
#'   )
#' )
#'
#' hypergraph(weights)
#'
#' # To retain only cliques of size three or greater, exclude pairwise
#' # hyperedges.
#' hypergraph(
#'   weights,
#'   include_pairwise = FALSE
#' )
#' @export
hypergraph <- function(data, type = NULL, ...) UseMethod("hypergraph")

# arguments that select a route for a data frame or a model object
.hgm_window_args <- c("window", "step", "time_threshold", "min_weight", "codes",
                      "mode")
.hgm_clock_args <- c("time", "start", "end", "observation_start",
                     "observation_end", "time_unit")

.hgm_types <- c("membership", "temporal", "window", "cliques")

# The type of a hypergraph() call: `NULL` (read from the arguments) or one of
# `allowed`, the types the input's class can be built as.
.hgm_type <- function(type, allowed, input) {
  if (is.null(type)) return(NULL)
  type <- .hon_check_choice(type, .hgm_types, "type")
  if (!type %in% allowed) {
    .thg_bad_input(sprintf(
      "`type = \"%s\"` does not apply to %s; it can be built as %s", type,
      input, paste0("\"", allowed, "\"", collapse = " or ")))
  }
  type
}

#' @export
hypergraph.data.frame <- function(data, type = NULL, ...) {
  type <- .hgm_type(type, c("membership", "temporal", "window"),
                    "a data frame")
  if (!is.null(type)) {
    return(switch(type,
                  membership = hypergraph_membership(data, ...),
                  temporal = hypergraph_temporal(data, ...),
                  window = hypergraph_window(data, ...)))
  }
  given <- names(list(...))
  if (any(given %in% .hgm_window_args)) {
    return(hypergraph_window(data, ...))
  }
  if ("action" %in% given) {
    return(.hgm_event_sets(data, ...))
  }
  if (any(given %in% .hgm_clock_args)) {
    return(hypergraph_temporal(data, ...))
  }
  hypergraph_membership(data, ...)
}

# Event data without a window: the actions of each session (within its actor,
# when both are given), or of each actor, form one hyperedge, built as
# membership data with the action as the node.
.hgm_event_sets <- function(data, action, actor = NULL, session = NULL, ...) {
  dots <- names(list(...))
  ordered <- intersect(dots, .hgm_clock_args)
  if (length(ordered)) {
    .thg_bad_input(sprintf(paste0(
      "the actions of a session form an unordered set, so %s does not ",
      "apply; give `window` for windows of consecutive actions"),
      paste0("`", ordered, "`", collapse = ", ")))
  }
  given <- Filter(Negate(is.null), list(action, actor, session))
  names_column <- vapply(given, function(column) {
    is.character(column) && length(column) == 1L && column %in% names(data)
  }, logical(1L))
  if (!all(names_column)) {
    .thg_bad_input(paste0("`action`, `actor` and `session` must each name ",
                          "one column of `data`"))
  }
  if (is.null(actor) && is.null(session)) {
    .thg_bad_input(paste0("event data need a `session` or an `actor` whose ",
                          "actions form a hyperedge, or `window` for windows"))
  }
  keys <- c(actor, session)
  if (anyNA(data[keys])) {
    .thg_bad_input(sprintf(paste0(
      "missing values in %s: every event needs an identifier; drop or ",
      "relabel these rows first"), paste0("`", keys, "`", collapse = ", ")))
  }
  hyperedge <- session %||% actor
  data[[hyperedge]] <- if (is.null(actor) || is.null(session)) {
    as.character(data[[hyperedge]])
  } else {
    .hgm_unit_labels(data[[actor]], data[[session]])
  }
  hypergraph_membership(data, node = action, hyperedge = hyperedge, ...)
}

# One label per hyperedge unit. With a session within its actor, the unit is
# the (actor, session) tuple: tuples are told apart by their integer codes,
# never by the pasted label, so `a.b` + `c` and `a` + `b.c` stay two units.
# When every session belongs to one actor, the session already names the
# unit and is the label. Otherwise the label is `actor.session`; two tuples
# whose labels coincide get distinct labels from make.unique(), in order of
# first appearance.
.hgm_unit_labels <- function(actor, session) {
  actor <- as.character(actor)
  session <- as.character(session)
  code <- match(actor, unique(actor)) * (length(session) + 1) +
    match(session, unique(session))
  tuple <- match(code, unique(code))
  if (identical(max(tuple, 0L), length(unique(session)))) return(session)
  first <- match(seq_len(max(tuple, 0L)), tuple)
  labels <- make.unique(paste(actor[first], session[first], sep = "."),
                        sep = "#")
  labels[tuple]
}

#' @export
hypergraph.list <- function(data, type = NULL, ...) {
  .hgm_type(type, "window", "a list of sequences")
  hypergraph_window(data, ...)
}

.hgm_network <- function(data, type, ...) {
  type <- .hgm_type(type, c("cliques", "window"), "a network")
  if (identical(type, "window") ||
      (is.null(type) && any(names(list(...)) %in% .hgm_window_args))) {
    return(hypergraph_window(data, ...))
  }
  hypergraph_cliques(data, ...)
}

#' @export
hypergraph.matrix <- function(data, type = NULL, ...) {
  .hgm_network(data, type, ...)
}

# clique finding works on a dense adjacency; a sparse matrix is converted
#' @export
hypergraph.Matrix <- function(data, type = NULL, ...) {
  .hgm_network(as.matrix(data), type, ...)
}

#' @export
hypergraph.netobject <- function(data, type = NULL, ...) {
  .hgm_network(data, type, ...)
}

#' @export
hypergraph.cograph_network <- function(data, type = NULL, ...) {
  .hgm_network(data, type, ...)
}

#' @export
hypergraph.tna <- function(data, type = NULL, ...) {
  .hgm_network(data, type, ...)
}

.hgm_sets <- function(data, type, input, ...) {
  .hgm_type(type, "membership", input)
  hypergraph_membership(data, ...)
}

#' @export
hypergraph.net_hg_topics <- function(data, type = NULL, ...) {
  .hgm_sets(data, type, "a topic model", ...)
}

#' @export
hypergraph.net_mmm <- function(data, type = NULL, ...) {
  .hgm_sets(data, type, "a clustering of sequences", ...)
}

#' @export
hypergraph.net_clustering <- function(data, type = NULL, ...) {
  .hgm_sets(data, type, "a clustering of sequences", ...)
}

#' @export
hypergraph.netobject_group <- function(data, type = NULL, ...) {
  .hgm_sets(data, type, "a clustering of sequences", ...)
}

#' @export
hypergraph.default <- function(data, type = NULL, ...) {
  .thg_bad_input(sprintf(paste0(
    "hypergraph() reads a data frame, a list of sequences, a network, a ",
    "topic model or a clustering of sequences, not an object of class %s"),
    paste(class(data), collapse = "/")))
}
