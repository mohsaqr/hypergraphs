# ---- hypergraph(): the main constructor ------------------------------------
# One verb for every input. Each method hands its input to the constructor of
# that kind of data and returns that constructor's result unchanged.

#' Build a hypergraph
#'
#' @description
#' A hyperedge is a set of nodes that belong together. For example, each
#' paper in an authorship table is one hyperedge, and its authors are the
#' nodes. The same author can belong to several papers.
#'
#' In an event log, you can group events by trial or by their order.
#' For example, `hypergraph(tutoring_events, action = "event", session = "trial")`
#' groups the event types in each trial. Adding `window = 3` groups the
#' event types in each run of three consecutive events within a trial.
#'
#' @aliases hypergraph.Matrix hypergraph.cograph_network
#' @aliases hypergraph.data.frame hypergraph.default
#' @aliases hypergraph.list hypergraph.matrix
#' @aliases hypergraph.net_clustering hypergraph.net_hg_topics
#' @aliases hypergraph.net_mmm hypergraph.netobject
#' @aliases hypergraph.netobject_group hypergraph.tna
#' @param data A data frame, a list of character sequences, a matrix,
#'   a network (`netobject`, `cograph_network` or `tna`), a topic model
#'   from [hg_topics()], or clustered sequences (`net_clustering`,
#'   `net_mmm` or `netobject_group`). Give column names as strings.
#' @param type How to form hyperedges. The default `NULL` selects a
#'   construction from the input and the arguments (see Details).
#'   \describe{
#'     \item{`"membership"`}{One set per identifier, such as a paper or a
#'       trial. Supply `node` and `hyperedge`. See [hypergraph_membership()].}
#'     \item{`"temporal"`}{Memberships at an instant or over an interval.
#'       Supply `time` or `start` and `end`. See [hypergraph_temporal()].}
#'     \item{`"window"`}{The distinct states or codes in consecutive events
#'       within a sequence. See [hypergraph_window()].}
#'     \item{`"cliques"`}{Groups of mutually connected nodes in a pairwise
#'       network. See [hypergraph_cliques()].}
#'   }
#' @param ... Named arguments for the chosen construction. For example,
#'   `top = 6` selects frequent sets, `window = 3` sets the number of events
#'   in a window, and `max_size = 6` limits the size of a clique.
#'
#'   **Membership and temporal tables**
#'
#'   \describe{
#'     \item{`node`, `hyperedge`}{Columns naming the member and the set
#'       it belongs to. With `node = "event", hyperedge = "step"`, each
#'       distinct event type is a node and each step is a hyperedge.}
#'     \item{`from`, `to`}{For an edge list, give the two endpoint columns
#'       in place of `node` and `hyperedge`. Each row defines one hyperedge.}
#'     \item{`separator`}{A literal string that separates members within
#'       one cell of `node`, such as `";"` in `"Ana; Ben"`. Surrounding
#'       spaces and empty entries are removed.}
#'     \item{`weight`}{Numeric column of membership weights. Static
#'       membership is binary by default. With `weight`, repeated entries
#'       for a node in the same hyperedge are summed.}
#'     \item{`nodes`}{Vector of all node names, including those with no
#'       memberships. For temporal data you can also give a data frame of
#'       names in the first column and entry times in a `start` column.}
#'     \item{`sparse`}{Set to `TRUE` to store the incidence matrix, or the
#'       incidence matrices of temporal snapshots, in sparse form.
#'       Default `FALSE`.}
#'   }
#'
#'   **Event logs**
#'
#'   \describe{
#'     \item{`action`}{Column holding one state per row, such as `"event"`.
#'       For one unordered set per session or actor, leave `type = NULL`
#'       and supply `session`, `actor` or both. Omit the clock and window
#'       arguments. You can apply the set counts below.}
#'     \item{`actor`}{Column identifying whose events belong together.
#'       With `actor = "child"` alone as the identifier, each child
#'       contributes one set.}
#'     \item{`session`}{Column identifying a sequence, such as `"trial"`.
#'       When both identifiers are given, the same session label for
#'       different actors identifies separate sequences. Windows also
#'       respect these boundaries.}
#'   }
#'
#'   **Counting repeated sets**
#'
#'   On a membership table or unordered event log, supplying `top`,
#'   `min_share` or `group` counts identical sets of distinct nodes.
#'   Otherwise, two trials with the same events remain separate hyperedges.
#'   Use `hg_get(x, what = "sets")` to read the counts and shares.
#'
#'   \describe{
#'     \item{`group`}{Column for counting sets separately, such as
#'       `"outcome"`. Its value must be constant within each original
#'       hyperedge. With `group = "outcome", top = 6` each outcome gets
#'       its own ranking of up to six sets.}
#'     \item{`top`}{A positive integer keeps that many of the most frequent
#'       sets. A fraction between zero and one keeps the shortest ranked
#'       list covering that fraction of eligible observations. For example,
#'       `top = 0.95` covers at least 95 percent, `top = 1` keeps just
#'       the most frequent set, and `top = Inf` keeps all eligible sets.
#'       Ties are broken by set name. The default when counting is eight
#'       per group unless `min_share` is supplied.}
#'     \item{`min_share`}{Minimum proportion of observations in the group
#'       with this exact set, in (0, 1]. For example, `min_share = 0.01`
#'       retains sets found in at least one percent of trials. Without
#'       `top`, all qualifying sets are kept.}
#'     \item{`states`}{Vector of state or topic names to retain before
#'       counting. By default all are used.}
#'     \item{`min_size`}{Minimum number of distinct nodes in a counted
#'       set (default `1`). Shares use all observations in the group as
#'       the denominator, even after filtering.}
#'     \item{`threshold`}{For weighted membership data, a positive minimum
#'       summed weight for a node to belong to a hyperedge. Applied before
#'       counting. For a topic model, the required minimum topic share
#'       in a document, in (0, 1].}
#'   }
#'
#'   Counted tables accept `weight` only with `threshold` and do not accept
#'   a custom `nodes` vector or sparse storage. Topic models count sets of
#'   topics per document and can use `group` from the document table.
#'   Clustered sequences count sets within each cluster and accept `top`,
#'   `min_share` and `states`.
#'
#'   **Windows of events or coded messages**
#'
#'   \describe{
#'     \item{`window`}{Number of consecutive positions or message rows
#'       per window. An integer of at least two, default `3`. Repeated
#'       states occupy positions but appear only once in the set.}
#'     \item{`time`}{Column ordering events within each sequence, such as
#'       a timestamp or a position. Defaults to row order.}
#'     \item{`time_threshold`}{A gap longer than this many seconds starts a
#'       new sequence when `time` is given. Default `900` (15 minutes).
#'       Use `FALSE` to disable splitting at gaps.}
#'     \item{`timezone`}{Time zone for timestamps without one.
#'       Default `"UTC"`. See [sequence-input].}
#'     \item{`step`}{Number of positions between starts of state windows.
#'       The default `1` slides one position at a time. Set it equal to
#'       `window` for disjoint blocks. Only full state windows count.}
#'     \item{`codes`}{Names of at least two numeric or logical code
#'       columns, in place of `action`. Positive values and `TRUE` mark
#'       active codes. Zero and `NA` mark inactive codes.}
#'     \item{`mode`}{For `codes`, use this instead of `step`.
#'       `"non-overlapping"` (default) includes the last partial block.
#'       `"overlapping"` slides one row at a time and keeps full windows.}
#'     \item{`collapse`}{By default (`TRUE`), windows with the same set
#'       become one hyperedge weighted by the number of such windows.
#'       `FALSE` keeps each window and records its sequence and positions.}
#'     \item{`min_size`}{Minimum number of distinct states or active codes
#'       in a window. Default `1`.}
#'     \item{`min_weight`}{Minimum number of windows containing the same
#'       exact set. Default `1`. For example, `min_weight = 1000` keeps
#'       sets observed in at least 1,000 windows. Values above one require
#'       `collapse = TRUE`.}
#'   }
#'
#'   **Temporal data**
#'
#'   \describe{
#'     \item{`time`}{Column giving the instant of each contact. Members
#'       of the same hyperedge can have different contact times.}
#'     \item{`start`, `end`}{Columns giving the first and last times a
#'       membership is active, including both endpoints. A missing end
#'       value extends to the end of observation. Supplying only the
#'       `start` column gives instantaneous contacts.}
#'     \item{`time_unit`}{Unit for calendar times. Choose `"auto"`
#'       (default), `"seconds"`, `"minutes"`, `"hours"`, `"days"` or
#'       `"weeks"`. Numeric times keep their original scale.}
#'     \item{`observation_start`, `observation_end`}{Optional bounds on
#'       the observation period. Supply values on the stored time scale
#'       or dates for calendar data. Omitted bounds come from the data.}
#'   }
#'
#'   **Cliques of a pairwise network**
#'
#'   \describe{
#'     \item{`threshold`}{Minimum absolute edge weight for two nodes to
#'       be connected. Default `0` keeps nonzero edges.}
#'     \item{`include_pairwise`}{Include qualifying pairs as hyperedges
#'       (default `TRUE`). Use `FALSE` to keep only cliques of size three
#'       or more.}
#'     \item{`max_size`}{Largest clique size to consider. An integer of
#'       at least two, default `3`. With `max_size = 6` and
#'       `include_pairwise = FALSE`, sizes three through six are eligible.}
#'     \item{`p`}{Probability of including each clique of size three or
#'       more, from zero to one. Default `1` keeps them all.}
#'     \item{`seed`}{Optional integer seed for sampling when `0 < p < 1`.}
#'   }
#' @details
#' **How the default type is selected**
#'
#' For a data frame, `window`, `step`, `time_threshold`, `min_weight`,
#' `codes` or `mode` selects windows first. Otherwise, `action` selects
#' unordered event sets. Next, any of `time`, `start`, `end`, `time_unit`,
#' `observation_start` or `observation_end` selects temporal data. Other
#' data frames use membership. Use `type = "window"` for a wide sequence
#' table with one sequence per row.
#'
#' A list of sequences selects windows. A network or matrix selects
#' cliques unless windows are requested. For windows, supply a character
#' matrix of sequences or a model carrying sequences. Sparse matrices
#' are converted to dense matrices before clique enumeration. Topic
#' models and clustered sequences select membership.
#'
#' For unordered event sets, the `action` shortcut requires `type = NULL`.
#' With explicit `type = "membership"`, use `node` and `hyperedge` instead.
#' @return A static `net_hg`, or a `net_temporal_hypergraph` for temporal
#'   data. Use [hg_snapshot()] to extract a static time slice. Use
#'   [hg_get()] to inspect the hyperedges, nodes or memberships and
#'   `plot()` to draw the result.
#' @section Conditions:
#' Unsupported input classes and incompatible types raise
#' `hypergraphs_bad_input`. Unordered event sets require an actor or a
#' session and reject clock arguments. Each constructor also checks its
#' own arguments.
#' @references
#' Battiston, F., Cencetti, G., Iacopini, I., Latora, V., Lucas, M., Patania,
#' A., Young, J.-G., & Petri, G. (2020). Networks beyond pairwise
#' interactions: Structure and dynamics. \emph{Physics Reports}, 874, 1-92.
#' \doi{10.1016/j.physrep.2020.05.004}
#' @seealso [text_hypergraph()] for a corpus; [pairwise_network()] for the
#'   pairwise network of a hypergraph.
#' @examples
#' # Each paper binds its authors
#' authorships <- data.frame(
#'   paper = c("p1", "p1", "p1", "p2", "p2", "p3", "p3", "p3", "p3"),
#'   author = c("Ana", "Ben", "Cai", "Ana", "Dee", "Ben", "Cai", "Dee", "Eli"))
#' papers <- hypergraph(authorships, type = "membership", node = "author",
#'                      hyperedge = "paper")
#' papers
#'
#' # The same papers, with the authors of a paper in one cell
#' records <- data.frame(
#'   paper = c("p1", "p2", "p3"),
#'   authors = c("Ana; Ben; Cai", "Ana; Dee", "Ben; Cai; Dee; Eli"))
#' hypergraph(records, node = "authors", hyperedge = "paper", separator = ";")
#'
#' # Events: the pages of each visit form one hyperedge
#' visits <- data.frame(
#'   user = c("u1", "u1", "u1", "u1", "u2", "u2"),
#'   visit = c(1, 1, 2, 2, 1, 1),
#'   page = c("home", "cart", "home", "help", "home", "cart"))
#' hypergraph(visits, action = "page", actor = "user", session = "visit")
#'
#' # Count the most frequent page sets separately for each device.
#' visits$device <- c("phone", "phone", "laptop", "laptop", "phone", "phone")
#' sets <- hypergraph(visits, action = "page", actor = "user",
#'                    session = "visit", group = "device", top = 2)
#' hg_get(sets, what = "sets")
#'
#' # Cover at least 95 percent of trials with the most frequent event sets.
#' hypergraph(tutoring_events, action = "event", session = "trial", top = 0.95)
#'
#' # Keep each event set that appears in at least one percent of all trials.
#' hypergraph(tutoring_events, action = "event", session = "trial",
#'            min_share = 0.01)
#'
#' # Each page is present at the position when it was visited.
#' visits$position <- c(1, 2, 1, 2, 1, 2)
#' visits$id <- paste(visits$user, visits$visit, sep = ".")
#' timed <- hypergraph(visits, type = "temporal", node = "page",
#'                     hyperedge = "id", time = "position")
#' hg_snapshot(timed, at = 2, mode = "cumulative")
#'
#' # Retain the two-page sets that occur in at least two windows.
#' hypergraph(visits, type = "window", action = "page", actor = "user",
#'            session = "visit", time = "position", window = 2, min_weight = 2)
#'
#' # Coded messages: the codes of two consecutive messages form one hyperedge
#' chat <- data.frame(
#'   group = c("g1", "g1", "g1", "g1", "g2", "g2"),
#'   sent = as.POSIXct("2024-01-01 10:00", tz = "UTC") + c(0, 60, 90, 200, 0, 30),
#'   plan = c(1, 0, 1, 0, 1, 0), monitor = c(1, 1, 0, 0, 0, 1),
#'   emotion = c(0, 0, 1, 1, 0, 1))
#' hypergraph(chat, codes = c("plan", "monitor", "emotion"), actor = "group",
#'            time = "sent", window = 2)
#'
#' # Sequences: the states of two consecutive positions form one hyperedge
#' sessions <- list(c("a", "b", "c", "a"), c("b", "c", "d"))
#' hypergraph(sessions, window = 2)
#'
#' # A network: its edges and its triangle become hyperedges
#' weights <- matrix(c(0, 1, 1, 1, 0, 1, 1, 1, 0), 3, 3,
#'                   dimnames = list(c("x", "y", "z"), c("x", "y", "z")))
#' hypergraph(weights)
#' # Keep only the triangle.
#' hypergraph(weights, type = "cliques", threshold = 0.5,
#'            max_size = 3, include_pairwise = FALSE)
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
