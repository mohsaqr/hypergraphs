# ---- hypergraph(): the main constructor ------------------------------------
# One verb for every input. Each method hands its input to the constructor of
# that kind of data and returns that constructor's result unchanged.

#' Build a hypergraph
#'
#' @description
#' `hypergraph()` builds a hypergraph from a data frame, a list of sequences,
#' a network or a fitted model, and returns a `net_hg`, the object every
#' `hg_*()` verb reads. A hyperedge binds any number of nodes at once: the
#' authors of a paper, the codes of a chat message, the states of a window of
#' a sequence. The arguments given declare what the nodes and the hyperedges
#' are; column names are never read as roles.
#'
#' Each type of hypergraph has its own arguments, given here by name and
#' described on the page of its type, as in
#' `hypergraph(authorships, type = "membership", node = "author",
#' hyperedge = "paper")`. The result is that type's result. Print it for an
#' overview; [hg_get()] returns one row per hyperedge, node or membership,
#' and `plot()` plots the hyperedges.
#'
#' @param data The input: a data frame; a list of sequences, each a character
#'   vector; a network (a weight matrix, a sparse matrix, a `netobject`, a
#'   `cograph_network` or a `tna` model); a topic model from [hg_topics()]; or
#'   a clustering of sequences (`net_clustering`, `net_mmm`,
#'   `netobject_group`). Any other class raises `hypergraphs_bad_input`.
#' @param type What the hyperedges are. Each type has its own page with its
#'   arguments:
#'   \tabular{lll}{
#'     `"membership"` \tab each value of a column binds the nodes of its
#'       rows, such as the authors of a paper \tab see
#'       [hypergraph_membership()] for details \cr
#'     `"temporal"` \tab membership with a time on each hyperedge \tab see
#'       [hypergraph_temporal()] for details \cr
#'     `"window"` \tab consecutive events, or coded messages, in windows
#'       \tab see [hypergraph_window()] for details \cr
#'     `"cliques"` \tab the cliques of a pairwise network \tab see
#'       [hypergraph_cliques()] for details \cr
#'   }
#'   Default `NULL` reads the type from the input and the arguments given: a
#'   network is `"cliques"` and a list of sequences `"window"`; a data frame
#'   is `"window"` with `window` or `codes`, `"temporal"` with `time`,
#'   `start` or `end`, and `"membership"` otherwise. Event data named with
#'   `action` and `session` (or `actor`) are membership data: the states of
#'   each session form one hyperedge. A topic model or a clustering of sequences is
#'   `"membership"`. A type the input cannot be built as raises
#'   `hypergraphs_bad_input`.
#' @param ... The arguments of the type, by name, as listed on its page, such
#'   as `node` and `hyperedge`, `action` and `session`, or `codes` and
#'   `window`.
#' @return A `net_hg` (a `net_temporal_hypergraph` for data with a time),
#'   identical to the result of the type's function, such as
#'   [hypergraph_membership()].
#' @section Conditions:
#' `hypergraphs_bad_input` for an input of another class, for event data
#' given `time` without `window` (the states of a session form an unordered
#' set), and the conditions of the constructor called.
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
