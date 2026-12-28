# ---- Shared internal helpers ----
#
# PRIVATE copies of Nestimate internals that hypergraphs' own verbs need
# (`:::` is not allowed and Nestimate does not export them):
# .coerce_sequence_input / .as_netobject / .extract_edges_from_matrix
# (sequence input of hg_bootstrap(), hg_compare(), hypergraph_temporal())
# and .validate_mcml_matrix / .wrap_netobject (pairwise_network()).
# Each is a verbatim copy of Nestimate's same-named internal; identity is
# asserted in local_testing_and_equivalence/test-identity-nestimate-memory.R.
# .coerce_grouped_sequences() is hypergraphs' own (hypergraph_membership()).

#' Coerce tna or netobject to labeled sequence data.frame
#'
#' When \code{data} is a \code{tna} or \code{netobject}, extracts the
#' sequence data and decodes positional IDs only for tna input. A netobject
#' stores literal states, including numeric states. This
#' allows \code{hg_bootstrap()}, \code{hg_compare()} and
#' \code{hypergraph_temporal()} to accept model objects directly.
#'
#' @param data Input: data.frame, list, tna, or netobject.
#' @return A data.frame or list suitable for \code{.hon_parse_input()}.
#' @noRd
.coerce_sequence_input <- function(data) {
  # Only sequences of states read as sequences: a group of networks, the 0/1
  # codes of a one-hot network, the variables of an association network and a
  # list of anything but state vectors would otherwise become "states".
  if (inherits(data, "netobject_group")) {
    stop(errorCondition(paste(
      "A netobject_group holds one network per group, not one set of",
      "sequences; pass one group's network or the sequences."),
      class = "nestimate_bad_input", call = NULL))
  }
  if (inherits(data, c("netobject", "cograph_network"))) {
    params <- data$params
    if (is.list(params) && (!is.null(params[["codes"]]) ||
                            identical(params[["format"]], "onehot"))) {
      stop(errorCondition(paste(
        "This is a one-hot network, whose data hold 0 and 1 per code, not",
        "positions of states. Build it from sequences."),
        class = "nestimate_bad_input", call = NULL))
    }
    if (isTRUE(data$method %in% c("cor", "pcor", "glasso", "ising", "mgm"))) {
      stop(errorCondition(sprintf(paste(
        "This \"%s\" network holds variables, not sequences of states; build",
        "it with a transition method or pass the sequences."), data$method),
        class = "nestimate_bad_input", call = NULL))
    }
    # the layer of an mcml built from an edge list holds one transition (and
    # its weight) per row, not one sequence per row
    if (identical(attr(data$data, "source"), "edgelist")) {
      stop(errorCondition(paste(
        "This network was built from an edge list: its data hold one",
        "weighted transition per row, not sequences of states. Pass the",
        "sequences, or build the network from them."),
        class = "nestimate_bad_input", call = NULL))
    }
  }
  if (inherits(data, "tna")) {
    if (is.null(data$data)) { # nocov start
      stop(errorCondition(paste0("tna object has no sequence data ($data). ",
        "Build the tna from sequence data, not a raw matrix."),
        class = "nestimate_bad_input", call = NULL))
    } # nocov end
    df <- as.data.frame(data$data, stringsAsFactors = FALSE) # nocov start
    lbl <- attr(data$data, "labels") %||% data$labels
    if (!is.null(lbl) && length(lbl) > 0L) {
      df[] <- lapply(df, function(col) {
        if (!is.numeric(col)) return(col)
        idx <- as.integer(col)
        valid <- !is.na(idx) & idx >= 1L & idx <= length(lbl)
        out <- rep(NA_character_, length(idx))
        out[valid] <- lbl[idx[valid]]
        out
      })
      attr(df, "labels") <- NULL
      attr(df, "alphabet") <- NULL
    }
    return(df) # nocov end
  }
  if (inherits(data, "cograph_network") && !inherits(data, "netobject")) {
    data <- .as_netobject(data)
  }
  if (inherits(data, "netobject")) {
    if (is.null(data$data)) { # nocov start
      stop(errorCondition(paste0("netobject has no sequence data ($data). ",
        "Build the network from sequence data."),
        class = "nestimate_bad_input", call = NULL)) # nocov end
    }
    return(as.data.frame(data$data, stringsAsFactors = FALSE))
  }
  # a matrix of only 0 and 1 could hold one-hot codes or positions
  if (is.matrix(data) && (is.numeric(data) || is.logical(data)) &&
      all(data[!is.na(data)] %in% c(0, 1))) {
    stop(errorCondition(paste(
      "This matrix holds only 0 and 1, so it could hold one-hot codes or",
      "positions. If they are positions, give them as a character matrix."),
      class = "nestimate_bad_input", call = NULL))
  }
  ## Bare sequence matrix (character / logical) -> wide data.frame.
  if (is.matrix(data) && !is.numeric(data)) {
    return(as.data.frame(data, stringsAsFactors = FALSE))
  }
  # a fitted result (htest, acf, ...) is a classed list of atomic fields
  if (is.list(data) && !is.data.frame(data) &&
      (!is.null(oldClass(data)) || !all(vapply(data, is.atomic, logical(1L))))) {
    stop(errorCondition(
      "A list of sequences must be a plain list holding one vector of states per sequence.",
      class = "nestimate_bad_input", call = NULL))
  }
  data
}

#' Convert pure cograph_network to dual-class netobject/cograph_network
#'
#' Internal converter so that the builders can accept either
#' \code{netobject} or \code{cograph_network} inputs transparently.
#' Objects that already have the \code{"netobject"} class are returned
#' unchanged.
#'
#' @param x A \code{netobject} (returned unchanged) or \code{cograph_network}.
#' @return A dual-class \code{c("netobject", "cograph_network")} object.
#' @noRd
.as_netobject <- function(x) {
  if (inherits(x, "netobject")) return(x)
  if (!inherits(x, "cograph_network")) {
    stop(errorCondition("Expected a netobject or cograph_network.",
                        class = "nestimate_bad_input", call = NULL))
  }

  mat <- x$weights
  if (is.null(mat)) {
    stop(errorCondition("cograph_network has no $weights matrix.",
                        class = "nestimate_bad_input", call = NULL))
  }
  if (!is.matrix(mat)) mat <- as.matrix(mat)
  if (!is.numeric(mat)) storage.mode(mat) <- "double"
  nodes_df <- x$nodes
  states <- nodes_df$label
  raw_data <- x$data
  directed <- x$directed %||% TRUE

  # Infer method from tna metadata or matrix symmetry
  tna_meta <- x$meta$tna
  method <- if (!is.null(tna_meta$method)) {
    tna_meta$method
  } else if (is.matrix(mat) && isSymmetric(mat)) {
    "co_occurrence"
  } else {
    "relative"
  }

  is_sequence_method <- method %in% c(
    "relative", "frequency", "co_occurrence", "attention"
  )

  # Numeric cells alone do not identify encoded states: generic networks
  # may store literal numeric labels. A converted tna model retains its
  # data class/alphabet or its explicit source metadata.
  if (!is.null(raw_data)) {
    encoded_labels <- attr(raw_data, "labels") %||% attr(raw_data, "alphabet")
    encoded <- inherits(raw_data, "tna_seq_data") ||
      !is.null(encoded_labels) || identical(x$meta$source, "tna")
    raw_data <- as.data.frame(raw_data, stringsAsFactors = FALSE)
    if (is_sequence_method && encoded) {
      labels <- encoded_labels %||% states
      raw_data[] <- lapply(raw_data, function(col) {
        if (!is.numeric(col)) return(col)
        idx <- as.integer(col)
        valid <- !is.na(idx) & idx >= 1L & idx <= length(labels)
        out <- rep(NA_character_, length(idx))
        out[valid] <- labels[idx[valid]]
        out
      })
      attr(raw_data, "labels") <- NULL
      attr(raw_data, "alphabet") <- NULL
    }
  }

  edges <- .extract_edges_from_matrix(mat, directed = directed)

  out <- structure(list(
    data = raw_data, weights = mat, nodes = nodes_df,
    edges = edges, directed = directed, method = method,
    params = x$params %||% list(), scaling = NULL, threshold = 0,
    n_nodes = length(states), n_edges = nrow(edges),
    level = NULL,
    meta = x$meta %||% list(source = "cograph", layout = NULL,
                            tna = list(method = method)),
    node_groups = x$node_groups
  ), class = c("netobject", "cograph_network"))
  # the declaration and the columns it names travel with the data
  if (!is.null(x$metadata)) out$metadata <- x$metadata
  .stamp_node_fill(out)
}

#' Extract a tidy edge list from a weight matrix
#'
#' @param mat Numeric weight matrix.
#' @param directed Logical. Directed network?
#' @return data.frame with integer \code{from}/\code{to} and \code{weight}.
#' @noRd
.extract_edges_from_matrix <- function(mat, directed = FALSE) {
  if (directed) {
    # Keep self-loops too: every non-zero entry is a real edge.
    idx <- which(mat != 0, arr.ind = TRUE)
  } else {
    # row <= col keeps the upper triangle PLUS the diagonal (one row
    # per self-loop, no double-count for undirected networks).
    idx <- which(mat != 0 & row(mat) <= col(mat), arr.ind = TRUE)
  }

  if (nrow(idx) == 0) {
    return(data.frame(
      from = integer(0), to = integer(0),
      weight = numeric(0), stringsAsFactors = FALSE
    ))
  }

  data.frame(
    from   = as.integer(idx[, 1]),
    to     = as.integer(idx[, 2]),
    weight = mat[idx],
    stringsAsFactors = FALSE
  )
}

# =========================================================================
# Matrix validation + minimal netobject wrapper (hypergraph family)
# =========================================================================

.validate_mcml_matrix <- function(mat) {
  if (any(is.na(mat) | !is.finite(mat))) {
    stop(errorCondition("x matrix must contain finite non-missing weights.",
      class = "nestimate_bad_input", call = NULL))
  }
  row_names <- rownames(mat)
  col_names <- colnames(mat)
  has_row_names <- !is.null(row_names)
  has_col_names <- !is.null(col_names)
  if (has_row_names && (any(is.na(row_names)) || any(!nzchar(row_names)))) {
    stop(errorCondition(
      "x matrix row names must not contain missing or empty values.",
      class = "nestimate_bad_input", call = NULL))
  }
  if (has_col_names && (any(is.na(col_names)) || any(!nzchar(col_names)))) {
    stop(errorCondition(
      "x matrix column names must not contain missing or empty values.",
      class = "nestimate_bad_input", call = NULL))
  }
  if (has_row_names && anyDuplicated(row_names)) {
    stop(errorCondition("x matrix row names must be unique.",
      class = "nestimate_bad_input", call = NULL))
  }
  if (has_col_names && anyDuplicated(col_names)) {
    stop(errorCondition("x matrix column names must be unique.",
      class = "nestimate_bad_input", call = NULL))
  }
  if (has_row_names && has_col_names && !identical(row_names, col_names)) {
    stop(errorCondition(
      "x matrix row and column names must be identical and in the same order.",
      class = "nestimate_bad_input", call = NULL))
  }
  invisible(TRUE)
}



#' Wrap a weight matrix + optional data into a minimal netobject
#' @noRd
.wrap_netobject <- function(mat, data = NULL, method = "relative",
                            directed = TRUE, inits = NULL,
                            params = list()) {
  if (!is.matrix(mat) || !is.numeric(mat)) {
    stop(errorCondition(
      "'mat' must be a numeric matrix.",
      class = "nestimate_bad_input", call = NULL))
  }
  if (nrow(mat) != ncol(mat)) {
    stop(errorCondition(
      "'mat' must be a square matrix.",
      class = "nestimate_bad_input", call = NULL))
  }
  .validate_mcml_matrix(mat)
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !nzchar(method)) {
    stop(errorCondition(
      "'method' must be a single non-missing character value.",
      class = "nestimate_bad_input", call = NULL))
  }
  if (!is.logical(directed) || length(directed) != 1L || is.na(directed)) {
    stop(errorCondition(
      "'directed' must be TRUE or FALSE.",
      class = "nestimate_bad_input", call = NULL))
  }
  states <- rownames(mat)
  if (is.null(states)) {
    states <- as.character(seq_len(nrow(mat)))
    dimnames(mat) <- list(states, states)
  }
  edges <- .extract_edges_from_matrix(mat, directed = directed)
  nodes_df <- data.frame(
    id = seq_along(states), label = states, name = states,
    x = NA_real_, y = NA_real_, stringsAsFactors = FALSE
  )
  if (!is.null(inits)) {
    if (!is.numeric(inits) || length(inits) != length(states) ||
        any(is.na(inits) | !is.finite(inits))) {
      stop(errorCondition(
        "'inits' must be a finite numeric vector with one value per state.",
        class = "nestimate_bad_input", call = NULL))
    }
    if (!is.null(names(inits))) {
      missing_inits <- setdiff(states, names(inits))
      extra_inits <- setdiff(names(inits), states)
      if (length(missing_inits) > 0L || length(extra_inits) > 0L) {
        stop(errorCondition(
          "'inits' names must match matrix state names.",
          class = "nestimate_bad_input", call = NULL))
      }
      inits <- inits[states]
    } else {
      names(inits) <- states
    }
  }

  .stamp_node_fill(structure(
    list(
      data       = data,
      weights    = mat,
      inits      = inits,
      nodes      = nodes_df,
      edges      = edges,
      directed   = directed,
      method     = method,
      params     = params,
      scaling    = NULL,
      threshold  = 0,
      n_nodes    = length(states),
      n_edges    = nrow(edges),
      level      = NULL,
      meta       = list(source = "nestimate", layout = NULL,
                        tna = list(method = method)),
      node_groups = NULL
    ),
    class = c("netobject", "cograph_network")
  ))
}

# Node colours of a netobject (private copies of Nestimate's, kept
# source-identical): the fill and label colour that cograph reads from
# `meta$splot$defaults`.
.okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
                "#D55E00", "#CC79A7", "#999999", "#000000")

.palette_of <- function(x) {
  if (inherits(x, "netobject_group")) attr(x, "state_colors", exact = TRUE)
  else x[["state_colors"]]
}

.base_of <- function(x) {
  if (inherits(x, "netobject_group")) attr(x, "palette_base", exact = TRUE)
  else x[["palette_base"]]
}

# The one sort() left in the package: .order_keys() must deal the colors in
# the order Nestimate deals them, so that a state has one color in the plots
# of both packages, and Nestimate sorts in the session's collation.
.order_keys <- function(keys) {
  keys <- unique(as.character(keys))
  numeric_keys <- length(keys) > 0L &&
    all(grepl("^-?[0-9]+([.][0-9]+)?$", keys))
  if (numeric_keys) keys[order(as.numeric(keys))] else sort(keys)
}

.fill_state_colors <- function(keys, user_colors) {
  keys <- as.character(keys)
  named <- keys %in% names(user_colors)
  out <- character(length(keys))
  out[named] <- unname(user_colors[keys[named]])
  spare <- setdiff(.okabe_ito, unique(out[named]))
  if (!length(spare)) spare <- .okabe_ito
  out[!named] <- rep_len(spare, sum(!named))
  out
}

.object_states <- function(x) {
  if (inherits(x, "mcml")) {
    states <- unlist(lapply(x$clusters, function(z) z$labels),
                     use.names = FALSE)
    return(unique(c(states, names(x$clusters))))
  }
  if (inherits(x, "netobject_group")) {
    members <- Filter(function(z) inherits(z, "netobject"), x)
    return(unique(unlist(lapply(members, .object_states),
                         use.names = FALSE)))
  }
  nodes <- x[["nodes"]]
  if (is.null(nodes)) {
    return(union(names(.palette_of(x)), names(.base_of(x))) %||%
             character(0))
  }
  unique(as.character(nodes[["labels"]] %||% nodes[["label"]] %||%
                        nodes[["name"]]))
}

.resolve_state_colors <- function(x) {
  keys <- as.character(.object_states(x))
  explicit <- .palette_of(x) %||% character(0)
  explicit <- explicit[names(explicit) %in% keys]
  base <- .base_of(x) %||% character(0)
  base <- base[setdiff(names(base), names(explicit))]
  base <- base[!(unname(base) %in% unname(explicit))]
  dealt <- .order_keys(keys)
  if (inherits(x, "mcml")) {
    states <- unique(as.character(unlist(lapply(x$clusters,
      function(z) z$labels), use.names = FALSE)))
    dealt <- c(.order_keys(states), .order_keys(setdiff(keys, states)))
  }
  stats::setNames(.fill_state_colors(dealt, c(explicit, base)), dealt)[keys]
}

.label_contrast <- function(fill) {
  rgb <- grDevices::col2rgb(fill) / 255
  lin <- ifelse(rgb <= 0.03928, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  lum <- colSums(lin * c(0.2126, 0.7152, 0.0722))
  ifelse((lum + 0.05) / 0.05 < 3, "white", "black")
}

.stamp_node_fill <- function(x) {
  keys <- .object_states(x)
  if (!length(keys)) return(x)
  nodes <- x[["nodes"]]
  per_node <- as.character(nodes[["labels"]] %||% nodes[["label"]] %||%
                             nodes[["name"]] %||% keys)
  fill <- unname(.resolve_state_colors(x)[per_node])
  x$meta$splot$defaults$node_fill <- fill
  x$meta$splot$defaults$label_color <- .label_contrast(fill)
  x
}

#' Sequences of a Nestimate clustering, split by group
#'
#' Reads the three shapes a Nestimate clustering takes without calling
#' Nestimate: a mixture Markov fit (`net_mmm`) or a distance clustering
#' (`net_clustering`), each with one row of `$data` per sequence and an
#' integer `$assignments`, and the per-group networks built from either
#' (`netobject_group`, a named list of netobjects each with its own `$data`).
#' Group labels are `"Cluster k"` for the first two, as Nestimate's
#' `build_network()` names them, and the list names for a
#' `netobject_group` (so `rename_models()` names carry through).
#'
#' @param x A `net_mmm`, `net_clustering` or `netobject_group`.
#' @return A named list, one element per group in group order, each a list
#'   of character vectors (one per sequence, NA cells dropped).
#' @noRd
.coerce_grouped_sequences <- function(x) {
  rows_of <- function(df) {
    df <- as.data.frame(df, stringsAsFactors = FALSE)
    if (nrow(df) == 0L) return(list())
    cells <- do.call(cbind, lapply(df, as.character))
    keep <- !is.na(cells) & nzchar(cells)
    # column-major order keeps each row's cells in sequence order
    unname(split(cells[keep], factor(row(cells)[keep], levels = seq_len(nrow(df)))))
  }
  if (inherits(x, "netobject_group")) {
    labels <- names(x)
    if (!length(x) || is.null(labels) || anyNA(labels) || any(!nzchar(labels)) ||
        anyDuplicated(labels)) {
      .thg_bad_input("a netobject_group needs unique, non-empty group names")
    }
    ok <- vapply(x, \(net) inherits(net, c("netobject", "cograph_network")) &&
                   !is.null(net$data), logical(1L))
    if (!all(ok)) {
      .thg_bad_input(sprintf(
        "every network of the netobject_group needs its sequence data ($data); missing in: %s",
        paste(labels[!ok], collapse = ", ")))
    }
    return(stats::setNames(
      lapply(unclass(x), \(net) rows_of(.ho_model_sequences(net))), labels))
  }
  if (!inherits(x, c("net_mmm", "net_clustering"))) {
    .thg_bad_input("expected a net_mmm, net_clustering or netobject_group")
  }
  if (is.null(x$data) || is.null(x$assignments)) {
    .thg_bad_input(sprintf("this %s carries no $data or no $assignments",
                           class(x)[1L]))
  }
  data <- as.data.frame(x$data, stringsAsFactors = FALSE)
  assignments <- x$assignments
  k <- x$k %||% max(assignments)
  if (length(assignments) != nrow(data) || anyNA(assignments) ||
      any(assignments < 1 | assignments > k | assignments != round(assignments))) {
    .thg_bad_input(sprintf(
      "`assignments` must be one whole number in 1..%d per sequence of $data (%d sequences)",
      k, nrow(data)))
  }
  # Nestimate mixture/clustering objects keep literal state values, even
  # when those values are numeric. Decode only data explicitly marked as
  # positional codes; component weight labels alone do not declare encoding.
  labels <- attr(x$data, "labels") %||% attr(x$data, "alphabet")
  if (length(labels) && ncol(data) &&
      all(vapply(data, is.numeric, logical(1L)))) {
    data[] <- lapply(data, \(col) {
      idx <- as.integer(col)
      ifelse(is.na(idx) | idx < 1L | idx > length(labels), NA_character_,
             labels[idx])
    })
  }
  sequences <- rows_of(data)
  groups <- lapply(seq_len(k), \(g) sequences[assignments == g])
  stats::setNames(groups, paste("Cluster", seq_len(k)))
}

# =========================================================================
# One sequence-input helper for every sequence-taking verb
# =========================================================================
#
# hon(), mogen(), hypa(), markov_order(), memory(),
# hg_markov_stability(), hg_bootstrap(), hg_compare(), simplicial(type =
# "window") and hypergraph_window() all read sequences through
# .ho_sequence_input(). It accepts
#   * a long event table, with `action` (the state column) and optionally
#     `actor`, `session`, `time`, `time_threshold` and `timezone`;
#   * a wide data.frame or character matrix, one sequence per row;
#   * a list of vectors, one sequence per element;
#   * a model object carrying its sequences (netobject, netobject_group,
#     tna, cograph_network).
# The long route is Nestimate's: column roles are declared, as in
# build_network() since Nestimate 1.0.7, and Nestimate::prepare() with the same
# arguments gives the wide $sequence_data returned unchanged. The sequences are
# therefore the ones build_network(method = "relative", ...) builds from the
# same call. `session = FALSE` means the same as `NULL`. A long table passed
# without `action`, or a column called `action` that is not declared, is refused
# (hypergraphs_long_format).

#' Coerce any sequence input to what a sequence verb consumes
#'
#' @param data Sequence input (see the block comment above).
#' @param action,actor,time,session Long-format column names or `NULL`;
#'   `session = FALSE` is the same as `NULL`.
#' @param time_threshold,timezone Passed to [Nestimate::prepare()].
#' @param lists `"keep"` returns a list of sequences as a list; `"wide"`
#'   pads it into a wide data.frame (one row per sequence, `NA`-padded),
#'   for consumers that read only frames.
#' @param models `"keep"` passes model objects through untouched (the
#'   consumer reads them itself); `"decode"` turns a `tna` or a bare
#'   `cograph_network` into its wide, label-decoded sequence frame, for
#'   consumers that only read a netobject's `$data`.
#' @return The wide sequence data.frame of [Nestimate::prepare()] (long
#'   input), a wide data.frame, a list, or the model object.
#' @noRd
.ho_sequence_input <- function(data, action = NULL, actor = NULL,
                               time = NULL, session = NULL,
                               time_threshold = 900, timezone = "UTC",
                               lists = c("keep", "wide"),
                               models = c("keep", "decode")) {
  lists <- match.arg(lists)
  models <- match.arg(models)
  if (isFALSE(session)) session <- NULL
  if (is.null(action)) {
    stray <- c(actor = !is.null(actor), time = !is.null(time),
               session = !is.null(session))
    if (any(stray)) {
      .ho_bad_input(sprintf(
        "`%s` requires `action` (the state column of a long event table)",
        names(stray)[stray][1L]))
    }
    if (is.null(.ho_marked_positions(data))) {
      .ho_stop_undeclared_action(data)
      .hon_guard_long_format(data)
      .ho_stop_undeclared_frame(data)
    }
    .ho_refuse_object_as_sequences(data)
    if (models == "decode" &&
        (inherits(data, "tna") ||
         (inherits(data, "cograph_network") && !inherits(data, "netobject")))) {
      data <- .ho_model_sequences(data)
    }
    # a character matrix holds nothing but positions
    if (is.matrix(data) && !is.numeric(data)) {
      data <- .ho_mark_positions(as.data.frame(data, stringsAsFactors = FALSE))
    }
    if (lists == "wide" && is.list(data) && !is.data.frame(data) &&
        !inherits(data, c("netobject", "netobject_group", "tna",
                          "cograph_network"))) {
      data <- .ho_wide_sequences(data)
    }
    return(data)
  }
  .ho_check_long_columns(data, action = action, actor = actor, time = time,
                         session = session)
  .ho_unused_role_notice(data, time = time, session = session, actor = actor,
                         action = action)
  if (!(isFALSE(time_threshold) ||
        (is.numeric(time_threshold) && length(time_threshold) == 1L &&
           !is.na(time_threshold) && time_threshold > 0))) {
    .ho_bad_input("`time_threshold` must be a positive number, Inf, or FALSE")
  }
  keys <- c(actor, session)
  if (length(keys) > 0L && anyNA(data[keys])) {
    .ho_bad_input(sprintf(paste0(
      "missing values in %s: every event needs an identifier; drop or ",
      "relabel these rows first"), paste0("`", keys, "`", collapse = ", ")))
  }
  # only the columns that define the sequences, so prepare() has no other
  # columns to aggregate into session metadata
  columns <- unique(c(action, actor, time, session))
  prepared <- Nestimate::prepare(data[columns], actor = actor,
                                 action = action, time = time,
                                 session = session,
                                 time_threshold = time_threshold,
                                 timezone = timezone)
  # build_network()'s notice, for what was built: sessions and time gaps split
  if (nrow(prepared$sequence_data) == 1L) {
    notice <- simpleMessage(paste0(
      "A network with one long sequence is not recommended and can't be ",
      "validated using bootstrap and other confirmatory testings.\n"))
    class(notice) <- c("hypergraphs_single_sequence", class(notice))
    message(notice)
  }
  prepared$sequence_data
}

#' Refuse an object that is not sequences where sequences are read
#'
#' A list is read as one sequence per element, so any other list-based
#' object -- a hypergraph, a fitted result -- would have its fields read as
#' sequences of states and give a model of nonsense without an error. A
#' list passes only when it is a plain list or one of the model objects
#' that carry sequences (`netobject`, `netobject_group`, `tna`,
#' `cograph_network`).
#'
#' @param data The sequence input, after the long-format route is ruled out.
#' @return `NULL`, invisibly; raises `hypergraphs_bad_input`.
#' @noRd
.ho_refuse_object_as_sequences <- function(data) {
  if (!is.list(data) || is.data.frame(data)) return(invisible(NULL))
  cls <- setdiff(oldClass(data), "list")
  if (!length(cls) || inherits(data, c("netobject", "netobject_group", "tna",
                                       "cograph_network"))) {
    return(invisible(NULL))
  }
  .ho_bad_input(sprintf(paste0(
    "`data` is an object of class %s, not sequences: give a long event ",
    "table (with `action`), a wide data.frame, a list of sequences, or a ",
    "netobject, netobject_group, tna or cograph_network carrying them"),
    paste(sprintf("`%s`", cls), collapse = "/")))
}

#' Refuse a column called `action` that was not declared
#'
#' Names give no role: the same rule as `Nestimate::build_network()`.
#'
#' @param data The sequence input.
#' @return `NULL`, invisibly; raises `hypergraphs_long_format`.
#' @noRd
.ho_stop_undeclared_action <- function(data) {
  if (!is.data.frame(data)) return(invisible(NULL))
  hit <- names(data)[tolower(names(data)) == "action"]
  if (length(hit) == 0L) return(invisible(NULL))
  stop(errorCondition(
    sprintf(paste0("column names are not read, and `%s` is not declared. Set ",
                   "`action = \"%s\"` for a long event table, with `actor` ",
                   "and `time` as they apply."), hit[1L], hit[1L]),
    class = c("hypergraphs_long_format", "hypergraphs_bad_input"),
    call = NULL))
}

#' Every name numbered, with one prefix
#'
#' T1, T2, ...; 1, 2, ...; and the window columns W0_T1, W1_T1, ... of a one-hot
#' import, which are one run.
#'
#' @param nms Column names.
#' @return `TRUE` when `nms` is one run of positions.
#' @noRd
.ho_position_run <- function(nms) {
  prefix <- sub("[0-9]+$", "", nms)
  prefix[grepl("^W[0-9]+_T[0-9]+$", nms)] <- "W_T"
  all(grepl("[0-9]+$", nms)) && length(unique(prefix)) == 1L
}

#' The columns a Nestimate verb marked as positions
#'
#' `Nestimate::extract_sequences()`, `mark_first_state()` and a network's `$data`
#' mark positions whose names are not a numbered run. The mark holds the columns,
#' so a column added afterwards is not trusted.
#'
#' @param data The sequence input.
#' @return The column names, or `NULL` when the frame does not hold them.
#' @noRd
.ho_marked_positions <- function(data) {
  if (!is.data.frame(data)) return(NULL)
  marked <- attr(data, "nestimate_positions", exact = TRUE)
  nms <- names(data)
  # setequal() ignores repeats, so a duplicated name would let a column in
  if (is.character(marked) && !anyDuplicated(nms) &&
      length(marked) == length(nms) && setequal(marked, nms)) marked
}

#' Mark the positions read from a model object
#'
#' A model's sequences are declared: passed on to a Nestimate estimator they read
#' as positions whatever they are called.
#'
#' @param data A frame of positions, or anything else, returned unchanged.
#' @return `data`; a numbered run needs no mark and stays a plain data frame.
#' @noRd
.ho_mark_positions <- function(data) {
  if (!is.data.frame(data)) return(data)
  nms <- names(data)
  if (!.ho_position_run(nms)) attr(data, "nestimate_positions") <- nms
  data
}

#' The sequences of a model object, declared as positions
#'
#' `.coerce_sequence_input()` stays a copy of Nestimate's, so the mark is added here.
#'
#' @param data A model object or sequence input.
#' @return The frame of positions, marked, or `data` when it is not a frame.
#' @noRd
.ho_model_sequences <- function(data) {
  if (inherits(data, "netobject_group")) {
    .ho_bad_input(paste0("a netobject_group holds one network per group, not one ",
                         "set of sequences; give one group's network or the sequences"))
  }
  if (inherits(data, c("netobject", "cograph_network"))) {
    params <- data$params
    # a one-hot network holds 0 and 1 per code, not positions of states
    if (is.list(params) && (!is.null(params[["codes"]]) ||
                            identical(params[["format"]], "onehot"))) {
      .ho_bad_input(paste0("this is a one-hot network, whose data hold 0 and 1 per code, ",
                           "not positions of states; build it from sequences"))
    }
    # an association network holds variables measured on each row
    if (isTRUE(data$method %in% c("cor", "pcor", "glasso", "ising", "mgm"))) {
      .ho_bad_input(sprintf(paste0("this \"%s\" network holds variables, not ",
                                   "sequences of states"), data$method))
    }
  }
  # the model declared these columns as positions, numbered or not: marked, a
  # numbered 0/1 run is not mistaken for undeclared one-hot codes downstream
  seqs <- .coerce_sequence_input(data)
  if (is.data.frame(seqs)) attr(seqs, "nestimate_positions") <- names(seqs)
  seqs
}

#' Refuse a frame that is not plainly a run of positions
#'
#' Sequence verbs read every column of a frame as a position. With nothing
#' declared that is safe only for one column or a numbered run (T1, T2, ...): any
#' other frame would turn its ids, dates and covariates into states, and columns of
#' only 0 and 1 could be one-hot codes. This refuses; it assigns no role from a name.
#'
#' @param data The sequence input.
#' @return `NULL`, invisibly; raises `hypergraphs_long_format`.
#' @noRd
.ho_stop_undeclared_frame <- function(data) {
  if (!is.data.frame(data) || ncol(data) == 0L) return(invisible(NULL))
  nms <- names(data)
  # two columns with one name cannot be told apart, and readers keep different ones
  dup <- unique(nms[duplicated(nms)])
  if (length(dup) > 0L) {
    stop(errorCondition(
      sprintf("column names must be unique; repeated: %s.",
              paste(sprintf("`%s`", dup), collapse = ", ")),
      class = "hypergraphs_bad_input", call = NULL))
  }
  if (!is.null(.ho_marked_positions(data))) return(invisible(NULL))
  binary <- vapply(data, function(col) {
    (is.numeric(col) || is.logical(col)) && all(col[!is.na(col)] %in% c(0, 1))
  }, logical(1L))
  # columns of 0 and 1 could be one-hot codes or positions: no reading is guessed
  if (all(binary)) {
    stop(errorCondition(
      sprintf(paste0("these columns hold only 0 and 1, so they could be one-hot codes ",
                     "or positions: %s. If they are positions, give them as a character ",
                     "matrix or a list of sequences."),
              paste(sprintf("`%s`", utils::head(nms, 6L)), collapse = ", ")),
      class = c("hypergraphs_long_format", "hypergraphs_bad_input"), call = NULL))
  }
  if (length(nms) == 1L || .ho_position_run(nms)) return(invisible(NULL))
  stop(errorCondition(
    sprintf(paste0("no column role is declared, and these columns are not a ",
                   "numbered run of positions (T1, T2, ...): %s. Set `action` ",
                   "for a long event table; give a wide table's positions alone, ",
                   "as a character matrix or a list of sequences."),
            paste(sprintf("`%s`", utils::head(nms, 6L)), collapse = ", ")),
    class = c("hypergraphs_long_format", "hypergraphs_bad_input"), call = NULL))
}

#' Say that an undeclared time or session column beside `action` went unused
#'
#' It changes the sequences, so the call names it, as
#' `Nestimate::build_network()` does.
#'
#' @param data The long table.
#' @param time,session,actor,action The declared columns, or `NULL`. A column
#'   declared under any role is in use, whatever it is called.
#' @return `NULL`, invisibly; raises a message of class
#'   `hypergraphs_column_role`.
#' @noRd
.ho_unused_role_notice <- function(data, time, session, actor = NULL,
                                   action = NULL) {
  lower <- tolower(names(data))
  unused <- setdiff(c(
    if (is.null(time)) names(data)[lower == "time"],
    if (is.null(session)) names(data)[lower %in% c("session", "session_id")]
  ), c(action, actor, time, session))
  if (length(unused) == 0L) return(invisible(NULL))
  effects <- c(if (is.null(time)) "events are read in row order",
               if (is.null(session)) "no session column splits them")
  roles <- c(if (is.null(time)) "`time`", if (is.null(session)) "`session`")
  notice <- simpleMessage(sprintf(
    "%s not used: %s. Set %s to use them.\n",
    paste(sprintf("`%s`", unused), collapse = ", "),
    paste(effects, collapse = " and "), paste(roles, collapse = " or ")))
  class(notice) <- c("hypergraphs_column_role", class(notice))
  message(notice)
  invisible(NULL)
}

#' Validate the long-format column arguments against a data.frame
#'
#' @param data The long table.
#' @param action,actor,time,session Column names or `NULL`; `actor` and
#'   `session` may name several columns.
#' @return `NULL`, invisibly; raises `hypergraphs_bad_input`.
#' @noRd
.ho_check_long_columns <- function(data, action, actor, time, session) {
  if (!is.data.frame(data)) {
    .ho_bad_input("`data` must be a data.frame when `action` is given")
  }
  single <- list(action = action, time = time)
  several <- list(actor = actor, session = session)
  lapply(names(single), function(arg) {
    col <- single[[arg]]
    if (is.null(col)) return(NULL)
    if (!is.character(col) || length(col) != 1L || !col %in% names(data)) {
      .ho_bad_input(sprintf("`%s` must name a column of `data`", arg))
    }
    NULL
  })
  lapply(names(several), function(arg) {
    col <- several[[arg]]
    if (is.null(col)) return(NULL)
    if (!is.character(col) || length(col) < 1L || !all(col %in% names(data))) {
      .ho_bad_input(sprintf("`%s` must name one or more columns of `data`",
                            arg))
    }
    NULL
  })
  invisible(NULL)
}

#' Pad a list of sequences into a wide data.frame
#'
#' @param sequences List of vectors.
#' @return data.frame, one row per sequence, columns `T1`..`Tn`, `NA`-padded
#'   on the right.
#' @noRd
.ho_wide_sequences <- function(sequences) {
  if (!length(sequences)) {
    .ho_bad_input("`data` holds no sequence: the list of sequences is empty")
  }
  atomic <- vapply(sequences, \(s) is.atomic(s) || is.factor(s), logical(1L))
  if (!all(atomic)) {
    .ho_bad_input(sprintf(paste0(
      "every sequence must be a vector of states; element %d is a %s"),
      which(!atomic)[1L], class(sequences[[which(!atomic)[1L]]])[1L]))
  }
  sequences <- lapply(sequences, as.character)
  if (all(lengths(sequences) == 0L)) {
    .ho_bad_input("`data` holds no state: every sequence is empty")
  }
  width <- max(lengths(sequences))
  rows <- lapply(sequences, function(s) {
    c(s, rep(NA_character_, width - length(s)))
  })
  out <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(out) <- paste0("T", seq_len(width))
  rownames(out) <- NULL
  out
}

#' Raise a classed bad-input error
#' @param msg Message.
#' @noRd
.ho_bad_input <- function(msg) {
  stop(errorCondition(msg, class = "hypergraphs_bad_input", call = NULL))
}

# sort() and order() in the C locale's byte order on every platform. The
# default method collates character vectors by the session locale ("A B a b"
# under C, "a A b B" under en_US), so node and hyperedge order, ties and any
# result that maps an unnamed vector onto that order would change with the
# machine. Every sort and order in the package goes through these two.
# A count with its noun, for printed headers: "1 hyperedge", "3 hyperedges".
.ho_n <- function(n, noun, plural = paste0(noun, "s")) {
  sprintf("%d %s", n, if (isTRUE(n == 1)) noun else plural)
}

# cat() for the lines a print or summary method writes. A line wider than
# the console is broken at a space and its continuation is indented by two
# more columns. A line within the console width is written unchanged.
.ho_cat <- function(..., sep = " ") {
  text <- paste(c(...), collapse = sep)
  whole <- isTRUE(.ho_state$whole_lines)
  if (whole && is.null(.ho_state$header)) .ho_state$header <- text
  width <- if (whole) Inf else getOption("width", 80L)
  lines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
  wide <- nchar(lines, type = "width") > width
  lines[wide] <- vapply(lines[wide], .ho_wrap_line, character(1L),
                        width = width, USE.NAMES = FALSE)
  cat(paste(lines, collapse = "\n"), if (endsWith(text, "\n")) "\n",
      sep = "")
}

# What .ho_cat() does with a wide line. A summary reads the header of a
# print method as one whole line (.ho_summary_header()), however long it is,
# and takes it from `header`, the text of the first call made meanwhile.
.ho_state <- new.env(parent = emptyenv())

# One line broken to `width`. The break falls before the last opening
# parenthesis when the rest then fits on one line, which keeps a
# parenthesis whole; otherwise the line is filled greedily. Widths are
# counted in columns of the console, where a wide character takes two.
.ho_wrap_line <- function(line, width) {
  shown <- function(x) nchar(x, type = "width")
  lead <- attr(regexpr("^ *", line), "match.length")
  open <- gregexpr(" (", line, fixed = TRUE)[[1L]]
  open <- open[open > lead + 1L]
  # substring() takes no empty vector of positions
  fits <- if (length(open)) {
    shown(substring(line, 1L, open - 1L)) <= width &
      lead + 2L + shown(substring(line, open + 1L)) <= width
  }
  if (any(fits)) {
    cut <- max(open[fits])
    return(paste0(substr(line, 1L, cut - 1L), "\n", strrep(" ", lead + 2L),
                  substring(line, cut + 1L)))
  }
  filled <- strwrap(line, width = width + 1L, indent = lead,
                    exdent = lead + 2L)
  paste(unlist(lapply(filled, .ho_break_word, width = width,
                      indent = lead + 2L)), collapse = "\n")
}

# strwrap() breaks at spaces only, so a single word wider than the console,
# such as a long identifier, is left on a line that is too wide. That line
# is cut after the last character that fits, and the rest of the word goes
# on the lines that follow, indented.
.ho_break_word <- function(line, width, indent) {
  if (nchar(line, type = "width") <= width) return(line)
  # an indent that leaves no room for a character two columns wide is given up
  if (indent > width - 2L) indent <- 0L
  chars <- strsplit(line, "", fixed = TRUE)[[1L]]
  ends <- cumsum(nchar(chars, type = "width"))
  # one pass per printed line: each takes the characters that fit and at
  # least one past its leading spaces, so every pass moves on
  lines <- character()
  from <- 1L
  room <- width
  least <- attr(regexpr("^ *", line), "match.length") + 1L
  while (from <= length(chars)) {
    used <- if (from > 1L) ends[from - 1L] else 0
    fit <- findInterval(used + room, ends) - from + 1L
    take <- min(length(chars) - from + 1L, max(least, fit))
    lines <- c(lines, paste0(if (from > 1L) strrep(" ", indent),
                             paste(chars[from:(from + take - 1L)],
                                   collapse = "")))
    from <- from + take
    room <- width - indent
    least <- 1L
  }
  lines
}

.ho_sort <- function(x, ...) sort(x, ..., method = "radix")
.ho_order <- function(...) order(..., method = "radix")

# A seed is NULL or one whole number in the integer range: set.seed() would
# truncate 1.7 to 1 and take the first of several values without a word.
# `runs` is the number of runs a call seeds one after the other, run r with
# `seed + r - 1`: the last of them must lie in the integer range too.
.ho_check_seed <- function(seed, runs = 1L) {
  if (!is.null(seed) &&
      !(is.numeric(seed) && !is.factor(seed) && length(seed) == 1L &&
          is.finite(seed) && abs(seed - round(seed)) < sqrt(.Machine$double.eps) &&
          abs(seed) <= .Machine$integer.max)) {
    .ho_bad_input("`seed` must be NULL or one whole number")
  }
  if (!is.null(seed) &&
      round(as.numeric(seed)) + as.numeric(runs) - 1 > .Machine$integer.max) {
    .ho_bad_input(sprintf(paste0(
      "`seed` is too large for %d runs: run r is seeded with `seed + r - 1`, ",
      "which must not pass %d, the largest integer"),
      as.integer(runs), .Machine$integer.max))
  }
  invisible(seed)
}

# The seed of run `r` of a call that seeds each run itself, `seed + r - 1`.
# The sum is taken in double precision: integer addition past the integer
# range gives NA with a warning, and set.seed() then stops with a message
# that names no argument.
.ho_run_seed <- function(seed, r) {
  .ho_check_seed(seed, r)
  # rounded as set.seed() is given it elsewhere: a seed a rounding error
  # below a whole number would otherwise give two runs the same seed
  as.integer(round(as.numeric(seed)) + r - 1)
}

# The seed a call runs on: the one supplied or, with `seed = NULL`, a whole
# number drawn from the caller's random number stream, which moves on by that
# one draw. The call then seeds itself exactly as for a supplied seed, so a
# session seeded with set.seed() reproduces it, a parallel run equals the
# serial one, and the result can report the seed that was used. The draw
# covers the lower half of the integer range, so that a call taking
# consecutive seeds (start r of hg_topics() runs on seed + r - 1) stays
# inside it.
.ho_resolve_seed <- function(seed) {
  if (!is.null(seed)) return(seed)
  sample.int(.Machine$integer.max %/% 2L, 1L)
}

# Seed the session's random stream for the rest of the calling function and
# hand the caller's stream back when that function returns: the caller's
# `.Random.seed` is saved here and restored (or removed, if there was none)
# by an exit handler registered in `frame`. With `seed = NULL` nothing is
# seeded and only the restore is registered, for code that seeds itself
# later (one seed per restart).
.ho_local_seed <- function(seed, frame = parent.frame()) {
  .ho_check_seed(seed)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  saved <- if (had_seed) get(".Random.seed", envir = globalenv(),
                             inherits = FALSE)
  restore <- function() {
    if (had_seed) {
      assign(".Random.seed", saved, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }
  do.call(base::on.exit, list(as.call(list(restore)), add = TRUE),
          envir = frame)
  if (!is.null(seed)) set.seed(as.integer(round(seed)))
  invisible(NULL)
}

# Apply `fn` to every element of `x`, serially or with parallel::mclapply
# (forking, so never on Windows, where it runs serially). Work that seeds
# itself per element returns the same result either way, so `fn` must not
# return NULL and must not draw from the caller's stream. A worker whose R
# code fails comes back as a "try-error" value and is re-raised as
# `hypergraphs_parallel_failed`. A worker the operating system killed comes
# back as NULL -- on macOS this happens when a forked child calls the
# Accelerate BLAS after the parent has (it is not fork-safe) -- and is rerun
# here, serially, with one `hypergraphs_parallel_fallback` warning: the work
# is deterministic, so the rerun gives the value the worker would have.
.ho_apply <- function(x, fn, parallel = FALSE, n_cores = 2L) {
  if (!is.logical(parallel) || length(parallel) != 1L || is.na(parallel)) {
    .ho_input_error("`parallel` must be TRUE or FALSE")
  }
  n_cores <- .ho_check_count(n_cores, "n_cores")
  if (!parallel || .Platform$OS.type == "windows") return(lapply(x, fn))
  # mclapply also warns "scheduled core(s) ... encountered errors" or "did
  # not deliver results"; both outcomes are handled below, so only those
  # warnings are muffled here.
  out <- withCallingHandlers(
    parallel::mclapply(x, fn, mc.cores = n_cores),
    warning = function(w) {
      if (grepl("scheduled cores?", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  errored <- vapply(out, inherits, logical(1L), "try-error")
  if (any(errored)) {
    stop(errorCondition(
      sprintf("%d of %d parallel workers failed; first error: %s",
              sum(errored), length(out),
              conditionMessage(attr(out[[which(errored)[1L]]], "condition"))),
      class = "hypergraphs_parallel_failed", call = NULL
    ))
  }
  killed <- vapply(out, is.null, logical(1L))
  if (any(killed)) {
    warning(warningCondition(sprintf(paste0(
      "%d of %d parallel workers were killed by the operating system and ",
      "were rerun serially (on macOS the Accelerate BLAS is not fork-safe)"),
      sum(killed), length(out)),
      class = "hypergraphs_parallel_fallback", call = NULL))
    out[killed] <- lapply(x[killed], fn)
  }
  out
}

# k-means with `nstart` random starts, drawn exactly as stats::kmeans(x, k,
# nstart = nstart) draws them (one start: k rows of `x`, redrawn from the
# unique rows if two coincide; several: every start from the unique rows,
# in order, from one stream), keeping the first start with the smallest
# total within-cluster sum. The difference: a Hartigan-Wong start that
# stops before it has finished (ifault 4, "Quick-TRANSfer stage steps
# exceeded", or ifault 2, `iter.max` reached) is finished instead of
# entering the comparison unfinished: Hartigan-Wong is continued from the
# centres it reached while that lowers the within-cluster sum (at most
# `max_continue` times), and a start that still cycles is finished by
# Lloyd's algorithm from those centres (Lloyd 1982), whose steps never
# raise the same objective. Starts that finish give exactly the
# stats::kmeans() result. A start Lloyd cannot finish either raises one
# `hypergraphs_no_converge` warning.
.ho_kmeans <- function(x, k, nstart = 1L, iter.max = 100L,
                       max_continue = 20L, lloyd_iter = 1000L) {
  first <- if (nstart == 1L) x[sample.int(nrow(x), k), , drop = FALSE]
  need_unique <- is.null(first) || anyDuplicated(first) > 0L
  unique_rows <- if (need_unique) unique(x)
  draw_unique <- \() unique_rows[sample.int(nrow(unique_rows), k), , drop = FALSE]
  if (need_unique) first <- draw_unique()
  starts <- c(list(first), lapply(seq_len(nstart - 1L), \(s) draw_unique()))
  runs <- lapply(starts, \(centres) {
    run <- .ho_kmeans_once(x, centres, iter.max)
    continued <- 0L
    # each continuation restarts Hartigan-Wong from the centres reached,
    # while it still lowers the within-cluster sum; bounded by `max_continue`
    while (!run$finished && continued < max_continue) {
      nxt <- .ho_kmeans_once(x, run$fit$centers, iter.max)
      improved <- nxt$fit$tot.withinss < run$fit$tot.withinss
      run <- nxt
      continued <- continued + 1L
      if (!improved) break
    }
    if (!run$finished) {
      run <- .ho_kmeans_once(x, run$fit$centers, iter.max = lloyd_iter,
                             algorithm = "Lloyd")
    }
    run
  })
  unfinished <- !vapply(runs, \(r) r$finished, logical(1L))
  if (any(unfinished)) {
    warning(warningCondition(sprintf(
      "k-means: %d of %d starts did not converge, even by Lloyd's algorithm",
      sum(unfinished), nstart),
      class = "hypergraphs_no_converge", call = NULL))
  }
  # which.min() keeps the first of tied minima, as stats::kmeans() does
  totals <- vapply(runs, \(r) r$fit$tot.withinss, numeric(1L))
  runs[[which.min(totals)]]$fit
}

# One k-means run from given centres, as list(fit, finished). The two
# "stopped early" warnings (Hartigan-Wong's ifault 4 "Quick-TRANSfer stage
# steps exceeded", and "did not converge in ... iterations" from either
# algorithm) are what .ho_kmeans() acts on, so they are recorded in
# `finished` and muffled; any other warning passes through.
.ho_kmeans_once <- function(x, centres, iter.max,
                            algorithm = "Hartigan-Wong") {
  stopped_early <- FALSE
  fit <- withCallingHandlers(
    stats::kmeans(x, centers = centres, iter.max = iter.max,
                  algorithm = algorithm),
    warning = function(w) {
      if (grepl("^(Quick-TRANSfer stage steps exceeded|did not converge in)",
                conditionMessage(w))) {
        stopped_early <<- TRUE
        invokeRestart("muffleWarning")
      }
    }
  )
  list(fit = fit, finished = !stopped_early)
}
