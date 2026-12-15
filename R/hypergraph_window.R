# ---- Windowed sequence hyperedges ----
#
# Sequence-to-hypergraph construction after Ding et al. (2020): a fixed-size
# window slides (or strides) over each sequence, and the distinct states
# inside one window form one hyperedge. Windows with identical state sets
# collapse into a single hyperedge whose weight is the window count; the
# incidence cells hold within-window occurrence totals, i.e. edge-dependent
# vertex weights (Chitra & Raphael 2019) that .hg_cluster_fit(type =
# "random_walk") consumes directly.

# ---------------------------------------------------------------------------
# Input parsing
# ---------------------------------------------------------------------------

#' Parse hypergraph_window input into a list of character trajectories
#'
#' Long format (action given): one trajectory per actor, ordered by time
#' (row order within actor when time is NULL). Otherwise wide data.frame /
#' character matrix (one trajectory per row, trailing NAs stripped) or a
#' list of vectors.
#'
#' @param data data.frame, character matrix, or list.
#' @param action,actor,time Long-format column names or NULL.
#' @return Named list of character vectors.
#' @noRd
.wh_parse_input <- function(data, action, actor, time) {
  if (!is.null(action)) {
    stopifnot(
      "`data` must be a data.frame when `action` is given" = is.data.frame(data),
      "`action` must name a column of `data`" =
        is.character(action) && length(action) == 1L && action %in% names(data),
      "`actor` must be NULL or name a column of `data`" =
        is.null(actor) ||
        (is.character(actor) && length(actor) == 1L && actor %in% names(data)),
      "`time` must be NULL or name a column of `data`" =
        is.null(time) ||
        (is.character(time) && length(time) == 1L && time %in% names(data))
    )
    a <- as.character(data[[action]])
    g <- if (is.null(actor)) rep("sequence_1", length(a)) else
      as.character(data[[actor]])
    keep <- !is.na(g)
    a <- a[keep]
    g <- g[keep]
    # order() is stable, so with time = NULL the row order within each
    # actor is preserved.
    o <- if (is.null(time)) .ho_order(g) else .ho_order(g, data[[time]][keep])
    return(split(a[o], g[o]))
  }
  stopifnot(
    "`actor` requires `action`" = is.null(actor),
    "`time` requires `action`"  = is.null(time)
  )
  if (is.matrix(data) && !is.numeric(data)) {
    data <- as.data.frame(data, stringsAsFactors = FALSE)
  }
  if (is.data.frame(data)) {
    if (nrow(data) == 0L || ncol(data) == 0L) {
      .thg_bad_input("`data` must have at least one row and one column")
    }
    trajectories <- lapply(seq_len(nrow(data)), function(i) {
      row_vals <- as.character(unlist(data[i, ], use.names = FALSE))
      non_na <- which(!is.na(row_vals))
      if (length(non_na) == 0L) return(character(0L))
      row_vals[seq_len(max(non_na))]  # strip trailing NAs, keep internal
    })
    names(trajectories) <- paste0("sequence_", seq_along(trajectories))
    return(trajectories)
  }
  if (is.list(data)) {
    trajectories <- lapply(data, as.character)
    # the names identify the sequences: windows are keyed by them, so two
    # sequences sharing a name would merge their windows
    if (is.null(names(trajectories))) {
      names(trajectories) <- paste0("sequence_", seq_along(trajectories))
    } else {
      .ho_check_ids(names(trajectories), "data")
    }
    return(trajectories)
  }
  .thg_bad_input(sprintf(paste0(
    "`data` must be a data.frame, character matrix, or list of vectors, ",
    "not an object of class %s"), paste(class(data), collapse = "/")))
}

#' Enumerate the full windows of one trajectory
#'
#' @param traj Character vector.
#' @param window,step Integers.
#' @return NULL when the trajectory is shorter than `window`, else a
#'   data.frame with one row per window position: `win` (window id within
#'   this trajectory), `state`, and the window's first and last position
#'   (`start`, `end`).
#' @noRd
.wh_windows_one <- function(traj, window, step) {
  n <- length(traj)
  if (n < window) return(NULL)
  starts <- seq.int(1L, n - window + 1L, by = step)
  idx <- outer(starts, 0L:(window - 1L), "+")  # n_windows x window positions
  win <- as.vector(row(idx))
  data.frame(
    win   = win,
    state = as.character(traj[idx]),
    start = starts[win],
    end   = starts[win] + window - 1L,
    stringsAsFactors = FALSE
  )
}

#' Windows of rows of one-hot code data
#'
#' Each row of `data` is one event, and the codes active in it are the
#' columns of `codes` holding a positive value (a 1, a count or a rank) or
#' `TRUE`. The rows are put into sequences by the long-format route of the
#' package (`actor`, `session`, `time`, `time_threshold`), with each row's
#' key as its action, and each sequence is cut into windows of `window`
#' rows: consecutive blocks (`"non-overlapping"`, the last block of a
#' sequence holding what remains) or one window per position
#' (`"overlapping"`, step 1, full windows only).
#'
#' @return A list: `per`, one data.frame per sequence with windows
#'   (`win`, `state`, `start`, `end`, one row per active code of each event
#'   of the window, `NA` for a window without one), `NULL` for a sequence
#'   with no window; and `n_sequences`.
#' @noRd
.wh_onehot_windows <- function(data, codes, window, mode, actor, time,
                               session, time_threshold, timezone) {
  if (!is.data.frame(data)) {
    .thg_bad_input(paste0("`codes` reads a data.frame with one row per ",
                          "event and one column per code"))
  }
  roles <- c(actor, time, session)
  if (!is.character(codes) || length(codes) < 2L || anyNA(codes) ||
      anyDuplicated(codes) || !all(codes %in% names(data))) {
    .thg_bad_input(paste0("`codes` must name at least two distinct ",
                          "columns of `data`"))
  }
  if (any(codes %in% roles)) {
    .thg_bad_input(sprintf("`codes` names a column used as %s",
                           paste0("`", intersect(codes, roles), "`",
                                  collapse = ", ")))
  }
  values <- data[codes]
  readable <- vapply(values, \(v) is.numeric(v) || is.logical(v),
                     logical(1L))
  if (!all(readable)) {
    .thg_bad_input(sprintf(paste0(
      "code columns must be numeric or logical (0/1, counts or ranks); ",
      "%s is not"), paste0("`", codes[!readable], "`", collapse = ", ")))
  }
  values <- as.matrix(values) * 1
  if (any(values < 0, na.rm = TRUE)) {
    .thg_bad_input("code columns must not hold negative values")
  }
  # a missing cell counts as inactive, as in a one-hot table
  active <- !is.na(values) & values > 0
  key <- sprintf("e%d", seq_len(nrow(data)))
  events <- data.frame(.hg_event = key, stringsAsFactors = FALSE)
  events[roles] <- data[roles]
  sequences <- .ho_sequence_input(events, action = ".hg_event",
                                  actor = actor, time = time,
                                  session = session,
                                  time_threshold = time_threshold,
                                  timezone = timezone)
  trajectories <- .wh_parse_input(sequences, action = NULL, actor = NULL,
                                  time = NULL)
  hits <- which(active, arr.ind = TRUE)
  hits <- hits[order(hits[, "row"], hits[, "col"]), , drop = FALSE]
  row_codes <- split(codes[hits[, "col"]],
                     factor(hits[, "row"], levels = seq_len(nrow(data))))
  per <- lapply(trajectories, \(traj) {
    rows <- match(traj, key)
    n <- length(rows)
    if (mode == "overlapping") {
      if (n < window) return(NULL)
      starts <- seq_len(n - window + 1L)
      ends <- starts + window - 1L
    } else {
      starts <- seq.int(1L, n, by = window)
      ends <- pmin(starts + window - 1L, n)
    }
    spans <- Map(seq.int, starts, ends)
    win <- rep(seq_along(spans), lengths(spans))
    position <- unlist(spans, use.names = FALSE)
    states <- row_codes[rows[position]]
    # an event without an active code holds a window place as NA
    states[lengths(states) == 0L] <- list(NA_character_)
    data.frame(
      win   = rep(win, lengths(states)),
      state = unlist(states, use.names = FALSE),
      start = rep(starts[win], lengths(states)),
      end   = rep(ends[win], lengths(states)),
      stringsAsFactors = FALSE
    )
  })
  list(per = per, n_sequences = length(trajectories))
}

# ---------------------------------------------------------------------------
# Constructor
# ---------------------------------------------------------------------------

#' Build a hypergraph of windows of events
#'
#' @description
#' `hypergraph(type = "window")`, or for short `hypergraph_window()`, builds
#' a hypergraph from sequences, an event log or coded events. A fixed-size
#' window moves over each sequence and the distinct states observed inside
#' one window form one hyperedge (Ding et al. 2020). Windows whose distinct
#' state sets coincide collapse into a single hyperedge whose weight is the
#' number of such windows (`window_counts`); the incidence cells hold the
#' total within-window occurrences of each state, so the incidence matrix
#' carries edge-dependent vertex weights (Chitra & Raphael 2019) that
#' [hg_cluster()] with `type = "random_walk"` uses directly. The
#' window counts are the default hyperedge weights of the whole Laplacian
#' family ([hg_laplacian()], [hg_cluster()],
#' [hg_classify()]).
#'
#' `step = 1` (default) gives sliding windows; `step = window` gives
#' tumbling (non-overlapping) windows. Only full windows are formed: a
#' sequence shorter than `window` contributes none. `NA` states are
#' excluded from a window's set, and a window containing only `NA`s is
#' skipped. The printed hypergraph reports how many windows were formed
#' from how many sequences.
#'
#' Coded events, such as chat messages coded for several processes at once,
#' are given as one row per event with one column per code (`codes`). A
#' code is active in a row when its column holds a positive value (a 1, a
#' count or a rank) or `TRUE`; zero and `NA` are inactive. The rows are put
#' into sequences as a long event table is, by `actor`, `session`, `time`
#' and `time_threshold`, and a window is then `window` consecutive rows
#' whose active codes form the hyperedge (the moving stanza windows of
#' Siebert-Evenstone et al. 2017). `mode = "non-overlapping"` (default)
#' cuts each sequence into consecutive blocks of `window` rows, the last
#' block holding the rows that remain. `mode = "overlapping"` forms one
#' window per row (step 1) and only full windows, so a sequence shorter than
#' `window` contributes none.
#'
#' For one unordered set per actor, use
#' `hypergraph(events, action = "event", actor = "person")` or
#' `hypergraph_membership(events, node = "event", hyperedge = "person")`.
#'
#' @param data Sequences in any form described in [sequence-input]: a long
#'   event table, a wide data.frame or character matrix (one sequence per
#'   row, trailing `NA`s stripped), or a list of character vectors. A
#'   list's names, when it has them, identify its sequences and must be
#'   unique and non-empty (`hypergraphs_bad_input` otherwise).
#' @param window Integer of at least 2 (default `3`). Count sequence
#'   positions, or rows when `codes` is given.
#' @param step Integer >= 1. Offset between consecutive window starts:
#'   `1` slides, `window` tumbles. For sequences of states only; with
#'   `codes`, `mode` sets the windows and `step` raises
#'   `hypergraphs_bad_input`.
#' @inheritParams hon
#' @param action Column of observed states for a long event table. Leave
#'   `NULL` for wide tables, lists or messages with separate `codes`
#'   columns. With `codes`, `actor`, `session` and `time` still identify
#'   and order the messages in each sequence.
#' @param min_size Integer >= 1. Drop hyperedges with fewer distinct states
#'   after collapsing. The default `1` keeps everything.
#' @param collapse `TRUE` (default) merges windows with the same set of
#'   states into one hyperedge weighted by its number of windows. `FALSE`
#'   keeps every window as a hyperedge of its own, in sequence order and in
#'   order of position, named by its positions (`"1-3"`, or
#'   `"sequence_2:1-3"` when there are several sequences); the edge
#'   metadata (`edge_data`) then records each window's `sequence`, `start`
#'   and `end` position, every window count is 1, and `min_weight` does not
#'   apply. The ordered windows of one sequence are the input of
#'   `plot(type = "storyline")`.
#' @param codes `NULL` (default) or the names of at least two code columns
#'   of a data.frame with one row per event: numeric or logical, never
#'   negative. Not used with `action`.
#' @param mode With `codes`: `"non-overlapping"` (default) or
#'   `"overlapping"`, as described above. Given without `codes`, it raises
#'   `hypergraphs_bad_input`.
#' @param min_weight Integer >= 1. Drop hyperedges observed in fewer than
#'   `min_weight` windows, keeping only recurrent state combinations (the
#'   role `min_freq` plays in rule extraction). The default `1` keeps
#'   everything. With `min_size` and `min_weight` at their defaults, the
#'   `weight` column of [hg_get()] sums to the number of non-empty full
#'   windows.
#'
#' @section Conditions:
#' `hypergraphs_bad_input` for an argument out of range, an input that is
#' not sequences, or a state label holding the control character U+0001;
#' `hypergraphs_empty_result` (also a `hypergraphs_bad_input`) when no window
#' or no hyperedge remains.
#'
#' @return A `net_hg`, as from [hypergraph_cliques()] and
#'   [hypergraph_membership()], whose incidence holds the number of occurrences
#'   of each state within the windows of a hyperedge. [hg_get()] returns one
#'   row per hyperedge, with `weight`, the number of windows that share its
#'   member set.
#'
#' @references
#' Ding, K., Wang, J., Li, J., Li, D., & Liu, H. (2020). Be more with less:
#' Hypergraph attention networks for inductive text classification.
#' \emph{Proceedings of EMNLP 2020}, 4927-4936.
#' \doi{10.18653/v1/2020.emnlp-main.399}
#'
#' Chitra, U., & Raphael, B. J. (2019). Random walks on hypergraphs with
#' edge-dependent vertex weights. \emph{Proceedings of the 36th
#' International Conference on Machine Learning}, PMLR 97, 1172-1181.
#'
#' Siebert-Evenstone, A. L., Arastoopour Irgens, G., Collier, W., Swiecki,
#' Z., Ruis, A. R., & Williamson Shaffer, D. (2017). In search of conversational grain size:
#' Modelling semantic structure using moving stanza windows. \emph{Journal
#' of Learning Analytics}, 4(3), 123-139. \doi{10.18608/jla.2017.43.7}
#'
#' @examples
#' hg <- hypergraph_window(human_long, action = "code",
#'                         actor = "session_id", time = "timestamp",
#'                         window = 3L)
#' hg
#' hg_get(hg, sort_by = "weight", top = 6)
#'
#' # Tumbling windows over wide-format sequences
#' wide <- data.frame(
#'   t1 = c("plan", "code"), t2 = c("code", "test"),
#'   t3 = c("test", "code"), t4 = c("plan", "debug")
#' )
#' hypergraph_window(wide, window = 2L, step = 2L)
#'
#' # Coded chat messages: one row per message, one column per code
#' chat <- data.frame(
#'   group = c("g1", "g1", "g1", "g1", "g2", "g2"),
#'   sent = as.POSIXct("2024-01-01 10:00", tz = "UTC") + c(0, 60, 90, 200, 0, 30),
#'   plan = c(1, 0, 1, 0, 1, 0), monitor = c(1, 1, 0, 0, 0, 1),
#'   emotion = c(0, 0, 1, 1, 0, 1)
#' )
#' hypergraph_window(chat, codes = c("plan", "monitor", "emotion"),
#'                   actor = "group", time = "sent", window = 2)
#'
#' @seealso [hypergraph_cliques()], [hypergraph_membership()],
#'   [hg_measures()], [hg_cluster()], [pairwise_network()]
#'
#' @export
hypergraph_window <- function(data, window = 3L, step = 1L,
                              action = NULL, actor = NULL, time = NULL,
                              session = NULL, time_threshold = 900,
                              timezone = "UTC", min_size = 1L,
                              min_weight = 1L, collapse = TRUE,
                              codes = NULL,
                              mode = c("non-overlapping", "overlapping")) {
  # missing() is read before `step` and `mode` are reassigned
  if (is.null(codes) && !missing(mode)) {
    .thg_bad_input(paste0("`mode` applies to rows of code columns given ",
                          "with `codes`; for sequences of states use `step`"))
  }
  if (!is.null(codes) && !missing(step)) {
    .thg_bad_input(paste0("`step` applies to sequences of states; with ",
                          "`codes`, `mode` sets how windows of rows are cut"))
  }
  if (!is.null(codes) && !is.null(action)) {
    .thg_bad_input(paste0("give `codes` (one row per event, one column per ",
                          "code) or `action` (one state per row), not both"))
  }
  window <- .ho_check_count(window, "window", min = 2)
  step <- .ho_check_count(step, "step")
  mode <- if (is.null(codes)) {
    NULL
  } else if (missing(mode)) {
    "non-overlapping"
  } else {
    .hon_check_choice(mode, c("non-overlapping", "overlapping"), "mode")
  }
  min_size <- .ho_check_count(min_size, "min_size")
  min_weight <- .ho_check_count(min_weight, "min_weight")
  if (!is.logical(collapse) || length(collapse) != 1L || is.na(collapse)) {
    .thg_bad_input("`collapse` must be TRUE or FALSE")
  }
  if (!collapse && min_weight > 1L) {
    .thg_bad_input("`min_weight` does not apply with `collapse = FALSE`: every window is its own hyperedge")
  }

  if (is.null(codes)) {
    # the long route is the package-wide one (Nestimate's prepare()); what
    # comes back is a wide frame, a list or a matrix, parsed here
    data <- .ho_sequence_input(data, action = action, actor = actor,
                               time = time, session = session,
                               time_threshold = time_threshold,
                               timezone = timezone, models = "decode")
    # a network is a list: its fields would otherwise be read as sequences
    if (inherits(data, c("netobject", "netobject_group"))) {
      data <- .ho_model_sequences(data)
    }
    trajectories <- .wh_parse_input(data, action = NULL, actor = NULL,
                                    time = NULL)
    n_sequences <- length(trajectories)
    # a window's state set is keyed by its states joined with "\x01" and
    # split back on it, so a state holding that character would be split
    # into states that do not exist
    if (any(grepl("\x01", unlist(trajectories, use.names = FALSE),
                  fixed = TRUE))) {
      .thg_bad_input("state labels must not contain the control character \\x01")
    }
    per <- lapply(trajectories, .wh_windows_one, window = window,
                  step = step)
  } else {
    if (any(grepl("\x01", codes, fixed = TRUE))) {
      .thg_bad_input("code names must not contain the control character \\x01")
    }
    windows <- .wh_onehot_windows(data, codes = codes, window = window,
                                  mode = mode, actor = actor, time = time,
                                  session = session,
                                  time_threshold = time_threshold,
                                  timezone = timezone)
    per <- windows$per
    n_sequences <- windows$n_sequences
    step <- NA_integer_
  }
  short <- vapply(per, is.null, logical(1L))
  n_short <- sum(short)
  per <- per[!short]
  if (length(per) == 0L) {
    .thg_bad_input(sprintf(
      "No windows: every sequence is shorter than `window` (%d).", window),
      class = "hypergraphs_empty_result")
  }

  if (!collapse) {
    return(.wh_ordered_windows(per, window, step, min_size, n_sequences,
                               n_short, mode = mode))
  }

  # Stack per-trajectory window tables with globally unique window ids
  n_win_per <- vapply(per, function(d) max(d$win), integer(1L))
  offsets <- cumsum(c(0L, n_win_per[-length(n_win_per)]))
  long <- do.call(rbind, Map(function(d, o) {
    d$win <- d$win + o
    d
  }, per, offsets))
  n_windows <- sum(n_win_per)

  long <- long[!is.na(long$state), , drop = FALSE]
  if (nrow(long) == 0L) {
    .thg_bad_input("No windows: all window positions are NA.",
                   class = "hypergraphs_empty_result")
  }

  # One set key per window; windows that were all-NA drop out of split()
  key_by_win <- vapply(
    split(long$state, factor(long$win)),
    function(s) paste(.ho_sort(unique(s)), collapse = "\x01"),
    character(1L)
  )
  n_empty <- n_windows - length(key_by_win)

  states_levels <- .ho_sort(unique(long$state))
  keys_levels <- .ho_sort(unique(key_by_win))
  n_states <- length(states_levels)
  n_keys <- length(keys_levels)

  # Occurrence-weighted incidence: cell [s, h] = total occurrences of state
  # s across all windows collapsed into hyperedge h
  occ_key <- key_by_win[as.character(long$win)]
  si <- match(long$state, states_levels)
  ki <- match(occ_key, keys_levels)
  counts <- tabulate((ki - 1L) * n_states + si, nbins = n_states * n_keys)
  incidence <- matrix(as.numeric(counts), n_states, n_keys,
                      dimnames = list(states_levels,
                                      paste0("h", seq_len(n_keys))))
  window_counts <- as.integer(table(factor(key_by_win, levels = keys_levels)))
  hyperedges <- lapply(strsplit(keys_levels, "\x01", fixed = TRUE),
                       function(s) .ho_sort(match(s, states_levels)))

  # min_size / min_weight filters (recorded, never silent)
  he_sizes <- lengths(hyperedges)
  keep <- he_sizes >= min_size & window_counts >= min_weight
  n_dropped <- sum(!keep)
  if (!any(keep)) {
    .thg_bad_input(sprintf(paste0(
      "No hyperedges left: all %d hyperedges fall below `min_size` (%d) or ",
      "`min_weight` (%d)."), n_keys, min_size, min_weight),
      class = "hypergraphs_empty_result")
  }
  incidence <- incidence[, keep, drop = FALSE]
  colnames(incidence) <- paste0("h", seq_len(ncol(incidence)))
  hyperedges <- hyperedges[keep]
  window_counts <- window_counts[keep]

  he_sizes <- lengths(hyperedges)
  tab <- table(he_sizes)
  size_dist <- as.integer(tab)
  names(size_dist) <- paste0("size_", names(tab))

  structure(
    list(
      hyperedges        = hyperedges,
      incidence         = incidence,
      nodes             = states_levels,
      n_nodes           = n_states,
      n_hyperedges      = length(hyperedges),
      window_counts     = window_counts,
      size_distribution = size_dist,
      params = list(
        source            = "hypergraph_window",
        window            = window,
        step              = step,
        mode              = mode,
        min_size          = min_size,
        min_weight        = min_weight,
        n_sequences       = n_sequences,
        n_short_sequences = n_short,
        n_windows         = n_windows,
        n_empty_windows   = n_empty,
        n_dropped         = n_dropped
      )
    ),
    class = "net_hg"
  )
}

# Every window as a hyperedge of its own, in sequence and position order
# (hypergraph_window(collapse = FALSE)). The incidence cells hold the
# occurrences of each state in the window; edge_data records the sequence
# and the first and last position of each window.
.wh_ordered_windows <- function(per, window, step, min_size, n_sequences,
                                n_short, mode = NULL) {
  one_sequence <- length(per) == 1L
  tables <- Map(function(d, sequence) {
    d$sequence <- sequence
    d$edge <- if (one_sequence) {
      sprintf("%d-%d", d$start, d$end)
    } else {
      sprintf("%s:%d-%d", sequence, d$start, d$end)
    }
    d
  }, per, names(per))
  long <- do.call(rbind, tables)
  edge_levels <- unique(long$edge)
  n_windows <- length(edge_levels)
  long <- long[!is.na(long$state), , drop = FALSE]
  if (nrow(long) == 0L) {
    .thg_bad_input("No windows: all window positions are NA.",
                   class = "hypergraphs_empty_result")
  }
  states_levels <- .ho_sort(unique(long$state))
  kept <- edge_levels[edge_levels %in% long$edge]
  incidence <- unclass(table(factor(long$state, levels = states_levels),
                             factor(long$edge, levels = kept)))
  incidence <- matrix(as.numeric(incidence), nrow = length(states_levels),
                      dimnames = list(states_levels, kept))
  sizes <- colSums(incidence > 0)
  keep <- sizes >= min_size
  if (!any(keep)) {
    .thg_bad_input(sprintf(paste0(
      "No hyperedges left: every window has fewer than `min_size` (%d) ",
      "distinct states."), min_size), class = "hypergraphs_empty_result")
  }
  incidence <- incidence[, keep, drop = FALSE]
  hyperedges <- lapply(seq_len(ncol(incidence)),
                       function(j) which(incidence[, j] > 0))
  hyperedges <- lapply(hyperedges, unname)
  first <- long[!duplicated(long$edge),
                c("edge", "sequence", "start", "end"), drop = FALSE]
  edge_data <- first[match(colnames(incidence), first$edge), , drop = FALSE]
  rownames(edge_data) <- NULL
  tab <- table(lengths(hyperedges))
  size_dist <- stats::setNames(as.integer(tab), paste0("size_", names(tab)))
  structure(
    list(
      hyperedges        = hyperedges,
      incidence         = incidence,
      nodes             = states_levels,
      n_nodes           = length(states_levels),
      n_hyperedges      = length(hyperedges),
      window_counts     = rep(1L, length(hyperedges)),
      size_distribution = size_dist,
      edge_data         = edge_data,
      params = list(
        source            = "hypergraph_window",
        window            = window,
        step              = step,
        mode              = mode,
        min_size          = min_size,
        min_weight        = 1L,
        collapse          = FALSE,
        n_sequences       = n_sequences,
        n_short_sequences = n_short,
        n_windows         = n_windows,
        n_empty_windows   = n_windows - length(kept),
        n_dropped         = sum(!keep),
        hyperedge         = "window",
        node              = "state"
      )
    ),
    class = "net_hg"
  )
}
