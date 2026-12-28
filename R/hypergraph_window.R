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
    .ho_require(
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
  .ho_require(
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
    trajectories <- if (all(vapply(data, is.character, logical(1L)))) {
      # character columns: one matrix, cut at the last value of each row.
      # Reading the frame row by row took most of the time on data with
      # many sequences.
      cells <- as.matrix(data)
      dimnames(cells) <- NULL
      present <- !is.na(cells)
      last <- max.col(present, ties.method = "last")
      last[rowSums(present) == 0L] <- 0L
      lapply(seq_len(nrow(cells)), function(i) cells[i, seq_len(last[i])])
    } else {
      lapply(seq_len(nrow(data)), function(i) {
        row_vals <- as.character(unlist(data[i, ], use.names = FALSE))
        non_na <- which(!is.na(row_vals))
        if (length(non_na) == 0L) return(character(0L))
        row_vals[seq_len(max(non_na))]  # strip trailing NAs, keep internal
      })
    }
    names(trajectories) <- paste0("sequence_", seq_along(trajectories))
    return(trajectories)
  }
  if (is.list(data)) {
    if (length(data) == 0L) {
      .thg_bad_input("`data` must hold at least one sequence")
    }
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
#' @return NULL when the trajectory is shorter than `window`, else a list
#'   of four vectors with one element per window position: `win` (window id
#'   within this trajectory), `state`, and the window's first and last
#'   position (`start`, `end`). A list, since a data.frame per trajectory
#'   costs more than the windows themselves; `.wh_stack()` binds them.
#' @noRd
.wh_windows_one <- function(traj, window, step) {
  n <- length(traj)
  if (n < window) return(NULL)
  starts <- seq.int(1L, n - window + 1L, by = step)
  idx <- outer(starts, 0L:(window - 1L), "+")  # n_windows x window positions
  win <- as.vector(row(idx))
  list(
    win   = win,
    state = as.character(traj[idx]),
    start = starts[win],
    end   = starts[win] + window - 1L
  )
}

#' Stack the per-sequence window tables
#'
#' @param per List of window tables (`.wh_windows_one()`,
#'   `.wh_onehot_windows()`), one per sequence.
#' @return A data.frame with the columns `win`, `state`, `start`, `end`, the
#'   sequences in the order of `per`.
#' @noRd
.wh_stack <- function(per) {
  column <- function(name) unlist(lapply(per, `[[`, name), use.names = FALSE)
  data.frame(win = column("win"), state = column("state"),
             start = column("start"), end = column("end"),
             stringsAsFactors = FALSE)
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
#' @return A list: `per`, one table per sequence with windows (a list of
#'   the vectors `win`, `state`, `start`, `end`, one element per active code
#'   of each event of the window, `NA` for a window without one), `NULL` for
#'   a sequence with no window; and `n_sequences`.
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
  hits <- hits[.ho_order(hits[, "row"], hits[, "col"]), , drop = FALSE]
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
    list(
      win   = rep(win, lengths(states)),
      state = unlist(states, use.names = FALSE),
      start = rep(starts[win], lengths(states)),
      end   = rep(ends[win], lengths(states))
    )
  })
  list(per = per, n_sequences = length(trajectories))
}

# ---------------------------------------------------------------------------
# Constructor
# ---------------------------------------------------------------------------

#' Build a hypergraph from event windows
#'
#' @description
#' `hypergraph(type = "window")`, or equivalently `hypergraph_window()`,
#' constructs a hypergraph from sequences, an event log or coded events.
#' A fixed-size window moves along each sequence, and the set of distinct
#' states observed within each window forms a hyperedge.
#'
#' By default, windows containing the same set of states are combined into
#' a single hyperedge. Its weight is the number of such windows, stored in
#' `window_counts`. Each incidence matrix entry records the total number
#' of occurrences of a state across the windows represented by that
#' hyperedge. These entries provide edge-dependent vertex weights used
#' directly by [hg_cluster()] with `type = "random_walk"`. Window counts
#' serve as the default hyperedge weights in [hg_laplacian()],
#' [hg_cluster()] and [hg_classify()].
#'
#' For sequences of states, `step = 1` (the default) produces sliding
#' windows, while `step = window` produces tumbling (non-overlapping)
#' windows. Only complete windows are formed. Sequences shorter than
#' `window` contribute no windows. Missing states (`NA`) are excluded
#' from the member set, and windows containing only missing states are
#' skipped. The printed hypergraph reports the numbers of windows and
#' sequences.
#'
#' Coded events, such as chat messages assigned multiple codes, are
#' represented by one row per event and one column per code. The code
#' columns are specified using `codes`. A code is active if its value is
#' positive (for example, an indicator, count or rank) or `TRUE`.
#' Zero and missing values are treated as inactive.
#'
#' Events are grouped and ordered into sequences using `actor`, `session`,
#' `time` and `time_threshold`, as for a long event table. Each window
#' consists of consecutive event rows, and its hyperedge contains all
#' codes active within those rows.
#'
#' With coded events, `mode = "non-overlapping"` (the default) divides
#' each sequence into consecutive blocks of `window` rows, retaining
#' any remaining rows as a final, possibly shorter block.
#' `mode = "overlapping"` advances the window by one row at a time
#' and retains only complete windows. Sequences shorter than `window`
#' therefore contribute no windows in overlapping mode.
#'
#' To construct a single unordered set of events per actor, use
#' `hypergraph(events, action = "event", actor = "person")` or
#' `hypergraph_membership(events, node = "event", hyperedge = "person")`.
#'
#' @param data Sequences in any of the formats described in
#'   [sequence-input]: a long event table, a wide data frame or character
#'   matrix with one sequence per row and trailing `NA`s removed, or a
#'   list of character vectors. If the list is named, its names identify
#'   the sequences and must be unique and non-empty. Otherwise, a
#'   `hypergraphs_bad_input` error is raised.
#' @param window Integer of at least 2 specifying the window size in
#'   sequence positions, or in event rows when `codes` is supplied.
#'   Defaults to `3`.
#' @param step Integer of at least 1 specifying the distance between
#'   successive window starts. Use `1` for sliding windows or `window`
#'   for tumbling windows. Applies only to sequences of states. When
#'   `codes` is supplied, windows are controlled by `mode`, and specifying
#'   `step` raises a `hypergraphs_bad_input` error.
#' @inheritParams hon
#' @param action Name of the column containing observed states in a long
#'   event table. Leave as `NULL` for wide tables, lists or coded events
#'   with separate code columns. When `codes` is supplied, `actor`,
#'   `session` and `time` are still used to identify and order events
#'   within sequences.
#' @param min_size Integer of at least 1 specifying the minimum number
#'   of distinct states in a hyperedge after combining identical windows.
#'   Smaller hyperedges are discarded. Defaults to `1`, retaining
#'   hyperedges of all sizes.
#' @param collapse Logical. If `TRUE` (the default), combine windows with
#'   identical member sets into a single hyperedge weighted by the number
#'   of windows it represents. If `FALSE`, retain each window as a separate
#'   hyperedge, ordered by sequence and then by position. Hyperedge names
#'   identify the window positions, for example `"1-3"` for a single
#'   sequence or `"sequence_2:1-3"` for multiple sequences. The hyperedge
#'   metadata (`edge_data`) records the `sequence`, `start` and `end`
#'   positions of each window. All window counts are 1, and `min_weight`
#'   does not apply. The ordered windows of a single sequence can be
#'   used with `plot(type = "storyline")`.
#' @param codes `NULL` (the default) or a character vector specifying at
#'   least two code columns in a data frame with one row per event. Code
#'   columns must contain numeric or logical values, with no negative
#'   values. Cannot be used with `action`.
#' @param mode Windowing method for coded events: `"non-overlapping"`
#'   (the default) or `"overlapping"`. See the description above for
#'   details. Specifying `mode` without `codes` raises a
#'   `hypergraphs_bad_input` error.
#' @param min_weight Integer of at least 1 specifying the minimum number
#'   of windows that must share a member set for the corresponding
#'   hyperedge to be retained. This filters state combinations by their
#'   frequency, analogously to `min_freq` in rule extraction.
#'   Defaults to `1`, retaining all observed combinations. With
#'   `min_size` and `min_weight` at their defaults, the sum of the
#'   `weight` column returned by [hg_get()] equals the number of
#'   non-empty full windows.
#'
#' @section Conditions:
#' A `hypergraphs_bad_input` error is raised if an argument is outside
#' its permitted range, the input does not represent sequences, or a
#' state label contains the control character U+0001.
#'
#' A `hypergraphs_empty_result` error, which also inherits from
#' `hypergraphs_bad_input`, is raised if no windows are formed or no
#' hyperedges remain.
#'
#' @return A `net_hg` object, as returned by [hypergraph_cliques()] and
#'   [hypergraph_membership()]. Its incidence matrix records the number
#'   of occurrences of each state across the windows represented by each
#'   hyperedge. [hg_get()] returns one row per hyperedge, with a `weight`
#'   column giving the number of windows that share its member set.
#'
#' @examples
#' # the first 2,000 rows keep the example short
#' turns <- head(human_long, 2000)
#' hg <- hypergraph_window(turns, action = "code",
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
#'   sent = as.POSIXct("2024-01-01 10:00", tz = "UTC") +
#'     c(0, 60, 90, 200, 0, 30),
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
  long <- .wh_stack(per)
  long$win <- long$win + rep(offsets, lengths(lapply(per, `[[`, "win")))
  n_windows <- sum(n_win_per)

  long <- long[!is.na(long$state), , drop = FALSE]
  if (nrow(long) == 0L) {
    .thg_bad_input("No windows: all window positions are NA.",
                   class = "hypergraphs_empty_result")
  }

  states_levels <- .ho_sort(unique(long$state))
  n_states <- length(states_levels)
  si <- match(long$state, states_levels)

  # One set key per window: its distinct states in sorted order, which is
  # the order of their codes in `states_levels`. Windows that were all-NA
  # have no row left and drop out.
  distinct <- !duplicated((as.numeric(long$win) - 1) * n_states + si)
  win_distinct <- long$win[distinct]
  si_distinct <- si[distinct]
  in_order <- .ho_order(win_distinct, si_distinct)
  key_by_win <- vapply(
    split(states_levels[si_distinct[in_order]], win_distinct[in_order]),
    paste, character(1L), collapse = "\x01"
  )
  n_empty <- n_windows - length(key_by_win)

  keys_levels <- .ho_sort(unique(key_by_win))
  n_keys <- length(keys_levels)

  # Occurrence-weighted incidence: cell [s, h] = total occurrences of state
  # s across all windows collapsed into hyperedge h
  occ_key <- key_by_win[as.character(long$win)]
  ki <- match(occ_key, keys_levels)
  .wh_check_cells(n_states, n_keys, "distinct sets")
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
# The cell index of an incidence matrix is integer arithmetic: a matrix of
# more cells than the largest integer cannot be addressed, and would need
# 16 GB before it got that far. It is refused instead of overflowing to NA.
.wh_check_cells <- function(n_states, n_edges, unit) {
  cells <- as.double(n_states) * n_edges
  if (cells > .Machine$integer.max) {
    stop(errorCondition(
      sprintf(paste0(
        "an incidence of %d states x %d %s (%.3g cells) cannot ",
        "be built; use a larger `step`, a smaller `window`, or fewer states"),
        n_states, n_edges, unit, cells),
      class = "hypergraphs_dense_too_large", call = NULL
    ))
  }
  invisible(cells)
}

.wh_ordered_windows <- function(per, window, step, min_size, n_sequences,
                                n_short, mode = NULL) {
  one_sequence <- length(per) == 1L
  long <- .wh_stack(per)
  long$sequence <- rep(names(per), lengths(lapply(per, `[[`, "win")))
  long$edge <- if (one_sequence) {
    sprintf("%d-%d", long$start, long$end)
  } else {
    sprintf("%s:%d-%d", long$sequence, long$start, long$end)
  }
  edge_levels <- unique(long$edge)
  n_windows <- length(edge_levels)
  long <- long[!is.na(long$state), , drop = FALSE]
  if (nrow(long) == 0L) {
    .thg_bad_input("No windows: all window positions are NA.",
                   class = "hypergraphs_empty_result")
  }
  states_levels <- .ho_sort(unique(long$state))
  kept <- edge_levels[edge_levels %in% long$edge]
  .wh_check_cells(length(states_levels), length(kept), "windows")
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
