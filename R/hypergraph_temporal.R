# Temporal hypergraphs as hyperedge spells. This is deliberately an hypergraphs
# object, not a Dynet adapter: hyperedges remain first-class throughout. The
# vocabulary is Dynet's (`../temporal`): column aliases, time parsing,
# observation bounds and the step/window measurement grid follow its
# definitions so a co-presence log reads the same way in both packages.

.thg_bad_input <- function(message, class = character()) {
  stop(errorCondition(message, class = c(class, "hypergraphs_bad_input"), call = NULL))
}

# ---------------------------------------------------------------------------
# Column names give no role (2026-11-06, as Nestimate 1.0.7). Dynet's alias table
# (R/detect.R), compared after stripping non-alphanumerics, only refuses tables
# whose columns need declaring.
# ---------------------------------------------------------------------------

.thg_aliases <- list(
  from     = c("from", "source", "sender", "tail", "ego", "actor1", "node1",
               "sourceid", "fromid", "i"),
  to       = c("to", "target", "receiver", "head", "alter", "actor2", "node2",
               "targetid", "toid", "j"),
  start    = c("start", "onset", "begin", "starttime", "startdate", "tstart",
               "fromtime"),
  time     = c("time", "timestamp", "datetime", "date", "when", "t", "occurred",
               "createdat", "posttime"),
  group    = c("group", "event", "context", "room", "class", "meeting",
               "venue", "team", "channel", "hyperedge"),
  actor    = c("actor", "person", "member", "student", "participant", "user",
               "id", "name", "node")
)

.thg_norm_name <- function(x) gsub("[^a-z0-9]", "", tolower(x))

# The alias table never gives a column a role: it only keeps a table of events
# from being read as a table of sequences (.thg_is_sequence_input()), which then
# fails with the message that names the arguments.
.thg_match_column <- function(data, role, exclude = character()) {
  aliases <- .thg_aliases[[role]]
  cand <- setdiff(names(data), exclude)
  hit <- match(aliases, .thg_norm_name(cand))
  hit <- hit[!is.na(hit)]
  if (length(hit) == 0L) NULL else cand[hit[1L]]
}

# One column, as declared: a name must exist as given; no name is NULL. Column
# names give no role.
.thg_resolve_column <- function(data, given, arg) {
  if (!is.null(given)) {
    if (!is.character(given) || length(given) != 1L || is.na(given)) {
      .thg_bad_input(sprintf("`%s` must be a single column name", arg))
    }
    if (!given %in% names(data)) {
      .thg_bad_input(
        sprintf("column `%s` (given as `%s`) is not in the data; available: %s",
                given, arg, paste(names(data), collapse = ", ")),
        class = "hypergraphs_missing_column"
      )
    }
    return(given)
  }
  NULL
}

# ---------------------------------------------------------------------------
# Time parsing: Dynet's rule. Numeric times pass through with unit "step";
# Date, POSIXct and character date-times become elapsed time since an origin
# in a unit chosen for the span (or requested).
# ---------------------------------------------------------------------------

.thg_time_formats <- c(
  "%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M",
  "%Y-%m-%dT%H:%M", "%Y-%m-%d",
  "%Y/%m/%d %H:%M:%S", "%Y/%m/%d %H:%M", "%Y/%m/%d",
  "%d/%m/%Y %H:%M:%S", "%d/%m/%Y %H:%M", "%d/%m/%Y",
  "%m/%d/%Y %H:%M:%S", "%m/%d/%Y %H:%M", "%m/%d/%Y",
  "%d-%m-%Y %H:%M:%S", "%d-%m-%Y %H:%M", "%d-%m-%Y",
  "%d %b %Y %H:%M", "%d %B %Y %H:%M", "%d %b %Y", "%d %B %Y"
)

# The whole-string pattern of a format: strptime() reads a prefix and
# ignores what follows, so a string is accepted only when it matches this
# pattern from end to end.
.thg_format_pattern <- function(fmt) {
  tokens <- c("%Y" = "[0-9]{4}", "%m" = "[0-9]{1,2}", "%d" = "[0-9]{1,2}",
              "%H" = "[0-9]{1,2}", "%M" = "[0-9]{1,2}", "%S" = "[0-9]{1,2}",
              "%b" = "[[:alpha:]]+", "%B" = "[[:alpha:]]+")
  pattern <- Reduce(function(p, token) gsub(token, tokens[[token]], p, fixed = TRUE),
                    names(tokens), fmt)
  paste0("^", pattern, "$")
}

# The date part of a format: formats that share it read one way of writing a
# date, with or without a time of day.
.thg_format_family <- function(fmt) sub("[ T]%H.*$", "", fmt)

# An ISO 8601 ending of a date-time: fractional seconds and a UTC designator
# (`Z`) or offset (`+0200`, `+02:00`, `-05`... in hours and minutes). Returns
# the string without them and the seconds to add to its reading as UTC.
.thg_iso_suffix <- function(x) {
  parts <- regmatches(x, regexec(
    "^(.*?[0-9]:[0-9]{2}(?::[0-9]{2})?)([.][0-9]+)?(Z|[+-][0-9]{2}:?[0-9]{2})?$",
    x, perl = TRUE))
  shift <- vapply(parts, function(p) {
    if (!length(p)) return(0)
    fraction <- if (nzchar(p[[3L]])) as.numeric(p[[3L]]) else 0
    zone <- p[[4L]]
    offset <- if (!nzchar(zone) || identical(zone, "Z")) 0 else {
      digits <- gsub(":", "", substring(zone, 2L), fixed = TRUE)
      (if (startsWith(zone, "-")) -1 else 1) *
        (as.numeric(substr(digits, 1L, 2L)) * 3600 +
           as.numeric(substr(digits, 3L, 4L)) * 60)
    }
    fraction - offset
  }, numeric(1L))
  # a fraction belongs to the seconds: after hours and minutes alone it is
  # left in place, and the string then fails to parse
  bare <- vapply(parts, function(p) {
    if (!length(p)) return(NA_character_)
    if (nzchar(p[[3L]]) && !grepl(":[0-9]{2}:[0-9]{2}$", p[[2L]])) {
      return(NA_character_)
    }
    p[[2L]]
  }, character(1L))
  matched <- !is.na(bare)
  list(base = ifelse(matched, bare, x), shift = ifelse(matched, shift, 0))
}

# Character date-times on one reading. Every non-missing string must be read
# completely, by the formats of one date family (the family that reads the
# most strings, the earlier one on a tie): a string read only in part, or by
# no format of that family, is an error, never a missing time. Strings
# without an offset are UTC; an ISO offset or `Z` is honoured.
.thg_parse_datetime_strings <- function(x) {
  present <- !is.na(x)
  text <- trimws(x)
  iso <- .thg_iso_suffix(text)
  families <- .thg_format_family(.thg_time_formats)
  read <- lapply(.thg_time_formats, function(fmt) {
    whole <- present & grepl(.thg_format_pattern(fmt), iso$base)
    out <- rep(as.POSIXct(NA_real_, tz = "UTC"), length(x))
    if (any(whole)) {
      out[whole] <- as.POSIXct(iso$base[whole], format = fmt, tz = "UTC")
    }
    out
  })
  family_names <- unique(families)
  n_ok <- vapply(family_names, function(f) {
    ok <- Reduce(`|`, lapply(read[families == f], \(p) !is.na(p)),
                 rep(FALSE, length(x)))
    sum(ok)
  }, integer(1L))
  best <- family_names[which.max(n_ok)]
  # within the family, the first format that reads a string reads it
  out <- Reduce(function(acc, p) {
    fill <- is.na(acc) & !is.na(p)
    acc[fill] <- p[fill]
    acc
  }, read[families == best], rep(as.POSIXct(NA_real_, tz = "UTC"), length(x)))
  failed <- present & is.na(out)
  if (any(failed)) {
    .thg_bad_input(
      sprintf(paste0("could not read %d time string(s) such as '%s' as a date ",
                     "or date-time; supply numeric, Date or POSIXct times"),
              sum(failed), x[failed][1L]),
      class = "hypergraphs_unparsed_time"
    )
  }
  out + iso$shift
}

.thg_unit_seconds <- function(time_unit) {
  switch(time_unit, seconds = 1, minutes = 60, hours = 3600, days = 86400,
         weeks = 604800)
}

.thg_auto_unit <- function(span_seconds) {
  if (!is.finite(span_seconds) || span_seconds <= 0) return("seconds")
  if (span_seconds < 2 * 60) "seconds"
  else if (span_seconds < 3 * 3600) "minutes"
  else if (span_seconds < 3 * 86400) "hours"
  else "days"
}

# Parse one or more time vectors on a shared clock. `columns` is a named
# list; NA entries are allowed (an open end, a node without an entry time)
# and stay NA. Returns the parsed columns plus `unit` and `origin`.
.thg_parse_clock <- function(columns, time_unit = "auto") {
  if (!is.character(time_unit) || length(time_unit) != 1L ||
      !time_unit %in% c("auto", "seconds", "minutes", "hours", "days", "weeks")) {
    .thg_bad_input("`time_unit` must be \"auto\", \"seconds\", \"minutes\", \"hours\", \"days\" or \"weeks\"")
  }
  columns <- lapply(columns, function(x) if (is.factor(x)) as.character(x) else x)
  # a column with no value at all (an `end` column of open intervals, read
  # by data.frame() as logical NA) takes the clock of the others
  empty <- vapply(columns, function(x) all(is.na(x)), logical(1L))
  if (all(empty)) .thg_bad_input("no time value could be read")
  if (any(empty)) {
    read <- .thg_parse_clock(columns[!empty], time_unit)
    blank <- lapply(columns[empty], function(x) rep(NA_real_, length(x)))
    return(c(read[names(columns)[!empty]], blank,
             read[c("unit", "origin")])[c(names(columns), "unit", "origin")])
  }
  kinds <- vapply(columns, function(x) {
    if (is.numeric(x)) "numeric"
    else if (inherits(x, "POSIXct") || inherits(x, "Date")) "calendar"
    else if (is.character(x)) "character"
    else "unsupported"
  }, character(1L))
  if (any(kinds == "unsupported")) {
    bad <- names(columns)[kinds == "unsupported"][1L]
    .thg_bad_input(sprintf(
      "time column `%s` has unsupported type <%s>; supply numeric, Date, POSIXct or character times",
      bad, paste(class(columns[[bad]]), collapse = "/")))
  }
  if (all(kinds == "numeric")) {
    # NA is a missing time (an open end); NaN and infinite values are not
    # times at all
    bad <- vapply(columns, function(x) any(is.nan(x) | is.infinite(x)), logical(1L))
    if (any(bad)) {
      .thg_bad_input(sprintf(
        "the %s times hold NaN or infinite values; times must be finite",
        sub("_", " ", names(columns)[bad][1L], fixed = TRUE)))
    }
    return(c(lapply(columns, as.numeric), list(unit = "step", origin = 0)))
  }
  if (any(kinds == "numeric")) {
    .thg_bad_input("time columns must all be dates or all be numbers; they cannot be mixed")
  }
  parsed <- lapply(columns, function(x) {
    if (is.character(x)) .thg_parse_datetime_strings(x) else as.POSIXct(x, tz = "UTC")
  })
  all_times <- do.call(c, lapply(parsed, function(p) p[!is.na(p)]))
  if (length(all_times) == 0L) .thg_bad_input("no time value could be read")
  span <- as.numeric(difftime(max(all_times), min(all_times), units = "secs"))
  unit <- if (identical(time_unit, "auto")) .thg_auto_unit(span) else time_unit
  origin <- min(all_times)
  values <- lapply(parsed, function(p) {
    as.numeric(difftime(p, origin, units = "secs")) / .thg_unit_seconds(unit)
  })
  c(values, list(unit = unit, origin = origin))
}

# A user-supplied time (`at`, `start`, `observation_end`, ...) on the stored
# clock: numbers pass through, dates are converted for a calendar hypergraph
# and refused for a numeric one. Vectorised.
.thg_as_time <- function(v, x, arg) {
  if (is.null(v)) return(NULL)
  if (is.factor(v)) v <- as.character(v)
  calendar <- inherits(x$origin, "POSIXt")
  if (inherits(v, "Date") || inherits(v, "POSIXt") || is.character(v)) {
    if (!calendar) {
      .thg_bad_input(sprintf(
        "`%s` was given as a date, but this hypergraph's times are plain numbers",
        arg))
    }
    parsed <- if (is.character(v)) .thg_parse_datetime_strings(v) else
      as.POSIXct(v, tz = "UTC")
    if (anyNA(parsed)) .thg_bad_input(sprintf("`%s` contains missing times", arg))
    return(as.numeric(difftime(parsed, x$origin, units = "secs")) /
             .thg_unit_seconds(x$time_unit))
  }
  if (!is.numeric(v) || anyNA(v) || any(!is.finite(v))) {
    .thg_bad_input(sprintf("`%s` must be finite numbers or dates", arg))
  }
  as.numeric(v)
}

# The calendar value of stored times, for axes and labels; numeric clocks
# return the numbers unchanged.
.thg_calendar <- function(t, origin, time_unit) {
  if (!inherits(origin, "POSIXt")) return(t)
  out <- origin + t * .thg_unit_seconds(time_unit)
  if (identical(time_unit, "days") || identical(time_unit, "weeks")) as.Date(out) else out
}

# The time of snapshot `i` of a hg_snapshots() list as a reader gives it: a
# date (or date-time) for a calendar hypergraph, the number on the clock
# otherwise.
.thg_snapshot_time <- function(snaps, i) {
  .thg_calendar(snaps[[i]]$params$at, attr(snaps, "origin"),
                attr(snaps, "time_unit"))
}

.thg_clock_label <- function(origin, time_unit) {
  if (!inherits(origin, "POSIXt")) return("time (numeric steps)")
  sprintf("%s since %s", time_unit,
          format(origin, if (.thg_at_midnight(origin) &&
                             time_unit %in% c("days", "weeks"))
            "%Y-%m-%d" else "%Y-%m-%d %H:%M:%S"))
}

.thg_at_midnight <- function(t) {
  seconds <- as.numeric(t) - as.numeric(as.POSIXct(format(t, "%Y-%m-%d"), tz = attr(t, "tzone") %||% ""))
  all(abs(seconds) < 1e-6)
}

# Times on the clock as a reader gives them: date-times on a calendar clock,
# dates when every time falls on a midnight, the numbers otherwise.
.thg_clock_times <- function(t, origin, time_unit) {
  if (!inherits(origin, "POSIXt")) return(t)
  out <- origin + t * .thg_unit_seconds(time_unit)
  if (.thg_at_midnight(out[!is.na(out)])) as.Date(format(out, "%Y-%m-%d")) else out
}

# One row per hyperedge for the print: its members in the order they joined,
# and its start and end on the calendar when the hypergraph has one.
.thg_edge_table <- function(x) {
  mem <- x$memberships
  ord <- .ho_order(match(mem$edge, x$edge_data$edge), mem$start)
  mem <- mem[ord, , drop = FALSE]
  members <- vapply(split(mem$node, factor(mem$edge, levels = x$edge_data$edge)),
                    \(v) paste(unique(v), collapse = ", "), character(1L))
  out <- data.frame(edge = x$edge_data$edge)
  out$start <- .thg_clock_times(x$edge_data$start, x$origin, x$time_unit)
  if (!all(is.na(x$edge_data$end))) {
    out$end <- .thg_clock_times(x$edge_data$end, x$origin, x$time_unit)
  }
  out$members <- unname(members)
  out
}

#' Build a temporal hypergraph
#'
#' @description
#' `hypergraph(type = "temporal")` and its shorthand
#' `hypergraph_temporal()` construct a hypergraph in which hyperedges and
#' their memberships are associated with time. Three input formats are
#' supported:
#'
#' - **Edge list:** Each row defines a pairwise relation using the columns
#'   specified by `from` and `to`. Each relation forms a hyperedge of size
#'   two, allowing ordinary temporal networks to be represented as temporal
#'   hypergraphs.
#' - **Membership data:** Each row associates a node with a hyperedge using
#'   the columns specified by `node` and `hyperedge`. Nodes sharing the same
#'   hyperedge identifier belong to the same hyperedge.
#' - **Sequence data:** Each session defines a hyperedge whose members are
#'   the states observed during that session.
#'
#' Relational data support two temporal formats, and the clock arguments
#' given select the format:
#'
#' \describe{
#'   \item{Interval}{The `start` and `end` columns define the closed interval
#'     during which a hyperedge is active. A missing `end` indicates that
#'     the hyperedge remains active through the end of the observation
#'     window.}
#'   \item{Contact}{The `time` column defines the instant at which a
#'     hyperedge occurs. A contact hyperedge is active only at that instant.
#'     To retain hyperedges after their first occurrence, use
#'     `mode = "cumulative"` in [hg_snapshot()], [hg_growth()] or
#'     [hg_edges()]. Cumulative aggregation is a property of the snapshot
#'     rather than the underlying data.}
#' }
#'
#' Sequence data may be supplied as a wide table with one row per session
#' and one column per state position, a list of character vectors, or a
#' `tna` or `netobject` model constructed from such data. A table is
#' automatically recognized as sequence data when no column roles are
#' specified, all columns are categorical, and the column names do not
#' suggest relational or temporal data, such as `from`, `time`, or the
#' combination of `actor` and `group`. Tables with such names require
#' explicit column specification; otherwise, a `hypergraphs_bad_input`
#' error is raised.
#'
#' Each session forms a hyperedge containing the states observed in its
#' sequence. Each state occurrence defines a contact membership at its
#' corresponding position, from 1 to the length of the session. Time is
#' therefore measured in `"step"` units and represents sequence order.
#'
#' In all input formats, individual memberships may have their own temporal
#' information. For example, an attendance log may record a different time
#' for each participant rather than a single time for the entire group.
#' In this case, the hyperedge spans the period from its earliest to its
#' latest membership, while each membership is active only during its own
#' interval or at its own contact time.
#'
#' Snapshots retain the memberships present within the specified temporal
#' window, whatever the input shape. For sequence data, for example,
#' `mode = "cumulative"` at step `t` includes all states observed in each
#' session up to and including that step, and `window = 3` at step `t`
#' includes states observed from `t` to `t + 2`. When every membership
#' carries the time of its hyperedge, as in a tribunal or a citation
#' block, the snapshots are the same as with hyperedge-level times.
#'
#' Column roles must be specified explicitly for relational data. Supplied
#' column names must match the names in `data` exactly.
#'
#' Times may be supplied as numeric values, `Date` or `POSIXct` objects,
#' or character strings representing dates or date-times. Numeric times
#' are retained unchanged and expressed in `"step"` units. Calendar times
#' are converted to elapsed time relative to the earliest time in the data.
#' The unit is selected automatically according to the temporal span
#' (`"days"` for spans exceeding three days), or specified through
#' `time_unit`. Both the time unit and the origin are stored in the object
#' and displayed by `print()`.
#'
#' Subsequent temporal arguments, including `at`, `start`, `end` and the
#' observation bounds, may be specified as numeric values on the stored
#' time scale or, for calendar-based hypergraphs, as dates. All `time`
#' columns in returned results use the stored time scale.
#'
#' The observation window may be specified independently of the data using
#' `observation_start` and `observation_end`. These bounds determine the
#' range of snapshot times and the temporal measurement grid. Open-ended
#' hyperedges remain active through `observation_end`. The observation
#' bounds do not modify the stored memberships, and [hg_get()] returns
#' the original membership spells. By default, the observation window
#' extends from the earliest to the latest time in the data.
#'
#' Memberships with missing or empty node identifiers, hyperedge
#' identifiers or times, or with missing weights, are omitted. A
#' `hypergraphs_dropped_rows` warning reports the number of affected input
#' rows. Missing `end` values are permitted and indicate open-ended
#' intervals. Temporal strings that cannot be parsed raise a
#' `hypergraphs_unparsed_time` error.
#'
#' Additional columns whose values are constant within each hyperedge are
#' retained as hyperedge attributes in the edge metadata. These attributes
#' can be used to color hyperedges in `plot()` or to identify the source
#' of a citation block in [pairwise_network()]. Columns whose values vary
#' within a hyperedge are not retained.
#'
#' @param data A data frame with one row per relation or membership, a wide
#'   sequence table, a list of character vectors, or a `tna` or `netobject`
#'   model constructed from sequence data.
#' @param from,to Column names identifying the endpoints of pairwise
#'   relations. Both must be specified when supplying an edge list.
#'   Relational data require either `from` and `to` or `node` and
#'   `hyperedge`; otherwise, a `hypergraphs_bad_input` error is raised.
#' @param node,hyperedge Column names identifying nodes and their hyperedge
#'   memberships, respectively. Nodes with the same hyperedge identifier
#'   belong to the same hyperedge. Both arguments must be specified when
#'   supplying membership data.
#' @param time Column name identifying the occurrence time of a contact
#'   hyperedge.
#' @param start,end Column names identifying the beginning and end of an
#'   interval. If `start` is specified without `end`, the data are treated
#'   as contact data.
#' @param weight Optional column name identifying membership weights.
#' @param nodes Optional specification of the node universe, either as a
#'   character vector of node names or as a data frame whose first column
#'   contains the node names. An optional `start` column specifies each
#'   node's entry time on the same time scale as `data`. Nodes that never
#'   belong to a hyperedge are retained as zero-degree nodes in every
#'   snapshot. [hg_growth()] counts each node from its specified entry
#'   time. The node universe must contain all nodes observed in `data`.
#' @param time_unit Time unit for calendar-based data. One of `"auto"`
#'   (the default), `"seconds"`, `"minutes"`, `"hours"`, `"days"` or
#'   `"weeks"`. Numeric times are retained unchanged and expressed in
#'   `"step"` units.
#' @param observation_start,observation_end Optional lower and upper bounds
#'   of the observation window, respectively. Supply numeric values on
#'   the stored time scale or dates for calendar-based hypergraphs.
#'   If either bound is omitted, the corresponding temporal limit of
#'   the data is used.
#' @param separator Optional string used to split values in the `node`
#'   column into separate membership rows before constructing the
#'   hypergraph. This is useful when multiple members are stored in a
#'   single delimited cell, as in the `citationcelex` and `eurovoc` fields
#'   of EUR-Lex data or the reference and keyword fields of Scopus and
#'   Web of Science exports. For example, `separator = ";"` splits
#'   semicolon-delimited values. Leading and trailing whitespace is
#'   removed from each member, and empty values are discarded. Rows
#'   with no remaining members do not contribute a hyperedge.
#' @param sparse Logical. If `TRUE`, the incidence matrix of each snapshot
#'   is stored as a sparse `Matrix`. Defaults to `FALSE`.
#' @return An object of class `net_temporal_hypergraph` containing:
#'
#' - The membership table, with columns `node`, `edge`, `start`, `end`
#'   and `weight`.
#' - The hyperedge metadata, with columns `edge`, `start`, `end` and
#'   any retained hyperedge attributes.
#' - The node universe and node entry times.
#' - The sorted event times.
#' - The temporal `format`, either `"interval"` or `"contact"`.
#' - The `time_unit` and temporal `origin`.
#' - The `observation` bounds.
#'
#' Use [hg_get()] with `what = "memberships"`, `what = "edges"` or
#' `what = "nodes"` to retrieve the corresponding table. `summary()`
#' returns a one-row summary of the hypergraph.
#' @examples
#' seats <- data.frame(
#'   case = c("A", "A", "A", "B", "B", "B"),
#'   arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3"),
#'   constituted = c(1, 1, 1, 2, 2, 2), concluded = c(4, 4, 4, 5, 5, 5),
#'   sector = c("oil", "oil", "oil", "gas", "gas", "gas")
#' )
#' thg <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
#'                            start = "constituted", end = "concluded")
#' thg
#' hg_snapshot(thg, at = 3)
#'
#' # a contact log on a calendar: instants at each date, cumulative on request
#' contact_dates <- as.Date(c("2024-01-01", "2024-01-05", "2024-01-09"))
#' contacts <- data.frame(from = c("a", "b", "c"), to = c("b", "c", "a"),
#'                        date = contact_dates)
#' calls <- hypergraph_temporal(contacts, from = "from", to = "to",
#'                              time = "date")
#' calls
#' hg_snapshot(calls, at = as.Date("2024-01-05"))
#' hg_snapshot(calls, at = as.Date("2024-01-05"), mode = "cumulative")
#' @export
hypergraph_temporal <- function(data, from = NULL, to = NULL, node = NULL,
                                hyperedge = NULL, time = NULL, start = NULL,
                                end = NULL, weight = NULL, nodes = NULL,
                                time_unit = "auto",
                                observation_start = NULL, observation_end = NULL,
                                sparse = FALSE, separator = NULL) {
  if (.thg_is_sequence_input(data, from, to, node, hyperedge, time, start, end)) {
    data <- .thg_sequence_memberships(data)
    node <- "state"
    hyperedge <- "sequence"
    time <- "position"
  }
  if (!is.data.frame(data) || nrow(data) == 0L) {
    .thg_bad_input("`data` must be a non-empty data.frame")
  }
  if (!is.null(separator)) {
    data <- .thg_expand_delimited(data, node %||% to, separator)
  }
  if (!is.logical(sparse) || length(sparse) != 1L || is.na(sparse)) {
    .thg_bad_input("`sparse` must be TRUE or FALSE")
  }
  roles <- .thg_resolve_roles(data, from, to, node, hyperedge, time, start, end,
                              weight)
  from <- roles$from; to <- roles$to; node <- roles$actor; hyperedge <- roles$group
  clock <- roles$clock; end <- roles$end; weight <- roles$weight
  edge_list <- !is.null(from)
  format <- roles$format

  # One row per membership. An edge list is unpivoted to its two ends; the
  # remaining columns ride along as candidate hyperedge attributes, kept in a
  # table of their own so that a column named `node`, `start` or `weight`
  # never replaces the structural column of that name.
  used <- c(from, to, node, hyperedge, clock, end, weight)
  candidates <- setdiff(names(data), used)
  if (edge_list) {
    edge_id <- paste0("e", seq_len(nrow(data)))
    memberships <- data.frame(
      node = c(as.character(data[[from]]), as.character(data[[to]])),
      edge = c(edge_id, edge_id),
      stringsAsFactors = FALSE
    )
    rows <- c(seq_len(nrow(data)), seq_len(nrow(data)))
  } else {
    memberships <- data.frame(
      node = as.character(data[[node]]),
      edge = as.character(data[[hyperedge]]),
      stringsAsFactors = FALSE
    )
    rows <- seq_len(nrow(data))
  }
  if (!is.null(weight) && (!is.numeric(data[[weight]]) || is.factor(data[[weight]]))) {
    .thg_bad_input("membership weights must be numbers (a factor's codes are not weights)")
  }
  if (is.numeric(data[[clock]]) && any(is.nan(data[[clock]]))) {
    .thg_bad_input(sprintf("time column `%s` holds NaN; times must be finite", clock))
  }
  memberships$start <- data[[clock]][rows]
  memberships$end <- if (is.null(end)) rep(NA, length(rows)) else data[[end]][rows]
  memberships$weight <- if (is.null(weight)) rep(1, length(rows)) else
    as.numeric(data[[weight]][rows])
  metadata <- data[rows, candidates, drop = FALSE]

  keep <- !is.na(memberships$node) & nzchar(memberships$node) &
    !is.na(memberships$edge) & nzchar(memberships$edge) &
    !is.na(memberships$start) & !is.na(memberships$weight)
  # an edge list row with a missing end is no relation: both of its
  # memberships go, never a hyperedge of the one end that is known
  if (edge_list) {
    row_complete <- as.logical(tapply(keep, factor(rows, levels = seq_len(nrow(data))), all))
    keep <- row_complete[rows]
  }
  if (!any(keep)) {
    .thg_bad_input("no complete memberships remain after dropping missing rows")
  }
  if (!all(keep)) {
    # an edge list row is two memberships; it is reported as the data's row
    dropped <- unique(rows[!keep])
    warning(warningCondition(sprintf(
      "dropped %d of %d rows with a missing or empty node, hyperedge, time or weight",
      length(dropped), nrow(data)),
      class = "hypergraphs_dropped_rows", call = NULL))
  }
  memberships <- memberships[keep, , drop = FALSE]
  metadata <- metadata[keep, , drop = FALSE]
  rownames(memberships) <- NULL
  rownames(metadata) <- NULL
  if (any(!is.finite(memberships$weight)) || any(memberships$weight < 0)) {
    .thg_bad_input("membership weights must be finite and non-negative")
  }
  # a weight of zero is no membership, as in hypergraph_membership()
  member <- memberships$weight > 0
  if (!any(member)) {
    .thg_bad_input("every membership weight is zero")
  }
  memberships <- memberships[member, , drop = FALSE]
  metadata <- metadata[member, , drop = FALSE]
  rownames(memberships) <- NULL
  rownames(metadata) <- NULL

  # One clock for every time the object holds: hyperedge starts and ends and
  # the node entry times share the origin and the unit.
  observed_nodes <- .ho_sort(unique(memberships$node))
  node_data <- .thg_node_universe(nodes, observed_nodes)
  clock_columns <- list(start = memberships$start)
  if (!is.null(end)) clock_columns$end <- memberships$end
  if (!all(is.na(node_data$start))) clock_columns$node_start <- node_data$start
  parsed <- .thg_parse_clock(clock_columns, time_unit)
  timed <- unlist(parsed[setdiff(names(clock_columns), "unit")], use.names = FALSE)
  if (any(is.infinite(timed))) {
    .thg_bad_input("times must be finite; an infinite time is not on the clock")
  }
  memberships$start <- parsed$start
  memberships$end <- if (is.null(end)) rep(NA_real_, nrow(memberships)) else parsed$end
  node_data$start <- if (is.null(parsed$node_start)) rep(NA_real_, nrow(node_data)) else
    parsed$node_start
  # every membership spell on its own, before any hyperedge envelope can hide
  # a reversed one behind a valid one
  if (any(!is.na(memberships$end) & memberships$end < memberships$start)) {
    .thg_bad_input("every interval must satisfy `end >= start`")
  }

  # Times must not depend on which membership row carried them; attribute
  # columns that vary within a hyperedge are not hyperedge attributes.
  constant_within_edge <- function(values, allow_na = FALSE) {
    by_edge <- split(values, memberships$edge)
    !any(vapply(by_edge, function(x) {
      x <- if (allow_na) x[!is.na(x)] else x
      length(unique(x)) > 1L
    }, logical(1L)))
  }
  # A hyperedge's time is the hull of its memberships. When every membership
  # carries the hyperedge's time (a tribunal, a citation block) the hull is
  # that time and nothing below changes. When memberships carry their own
  # times (a session read as a sequence, a log with one row per attendance)
  # the hyperedge spans its first to its last membership and each membership
  # is present on its own spell only; a contact is present at its instant.
  # An open end (NA) is an end of its own: a membership still active is not
  # one that ended, so open and finite ends within a hyperedge differ.
  membership_times <- !constant_within_edge(memberships$start) ||
    (!is.null(end) && !constant_within_edge(memberships$end))
  if (membership_times && identical(format, "contact")) {
    memberships$end <- memberships$start
    format <- "interval"
  }
  attributes <- Filter(function(column) {
    constant_within_edge(metadata[[column]], allow_na = TRUE)
  }, candidates)

  edge_names <- .ho_sort(unique(memberships$edge))
  first <- match(edge_names, memberships$edge)
  edge_data <- .thg_edge_attributes(metadata[attributes], memberships$edge,
                                    edge_names,
                                    reserved = c("edge", "start", "end"))
  edge_data$start <- memberships$start[first]
  edge_data$end <- memberships$end[first]
  edge_data <- edge_data[, c("edge", "start", "end",
                             setdiff(names(edge_data), c("edge", "start", "end"))),
                         drop = FALSE]
  attributes <- setdiff(names(edge_data), c("edge", "start", "end"))
  if (membership_times) {
    by_edge <- factor(memberships$edge, levels = edge_names)
    edge_data$start <- as.numeric(tapply(memberships$start, by_edge, min))
    edge_data$end <- as.numeric(tapply(memberships$end, by_edge, function(e) {
      if (anyNA(e)) NA_real_ else max(e)
    }))
  }
  if (identical(format, "interval")) {
    bad_interval <- !is.na(edge_data$end) & edge_data$end < edge_data$start
    if (any(bad_interval)) .thg_bad_input("every interval must satisfy `end >= start`")
  }
  memberships <- memberships[, c("node", "edge", "start", "end", "weight"),
                             drop = FALSE]

  times <- .ho_sort(unique(c(edge_data$start, edge_data$end[!is.na(edge_data$end)],
                         memberships$start, memberships$end[!is.na(memberships$end)])))
  span <- range(c(times, node_data$start[!is.na(node_data$start)]))

  x <- structure(
    list(
      memberships = memberships,
      edge_data = edge_data,
      node_data = node_data,
      nodes = node_data$node,
      edges = edge_names,
      times = times,
      format = format,
      time_unit = parsed$unit,
      origin = parsed$origin,
      observation = c(start = span[[1L]], end = span[[2L]]),
      params = list(from = from, to = to, node = node, hyperedge = hyperedge,
                    time = clock, end = end, weight = weight,
                    attributes = attributes, sparse = sparse,
                    membership_times = membership_times,
                    nodes_given = !is.null(nodes),
                    observation_explicit = !is.null(observation_start) ||
                      !is.null(observation_end))
    ),
    class = "net_temporal_hypergraph"
  )
  lower <- .thg_as_time(observation_start, x, "observation_start")
  upper <- .thg_as_time(observation_end, x, "observation_end")
  if (!is.null(lower) && length(lower) != 1L) .thg_bad_input("`observation_start` must be one time")
  if (!is.null(upper) && length(upper) != 1L) .thg_bad_input("`observation_end` must be one time")
  x$observation <- c(start = lower %||% span[[1L]], end = upper %||% span[[2L]])
  if (x$observation[["end"]] < x$observation[["start"]]) {
    .thg_bad_input("`observation_end` is earlier than `observation_start`")
  }
  x
}

# A sequence table is states only: no column is named, none is called like a
# relational or clock column, and every column is categorical. Anything else
# takes the relational route, where a table without declared columns fails with
# the message that names them.
.thg_is_sequence_input <- function(data, from, to, actor, group, time, start, end) {
  named <- !is.null(from) || !is.null(to) || !is.null(actor) || !is.null(group) ||
    !is.null(time) || !is.null(start) || !is.null(end)
  if (named) return(FALSE)
  if (inherits(data, c("tna", "netobject", "cograph_network"))) return(TRUE)
  if (is.matrix(data)) return(!is.numeric(data))
  if (!is.data.frame(data)) return(is.list(data))
  if (ncol(data) == 0L) return(FALSE)
  categorical <- vapply(data, function(column) {
    is.character(column) || is.factor(column) || all(is.na(column))
  }, logical(1L))
  if (!all(categorical)) return(FALSE)
  detected <- function(role) !is.null(.thg_match_column(data, role))
  relational <- (detected("from") && detected("to")) ||
    (detected("actor") && detected("group"))
  !relational && !detected("time") && !detected("start")
}

# One row per state occurrence: the session is the hyperedge, the state the
# member, and the position 1..n its contact time. Sessions are named as
# hypergraph_window() names them, so the two readings of one table agree.
.thg_sequence_memberships <- function(data) {
  if (inherits(data, c("tna", "netobject", "cograph_network"))) {
    data <- .coerce_sequence_input(data)
  }
  trajectories <- .wh_parse_input(data, action = NULL, actor = NULL, time = NULL)
  trajectories <- trajectories[lengths(trajectories) > 0L]
  if (!length(trajectories)) .thg_bad_input("`data` holds no non-empty sequence")
  n <- lengths(trajectories)
  data.frame(
    state = unlist(trajectories, use.names = FALSE),
    sequence = rep(names(trajectories), n),
    position = unlist(lapply(n, seq_len), use.names = FALSE),
    stringsAsFactors = FALSE
  )
}

# Which columns play which role, and therefore the input shape and the clock.
.thg_resolve_roles <- function(data, from, to, actor, group, time, start, end,
                               weight) {
  copresence <- !is.null(actor) || !is.null(group)
  if (copresence && (!is.null(from) || !is.null(to))) {
    .thg_bad_input("name either `from` and `to` or `node` and `hyperedge`, not both")
  }
  if (copresence) {
    actor <- .thg_resolve_column(data, actor, arg = "node")
    group <- .thg_resolve_column(data, group, arg = "hyperedge")
    if (is.null(actor) || is.null(group)) {
      .thg_bad_input("membership data need both `node` and `hyperedge`; name both")
    }
    claimed <- c(actor, group)
  } else {
    from <- .thg_resolve_column(data, from, arg = "from")
    to <- .thg_resolve_column(data, to, arg = "to")
    if (is.null(from) || is.null(to)) {
      .thg_bad_input("name `from` and `to` for an edge list, or `node` and `hyperedge` for membership data: column names are not read")
    }
    claimed <- c(from, to)
  }
  if (!is.null(start) && !is.null(time)) {
    .thg_bad_input("supply only one of `start` and `time`")
  }
  weight <- .thg_resolve_column(data, weight, arg = "weight")
  if (!is.null(time)) {
    clock <- .thg_resolve_column(data, time, arg = "time")
    if (!is.null(end)) .thg_bad_input("`end` belongs to the interval format; name `start` with it, not `time`")
    format <- "contact"
  } else if (!is.null(start)) {
    clock <- .thg_resolve_column(data, start, arg = "start")
    end <- .thg_resolve_column(data, end, arg = "end")
    format <- if (is.null(end)) "contact" else "interval"
  } else {
    if (!is.null(end)) .thg_bad_input("`end` needs a `start` column; name it")
    .thg_bad_input("no clock named: name `time` for a contact log or `start` and `end` for intervals; column names are not read")
  }
  list(from = from, to = to, actor = actor, group = group, clock = clock,
       end = end, weight = weight, format = format)
}

# The node universe as a sorted `node` / `start` table. `start` is NA when the
# caller gave no entry times.
.thg_node_universe <- function(nodes, observed_nodes) {
  if (is.null(nodes)) {
    return(data.frame(node = observed_nodes, start = rep(NA, length(observed_nodes)),
                      stringsAsFactors = FALSE))
  }
  if (is.data.frame(nodes)) {
    if (ncol(nodes) == 0L) .thg_bad_input("a `nodes` data.frame needs a column of node names")
    node <- as.character(nodes[[1L]])
    start <- if ("start" %in% names(nodes)) nodes[["start"]] else rep(NA, length(node))
  } else if (is.atomic(nodes)) {
    node <- as.character(nodes)
    start <- rep(NA, length(node))
  } else {
    .thg_bad_input("`nodes` must be a character vector or a data.frame")
  }
  if (anyNA(node) || any(!nzchar(node)) || anyDuplicated(node)) {
    .thg_bad_input("`nodes` must contain unique, non-missing node names")
  }
  missing_members <- setdiff(observed_nodes, node)
  if (length(missing_members)) {
    .thg_bad_input(sprintf("%d observed node(s) are not in `nodes`",
                           length(missing_members)))
  }
  ord <- .ho_order(node)
  data.frame(node = node[ord], start = start[ord], stringsAsFactors = FALSE)
}

.thg_empty_hypergraph <- function(nodes = character(), sparse = FALSE) {
  # a snapshot without a node universe has no nodes: character(0), not NULL
  nodes <- as.character(nodes %||% character())
  n <- length(nodes)
  incidence <- if (sparse) {
    Matrix::Matrix(0, n, 0L, sparse = TRUE, dimnames = list(nodes, NULL))
  } else {
    matrix(0, n, 0L, dimnames = list(nodes, NULL))
  }
  structure(list(
    hyperedges = list(), incidence = incidence, nodes = nodes,
    n_nodes = n, n_hyperedges = 0L, size_distribution = integer(),
    params = list(source = "hypergraph_membership", member = "member",
                  group = "edge", weight = NULL)
  ), class = "net_hg")
}

# Hyperedges with the same member set combined into one, their number kept
# in `edge_multiplicity`. A hyperedge that has no copy keeps its membership
# weights. The weight of a member in a combined hyperedge is the mean of its
# weights in the copies, so that an unweighted hypergraph stays unweighted
# and the mean times the multiplicity gives back the total. The sum is taken
# first and divided once: a mean of ones is then exactly one.
.thg_collapse_duplicate_edges <- function(hg) {
  members <- .thg_edge_members(hg$incidence)
  signatures <- vapply(members, paste, collapse = "\r", character(1L))
  unique_sig <- unique(signatures)
  copy_of <- match(signatures, unique_sig)
  multiplicity <- tabulate(copy_of, length(unique_sig))
  if (!any(multiplicity > 1L)) {
    hg$edge_multiplicity <- as.integer(multiplicity)
    return(hg)
  }
  first <- match(unique_sig, signatures)
  incidence <- hg$incidence[, first, drop = FALSE]
  repeated <- which(multiplicity > 1L)
  copies <- which(copy_of %in% repeated)
  indicator <- Matrix::sparseMatrix(
    i = seq_along(copies), j = match(copy_of[copies], repeated), x = 1,
    dims = c(length(copies), length(repeated))
  )
  total <- hg$incidence[, copies, drop = FALSE] %*% indicator
  if (.thg_is_sparse(hg)) {
    total <- methods::as(methods::as(total, "CsparseMatrix"), "generalMatrix")
    total@x <- total@x / rep(multiplicity[repeated], diff(total@p))
    incidence[, repeated] <- total
  } else {
    incidence[, repeated] <- as.matrix(total) /
      rep(multiplicity[repeated], each = nrow(incidence))
  }
  keep <- seq_len(hg$n_hyperedges) %in% first
  hg <- .thg_rebuild(hg, incidence, keep)
  hg$edge_multiplicity <- as.integer(multiplicity)
  hg
}

# ---------------------------------------------------------------------------
# The measurement grid (Dynet's `.window_spec`): `start`/`end` bound the
# measured period, `step` is how often to look, `window` how much time each
# look covers (0 = a point; "all" = one window over the whole period), and
# `at` names instants directly. Without `step` and `at`, the grid is the
# event times of the hypergraph.
# ---------------------------------------------------------------------------

.thg_check_temporal <- function(x) {
  if (!inherits(x, "net_temporal_hypergraph")) {
    .thg_bad_input("`x` must come from hypergraph_temporal()")
  }
}

.thg_grid <- function(x, start = NULL, end = NULL, step = NULL, window = NULL,
                      at = NULL) {
  whole <- is.character(window) && length(window) == 1L && !is.na(window) &&
    identical(tolower(window), "all")
  if (!whole && !is.null(window) &&
      (!is.numeric(window) || length(window) != 1L || !is.finite(window) || window < 0)) {
    .thg_bad_input("`window` must be a single non-negative number, or the string \"all\"")
  }
  if (!is.null(step) && (!is.numeric(step) || length(step) != 1L ||
                         !is.finite(step) || step <= 0)) {
    .thg_bad_input("`step` must be a single positive number")
  }
  if (whole && !is.null(step)) {
    .thg_bad_input("`step` has no meaning with `window = \"all\"`, which measures one window")
  }
  if (!is.null(at) && !is.null(step)) {
    .thg_bad_input("supply either `at` (instants) or `step` (a grid), not both")
  }
  obs <- x$observation
  explicit <- isTRUE(x$params$observation_explicit)
  start <- .thg_as_time(start, x, "start")
  end <- .thg_as_time(end, x, "end")
  if (!is.null(start) && length(start) != 1L) .thg_bad_input("`start` must be one time")
  if (!is.null(end) && length(end) != 1L) .thg_bad_input("`end` must be one time")
  if (!is.null(start) && !is.null(end) && end < start) {
    .thg_bad_input(sprintf("`end` (%s) is earlier than `start` (%s)", end, start))
  }
  if (explicit) {
    query_start <- start %||% obs[["start"]]
    query_end <- end %||% obs[["end"]]
    if (query_end < obs[["start"]] || query_start > obs[["end"]]) {
      .thg_bad_input("the requested measurement range does not intersect the observation window",
                     class = "hypergraphs_outside_observation")
    }
    if (!is.null(start)) start <- max(start, obs[["start"]])
    if (!is.null(end)) end <- min(end, obs[["end"]])
  }
  start <- start %||% obs[["start"]]
  end <- end %||% obs[["end"]]

  if (!is.null(at)) {
    times <- .thg_as_time(at, x, "at")
    if (length(times) == 0L) .thg_bad_input("`at` contains no valid times")
    if (explicit && any(times < obs[["start"]] | times > obs[["end"]])) {
      .thg_bad_input("`at` lies outside the observation window",
                     class = "hypergraphs_outside_observation")
    }
    times <- .ho_sort(unique(times))
    window <- if (whole) end - start else as.numeric(window %||% 0)
  } else if (whole) {
    times <- start
    window <- end - start
  } else if (!is.null(step)) {
    times <- .thg_seq(start, end, step)
    window <- as.numeric(window %||% step)
  } else {
    times <- x$times[x$times >= start & x$times <= end]
    if (length(times) == 0L) times <- end
    window <- as.numeric(window %||% 0)
  }
  list(times = times, window = window, closed = whole)
}

# The grid times start, start + step, ... up to `end`, by the arithmetic of
# seq(start, end, by = step). seq() itself returns `start` alone when the
# period is shorter than 100 units of the floating-point resolution at its
# size, which a few microseconds counted from 1970 are, and that left a
# grid of one window.
.thg_seq <- function(start, end, step) {
  n <- (end - start) / step
  if (n < 0) {
    .thg_bad_input(sprintf("`end` (%s) is earlier than `start` (%s)",
                           format(end), format(start)))
  }
  if (n > .Machine$integer.max) {
    .thg_bad_input("`step` is too small for the measured period")
  }
  # the index is multiplied as a double: an integer `step` would overflow.
  # Whole-number times give a whole-number grid, as seq() does.
  grid <- pmin(start + as.numeric(0L:as.integer(n + 1e-10)) * step, end)
  if (is.integer(start) && is.integer(end) && is.integer(step)) {
    as.integer(grid)
  } else {
    grid
  }
}

# Has a spell begun by the end of the window from `t`? A point (window 0) and
# the closed whole-period window include their end; a positive window
# [t, t + window) excludes it. The one boundary rule for hyperedges,
# memberships and node entries alike, so growth counts and snapshots agree.
.thg_begun <- function(start, t, window, closed = FALSE) {
  upper <- t + window
  slack <- .thg_time_slack(upper, start)
  if (window > 0 && !closed) start < upper - slack else start <= upper + slack
}

# How far a recorded time may lie from the time `t` it is compared with and
# still be that time. A grid time is start + k * step in floating point, so
# 3 * 0.1 is not the recorded 0.3: the two differ by rounding error, which
# is a few units of the floating-point resolution at their size (and at the
# size of 1 for times nearer zero, which a grid starting below zero reaches
# only approximately). Whole numbers carry no rounding error and are compared
# exactly, so timestamps counted in milliseconds are never merged with their
# neighbors. A slack proportional to the time alone reached a whole time
# unit at 1e12.
.thg_time_slack <- function(t, recorded) {
  slack <- 4 * .Machine$double.eps * pmax(1, abs(t), abs(recorded))
  whole <- t == round(t) & recorded == round(recorded)
  slack[which(whole)] <- 0
  slack
}

# Logical over the edge metadata: which hyperedges a window from `t`
# measures. A point (window 0) is closed: an interval ending exactly at `t`
# is still active, a contact at `t` is present. A positive window covers
# [t, t + window), closed on the right only for the whole-period window.
# Which spells [start, end] (end NA = open) are in the window [t, t + window)
# -- closed on the right for a point or a closed grid -- or, cumulatively,
# have begun by its end.
.thg_spells_in_window <- function(start, end, t, window, mode, closed = FALSE) {
  begun <- .thg_begun(start, t, window, closed)
  if (identical(mode, "cumulative")) return(begun)
  begun & (is.na(end) | end >= t - .thg_time_slack(t, end))
}

.thg_edges_in_window <- function(x, t, window, mode, closed = FALSE) {
  ed <- x$edge_data
  if (identical(x$format, "contact") && !identical(mode, "cumulative")) {
    return(.thg_begun(ed$start, t, window, closed) &
             ed$start >= t - .thg_time_slack(t, ed$start))
  }
  .thg_spells_in_window(ed$start, ed$end, t, window, mode, closed)
}

# The memberships of the active hyperedges; when memberships carry their own
# times, only those present in the window.
.thg_memberships_in_window <- function(x, t, window, mode, closed = FALSE) {
  keep <- .thg_edges_in_window(x, t, window, mode, closed)
  mem <- x$memberships
  present <- mem$edge %in% x$edge_data$edge[keep]
  if (isTRUE(x$params$membership_times)) {
    present <- present & .thg_spells_in_window(mem$start, mem$end, t, window, mode, closed)
  }
  present
}

# Node universe of a snapshot. Without a universe, the nodes are the members
# of the active hyperedges. With one, every node is kept; when nodes carry
# entry times, only nodes entered by the end of the window plus any active
# member are kept.
.thg_snapshot_nodes <- function(x, t, window, closed, active_members) {
  if (!isTRUE(x$params$nodes_given)) return(NULL)
  node_data <- x$node_data
  if (all(is.na(node_data$start))) return(node_data$node)
  entered <- !is.na(node_data$start) &
    .thg_begun(node_data$start, t, window, closed)
  .ho_sort(union(node_data$node[entered], unique(active_members)))
}

.thg_snapshot_at <- function(x, t, window, mode, multiedges, closed = FALSE) {
  ed <- x$edge_data
  d <- x$memberships[.thg_memberships_in_window(x, t, window, mode, closed), , drop = FALSE]
  # without a weight column a membership is present or absent: a node
  # recorded twice in a hyperedge is in it once, as in hypergraph_membership()
  if (is.null(x$params$weight)) {
    d <- d[!duplicated(d[c("node", "edge")]), , drop = FALSE]
  }
  sparse <- isTRUE(x$params$sparse)
  universe <- .thg_snapshot_nodes(x, t, window, closed, d$node)
  if (nrow(d) == 0L) {
    hg <- .thg_empty_hypergraph(universe, sparse)
  } else {
    hg <- hypergraph_membership(d, node = "node", hyperedge = "edge", weight = "weight",
                           nodes = universe, sparse = sparse)
    hg$edge_data <- ed[match(colnames(hg$incidence), ed$edge), , drop = FALSE]
    rownames(hg$edge_data) <- NULL
  }
  # the data's names for nodes and hyperedges (arbitrator, case), not the
  # internal membership columns, so printed and plotted snapshots use them
  hg$params$node <- x$params$node %||% hg$params$node
  hg$params$hyperedge <- x$params$hyperedge %||% hg$params$hyperedge
  hg$params$temporal_mode <- mode
  hg$params$at <- t
  hg$params$window <- window
  hg$params$format <- x$format
  hg$params$time_unit <- x$time_unit
  hg$params$origin <- x$origin
  if (!multiedges) hg <- .thg_collapse_duplicate_edges(hg)
  hg
}

.thg_check_mode <- function(mode, fn, arg = "mode") {
  choices <- c("active", "cumulative")
  if (identical(mode, choices)) return(choices[[1L]])
  hit <- if (is.character(mode) && length(mode) == 1L && !is.na(mode)) {
    pmatch(mode, choices)
  } else {
    NA_integer_
  }
  if (is.na(hit)) {
    .thg_bad_input(sprintf("`%s` must be \"active\" or \"cumulative\" in %s()",
                           arg, fn))
  }
  choices[[hit]]
}

.thg_check_multiedges <- function(multiedges) {
  if (!is.logical(multiedges) || length(multiedges) != 1L || is.na(multiedges)) {
    .thg_bad_input("`multiedges` must be TRUE or FALSE")
  }
}

#' Extract a snapshot of a temporal hypergraph
#'
#' A snapshot is a static `net_hg` containing the hyperedges selected within
#' a given time window. With `mode = "active"`, interval hyperedges are active
#' throughout their closed intervals, and contact hyperedges are active at
#' their event times.
#'
#' With `mode = "cumulative"`, the snapshot includes all hyperedges that have
#' started by the end of the window, providing a growing view of a contact
#' log. If `at` is not specified, the result is a static aggregate of the
#' entire observed hypergraph.
#'
#' @param x A temporal hypergraph created by [hypergraph_temporal()].
#' @param at A single time value, given as a number on the hypergraph's time
#'   scale or as a date for a calendar hypergraph. The default, `NULL`,
#'   corresponds to the end of the observation period.
#' @param window Width of the time window, expressed in the hypergraph's
#'   time unit. The default, `0`, selects the instant `at`. A positive
#'   width defines the half-open interval `[at, at + window)`.
#'   Use `"all"` to cover the entire observation period.
#' @param mode Character string specifying which hyperedges to include:
#'   `"active"` (default) or `"cumulative"`. See Description.
#' @param multiedges Logical. If `TRUE`, retain distinct hyperedges with
#'   identical member sets, as in a multi-hypergraph. If `FALSE`, combine
#'   them into a single hyperedge, named after the first of them. The
#'   number of hyperedges it replaces is the column `multiplicity` of
#'   `hg_get(snapshot, what = "edges")`. A hyperedge that is combined with
#'   no other keeps its membership weights; in a combined hyperedge the
#'   weight of a member is the mean of its weights in the hyperedges it
#'   replaces, so the snapshot of an unweighted hypergraph is unweighted.
#' @return A static `net_hg` object compatible with all hypergraph
#'   operations in the hypergraphs package. Its `params` component records
#'   `at`, `window`, `temporal_mode`, and the hypergraph's time scale.
#' @examples
#' seats <- data.frame(
#'   case = c("A", "A", "A", "B", "B", "B"),
#'   arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3"),
#'   constituted = c(1, 1, 1, 2, 2, 2), concluded = c(4, 4, 4, 5, 5, 5)
#' )
#' thg <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
#'                            start = "constituted", end = "concluded")
#' hg_snapshot(thg, at = 3)
#' hg_snapshot(thg, mode = "cumulative")
#' @export
hg_snapshot <- function(x, at = NULL, window = 0,
                                mode = c("active", "cumulative"),
                                multiedges = TRUE) {
  .thg_check_temporal(x)
  mode <- .thg_check_mode(mode, "hg_snapshot")
  .thg_check_multiedges(multiedges)
  if (!is.null(at) && length(at) != 1L) {
    .thg_bad_input("`at` must be one time value; use hg_snapshots() for several")
  }
  whole <- is.character(window) && length(window) == 1L && !is.na(window) &&
    identical(tolower(window), "all")
  if (whole && !is.null(at)) {
    .thg_bad_input("`at` has no meaning with `window = \"all\"`, which covers the whole period")
  }
  grid <- .thg_grid(x, window = window,
                    at = if (whole) NULL else at %||% x$observation[["end"]])
  .thg_snapshot_at(x, grid$times, grid$window, mode, multiedges, grid$closed)
}

#' Extract a sequence of snapshots of a temporal hypergraph
#'
#' Extract snapshots at regularly spaced times or at explicitly specified
#' time points. Following Dynet's measurement conventions, `start` and `end`
#' define the measurement period, `step` specifies the spacing between
#' measurements, and `window` determines the duration of each measurement.
#' Alternatively, use `at` to specify measurement times directly.
#'
#' If neither `step` nor `at` is specified, point-in-time snapshots are
#' extracted at each event time of the hypergraph.
#'
#' @inheritParams hg_snapshot
#' @param start,end Start and end of the measurement period, given as
#'   numbers on the hypergraph's time scale or as dates for a calendar
#'   hypergraph. Defaults to the observation period.
#' @param step Interval between consecutive measurements, expressed in the
#'   hypergraph's time unit. The default, `NULL`, selects event times.
#' @param window Width of each measurement window. Defaults to `step` when
#'   specified, partitioning the measurement period into consecutive windows,
#'   and to `0` otherwise, producing point-in-time snapshots. A width
#'   greater than `step` produces overlapping rolling windows. Use `"all"`
#'   to measure the entire period in a single window.
#' @param at A single time value or a vector of time values specifying the
#'   measurement times instead of a measurement grid.
#' @return A named list of `net_hg` objects with class `net_hg_snapshots`.
#'   List elements are named by the start times of their respective windows
#'   on the hypergraph's time scale.
#' @examples
#' seats <- data.frame(
#'   case = rep(c("A", "B", "C"), each = 3),
#'   arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3", "p1", "a4", "a5"),
#'   constituted = rep(c(1, 2, 4), each = 3),
#'   concluded = rep(c(4, 3, 6), each = 3)
#' )
#' thg <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
#'                            start = "constituted", end = "concluded")
#' yearly <- hg_snapshots(thg, step = 2)
#' hg_get(yearly)
#' @export
hg_snapshots <- function(x, start = NULL, end = NULL, step = NULL,
                                 window = NULL, mode = c("active", "cumulative"),
                                 at = NULL, multiedges = TRUE) {
  .thg_check_temporal(x)
  mode <- .thg_check_mode(mode, "hg_snapshots")
  .thg_check_multiedges(multiedges)
  grid <- .thg_grid(x, start, end, step, window, at)
  out <- lapply(grid$times, function(t) {
    .thg_snapshot_at(x, t, grid$window, mode, multiedges, grid$closed)
  })
  names(out) <- make.unique(as.character(grid$times))
  structure(out, class = c("net_hg_snapshots", "list"),
            time_unit = x$time_unit, origin = x$origin, window = grid$window)
}

# One row per snapshot: its time on the clock (and on the calendar when the
# hypergraph has one) and the size of the hypergraph it holds.
.thg_snapshot_table <- function(x) {
  origin <- attr(x, "origin")
  times <- vapply(x, function(s) as.numeric(s$params$at), numeric(1L))
  out <- data.frame(snapshot = names(x), time = unname(times))
  if (inherits(origin, "POSIXt")) {
    out$datetime <- origin + out$time * .thg_unit_seconds(attr(x, "time_unit"))
  }
  out$n_nodes <- vapply(x, function(s) as.integer(s$n_nodes), integer(1L), USE.NAMES = FALSE)
  out$n_hyperedges <- vapply(x, function(s) length(s$hyperedges), integer(1L),
                             USE.NAMES = FALSE)
  out$n_distinct_sets <- vapply(x, function(s) length(.hg_distinct_sets(s)$sets),
                                integer(1L), USE.NAMES = FALSE)
  out
}

#' @param x For `hg_snapshots()`, a temporal hypergraph created by
#'   [hypergraph_temporal()]. For `print()` and `hg_get()`, a
#'   `net_hg_snapshots` object returned by `hg_snapshots()`.
#' @param mode Use `"active"` to include memberships active within each
#'   window or `"cumulative"` to include earlier memberships as well.
#'   See [hg_snapshot()] for details.
#' @param n Number of snapshots to display. Defaults to `10`.
#' @param what Use the default, `NULL`, to retrieve the table of snapshot
#'   sizes, the only table available for this object.
#' @param ... Additional arguments. Ignored by `print()`; must be empty
#'   for `hg_get()`.
#' @return The `print()` method displays the number of snapshots, the
#'   measurement window, and one row for each of the first `n` snapshots.
#'   It returns `x` invisibly.
#' @rdname hg_snapshots
#' @export
print.net_hg_snapshots <- function(x, n = 10L, ...) {
  n <- .ho_check_count(n, "n")
  window <- attr(x, "window")
  .ho_cat(sprintf("Snapshots of a temporal hypergraph: %d (window = %s, in %s)\n",
                  length(x), format(window), attr(x, "time_unit") %||% "steps"))
  shown <- x[seq_len(min(n, length(x)))]
  attributes(shown) <- c(attributes(shown), attributes(x)[c("origin", "time_unit")])
  print(.thg_snapshot_table(shown), row.names = FALSE)
  if (length(x) > n) .ho_cat(sprintf("... %d more snapshots\n", length(x) - n))
  invisible(x)
}

#' @return `hg_get()` returns a base data.frame with one row per snapshot:
#'   `snapshot` (its name in the list), `time` (the window start on the
#'   hypergraph's clock), `datetime` for a calendar hypergraph, `n_nodes`,
#'   `n_hyperedges` and `n_distinct_sets`.
#' @rdname hg_snapshots
#' @export
hg_get.net_hg_snapshots <- function(x, what = NULL, ...) {
  .ho_no_dots(..., .for = "hg_get() on a `net_hg_snapshots`")
  if (!is.null(what)) .thg_bad_input("`what` is not used for a list of snapshots")
  .thg_snapshot_table(x)
}

#' @param x A `net_temporal_hypergraph` object (for `print()`).
#' @param n Number of membership rows to display. Defaults to `10`.
#' @param ... Additional arguments. Ignored.
#' @return The `print()` method returns `x` invisibly. The `summary()`
#'   method returns a one-row `data.frame` with the following columns:
#'   \describe{
#'     \item{`n_nodes`}{Number of nodes.}
#'     \item{`n_hyperedges`}{Number of hyperedges.}
#'     \item{`n_event_times`}{Number of event times.}
#'     \item{`first_time`, `last_time`}{First and last times.}
#'     \item{`n_memberships`}{Number of memberships.}
#'     \item{`mean_edge_size`, `median_edge_size`}{Mean and median numbers
#'       of distinct members per hyperedge.}
#'     \item{`mean_duration`}{Mean duration, or `NA` for a contact log.}
#'     \item{`format`}{Temporal hypergraph format.}
#'     \item{`time_unit`}{Time unit of the hypergraph.}
#'   }
#' @rdname hypergraph_temporal
#' @export
print.net_temporal_hypergraph <- function(x, n = 10L, ...) {
  n <- .ho_check_count(n, "n")
  .ho_cat(sprintf("Temporal hypergraph: %s, %s, %s\n",
                  .ho_n(length(x$nodes), "node"),
                  .ho_n(length(x$edges), "hyperedge"),
                  .ho_n(length(x$times), "event time")))
  .ho_cat(if (isTRUE(x$params$membership_times)) {
        paste0("Format: interval; memberships carry their own times ",
               "(a hyperedge spans its first to its last membership)\n")
      } else if (identical(x$format, "interval")) {
        "Format: interval (a hyperedge is active from its start to its end)\n"
      } else {
        paste0("Format: contact (a hyperedge is an instantaneous event; ",
               "mode = \"cumulative\" keeps every hyperedge once it appears)\n")
      })
  .ho_cat(sprintf("Time: %s; observed from %s to %s%s\n",
                  .thg_clock_label(x$origin, x$time_unit),
                  format(.thg_clock_times(x$observation[["start"]], x$origin, x$time_unit)),
                  format(.thg_clock_times(x$observation[["end"]], x$origin, x$time_unit)),
                  if (isTRUE(x$params$observation_explicit)) " (declared)" else ""))
  shown <- utils::head(.thg_edge_table(x), n)
  # the members take what the other columns leave of the console width
  others <- setdiff(names(shown), "members")
  used <- sum(vapply(others, \(k) max(nchar(c(k, format(shown[[k]])))) + 1L, integer(1L)))
  room <- max(getOption("width", 80L) - used - 2L, 20L)
  long <- nchar(shown$members) > room
  shown$members[long] <- paste0(substr(shown$members[long], 1L, room - 3L), "...")
  shown$members <- format(shown$members, justify = "left")
  names(shown)[names(shown) == "members"] <- format("members", width = max(nchar(shown$members), 7L))
  print(shown, row.names = FALSE)
  rest <- nrow(x$edge_data) - nrow(shown)
  if (rest > 0L) .ho_cat(sprintf("... %d more hyperedge%s\n", rest, if (rest == 1L) "" else "s"))
  invisible(x)
}

#' @param object A `net_temporal_hypergraph` (for `summary`).
#' @rdname hypergraph_temporal
#' @export
summary.net_temporal_hypergraph <- function(object, ...) {
  # an edge's size counts its distinct members: a member recorded twice (a
  # repeated contact, a second spell) is one member
  distinct <- unique(object$memberships[c("edge", "node")])
  memberships_per_edge <- table(distinct$edge)
  duration <- if (all(is.na(object$edge_data$end))) NA_real_ else
    as.numeric(object$edge_data$end - object$edge_data$start)
  data.frame(
    n_nodes = length(object$nodes),
    n_hyperedges = length(object$edges),
    n_event_times = length(object$times),
    first_time = min(object$times),
    last_time = max(object$times),
    n_memberships = nrow(object$memberships),
    mean_edge_size = mean(as.numeric(memberships_per_edge)),
    median_edge_size = stats::median(as.numeric(memberships_per_edge)),
    mean_duration = if (all(is.na(duration))) NA_real_ else
      mean(as.numeric(duration), na.rm = TRUE),
    format = object$format,
    time_unit = object$time_unit,
    row.names = NULL
  )
}

#' Extract tidy tables from a temporal hypergraph
#'
#' @param x A temporal hypergraph created by [hypergraph_temporal()].
#' @param what Character string specifying the table to extract:
#'   \describe{
#'     \item{`"memberships"`}{One row per node membership spell in a
#'       hyperedge, with columns `node`, `edge`, `start`, `end`, and
#'       `weight`. This is the default.}
#'     \item{`"edges"`}{One row per hyperedge, including its temporal
#'       information and attributes (`edge`, `start`, `end`, and any
#'       additional attribute columns).}
#'     \item{`"nodes"`}{One row per node in the node universe, with its
#'       entry time (`node` and `start`).}
#'   }
#'   All times are expressed on the hypergraph's time scale.
#' @param ... Must be empty. Unrecognized arguments raise a
#'   `hypergraphs_bad_input` error.
#' @param top Integer specifying the maximum number of rows to return.
#'   The default, `NULL`, returns all rows.
#' @return A base R `data.frame`.
#' @examples
#' seats <- data.frame(
#'   case = c("A", "A", "A", "B", "B", "B"),
#'   arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3"),
#'   constituted = c(1, 1, 1, 2, 2, 2), concluded = c(4, 4, 4, 5, 5, 5)
#' )
#' thg <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
#'                            start = "constituted", end = "concluded")
#' hg_get(thg)
#' hg_get(thg, what = "edges")
#' @export
hg_get.net_temporal_hypergraph <- function(x, what = c("memberships",
                                                       "edges", "nodes"),
                                           ..., top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_temporal_hypergraph`")
  what <- .ho_match_what(what)
  out <- switch(what, memberships = x$memberships, edges = x$edge_data,
                nodes = x$node_data)
  .ho_top(out, top)
}

#' Plot a temporal hypergraph
#'
#' Plots a snapshot of a temporal hypergraph or displays its history as a
#' storyline.
#'
#' For `type = "hulls"` or `type = "incidence"`, a snapshot is obtained
#' using [hg_snapshot()] and plotted using [plot.net_hg()]. Hyperedge
#' attributes and the original node and hyperedge names are retained.
#' Hyperedges can therefore be colored by an attribute using `color_by`,
#' and the original names are used in the legends.
#'
#' For `type = "storyline"`, each of the `top` nodes with the most
#' hyperedges is represented by a line extending from its first to its
#' last hyperedge. Each column represents a hyperedge, ordered by start
#' time. A gray bar connects the plotted members of each hyperedge.
#' Columns are equally spaced regardless of the elapsed time between
#' hyperedges and are labeled with the hyperedge name and start time.
#'
#' The vertical order of the lines is determined using the barycenter
#' rule. At each column, members of the corresponding hyperedge are
#' moved towards the median of their current row positions. The ordering
#' is refined over repeated sweeps, retaining the arrangement with the
#' fewest line crossings.
#'
#' Each node is represented by a line in an Okabe-Ito color and a
#' corresponding point shape. Eight colors and nine shapes are recycled,
#' providing up to 72 distinct color and shape combinations. The legend
#' lists nodes in decreasing order of their number of hyperedges.
#'
#' @param x A [hypergraph_temporal()] object.
#' @param at Time at which to take the snapshot. Defaults to the end of
#'   the observation period. Not used for storylines.
#' @param mode Snapshot mode passed to [hg_snapshot()]. If neither `at`
#'   nor `mode` is supplied, the cumulative snapshot at the end of the
#'   observation period is plotted, including all observed hyperedges.
#'   If `at` is supplied, the default is `"active"`, which includes only
#'   hyperedges active at that time. Not used for storylines.
#' @param type Plot type. One of `"hulls"` (default) or `"incidence"` for
#'   a snapshot (see [plot.net_hg()]), or `"storyline"` for the temporal
#'   history.
#' @param top For `type = "storyline"`, the number of nodes with the most
#'   hyperedges to display. Defaults to `8`, providing a distinct
#'   Okabe-Ito color for each node. Ties are broken by node name.
#'   Use `NULL` to display all nodes.
#' @param start,end For `type = "storyline"`, the bounds of the period
#'   within which hyperedges must begin to be included in the plot.
#'   Supply dates for a calendar hypergraph or numeric values on the
#'   hypergraph's time scale. `NULL` (default) leaves the corresponding
#'   bound unrestricted.
#' @param ... Additional plotting arguments. For `"hulls"` and
#'   `"incidence"`, arguments are passed to [plot.net_hg()]. For
#'   `"storyline"`, the following storyline options are available.
#'
#'   **Snapshots**
#'   \describe{
#'     \item{`color_by`}{A hyperedge attribute or a vector specifying
#'       hyperedge colors.}
#'     \item{`labels`}{Whether to display node names (`TRUE`, default)
#'       or omit them (`FALSE`), or a named vector of replacement labels
#'       indexed by node name.}
#'     \item{`legend_title`}{Replacement title for the color legend.}
#'     \item{`layout`}{Hull layout, such as `"bipartite"` (default)
#'       or `"circle"`.}
#'   }
#'
#'   **Storylines**
#'   \describe{
#'     \item{`edge_labels`}{Whether to label each column with its
#'       hyperedge name and start time (`TRUE`, default). Use `FALSE`
#'       to omit the labels.}
#'     \item{`point_size`}{Size of the hyperedge membership points
#'       (default `2.5`).}
#'     \item{`spacing`}{With `"even"` (default), neighboring lines are
#'       spaced one row apart. With `"strength"`, neighboring lines
#'       are closer together when their nodes share more hyperedges.
#'       The strongest overlap reduces the spacing to 0.35 rows.
#'       The line order is unchanged.}
#'     \item{`width_by`}{Use equal line widths (`NULL`, default) or
#'       vary line width according to the number of hyperedges to which
#'       each node belongs (`"degree"`). The latter adds a legend.}
#'   }
#' @return A ggplot object.
#' @section Conditions:
#' Raises `hypergraphs_bad_input` if:
#'
#' * The snapshot contains no hyperedges, or, for `type = "hulls"`,
#'   no hyperedges with at least two members.
#' * No hyperedges begin within the period specified by `start` and `end`.
#' * `top` is invalid.
#' * `at`, `mode` or an argument of [plot.net_hg()] is supplied with
#'   `type = "storyline"`.
#' * `top`, `start` or `end` is supplied with a snapshot plot type.
#' * [plot.net_hg()] raises this condition.
#' @examples
#' seats <- data.frame(
#'   case = rep(c("A", "B", "C"), each = 3),
#'   arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3", "p1", "a4", "a5"),
#'   constituted = rep(c(1, 2, 4), each = 3),
#'   concluded = rep(c(4, 3, 6), each = 3)
#' )
#' thg <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
#'                            start = "constituted", end = "concluded")
#' plot(thg, at = 2.5)
#' plot(thg, at = 2.5, type = "incidence", edge_labels = TRUE)
#' plot(thg, type = "storyline")
#' @export
plot.net_temporal_hypergraph <- function(x, at = NULL,
                                         mode = c("active", "cumulative"),
                                         type = c("hulls", "incidence", "storyline"),
                                         top = 8L, start = NULL, end = NULL,
                                         ...) {
  type <- match.arg(type)
  given <- names(match.call())[-1L]
  if (identical(type, "storyline")) {
    snapshot_only <- intersect(given, c("at", "mode"))
    dots <- list(...)
    dot_names <- names(dots) %||% rep("", length(dots))
    refused <- c(paste0("`", snapshot_only, "`"),
                 paste0("`", setdiff(dot_names[nzchar(dot_names)],
                                     c("edge_labels", "point_size", "spacing", "width_by")), "`"),
                 if (any(!nzchar(dot_names))) "unnamed arguments")
    refused <- refused[refused != "``"]
    if (length(refused)) {
      .thg_bad_input(sprintf("%s: not used by `type = \"storyline\"`",
                             paste(refused, collapse = ", ")))
    }
    return(do.call(.thg_plot_storyline,
                   c(list(x, top = top, start = start, end = end), dots)))
  }
  storyline_only <- intersect(given, c("top", "start", "end"))
  if (length(storyline_only)) {
    .thg_bad_input(sprintf("%s applies only to `type = \"storyline\"`",
                           paste0("`", storyline_only, "`", collapse = ", ")))
  }
  if (!any(c("at", "mode") %in% given)) mode <- "cumulative"
  mode <- .thg_check_mode(mode, "plot")
  hg <- hg_snapshot(x, at = at, mode = mode)
  smallest <- if (identical(type, "hulls")) 2L else 1L
  if (hg$n_nodes == 0L || !any(lengths(hg$hyperedges) >= smallest)) {
    .thg_bad_input(paste0(
      "no hyperedge", if (smallest > 1L) " with two or more members", " is ", mode,
      " at the selected time; ",
      "choose another `at`, or `mode = \"cumulative\"` for every hyperedge begun by then"))
  }
  plot(hg, type = type, ...)
}
