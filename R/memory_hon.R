# ---- HON rule extraction core (private) + hg_get() for net_hon ----
#
# hon() wraps the Nestimate HON builder (see memory_wrappers.R).
# hypergraphs keeps a PRIVATE copy of the eager ("hon") rule-extraction core
# because its own inference verbs, hg_bootstrap() and hg_compare(),
# re-run extraction on reweighted counts (.hon_extract_rules_count, which
# Nestimate does not have) and `:::` is not allowed. Every helper below is
# a verbatim copy of Nestimate's same-named internal; identity is asserted
# in local_testing_and_equivalence/test-identity-nestimate-memory.R.
# The one addition is the long-format guard (.hon_guard_long_format()),
# which every sequence-taking verb runs through .ho_sequence_input().

# Separator for encoding tuple keys as strings (non-printable, avoids
# collision with any state label)
.HON_SEP <- "\x01"

# ---------------------------------------------------------------------------
# Encoding / decoding helpers
# ---------------------------------------------------------------------------

#' Encode a character vector (source tuple) into a single string key
#' @param x Character vector representing a source tuple.
#' @return Single string with elements joined by .HON_SEP.
#' @noRd
.hon_encode <- function(x) {
  paste(x, collapse = .HON_SEP)
}

#' Decode a string key back to its character vector tuple
#' @param key Single string created by .hon_encode().
#' @return Character vector.
#' @noRd
.hon_decode <- function(key) {
  strsplit(key, .HON_SEP, fixed = TRUE)[[1L]]
}

#' Return the tuple length for one or more encoded keys
#' @param keys Character vector of encoded keys.
#' @return Integer vector of lengths.
#' @noRd
.hon_key_len <- function(keys) {
  # Count separators + 1
  n_sep <- nchar(keys) - nchar(gsub(.HON_SEP, "", keys, fixed = TRUE))
  as.integer(n_sep + 1L)
}

# ---------------------------------------------------------------------------
# Input parsing
# ---------------------------------------------------------------------------

#' Parse and validate sequence input (private copy of Nestimate's)
#'
#' Converts data.frame or list input into a canonical list of character
#' vectors (one per trajectory). Strips trailing NAs from data.frame rows.
#' Optionally collapses adjacent duplicate states.
#'
#' @param data data.frame or list of character/numeric vectors.
#' @param collapse_repeats Logical. Remove adjacent duplicates.
#' @return List of character vectors.
#' @noRd
# One event per row (long) or one trajectory per row (wide)? Nothing in a
# data.frame's shape distinguishes them, and this parser reads every frame as
# wide. Handed a long table it would treat each ROW as a trajectory and
# silently promote actor ids and timestamps to states -- a two-actor,
# four-turn table became states "1", "2", "3", "4", "A", "B", "C", "s1", "s2"
# and eight trajectories instead of three states and two.
#
# Long-format column names are recognised by role (case-insensitive): a
# frame carrying columns of two or more roles -- a state column, an actor or
# session column, a time or position column -- passed where a wide frame is
# expected, is a long table whose `action`/`actor`/`time` arguments were
# forgotten. Refusing is deliberate -- routing it automatically would guess
# the caller's intent. A wide frame of states never names its columns this
# way (T1, V1, step_1, ...), so it passes. This guard is hypergraphs' addition;
# Nestimate's parser has none.
.HON_LONG_COLUMNS <- list(
  action = c("action", "code", "state", "event", "activity", "verb"),
  actor = c("actor", "user", "user_id", "userid", "student", "student_id",
            "participant", "person", "session", "session_id", "id"),
  time = c("time", "timestamp", "datetime", "date", "order", "position",
           "order_in_session", "seq_order")
)

.hon_guard_long_format <- function(data) {
  if (!is.data.frame(data) || !is.null(.ho_marked_positions(data))) {
    return(invisible(NULL))
  }
  cols <- names(data)
  hits <- lapply(.HON_LONG_COLUMNS, function(aliases) {
    cols[tolower(cols) %in% aliases]
  })
  roles <- names(hits)[lengths(hits) > 0L]
  if (length(roles) < 2L) return(invisible(NULL))
  found <- unlist(hits[roles], use.names = FALSE)
  suggestion <- paste(vapply(roles, function(r) {
    sprintf("%s = \"%s\"", r, hits[[r]][1L])
  }, character(1L)), collapse = ", ")
  stop(errorCondition(
    sprintf(paste0("`data` looks like a long event table (columns %s), but it ",
                   "would be read as wide -- one trajectory per row, so actor ",
                   "ids and times would become states. To use it, pass the ",
                   "long-format arguments, e.g. `%s`."),
            paste(sprintf("`%s`", found), collapse = ", "), suggestion),
    class = c("hypergraphs_long_format", "hypergraphs_bad_input"), call = NULL))
}

.hon_parse_input <- function(data, collapse_repeats = FALSE) {
  .hon_guard_long_format(data)
  if (is.matrix(data) && !is.numeric(data)) {
    data <- as.data.frame(data, stringsAsFactors = FALSE)
  }
  if (is.data.frame(data)) {
    .ho_require("data.frame must have at least one column" = ncol(data) >= 1L)
    .ho_require("data.frame must have at least one row" = nrow(data) >= 1L)
    trajectories <- lapply(seq_len(nrow(data)), function(i) {
      row_vals <- as.character(unlist(data[i, ], use.names = FALSE))
      # Strip trailing NAs
      non_na <- which(!is.na(row_vals))
      if (length(non_na) == 0L) return(character(0L))
      row_vals[seq_len(max(non_na))]
    })
    # Remove empty trajectories
    trajectories <- trajectories[vapply(trajectories, length, integer(1L)) > 0L]
  } else if (is.list(data)) {
    trajectories <- lapply(data, function(x) as.character(x))
  } else {
    stop("'data' must be a data.frame or list of character vectors") # nocov
  }

  if (collapse_repeats) {
    trajectories <- lapply(trajectories, function(traj) {
      if (length(traj) <= 1L) return(traj) # nocov
      keep <- c(TRUE, traj[-1L] != traj[-length(traj)])
      traj[keep]
    })
  }

  # Filter trajectories with < 2 states (no transitions possible)
  trajectories <- trajectories[vapply(trajectories, length, integer(1L)) >= 2L]
  trajectories
}

# ---------------------------------------------------------------------------
# Missing states and reserved labels (hypergraphs' own, not Nestimate's)
# ---------------------------------------------------------------------------
#
# A missing state (NA) is a gap in the observation, not a state: a sequence
# is split at every gap into its contiguous runs of observed states, so no
# transition is counted across or into a gap and no state "NA" is invented
# (a real state spelled "NA" is a string and stays a state). The Nestimate
# estimators the wrappers call read NA as a value or stop on it, so a
# sequence with a gap reaches them as its runs. Trailing NAs of a wide row
# are padding, not gaps. Raw input without a gap is passed on unchanged;
# model input is decoded locally before delegation, including when the
# installed Nestimate still uses numeric type as an encoding heuristic.
#
# Memory nodes are written "a -> b" and tuple keys are joined with control
# characters, so a state whose label contains " -> " or one of those
# characters cannot be told apart from a history; such labels are refused.

#' The contiguous runs of observed states of one sequence
#' @param traj Character vector, possibly with NA.
#' @return List of non-empty character vectors, in sequence order.
#' @noRd
.hon_gap_runs <- function(traj) {
  if (!anyNA(traj)) return(list(traj))
  observed <- !is.na(traj)
  run_id <- cumsum(!observed)
  unname(split(traj[observed], run_id[observed]))
}

#' Repeat collapse within one run (a run holds no NA)
#' @noRd
.hon_collapse_run <- function(run) {
  if (length(run) <= 1L) return(run)
  run[c(TRUE, run[-1L] != run[-length(run)])]
}

#' The sequences of a sequence input as character vectors, NA kept
#'
#' @param data Output of .ho_sequence_input(): a list, a wide data.frame or
#'   matrix, or a model object.
#' @return A list of character vectors (trailing NAs of a wide row
#'   dropped), or `NULL` for a model object that carries no sequences the
#'   package can read (a group, a network without data).
#' @noRd
.hon_sequence_values <- function(data) {
  if (inherits(data, "netobject_group")) return(NULL)
  if (inherits(data, c("netobject", "tna", "cograph_network"))) {
    if (is.null(data$data)) return(NULL)
    data <- .ho_model_sequences(data)
  }
  if (is.matrix(data)) data <- as.data.frame(data, stringsAsFactors = FALSE)
  if (is.data.frame(data)) {
    # one character matrix, column by column (a factor gives its labels),
    # then one sequence per row without its trailing NAs
    if (ncol(data) == 0L) return(rep(list(character(0L)), nrow(data)))
    cells <- matrix(unlist(lapply(data, as.character), use.names = FALSE),
                    nrow = nrow(data))
    return(lapply(seq_len(nrow(cells)), \(i) {
      row <- cells[i, ]
      observed <- which(!is.na(row))
      row[seq_len(if (length(observed)) max(observed) else 0L)]
    }))
  }
  if (is.list(data)) return(lapply(data, as.character))
  NULL
}

#' Refuse state labels that collide with the memory-node notation
#' @param states Character vector of state labels (NA ignored).
#' @noRd
.hon_check_states <- function(states) {
  states <- unique(states[!is.na(states)])
  bad <- states[grepl(" -> ", states, fixed = TRUE) |
                  grepl("[\x01\x02\x03]", states, useBytes = TRUE)]
  if (length(bad)) {
    .ho_input_error(sprintf(paste0(
      "state labels must not contain \" -> \" (the notation of memory ",
      "nodes) or control characters; relabel: %s"),
      paste(sprintf("\"%s\"", utils::head(bad, 5L)), collapse = ", ")))
  }
  invisible(NULL)
}

#' Refuse a sequence source no memory estimator can read
#'
#' A `netobject_group` is a list of models, so an estimator that reads one
#' list of sequences would read the fields of each model as states; a model
#' object without its sequence data has nothing to estimate from. Both are
#' refused here instead of reaching the estimator.
#'
#' @param data Output of .ho_sequence_input().
#' @param groups Logical. Accept a `netobject_group` (the estimator fits one
#'   model per group).
#' @return `NULL`, invisibly; raises `hypergraphs_bad_input`.
#' @noRd
.hon_check_sequence_source <- function(data, groups = FALSE) {
  if (inherits(data, "netobject_group")) {
    if (groups) return(invisible(NULL))
    .ho_bad_input(paste0(
      "`data` is a `netobject_group` (one model per group), but this verb ",
      "fits one model: pass one group's model or the sequences; hon() fits ",
      "one network per group with `group =`"))
  }
  if (inherits(data, c("netobject", "tna", "cograph_network"))) {
    if (is.null(data$data)) {
      .ho_bad_input(paste0(
        "`data` is a model object without its sequence data; build the ",
        "model from the sequences, or pass the sequences"))
    }
    return(invisible(NULL))
  }
  if (!is.data.frame(data) && !is.matrix(data) && !is.list(data)) {
    .ho_bad_input(paste0(
      "`data` must be a data.frame or list of sequences, or a model object ",
      "carrying them"))
  }
  invisible(NULL)
}

#' A single TRUE or FALSE
#' @noRd
.hon_check_flag <- function(x, arg) {
  if (!(is.logical(x) && length(x) == 1L && !is.na(x))) {
    .ho_bad_input(sprintf("`%s` must be TRUE or FALSE", arg))
  }
  x
}

#' One of a set of choices (partial matching, as match.arg())
#' @return The matched choice.
#' @noRd
.hon_check_choice <- function(x, choices, arg) {
  hit <- if (is.character(x) && length(x) == 1L && !is.na(x)) {
    pmatch(x, choices)
  } else {
    NA_integer_
  }
  if (is.na(hit)) {
    .ho_bad_input(sprintf("`%s` must be one of %s; got %s", arg,
                          paste(sprintf("\"%s\"", choices), collapse = ", "),
                          deparse1(x)))
  }
  choices[[hit]]
}

#' A significance level strictly between 0 and 1
#' @noRd
.hon_check_level <- function(x, arg) {
  if (!(is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0 &&
        x < 1)) {
    .ho_bad_input(sprintf("`%s` must be one number strictly between 0 and 1",
                          arg))
  }
  x
}

#' Refuse accessor arguments given for a table they do not apply to
#'
#' @param given Named logical: which arguments the caller supplied.
#' @param what The table asked for.
#' @param cls The class read, for the message.
#' @noRd
.hon_refuse_args <- function(given, what, cls) {
  given <- names(given)[given]
  if (length(given)) {
    .ho_bad_input(sprintf(
      "%s: not an argument for hg_get(what = \"%s\") on a `%s`",
      paste0("`", given, "`", collapse = ", "), what, cls))
  }
  invisible(NULL)
}

#' Refuse `...` arguments outside an allowed set
#'
#' @param dots `list(...)` of the method.
#' @param allowed Names the method passes on.
#' @param .for Description of the call, for the message.
#' @noRd
.hon_allowed_dots <- function(dots, allowed, .for) {
  if (!length(dots)) return(invisible(NULL))
  nm <- names(dots) %||% rep("", length(dots))
  bad <- !nzchar(nm) | !nm %in% allowed
  if (any(bad)) {
    nm[!nzchar(nm)] <- "<unnamed>"
    .ho_bad_input(sprintf("%s: not an argument for %s",
                          paste0("`", nm[bad], "`", collapse = ", "), .for))
  }
  invisible(NULL)
}

#' Sequence input for a Nestimate memory estimator
#'
#' Checks the state labels and splits every sequence with a gap into its
#' runs. Model data are extracted with explicit encoding provenance before
#' delegation; raw input without a gap is returned unchanged.
#'
#' @param data Output of .ho_sequence_input().
#' @param check_labels Logical. Refuse labels with " -> " (for estimators
#'   whose results name paths).
#' @param groups Logical. Pass a `netobject_group` through to an estimator
#'   that fits one model per group (`TRUE`) or refuse it (`FALSE`).
#' @return Raw `data`, a model's sequence frame, or a list of character runs
#'   when a sequence had a gap.
#' @noRd
.hon_estimator_input <- function(data, check_labels = TRUE, groups = FALSE) {
  .hon_check_sequence_source(data, groups = groups)
  if (inherits(data, "netobject_group")) return(data)
  if (inherits(data, c("netobject", "tna", "cograph_network"))) {
    data <- .ho_model_sequences(data)
  }
  sequences <- .hon_sequence_values(data)
  if (is.null(sequences)) return(data)
  if (check_labels) .hon_check_states(unlist(sequences, use.names = FALSE))
  runs <- unlist(lapply(sequences, .hon_gap_runs), recursive = FALSE)
  if (!any(lengths(runs) >= 2L)) {
    .ho_bad_input(paste0("no sequence has two consecutive states, so there ",
                         "is no transition to model"))
  }
  if (!any(vapply(sequences, anyNA, logical(1L)))) return(data)
  runs
}

# ---------------------------------------------------------------------------
# Observation counting
# ---------------------------------------------------------------------------

#' Build observation counts from trajectories
#'
#' For each trajectory and each subsequence length from 2 to (max_order + 1),
#' counts how many times each (source_tuple -> target) transition occurs.
#'
#' @param trajectories List of character vectors.
#' @param max_order Integer. Maximum order to consider.
#' @return Environment mapping encoded source keys to named integer vectors
#'   of target counts.
#' @noRd
.hon_build_observations <- function(trajectories, max_order) {
  count <- new.env(hash = TRUE, parent = emptyenv())

  for (traj in trajectories) {
    n <- length(traj)
    # Subsequence lengths from 2 to min(max_order + 1, n)
    max_len <- min(max_order + 1L, n)
    for (order in seq.int(2L, max_len)) {
      n_subseqs <- n - order + 1L
      for (start in seq_len(n_subseqs)) {
        subseq <- traj[start:(start + order - 1L)]
        target <- subseq[order]
        source_key <- .hon_encode(subseq[-order])
        if (is.null(count[[source_key]])) {
          count[[source_key]] <- integer(0L)
        }
        existing <- count[[source_key]]
        if (is.na(existing[target])) {
          existing[target] <- 1L
        } else {
          existing[target] <- existing[target] + 1L
        }
        count[[source_key]] <- existing
      }
    }
  }

  count
}

# ---------------------------------------------------------------------------
# Distribution building
# ---------------------------------------------------------------------------

#' Build probability distributions from observation counts
#'
#' Zeros out counts below min_freq, then normalizes remaining counts to
#' probabilities.
#'
#' @param count Environment from .hon_build_observations().
#' @param min_freq Integer. Minimum count to keep a transition.
#' @return Environment mapping encoded source keys to named numeric vectors
#'   of probabilities.
#' @noRd
.hon_build_distributions <- function(count, min_freq) {
  distr <- new.env(hash = TRUE, parent = emptyenv())

  for (source_key in ls(count)) {
    counts <- count[[source_key]]
    # Zero out below min_freq - modify count in place so KLDThreshold
    # uses filtered totals (matching pyHON's BuildDistributions behavior)
    counts[counts < min_freq] <- 0L
    count[[source_key]] <- counts
    total <- sum(counts)
    if (total > 0L) {
      # Keep only positive entries
      pos <- counts[counts > 0L]
      distr[[source_key]] <- pos / total
    } else {
      distr[[source_key]] <- numeric(0L)
    }
  }

  distr
}

# ---------------------------------------------------------------------------
# KL-divergence
# ---------------------------------------------------------------------------

#' KL-divergence from distribution a to distribution b
#'
#' Computes sum over targets in a of P(a,t) * log2(P(a,t) / P(b,t)).
#' When P(b,t) = 0 for a target where P(a,t) > 0, contributes Inf.
#'
#' @param a Named numeric vector (probabilities).
#' @param b Named numeric vector (probabilities).
#' @return Numeric scalar.
#' @noRd
.hon_kld <- function(a, b) {
  if (length(a) == 0L) return(0.0)

  divergence <- 0.0
  for (target in names(a)) {
    p_a <- unname(a[target])
    p_b_raw <- b[target]
    p_b <- if (is.na(p_b_raw)) 0.0 else unname(p_b_raw)
    if (p_a > 0.0 && p_b > 0.0) {
      divergence <- divergence + p_a * log2(p_a / p_b)
    } else if (p_a > 0.0 && p_b == 0.0) {
      divergence <- Inf
    }
  }
  divergence
}

#' KL-divergence threshold for deciding whether to extend
#'
#' Threshold = new_order / log2(1 + sum(counts for ext_source)).
#' More data -> lower threshold -> easier to extend.
#' Higher order -> higher threshold -> harder to extend.
#'
#' @param new_order Integer. The proposed new order.
#' @param ext_source_key Encoded source key.
#' @param count Environment of observation counts.
#' @return Numeric scalar.
#' @noRd
.hon_kld_threshold <- function(new_order, ext_source_key, count) {
  total <- sum(count[[ext_source_key]])
  new_order / log2(1.0 + total)
}

# ---------------------------------------------------------------------------
# Source cache (suffix -> extended sources)
# ---------------------------------------------------------------------------

#' Build mapping from suffix tuples to their extended source tuples
#'
#' For each source tuple of length > 1 in the distribution, maps each suffix
#' of that tuple to the full source at the appropriate order.
#'
#' @param distr Environment of distributions.
#' @return Environment mapping encoded suffix keys to environments mapping
#'   order (as character) to character vectors of encoded extended source keys.
#' @noRd
.hon_build_source_cache <- function(distr) {
  cache <- new.env(hash = TRUE, parent = emptyenv())

  for (source_key in ls(distr)) {
    source <- .hon_decode(source_key)
    src_len <- length(source)
    if (src_len > 1L && length(distr[[source_key]]) > 0L) {
      new_order <- src_len
      order_key <- as.character(new_order)
      # For each suffix (starting positions 2, 3, ..., src_len)
      for (start in seq.int(2L, src_len)) {
        curr <- source[start:src_len]
        curr_key <- .hon_encode(curr)
        if (is.null(cache[[curr_key]])) {
          cache[[curr_key]] <- new.env(hash = TRUE, parent = emptyenv())
        }
        order_env <- cache[[curr_key]]
        if (is.null(order_env[[order_key]])) {
          order_env[[order_key]] <- character(0L)
        }
        existing <- order_env[[order_key]]
        # Add if not already present (set behavior)
        if (!(source_key %in% existing)) {
          order_env[[order_key]] <- c(existing, source_key)
        }
      }
    }
  }

  cache
}

#' Get extensions for a source at a given order from the cache
#'
#' @param curr_key Encoded key for the current source.
#' @param new_order Integer order.
#' @param cache Environment from .hon_build_source_cache().
#' @return Character vector of encoded extended source keys, or character(0).
#' @noRd
.hon_get_extensions <- function(curr_key, new_order, cache) {
  if (is.null(cache[[curr_key]])) return(character(0L))
  order_env <- cache[[curr_key]]
  order_key <- as.character(new_order)
  if (is.null(order_env[[order_key]])) return(character(0L))
  order_env[[order_key]]
}

# ---------------------------------------------------------------------------
# Rule generation (recursive)
# ---------------------------------------------------------------------------

#' Add a source and all its prefixes to the rules
#'
#' @param source_key Encoded source key.
#' @param distr Environment of distributions.
#' @param rules Environment to store rules.
#' @noRd
.hon_add_to_rules <- function(source_key, distr, rules) {
  source <- .hon_decode(source_key)
  if (length(source) > 0L) {
    if (is.null(rules[[source_key]])) {
      rules[[source_key]] <- distr[[source_key]]
    }
    if (length(source) > 1L) {
      prev_key <- .hon_encode(source[-length(source)])
      .hon_add_to_rules(prev_key, distr, rules)
    }
  }
}

#' Recursively extend a rule to higher orders if KLD justifies it
#'
#' @param valid_key Encoded key of the currently valid (accepted) source.
#' @param curr_key Encoded key of the current source to try extending from.
#' @param order Current order level.
#' @param max_order Maximum order.
#' @param distr Environment of distributions.
#' @param count Environment of observation counts.
#' @param cache Source extension cache.
#' @param rules Environment to store rules.
#' @noRd
.hon_extend_rule <- function(valid_key, curr_key, order, max_order,
                             distr, count, cache, rules) {
  if (order >= max_order) {
    .hon_add_to_rules(valid_key, distr, rules)
  } else {
    valid_distr <- distr[[valid_key]]
    new_order <- order + 1L
    extended <- .hon_get_extensions(curr_key, new_order, cache)
    if (length(extended) == 0L) {
      .hon_add_to_rules(valid_key, distr, rules)
    } else {
      for (ext_key in extended) {
        ext_distr <- distr[[ext_key]]
        if (length(ext_distr) > 0L &&
            .hon_kld(ext_distr, valid_distr) >
            .hon_kld_threshold(new_order, ext_key, count)) {
          .hon_extend_rule(ext_key, ext_key, new_order, max_order,
                           distr, count, cache, rules)
        } else {
          .hon_extend_rule(valid_key, ext_key, new_order, max_order,
                           distr, count, cache, rules)
        }
      }
    }
  }
}

#' Extract all HON rules from trajectories
#'
#' Main rule extraction pipeline: builds observations, distributions,
#' source cache, and then generates rules via recursive KLD extension.
#'
#' @param trajectories List of character vectors.
#' @param max_order Integer.
#' @param min_freq Integer.
#' @return List with \code{rules} (environment) and \code{count} (environment).
#' @noRd
.hon_extract_rules <- function(trajectories, max_order, min_freq) {
  count <- .hon_build_observations(trajectories, max_order)
  .hon_extract_rules_count(count, max_order, min_freq)
}

#' Extract rules from a precomputed observation-count environment
#'
#' The counts-based core of .hon_extract_rules(), split out so the
#' inference verbs (hg_bootstrap, hg_compare) can re-run extraction on
#' reweighted counts without re-scanning trajectories.
#'
#' @param count Environment from .hon_build_observations() (or an
#'   equivalent weighted aggregation).
#' @param max_order,min_freq As in .hon_extract_rules().
#' @return list(rules, count).
#' @noRd
.hon_extract_rules_count <- function(count, max_order, min_freq) {
  distr <- .hon_build_distributions(count, min_freq)
  cache <- .hon_build_source_cache(distr)
  rules <- new.env(hash = TRUE, parent = emptyenv())

  # Start from each first-order source
  for (source_key in ls(distr)) {
    if (.hon_key_len(source_key) == 1L) {
      .hon_add_to_rules(source_key, distr, rules)
      .hon_extend_rule(source_key, source_key, 1L, max_order,
                       distr, count, cache, rules)
    }
  }

  list(rules = rules, count = count)
}

# ---------------------------------------------------------------------------
# Node naming
# ---------------------------------------------------------------------------

#' Convert a source/target tuple to readable arrow notation
#'
#' Examples:
#'   ("A",)  -> "A"
#'   ("A","B")  -> "A -> B"
#'   ("X","A","B") -> "X -> A -> B"
#'
#' @param seq Character vector (decoded tuple).
#' @return Character string in arrow notation.
#' @noRd
.hon_sequence_to_node <- function(seq) {
  if (length(seq) == 0L) return("")
  paste(seq, collapse = " -> ")
}

# ---------------------------------------------------------------------------
# hg_get() for net_hon
# ---------------------------------------------------------------------------

#' Extract tables from a higher-order network
#'
#' @param x A `net_hon` object created by [hon()].
#' @param what Character string specifying the table to return:
#'   `"rules"` (default) for the extracted rules, `"nodes"` for the nodes
#'   of the higher-order network topology, or `"pathways"` for rules with
#'   contexts of order two or higher. Pathways are returned in decreasing
#'   order of frequency and are expressed as the context states followed
#'   by the next state (e.g. `"a b -> c"`), in the format that
#'   [simplicial()] converts to simplices.
#' @param ... Additional filtering arguments, available only when
#'   `what = "pathways"`.
#'
#'   **Pathway filters**
#'   \describe{
#'     \item{`min_count`}{Minimum rule count. Defaults to `1`.}
#'     \item{`min_prob`}{Minimum rule probability. Defaults to `0`.}
#'     \item{`order`}{A single context order to retain. Use `NULL` to
#'       include all orders.}
#'   }
#' @param order_min Integer or `NULL`. Minimum source context order of the
#'   rules to retain. Use `2` to retain only genuinely higher-order rules.
#'   Specifying this argument for a value of `what` other than `"rules"`
#'   causes a `hypergraphs_bad_input` error.
#' @param sort_by Sorting criterion: `NULL` (default) preserves construction
#'   order, while `"count"` and `"probability"` sort rules in decreasing
#'   order of the corresponding value. Ties are resolved using `from`
#'   and `to` to ensure deterministic ordering. Specifying this argument
#'   for a value of `what` other than `"rules"` causes a
#'   `hypergraphs_bad_input` error.
#' @param top Integer or `NULL`. Maximum number of rows to return.
#'   Applied after filtering and sorting, so it can be combined with
#'   `sort_by` to select the highest-ranked rows. Defaults to `NULL`,
#'   which returns all rows.
#' @return A data frame whose structure depends on `what`:
#'   - `"rules"`: one row per rule edge, with columns `path`, `from`,
#'     `to`, `count`, `probability`, `from_order` and `to_order`.
#'   - `"nodes"`: one row per higher-order node, with columns `id`
#'     and `node`.
#'   - `"pathways"`: one row per higher-order rule, with a single
#'     column `pathway`.
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' net <- hon(seqs, max_order = 2)
#' hg_get(net, order_min = 2)
#' hg_get(net, what = "nodes")
#' hg_get(net, what = "pathways")
#' @export
hg_get.net_hon <- function(x, what = c("rules", "nodes", "pathways"), ...,
                           order_min = NULL, sort_by = NULL,
                           top = NULL) {
  what <- .ho_match_what(what)
  if (what != "rules") {
    .hon_refuse_args(c(order_min = !is.null(order_min),
                       sort_by = !is.null(sort_by)), what, "net_hon")
  }
  if (what == "pathways") {
    .hon_allowed_dots(list(...), c("min_count", "min_prob", "order"),
                      "hg_get(what = \"pathways\") on a `net_hon`")
    return(.ho_top(.ho_pathway_table(Nestimate::pathways(x, ...)), top))
  }
  .ho_no_dots(..., .for = sprintf("hg_get(what = \"%s\") on a `net_hon`", what))
  if (what == "nodes") {
    # the network's node table carries the label twice (label and name)
    out <- data.frame(id = x$nodes$id, node = x$nodes$label,
                      stringsAsFactors = FALSE)
    return(.ho_top(out, top))
  }
  out <- x$ho_edges
  if (!is.null(order_min)) {
    order_min <- .ho_check_count(order_min, "order_min")
    out <- out[out$from_order >= order_min, , drop = FALSE]
  }
  if (!is.null(sort_by)) {
    sort_by <- .hon_check_choice(sort_by, c("count", "probability"),
                                 "sort_by")
    out <- out[.ho_order(-out[[sort_by]], out$from, out$to), , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}
