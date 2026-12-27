# ---- Inference for HON rules: bootstrap CIs + two-sample comparison ------
#
# Both verbs follow the family bootstrap discipline: per-sequence
# observation counts are precomputed ONCE (.hi_seq_counts), and every
# bootstrap / permutation replicate is a weighted aggregation of those
# counts (.hi_count_env) followed by the counts-based rule extraction
# (.hon_extract_rules_count) - trajectories are never re-scanned. All
# randomness is drawn serially up front, so parallel and serial runs give
# identical results under the same seed.
#
# Rule extraction in replicates uses the eager counts-based path
# (method = "hon"); the shipped test suite pins that "hon" and "hon+"
# produce identical networks, so the results apply to hon() output
# of either method.

# ---------------------------------------------------------------------------
# Shared input parsing (wide / list / model objects / long format)
# ---------------------------------------------------------------------------

#' Parse inference input into a list of trajectories, each a list of runs
#'
#' Every input route goes through the package's one sequence-input helper
#' (.ho_sequence_input): long format becomes one trajectory per actor (and
#' session), ordered by time; wide frames, lists and model objects are then
#' parsed by the package input contract (.coerce_sequence_input +
#' .hon_parse_input).
#'
#' A missing state is a gap: each trajectory is split into its contiguous
#' runs of observed states (.hon_gap_runs), repeats are collapsed within a
#' run, and runs without a transition are dropped. A trajectory stays one
#' resampling unit with all its runs, so the bootstrap and the permutations
#' resample the original sequences. Without a gap a trajectory is the one
#' run it always was.
#'
#' @param data Sequence data (wide data.frame, list, tna, netobject, or
#'   long data.frame with `action`).
#' @param action,actor,time,session,time_threshold,timezone Long-format
#'   arguments or NULL.
#' @param collapse_repeats Logical, as in hon().
#' @return List of trajectories (length >= 1); each is a list of character
#'   runs with at least one transition.
#' @noRd
.hi_parse <- function(data, action = NULL, actor = NULL, time = NULL,
                      session = NULL, time_threshold = 900,
                      timezone = "UTC", collapse_repeats = FALSE) {
  data <- .ho_sequence_input(data, action = action, actor = actor,
                             time = time, session = session,
                             time_threshold = time_threshold,
                             timezone = timezone)
  .hon_check_sequence_source(data)
  data <- .ho_model_sequences(data)
  trajectories <- .hon_parse_input(data, collapse_repeats = FALSE)
  .hon_check_states(unlist(trajectories, use.names = FALSE))
  trajectories <- lapply(trajectories, \(traj) {
    runs <- .hon_gap_runs(traj)
    if (isTRUE(collapse_repeats)) runs <- lapply(runs, .hon_collapse_run)
    runs[lengths(runs) >= 2L]
  })
  trajectories <- trajectories[lengths(trajectories) > 0L]
  if (length(trajectories) == 0L) {
    .ho_bad_input(paste0("no sequence has two consecutive states, so ",
                         "there is no transition to model"))
  }
  trajectories
}

# ---------------------------------------------------------------------------
# Per-sequence counts and weighted aggregation
# ---------------------------------------------------------------------------

#' Precompute per-sequence observation counts as a tidy triplet table
#'
#' @param trajectories List of character trajectories (runs without NA).
#' @param max_order Integer.
#' @param unit Integer, one per trajectory: the resampling unit (original
#'   sequence) it belongs to, 1..n. The counts of a unit are those of all
#'   its runs. Default: every trajectory is its own unit.
#' @return data.frame: seq (integer unit), source_key (encoded context),
#'   target (state), n (integer count).
#' @noRd
.hi_seq_counts <- function(trajectories, max_order,
                           unit = seq_along(trajectories)) {
  members <- split(seq_along(trajectories), unit)
  per <- lapply(seq_along(members), function(i) {
    env <- .hon_build_observations(trajectories[members[[i]]], max_order)
    keys <- ls(env)
    if (length(keys) == 0L) return(NULL)
    counts <- lapply(keys, function(k) env[[k]])
    lens <- vapply(counts, length, integer(1L))
    data.frame(
      seq        = rep(as.integer(names(members)[i]), sum(lens)),
      source_key = rep(keys, lens),
      target     = unlist(lapply(counts, names), use.names = FALSE),
      n          = unlist(counts, use.names = FALSE),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, per)
}

#' Aggregate per-sequence counts under sequence weights into a count env
#'
#' Equivalent to .hon_build_observations() on the weighted multiset of
#' trajectories (counts are additive), without re-scanning them. Returns a
#' fresh environment on every call because .hon_build_distributions()
#' mutates it in place.
#'
#' @param sc Triplet data.frame from .hi_seq_counts().
#' @param w Integer weights, one per sequence (0 = not drawn).
#' @return Environment: source_key -> named integer vector of counts.
#' @noRd
.hi_count_env <- function(sc, w) {
  wk <- w[sc$seq]
  keep <- wk > 0L
  if (!any(keep)) {
    return(new.env(hash = TRUE, parent = emptyenv()))
  }
  n2 <- sc$n[keep] * wk[keep]
  pair <- paste(sc$source_key[keep], sc$target[keep], sep = "\x03")
  agg <- rowsum(n2, pair, reorder = FALSE)
  parts <- strsplit(rownames(agg), "\x03", fixed = TRUE)
  src <- vapply(parts, `[[`, character(1L), 1L)
  tgt <- vapply(parts, `[[`, character(1L), 2L)
  vals <- as.integer(agg[, 1L])
  lst <- lapply(split(seq_along(src), src), function(idx) {
    stats::setNames(vals[idx], tgt[idx])
  })
  list2env(lst, hash = TRUE, parent = emptyenv())
}

#' Tidy rule table from an extraction result
#'
#' @param extraction list(rules, count) from .hon_extract_rules_count().
#' @return data.frame, one row per rule edge: from, to, order, count,
#'   probability - ordered by (order, from, to).
#' @noRd
.hi_rule_table <- function(extraction) {
  rules <- extraction$rules
  count <- extraction$count
  keys <- ls(rules)
  rows <- lapply(keys, function(k) {
    p <- rules[[k]]
    p <- p[p > 0]
    if (length(p) == 0L) return(NULL)
    data.frame(
      source_key = k,
      from   = .hon_sequence_to_node(.hon_decode(k)),
      to     = names(p),
      order  = .hon_key_len(k),
      count  = as.integer(count[[k]][names(p)]),
      probability = as.numeric(p),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    # no rule survived min_freq: the same columns, no rows
    out <- data.frame(source_key = character(0L), from = character(0L),
                      to = character(0L), order = integer(0L),
                      count = integer(0L), probability = numeric(0L),
                      stringsAsFactors = FALSE)
  }
  out <- out[.ho_order(out$order, out$from, out$to), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Refuse inference when the observed fit has no rule
#' @param rules Rule table from .hi_rule_table().
#' @param min_freq The min_freq used.
#' @noRd
.hi_require_rules <- function(rules, min_freq) {
  if (nrow(rules) > 0L) return(invisible(NULL))
  stop(errorCondition(sprintf(paste0(
    "no transition is observed at least `min_freq` = %d times, so there is ",
    "no rule to infer; lower `min_freq`"), as.integer(min_freq)),
    class = c("hypergraphs_empty_result", "hypergraphs_bad_input"),
    call = NULL))
}

#' Conditional probabilities of fixed (context, target) pairs under a
#' distribution environment
#'
#' @param distr Environment from .hon_build_distributions().
#' @param source_key,target Parallel character vectors.
#' @return Numeric vector: probability; 0 when the context is observed but
#'   the target is not retained; NA when the context is unobserved.
#' @noRd
.hi_lookup_prob <- function(distr, source_key, target) {
  vapply(seq_along(source_key), function(i) {
    p <- distr[[source_key[i]]]
    if (is.null(p)) return(NA_real_)
    out <- p[target[i]]
    if (is.na(out)) 0 else as.numeric(out)
  }, numeric(1L))
}

# ---------------------------------------------------------------------------
# hg_bootstrap
# ---------------------------------------------------------------------------

#' Bootstrap inference for higher-order network rules
#'
#' Perform a nonparametric bootstrap of the rules in a higher-order
#' network (see [hon()]) by resampling sequences with replacement.
#' For each rule edge in the observed network, the bootstrap provides a
#' percentile confidence interval for its conditional probability and
#' a measure of rule support.
#'
#' Support is the proportion of bootstrap replicates in which the
#' corresponding context is extracted as a rule. For a higher-order
#' context, support close to one indicates that its elevation to a
#' higher order is stable under resampling rather than specific to the
#' observed sample. A first-order context is extracted as a rule in
#' every replicate in which it is observed. Its support is therefore
#' less than one only if some replicates contain no sequence reaching
#' that context. These replicates are also excluded from `n_boot_used`.
#'
#' Sequences are the sampling units. When `session` is specified,
#' individual sessions are resampled separately, even if they belong
#' to the same actor. The confidence intervals then assume independence
#' between sessions.
#'
#' Observation counts are computed once for each sequence. Each bootstrap
#' replicate is obtained by aggregating these counts according to the
#' resampling weights and extracting rules directly from the resulting
#' counts, without scanning the original data again. All random draws
#' are generated before parallel processing begins, so serial and
#' parallel execution give identical results for the same random seed.
#'
#' @param data Sequence data in any of the forms described in
#'   [sequence-input]: a long-format event table (with `action`), a
#'   wide-format data frame with one sequence per row, a list of vectors,
#'   or a model object containing its sequences. If `data` is a grouped
#'   model fitted by [hon()] using `group`, each group is resampled
#'   separately using its own model settings. The result is a
#'   `hypergraphs_bootstrap_group` object containing one bootstrap result
#'   per group. Its `summary()` and [hg_get()] methods combine the
#'   results into a single table with a `group` column. The estimation
#'   and long-format input settings are inherited from the grouped model;
#'   supplying any of these arguments raises a `hypergraphs_bad_input`
#'   error.
#' @param n_boot Integer greater than or equal to two. Number of
#'   bootstrap replicates. Defaults to `500`.
#' @param level Numeric value strictly between zero and one. Confidence
#'   level for the percentile confidence intervals. Defaults to `0.95`.
#' @inheritParams hon
#' @seealso [sequence-input] for event tables and session boundaries.
#' @param parallel Logical. If `TRUE`, process bootstrap replicates
#'   using `parallel::mclapply()` (not available on Windows).
#'   Results are identical to those obtained by serial execution
#'   with the same random seed.
#' @param n_cores Integer. Number of cores to use when `parallel = TRUE`.
#' @param seed Optional integer random seed. The caller's random-number
#'   stream is restored on exit.
#'
#' @return An object of class `hypergraphs_bootstrap`, with `print()`,
#'   `summary()` and `plot()` methods. Its [hg_get()] method returns
#'   an inference table with one row per rule edge in the observed
#'   network and columns `from`, `to`, `order`, `count`, `probability`,
#'   `ci_lower`, `ci_upper`, `support` and `n_boot_used`. Use
#'   `min_support` to filter rule edges by bootstrap support and
#'   `order_min` to restrict the results to higher-order rules.
#'   For grouped models, an object of class
#'   `hypergraphs_bootstrap_group` is returned, as described under
#'   `data`.
#'
#' @examples
#' hg_seqs <- list(
#'   c("a", "b", "c", "a", "b", "c"),
#'   c("x", "b", "d", "x", "b", "d"),
#'   c("a", "b", "c", "a", "b", "c"),
#'   c("x", "b", "d", "x", "b", "d")
#' )
#' bs <- hg_bootstrap(hg_seqs, n_boot = 50, max_order = 2, seed = 1)
#' bs
#' hg_get(bs, sort_by = "support", top = 6)
#'
#' @seealso [hon()], [hg_compare()], [markov_order()]
#'
#' @export
hg_bootstrap <- function(data, n_boot = 500L, level = 0.95,
                         max_order = 5L, min_freq = 1L,
                         collapse_repeats = FALSE,
                         action = NULL, actor = NULL, time = NULL,
                         parallel = FALSE, n_cores = 2L, seed = NULL,
                         session = NULL, time_threshold = 900,
                         timezone = "UTC") {
  if (inherits(data, "hypergraphs_memory_group")) {
    # a group model: resample each group separately, with its settings; an
    # estimation argument given here would be silently overridden by the
    # model's, so it is refused instead
    model_args <- c("max_order", "min_freq", "collapse_repeats", "action",
                    "actor", "time", "session", "time_threshold", "timezone")
    given <- intersect(names(match.call())[-1L], model_args)
    if (length(given)) {
      .ho_bad_input(sprintf(paste0(
        "a group model is resampled with its own estimation settings; ",
        "drop %s (set them in hon(..., group =) instead)"),
        paste0("`", given, "`", collapse = ", ")))
    }
    parts <- attr(data, "data")
    args <- attr(data, "args")
    fits <- lapply(parts, \(d) hg_bootstrap(
      d, n_boot = n_boot, level = level, max_order = args$max_order,
      min_freq = args$min_freq, collapse_repeats = args$collapse_repeats,
      action = args$action, actor = args$actor, time = args$time,
      parallel = parallel, n_cores = n_cores, seed = seed,
      session = args$session, time_threshold = args$time_threshold,
      timezone = args$timezone))
    return(structure(fits, class = c("hypergraphs_bootstrap_group", "list")))
  }
  .ho_require(
    "`level` must be a single number in (0, 1)" =
      is.numeric(level) && length(level) == 1L && is.finite(level) &&
      level > 0 && level < 1
  )
  n_boot <- .ho_check_count(n_boot, "n_boot", min = 2)
  max_order <- .ho_check_count(max_order, "max_order")
  min_freq <- .ho_check_count(min_freq, "min_freq")
  if (!is.null(seed)) {
    seed <- .ho_check_count(seed, "seed", min = -.Machine$integer.max)
  }

  trajectories <- .hi_parse(data, action = action, actor = actor,
                            time = time, session = session,
                            time_threshold = time_threshold,
                            timezone = timezone,
                            collapse_repeats = collapse_repeats)
  n_seq <- length(trajectories)
  if (n_seq < 2L) {
    .ho_bad_input("Bootstrap over sequences needs at least 2 sequences.")
  }

  sc <- .hi_seq_counts(unlist(trajectories, recursive = FALSE), max_order,
                       unit = rep(seq_len(n_seq), lengths(trajectories)))

  # Observed fit from the same counts functional the replicates use
  observed <- .hi_rule_table(
    .hon_extract_rules_count(.hi_count_env(sc, rep(1L, n_seq)),
                             max_order, min_freq))
  .hi_require_rules(observed, min_freq)

  # All randomness up front (serial), so parallel == serial under a seed
  if (!is.null(seed)) .ho_local_seed(seed)
  draws <- matrix(sample.int(n_seq, n_seq * n_boot, replace = TRUE),
                  nrow = n_seq, ncol = n_boot)

  one_rep <- function(b) {
    w <- tabulate(draws[, b], nbins = n_seq)
    env <- .hi_count_env(sc, w)
    extraction <- .hon_extract_rules_count(env, max_order, min_freq)
    # distributions were built inside extraction; rebuild lookup from the
    # rules env for extracted contexts and the distr env for probabilities
    distr <- .hon_build_distributions(env, min_freq)
    list(
      prob = .hi_lookup_prob(distr, observed$source_key, observed$to),
      is_rule = observed$source_key %in% ls(extraction$rules)
    )
  }
  reps <- .ho_apply(seq_len(n_boot), one_rep, parallel = parallel,
                    n_cores = n_cores)

  prob_mat <- do.call(cbind, lapply(reps, `[[`, "prob"))
  rule_mat <- do.call(cbind, lapply(reps, `[[`, "is_rule"))

  alpha <- 1 - level
  ci <- apply(prob_mat, 1L, stats::quantile,
              probs = c(alpha / 2, 1 - alpha / 2), na.rm = TRUE)
  n_used <- rowSums(!is.na(prob_mat))

  edges <- data.frame(
    from        = observed$from,
    to          = observed$to,
    order       = observed$order,
    count       = observed$count,
    probability = observed$probability,
    ci_lower    = as.numeric(ci[1L, ]),
    ci_upper    = as.numeric(ci[2L, ]),
    support     = rowMeans(rule_mat),
    n_boot_used = as.integer(n_used),
    stringsAsFactors = FALSE
  )

  structure(
    list(
      edges = edges,
      n_boot = n_boot,
      level = level,
      max_order = max_order,
      min_freq = min_freq,
      n_trajectories = n_seq,
      seed = seed
    ),
    class = "hypergraphs_bootstrap"
  )
}

# ---------------------------------------------------------------------------
# hg_compare
# ---------------------------------------------------------------------------

# Two-cohort engine behind hg_compare(): x and y are the two groups'
# sequence data in any input form; see hg_compare() for the method.
.hg_compare_pair <- function(x, y, n_perm = 1000L, alpha = 0.05,
                       max_order = 5L, min_freq = 1L,
                       collapse_repeats = FALSE,
                       action = NULL, actor = NULL, time = NULL,
                       names = c("x", "y"),
                       parallel = FALSE, n_cores = 2L, seed = NULL,
                       session = NULL, time_threshold = 900,
                       timezone = "UTC") {
  .ho_require(
    "`alpha` must be a single number in (0, 1)" =
      is.numeric(alpha) && length(alpha) == 1L && is.finite(alpha) &&
      alpha > 0 && alpha < 1,
    "`names` must be two distinct cohort labels" =
      is.character(names) && length(names) == 2L && !anyNA(names) &&
      names[1L] != names[2L]
  )
  n_perm <- .ho_check_count(n_perm, "n_perm", min = 2)
  max_order <- .ho_check_count(max_order, "max_order")
  min_freq <- .ho_check_count(min_freq, "min_freq")
  if (!is.null(seed)) {
    seed <- .ho_check_count(seed, "seed", min = -.Machine$integer.max)
  }

  tr_x <- .hi_parse(x, action = action, actor = actor, time = time,
                    session = session, time_threshold = time_threshold,
                    timezone = timezone, collapse_repeats = collapse_repeats)
  tr_y <- .hi_parse(y, action = action, actor = actor, time = time,
                    session = session, time_threshold = time_threshold,
                    timezone = timezone, collapse_repeats = collapse_repeats)
  n_x <- length(tr_x)
  n_y <- length(tr_y)
  if (n_x < 2L || n_y < 2L) {
    .ho_bad_input("Each cohort needs at least 2 sequences.")
  }

  trajectories <- c(tr_x, tr_y)
  n_seq <- n_x + n_y
  is_x_obs <- c(rep(TRUE, n_x), rep(FALSE, n_y))

  sc <- .hi_seq_counts(unlist(trajectories, recursive = FALSE), max_order,
                       unit = rep(seq_len(n_seq), lengths(trajectories)))

  # Pooled rule set defines the edges under test
  pooled <- .hi_rule_table(
    .hon_extract_rules_count(.hi_count_env(sc, rep(1L, n_seq)),
                             max_order, min_freq))
  .hi_require_rules(pooled, min_freq)

  probs_for <- function(is_x) {
    distr_x <- .hon_build_distributions(
      .hi_count_env(sc, as.integer(is_x)), min_freq)
    distr_y <- .hon_build_distributions(
      .hi_count_env(sc, as.integer(!is_x)), min_freq)
    cbind(.hi_lookup_prob(distr_x, pooled$source_key, pooled$to),
          .hi_lookup_prob(distr_y, pooled$source_key, pooled$to))
  }

  obs_probs <- probs_for(is_x_obs)
  obs_diff <- obs_probs[, 1L] - obs_probs[, 2L]
  # The global statistic is the pooled-count-weighted mean |diff| over the
  # comparable rules: those whose context both groups observe. A rule one
  # group never reaches has no difference, and counting it as zero would
  # pull the statistic towards "no difference". The comparable set is fixed
  # by the observed groups; in a permutation, a comparable rule whose
  # context one permuted group lacks is left out of that permutation's mean
  # (the weights are renormalised over the rules evaluated).
  comparable <- !is.na(obs_diff)
  global_of <- function(diff) {
    defined <- comparable & !is.na(diff)
    if (!any(defined)) return(NA_real_)
    w <- pooled$count[defined] / sum(pooled$count[defined])
    sum(w * abs(diff[defined]))
  }
  obs_global <- global_of(obs_diff)
  if (!any(comparable)) {
    warning(warningCondition(paste0(
      "no rule context is observed in both groups, so the groups share ",
      "nothing to compare; the global statistic and its p-value are NA"),
      class = "hypergraphs_undefined_statistic", call = NULL))
  }

  count_x_env <- .hi_count_env(sc, as.integer(is_x_obs))
  count_y_env <- .hi_count_env(sc, as.integer(!is_x_obs))
  count_of <- function(env) {
    vapply(seq_len(nrow(pooled)), function(i) {
      counts <- env[[pooled$source_key[i]]]
      if (is.null(counts)) return(0L)  # context absent from this cohort
      v <- counts[pooled$to[i]]
      if (is.na(v)) 0L else as.integer(v)
    }, integer(1L))
  }

  # All permutations drawn up front (serial), so parallel == serial
  if (!is.null(seed)) .ho_local_seed(seed)
  perms <- replicate(n_perm, sample(is_x_obs))

  one_perm <- function(p) {
    pp <- probs_for(perms[, p])
    list(diff = abs(pp[, 1L] - pp[, 2L]),
         global = global_of(pp[, 1L] - pp[, 2L]))
  }
  reps <- .ho_apply(seq_len(n_perm), one_perm, parallel = parallel,
                    n_cores = n_cores)

  diff_mat <- do.call(cbind, lapply(reps, `[[`, "diff"))
  global_null <- vapply(reps, `[[`, numeric(1L), "global")

  n_valid <- rowSums(!is.na(diff_mat))
  exceed <- rowSums(diff_mat >= abs(obs_diff) - 1e-12, na.rm = TRUE)
  p_edge <- ifelse(is.na(obs_diff), NA_real_,
                   (exceed + 1) / (n_valid + 1))
  p_adj <- stats::p.adjust(p_edge, method = "BH")
  global_used <- sum(!is.na(global_null))
  p_global <- if (is.na(obs_global)) {
    NA_real_
  } else {
    (sum(global_null >= obs_global - 1e-12, na.rm = TRUE) + 1) /
      (global_used + 1)
  }

  edges <- data.frame(
    from  = pooled$from,
    to    = pooled$to,
    order = pooled$order,
    count = pooled$count,
    stringsAsFactors = FALSE
  )
  edges[[paste0("count_", names[1L])]] <- count_of(count_x_env)
  edges[[paste0("count_", names[2L])]] <- count_of(count_y_env)
  edges[[paste0("probability_", names[1L])]] <- obs_probs[, 1L]
  edges[[paste0("probability_", names[2L])]] <- obs_probs[, 2L]
  edges$diff <- obs_diff
  edges$p_value <- p_edge
  edges$p_adj <- p_adj
  edges$significant <- !is.na(p_adj) & p_adj < alpha
  edges$n_perm_used <- as.integer(n_valid)

  structure(
    list(
      edges = edges,
      global = list(statistic = obs_global, p_value = p_global,
                    n_comparable = sum(comparable),
                    n_rules = nrow(pooled),
                    n_perm_used = as.integer(global_used)),
      names = names,
      n_perm = n_perm,
      alpha = alpha,
      max_order = max_order,
      min_freq = min_freq,
      n_trajectories = stats::setNames(c(n_x, n_y), names),
      seed = seed
    ),
    class = "hypergraphs_comparison"
  )
}

# ---------------------------------------------------------------------------
# S3 methods: hypergraphs_bootstrap
# ---------------------------------------------------------------------------

#' Extract a higher-order network bootstrap inference table
#'
#' @param x A `hypergraphs_bootstrap` object returned by [hg_bootstrap()].
#' @param what Character string specifying the table to return.
#'   The only supported value is `"edges"`, which returns one row per
#'   rule edge.
#' @param ... Must be empty. Supplying an unsupported argument raises
#'   a `hypergraphs_bad_input` error.
#' @param min_support Numeric value between zero and one (inclusive)
#'   or `NULL`. Retain only rule edges whose bootstrap support is
#'   greater than or equal to this value. Use `NULL` to disable
#'   filtering by support.
#' @param order_min Integer or `NULL`. Retain only rule edges whose
#'   order is greater than or equal to this value. For example, use
#'   `2` to exclude first-order rules. Use `NULL` to disable
#'   filtering by order.
#' @param sort_by Character string or `NULL`. One of `"count"`,
#'   `"probability"` or `"support"` to sort in decreasing order of
#'   the specified column. Ties are resolved by `from` and `to` to
#'   ensure a deterministic row order. The default, `NULL`, sorts
#'   by `order`, `from` and `to`.
#' @return A data frame with one row per selected rule edge and columns
#'   `from`, `to`, `order`, `count`, `probability`, `ci_lower`,
#'   `ci_upper`, `support` and `n_boot_used`.
#' @param top Integer or `NULL`. Maximum number of rows to return after
#'   filtering and sorting. The default, `NULL`, returns all rows.
#' @examples
#' seqs <- list(
#'   c("a", "b", "c", "a", "b", "c"),
#'   c("x", "b", "d", "x", "b", "d"),
#'   c("a", "b", "c", "a", "b", "c"),
#'   c("x", "b", "d", "x", "b", "d")
#' )
#' bs <- hg_bootstrap(seqs, n_boot = 50, max_order = 2, seed = 1)
#' hg_get(bs, sort_by = "support", top = 6)
#' @export
hg_get.hypergraphs_bootstrap <- function(x, what = "edges", ...,
                                min_support = NULL,
                                order_min = NULL,
                                sort_by = NULL, top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `hypergraphs_bootstrap`")
  .ho_match_what(what, "edges")
  out <- x$edges
  if (!is.null(min_support)) {
    min_support <- .ho_check_number(min_support, "min_support", 0, 1)
    out <- out[out$support >= min_support, , drop = FALSE]
  }
  if (!is.null(order_min)) {
    order_min <- .ho_check_count(order_min, "order_min")
    out <- out[out$order >= order_min, , drop = FALSE]
  }
  if (!is.null(sort_by)) {
    sort_by <- match.arg(sort_by, c("count", "probability", "support"))
    out <- out[.ho_order(-out[[sort_by]], out$from, out$to), , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}

#' Print a higher-order network bootstrap result
#'
#' @param x A `hypergraphs_bootstrap` object.
#' @param n Number of rows of the default table to print.
#'   Defaults to `10`.
#' @param ... Additional arguments. Ignored.
#' @return The input object `x`, invisibly.
#' @examples
#' seqs <- list(
#'   c("a", "b", "c", "a", "b", "c"),
#'   c("x", "b", "d", "x", "b", "d"),
#'   c("a", "b", "c", "a", "b", "c"),
#'   c("x", "b", "d", "x", "b", "d")
#' )
#' bs <- hg_bootstrap(seqs, n_boot = 50, max_order = 2, seed = 1)
#' print(bs, n = 5)
#' @export
print.hypergraphs_bootstrap <- function(x, n = 10L, ...) {
  e <- x$edges
  ho <- e[e$order > 1L, , drop = FALSE]
  .ho_cat(sprintf("Memory-network bootstrap: %s (%d higher-order) from %s\n",
                  .ho_n(nrow(e), "rule edge"), nrow(ho),
                  .ho_n(x$n_trajectories, "sequence")))
  .ho_cat(sprintf("  %s, %.0f%% percentile CIs\n",
                  .ho_n(x$n_boot, "replicate"), 100 * x$level))
  if (nrow(ho) > 0L) {
    .ho_cat(sprintf("  Higher-order rule support: min %.2f, median %.2f, max %.2f\n",
                    min(ho$support), stats::median(ho$support), max(ho$support)))
  }
  .ho_print_table(x, n)
  invisible(x)
}

#' @rdname result-summary
#' @export
summary.hypergraphs_bootstrap <- function(object, ...) {
  e <- object$edges
  by_order <- do.call(rbind, lapply(split(e, e$order), function(d) {
    data.frame(order = d$order[1L], n_edges = nrow(d),
               mean_support = mean(d$support), min_support = min(d$support),
               mean_ci_width = mean(d$ci_upper - d$ci_lower),
               stringsAsFactors = FALSE)
  }))
  rownames(by_order) <- NULL
  .ho_summary(object, list(by_order = by_order))
}

#' Plot bootstrap results for a memory network
#'
#' Draws a forest plot of rule-edge probabilities and their bootstrap
#' percentile intervals, with the most frequent edges shown first.
#' Rule order is indicated by both color (using the Okabe-Ito palette)
#' and point shape.
#'
#' @param x A `hypergraphs_bootstrap` object.
#' @param top Integer. Number of edges to plot, selected in decreasing
#'   order of count. Defaults to `20`.
#' @param ... Additional arguments, ignored.
#' @return A `ggplot` object, returned invisibly.
#' @examples
#' seqs <- list(
#'   c("a", "b", "c", "a", "b", "c"),
#'   c("x", "b", "d", "x", "b", "d"),
#'   c("a", "b", "c", "a", "b", "c"),
#'   c("x", "b", "d", "x", "b", "d")
#' )
#' bs <- hg_bootstrap(seqs, n_boot = 50, max_order = 2, seed = 1)
#' plot(bs, top = 10)
#' @export
plot.hypergraphs_bootstrap <- function(x, top = 20L, ...) {
  top <- .ho_check_count(top, "top")
  e <- x$edges
  e <- e[.ho_order(-e$count, e$from, e$to), , drop = FALSE]
  e <- e[seq_len(min(top, nrow(e))), , drop = FALSE]
  e$label <- paste(e$from, "->", e$to)
  e$label <- factor(e$label, levels = rev(e$label))
  e$order_f <- factor(e$order)
  pal <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
           "#D55E00", "#CC79A7", "#999999", "#000000")
  p <- ggplot2::ggplot(e, ggplot2::aes(x = .data$probability,
                                       y = .data$label)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = .data$ci_lower, xmax = .data$ci_upper,
                   colour = .data$order_f),
      orientation = "y", width = 0.25, linewidth = 0.5) +
    ggplot2::geom_point(
      ggplot2::aes(colour = .data$order_f, shape = .data$order_f),
      size = 2.2) +
    ggplot2::scale_colour_manual(
      values = rep_len(pal, nlevels(e$order_f)), name = "order") +
    ggplot2::scale_shape_manual(
      values = rep_len(c(16, 17, 15, 18, 8, 3, 4, 0, 1, 2),
                       nlevels(e$order_f)),
      name = "order") +
    ggplot2::labs(x = sprintf("conditional probability (%.0f%% CI)",
                              100 * x$level),
                  y = NULL) +
    ggplot2::theme_minimal(base_size = 12)
  print(p)
  invisible(p)
}

# ---------------------------------------------------------------------------
# S3 methods: hypergraphs_comparison
# ---------------------------------------------------------------------------

#' Extract tables from a memory-network comparison
#'
#' @param x A `hypergraphs_comparison` object returned by [hg_compare()].
#' @param what Character string specifying the table to return.
#'   `"edges"` (the default) returns one row per pooled rule edge.
#'   `"global"` returns a single row containing the global permutation
#'   test results: `statistic` (the weighted mean absolute difference),
#'   `p_value`, `n_comparable` (the number of rules estimated in both
#'   groups), `n_rules` and `n_perm_used` (the number of permutations
#'   for which the statistic is defined).
#' @param ... Must be empty. Unrecognized arguments raise a
#'   `hypergraphs_bad_input` error.
#' @param significant Logical. If `TRUE`, retain only edges with an
#'   adjusted p-value below the object's `alpha`. Defaults to `FALSE`,
#'   which retains all edges.
#' @param sort_by Specifies how rows are sorted. `NULL` (the default)
#'   sorts by order, `from` and `to`. `"abs_diff"` and `"count"` sort
#'   by decreasing absolute difference and count, respectively.
#'   `"p_adj"` sorts by increasing adjusted p-value. Ties are broken
#'   by `from` and `to`.
#' @return A data frame with one row per pooled rule edge for
#'   `what = "edges"` (see [hg_compare()] for the columns), or a
#'   single row for `what = "global"`.
#' @param top Integer or `NULL`. Number of rows to retain after
#'   filtering and sorting. Defaults to `NULL`, which retains all rows.
#' @examples
#' set.seed(1)
#' first_order <- replicate(6, sample(c("a", "b", "c"), 12, replace = TRUE),
#'                          simplify = FALSE)
#' second_order <- replicate(6, rep(c("a", "b", "c", "b"), 3),
#'                           simplify = FALSE)
#' by_group <- hon(c(first_order, second_order),
#'                 group = rep(c("first", "second"), each = 6), max_order = 2)
#' comparison <- hg_compare(by_group, n_perm = 99, seed = 1)
#' hg_get(comparison, sort_by = "p_adj", top = 6)
#' hg_get(comparison, what = "global")
#' @export
hg_get.hypergraphs_comparison <- function(x, what = c("edges", "global"), ...,
                                   significant = FALSE,
                                   sort_by = NULL, top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `hypergraphs_comparison`")
  what <- .ho_match_what(what, c("edges", "global"))
  if (!is.logical(significant) || length(significant) != 1L ||
      is.na(significant)) {
    .ho_bad_input("`significant` must be TRUE or FALSE")
  }
  if (identical(what, "global")) {
    return(data.frame(statistic = x$global$statistic,
                      p_value = x$global$p_value,
                      n_comparable = x$global$n_comparable,
                      n_rules = x$global$n_rules,
                      n_perm_used = as.integer(x$global$n_perm_used)))
  }
  out <- x$edges
  if (isTRUE(significant)) {
    out <- out[out$significant, , drop = FALSE]
  }
  if (!is.null(sort_by)) {
    sort_by <- match.arg(sort_by, c("abs_diff", "count", "p_adj"))
    key <- switch(sort_by,
                  abs_diff = -abs(out$diff),
                  count    = -out$count,
                  p_adj    = out$p_adj)
    out <- out[.ho_order(key, out$from, out$to), , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}

#' Print a memory-network comparison
#'
#' @param x A `hypergraphs_comparison` object.
#' @param n Number of rows of the default table to print.
#'   Defaults to `10`.
#' @param ... Additional arguments, ignored.
#' @return The input object `x`, returned invisibly.
#' @examples
#' set.seed(1)
#' first_order <- replicate(6, sample(c("a", "b", "c"), 12, replace = TRUE),
#'                          simplify = FALSE)
#' second_order <- replicate(6, rep(c("a", "b", "c", "b"), 3),
#'                           simplify = FALSE)
#' by_group <- hon(c(first_order, second_order),
#'                 group = rep(c("first", "second"), each = 6), max_order = 2)
#' comparison <- hg_compare(by_group, n_perm = 99, seed = 1)
#' print(comparison, n = 5)
#' @export
print.hypergraphs_comparison <- function(x, n = 10L, ...) {
  e <- x$edges
  .ho_cat(sprintf("Memory-network comparison: %s (%s) vs %s (%s)\n",
                  x$names[1L], .ho_n(x$n_trajectories[1L], "sequence"),
                  x$names[2L], .ho_n(x$n_trajectories[2L], "sequence")))
  .ho_cat(sprintf("  %s, %s\n",
                  .ho_n(nrow(e), "pooled rule edge"),
                  .ho_n(x$n_perm, "permutation")))
  .ho_cat(sprintf("  Global weighted |diff|: %.4f, p = %.4g (%d of %d rules comparable)\n",
                  x$global$statistic, x$global$p_value,
                  x$global$n_comparable %||% nrow(e), nrow(e)))
  .ho_cat(sprintf("  Significant edges (BH, alpha = %.2f): %d\n",
                  x$alpha, sum(e$significant)))
  .ho_print_table(x, n)
  invisible(x)
}

#' @rdname result-summary
#' @export
summary.hypergraphs_comparison <- function(object, ...) {
  e <- object$edges
  by_order <- do.call(rbind, lapply(split(e, e$order), function(d) {
    data.frame(order = d$order[1L], n_edges = nrow(d),
               n_significant = sum(d$significant),
               max_abs_diff = if (all(is.na(d$diff))) NA_real_ else
                 max(abs(d$diff), na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  rownames(by_order) <- NULL
  overall <- data.frame(statistic = object$global$statistic,
                        p_value = object$global$p_value,
                        n_permutations = as.integer(object$n_perm))
  .ho_summary(object, list(by_order = by_order, overall = overall))
}

#' Plot a memory-network comparison
#'
#' Plots the difference in probability between groups for each rule edge,
#' with the largest absolute differences shown first. Statistical
#' significance, based on BH-adjusted p-values, is indicated by both
#' color and point shape.
#'
#' @param x A `hypergraphs_comparison` object.
#' @param top Integer. Number of edges to plot, selected in decreasing
#'   order of absolute probability difference. Defaults to `20`.
#' @param ... Additional arguments, ignored.
#' @return A `ggplot` object, returned invisibly. If no rule is estimated
#'   in both groups, there are no differences to plot and a
#'   `hypergraphs_empty_result` error is raised.
#' @examples
#' set.seed(1)
#' first_order <- replicate(6, sample(c("a", "b", "c"), 12, replace = TRUE),
#'                          simplify = FALSE)
#' second_order <- replicate(6, rep(c("a", "b", "c", "b"), 3),
#'                           simplify = FALSE)
#' by_group <- hon(c(first_order, second_order),
#'                 group = rep(c("first", "second"), each = 6), max_order = 2)
#' comparison <- hg_compare(by_group, n_perm = 99, seed = 1)
#' plot(comparison, top = 10)
#' @export
plot.hypergraphs_comparison <- function(x, top = 20L, ...) {
  top <- .ho_check_count(top, "top")
  e <- x$edges
  e <- e[!is.na(e$diff), , drop = FALSE]
  if (nrow(e) == 0L) {
    stop(errorCondition(paste0(
      "no rule is estimated in both groups, so there is no probability ",
      "difference to plot"),
      class = c("hypergraphs_empty_result", "hypergraphs_bad_input"),
      call = NULL))
  }
  e <- e[.ho_order(-abs(e$diff), e$from, e$to), , drop = FALSE]
  e <- e[seq_len(min(top, nrow(e))), , drop = FALSE]
  e$label <- paste(e$from, "->", e$to)
  e$label <- factor(e$label, levels = rev(e$label))
  e$sig_f <- factor(ifelse(e$significant, "significant", "not significant"),
                    levels = c("significant", "not significant"))
  p <- ggplot2::ggplot(e, ggplot2::aes(x = .data$diff, y = .data$label)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        colour = "#999999") +
    ggplot2::geom_point(
      ggplot2::aes(colour = .data$sig_f, shape = .data$sig_f),
      size = 2.4) +
    ggplot2::scale_colour_manual(
      values = c(significant = "#D55E00", `not significant` = "#0072B2"),
      name = NULL, drop = FALSE) +
    ggplot2::scale_shape_manual(
      values = c(significant = 17, `not significant` = 16),
      name = NULL, drop = FALSE) +
    ggplot2::labs(
      x = sprintf("probability difference (%s - %s)",
                  x$names[1L], x$names[2L]),
      y = NULL) +
    ggplot2::theme_minimal(base_size = 12)
  print(p)
  invisible(p)
}
