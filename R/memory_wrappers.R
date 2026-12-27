# ---- Memory-network constructors and tests ----
#
# hon(), honem(), mogen(), hypa() on sequences, markov_order(),
# memory() and hg_markov_stability() compute nothing: each reads
# its input through .ho_sequence_input() (long / wide / list / model
# objects), calls the Nestimate estimator, and returns Nestimate's object
# unchanged. Every number is therefore Nestimate's; identity with the direct
# call is asserted in tests/testthat/test-memory_wrappers.R.

#' Sequence input shared by the sequence verbs
#'
#' @name sequence-input
#' @section Sequence input:
#' Every verb that reads sequences reads them the same way:
#' \describe{
#'   \item{Long event table}{a data.frame with one event per row. `action`
#'     names the state column, `actor` the column (or columns) that
#'     identify whose events they are, `session` the column (or columns)
#'     that split an actor's events into sessions, and `time` the column
#'     that orders them: timestamps in any common date-time format, Unix
#'     times, or positions; row order when `NULL`. Column names give no
#'     role: a column called `action` that is not declared raises
#'     `hypergraphs_long_format`, and an undeclared `time`, `session` or
#'     `session_id` column beside `action` is named in a message of class
#'     `hypergraphs_column_role` and not used. When `time` is given, a gap of more than
#'     `time_threshold` seconds between consecutive events starts a new
#'     sequence (default `900`, fifteen minutes); `time_threshold = FALSE`
#'     keeps each actor or session in one sequence however long the gaps.
#'     `timezone` is the time zone of timestamps that carry none (default
#'     `"UTC"`). Events with a missing actor or session raise
#'     `hypergraphs_bad_input`; a missing action stays in its sequence as a
#'     gap. With `action` alone all events form one sequence; `session`, or a
#'     `time` gap above `time_threshold`, splits them without an `actor`. When one
#'     sequence is built, the message `hypergraphs_single_sequence` says so.}
#'   \item{Wide data.frame or character matrix}{one sequence per row;
#'     trailing `NA`s end a sequence.}
#'   \item{List}{one character vector per sequence.}
#'   \item{Model object}{a `netobject`, `netobject_group`, `tna` or
#'     `cograph_network` that carries its sequence data. A `netobject`
#'     retains literal state values, including numeric states.
#'     Positional integer codes are decoded for `tna` models and converted
#'     `cograph_network` data explicitly carrying a tna encoding alphabet.
#'     [markov_order()] and [hg_markov_stability()] fit one model per group
#'     of a `netobject_group`; [hon()], [mogen()], [hypa()] and [memory()]
#'     refuse one with `hypergraphs_bad_input` (pass `group =` to [hon()]
#'     instead), as they refuse a model object without its sequence data.}
#' }
#' These are the conventions of the tna family of packages, and the same
#' call builds the same sequences there.
#'
#' A missing state anywhere but at the end of a wide row is a gap. The
#' memory verbs ([hon()], [mogen()], [hypa()], [markov_order()],
#' [memory()], [hg_bootstrap()], [hg_compare()]) split a sequence at every
#' gap into its runs of observed states: no transition is counted across or
#' into a gap and no state `"NA"` is created (a state spelled `"NA"` is an
#' ordinary state). [hg_bootstrap()] and [hg_compare()] still resample the
#' original sequences, each with all its runs. Repeats are collapsed within
#' a run. State labels containing `" -> "` (the notation of memory nodes) are
#' refused with `hypergraphs_bad_input` by the verbs whose results name
#' paths.
#'
#' A data.frame with columns named like an event table (`code`, `state`,
#' `user`, `timestamp`, ...) that is passed without `action =` and has no
#' `action` column raises `hypergraphs_long_format` (a
#' `hypergraphs_bad_input`): read as wide, its actor ids and times would
#' silently become states. So does any other frame that is not one column or
#' nothing but a numbered run of positions (`T1`, `T2`, ...), and columns of only 0
#' and 1 are refused because they could be one-hot codes: declare the columns with
#' `action`, or give a wide table's positions alone, as a character matrix or a list
#' of sequences. `actor`, `time` or `session` without an action
#' column raises `hypergraphs_bad_input`.
#' @keywords internal
NULL

#' Construct a higher-order network (HON) from sequences
#'
#' Constructs a higher-order network in which states are represented by
#' memory nodes when the distribution of the next state depends on the
#' preceding states. For example, `"a -> b"` represents state `b` reached
#' from state `a`. Higher-order dependencies are identified using the
#' BuildHON or BuildHON+ rule extraction algorithm.
#'
#' @param data Sequences in any format described in [sequence-input]:
#'   a long event table (with `action` specified), a wide data frame,
#'   a list of vectors, or a model object containing its sequences.
#' @param max_order Integer. Maximum order considered. Defaults to `5`.
#' @param min_freq Integer. Minimum transition frequency. Transitions
#'   observed fewer than this many times are treated as having zero
#'   frequency. Defaults to `1`.
#' @param collapse_repeats Logical. Whether to collapse consecutive
#'   occurrences of the same state before extracting rules.
#'   Defaults to `FALSE`.
#' @param method Rule extraction algorithm: `"hon"` (default) for BuildHON
#'   or `"hon+"` for the lazy rule extraction used by BuildHON+.
#'   The two methods generally retain the same rules. When their results
#'   differ, `"hon+"` may omit rules retained by `"hon"`, and its results
#'   may depend on the order of the input sequences. [hg_bootstrap()]
#'   and [hg_compare()] use the `"hon"` rules.
#' @param action Name of the column containing the observed states in a
#'   long event table. Leave the column arguments at `NULL` when supplying
#'   a wide data frame, a list, or a model object.
#' @param actor Column name or names identifying actors. If `NULL`, the
#'   default, events are pooled across actors.
#' @param time Name of the column containing timestamps, Unix times, or
#'   positions. If `NULL`, the default, the original row order is used.
#' @param session Column name or names identifying sessions within each
#'   actor. If `NULL`, the default, no session identifier is used.
#' @param time_threshold Maximum time gap, in seconds, between consecutive
#'   events in a sequence. A longer gap starts a new sequence.
#'   Defaults to `900` (15 minutes). Set to `FALSE` to disable splitting
#'   by time gaps.
#' @param timezone Time zone to use for timestamps without time zone
#'   information. Defaults to `"UTC"`.
#' @return A `net_hon` object, which also inherits from `cograph_network`
#'   and can be plotted directly. Use [hg_get()] to extract the rules
#'   (`what = "rules"`, the default), memory nodes (`what = "nodes"`),
#'   or higher-order pathways (`what = "pathways"`).
#' @param group Group membership of the sequences. Use `NULL` (default)
#'   to construct a single network. To construct a group model, specify
#'   a column name in `data` or a vector of group labels with one label
#'   per row of a data frame (sequence in wide format or event in long
#'   format), or per element of a list. When sequences are defined by
#'   `actor`, `session`, or `time`, all events within a sequence must
#'   belong to the same group. Assign a distinct identifier to each
#'   separate session to prevent transitions across session boundaries.
#'   A `netobject_group` object is already grouped. A group model
#'   contains a separate network and its associated data for each group.
#'   It is the input of [hg_compare()] and can be passed to
#'   [hg_bootstrap()] and [hg_get()].
#' @seealso [honem()], [hg_centrality()], [hg_communities()],
#'   [hg_bootstrap()], [hg_compare()]
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' net <- hon(seqs, max_order = 2)
#' hg_get(net)
#'
#' # the same network from a long event table
#' events <- data.frame(
#'   who  = rep(c("s1", "s2", "s3", "s4"), each = 6),
#'   step = rep(1:6, 4),
#'   what = unlist(seqs)
#' )
#' hg_get(hon(events, action = "what", actor = "who", time = "step",
#'            max_order = 2), what = "nodes")
#' @export
hon <- function(data, max_order = 5L, min_freq = 1L,
                collapse_repeats = FALSE, method = "hon",
                action = NULL, actor = NULL, time = NULL, session = NULL,
                time_threshold = 900, timezone = "UTC", group = NULL) {
  .ho_check_count(max_order, "max_order")
  .ho_check_count(min_freq, "min_freq")
  .hon_check_flag(collapse_repeats, "collapse_repeats")
  .hon_check_choice(method, c("hon+", "hon"), "method")
  if (!is.null(group)) {
    return(.hon_group(data, group = group, max_order = max_order,
                      min_freq = min_freq,
                      collapse_repeats = collapse_repeats, method = method,
                      action = action, actor = actor, time = time,
                      session = session, time_threshold = time_threshold,
                      timezone = timezone))
  }
  data <- .ho_sequence_input(data, action = action, actor = actor,
                             time = time, session = session,
                             time_threshold = time_threshold,
                             timezone = timezone)
  data <- .hon_estimator_input(data)
  .ho_result(Nestimate::build_hon(data, max_order = max_order,
                                  min_freq = min_freq,
                                  collapse_repeats = collapse_repeats,
                                  method = method))
}

#' Compute a higher-order network embedding (HONEM)
#'
#' Computes a low-dimensional embedding of the nodes in a higher-order
#' network. A neighbourhood matrix is constructed by combining powers
#' of the transition matrix with exponentially decreasing weights.
#' Truncated singular value decomposition is then used to obtain an
#' embedding with one row per node.
#'
#' The implementation operates on all network nodes, including memory
#' nodes such as `"a -> b"`. It differs from the original HONEM
#' formulation, in which order-specific neighbourhood matrices are
#' combined over first-order states. Those matrices are not specified
#' in sufficient detail to reproduce the original formulation.
#'
#' @param hon A `net_hon` object returned by [hon()], or a square weighted
#'   adjacency matrix.
#' @param dim Integer. Number of embedding dimensions, limited to the
#'   number of nodes minus one. Defaults to `32`.
#' @param max_power Integer. Controls the maximum walk length included
#'   in the neighbourhood matrix. Walks of lengths 1 through
#'   `max_power + 1` are included. Defaults to `10`.
#' @return A `net_honem` object. Use [hg_get()] to extract the node
#'   coordinates (`what = "embeddings"`, the default) or the variance
#'   associated with each dimension (`what = "variance"`).
#' @seealso [hon()]
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' emb <- honem(hon(seqs, max_order = 2), dim = 2)
#' hg_get(emb)
#' @export
honem <- function(hon, dim = 32L, max_power = 10L) {
  if (!inherits(hon, "net_hon") &&
      !(is.matrix(hon) && is.numeric(hon) && nrow(hon) == ncol(hon))) {
    .ho_bad_input(paste0("`hon` must be a net_hon object or a square matrix ",
                         "(a net_hon from hon(), or a weighted adjacency ",
                         "matrix)"))
  }
  .ho_check_count(dim, "dim")
  .ho_check_count(max_power, "max_power")
  if (is.matrix(hon)) {
    if (anyNA(hon) || any(!is.finite(hon)) || any(hon < 0)) {
      .ho_bad_input("a weight matrix must hold finite, non-negative weights")
    }
    if (is.null(rownames(hon))) {
      dimnames(hon) <- list(as.character(seq_len(nrow(hon))),
                            as.character(seq_len(nrow(hon))))
    }
  }
  .ho_result(Nestimate::build_honem(.ho_unresult(hon), dim = dim,
                                    max_power = max_power))
}

#' Fit a multi-order generative model (MOGen) to sequences
#'
#' Fits Markov chains of orders 0 through `max_order` as layers of
#' a single multi-order model. The layers are represented by higher-order
#' de Bruijn graphs. The optimal order is selected by balancing model
#' fit against model complexity.
#'
#' The implementation follows the multi-order modelling approach used
#' by pathpy's `MultiOrderModel`. Unlike the MOGen formulation with
#' explicit start and end states, this implementation does not add
#' such states to the model.
#'
#' @inheritParams hon
#' @param max_order Integer. Maximum Markov order tested. Defaults to
#'   `5`. If this exceeds the length of the longest sequence minus one,
#'   it is reduced to that limit and a message is issued.
#' @param criterion Model selection criterion: `"aic"` (default) for
#'   the Akaike information criterion, `"bic"` for the Bayesian
#'   information criterion, or `"lrt"` for the likelihood-ratio test.
#' @param lrt_alpha Significance level for the likelihood-ratio test.
#'   Must be strictly between 0 and 1. Defaults to `0.01`.
#' @return A `net_mogen` object, which also inherits from
#'   `cograph_network`. Use [hg_get()] to extract the order selection
#'   table (`what = "orders"`, the default), fitted transitions for a
#'   model layer (`what = "transitions"`), path counts (`what = "paths"`,
#'   with `k` specified), or pathways (`what = "pathways"`).
#' @seealso [markov_order()], [memory()]
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' mg <- mogen(seqs, max_order = 2)
#' hg_get(mg)
#' hg_get(mg, what = "paths", k = 3)
#' @export
mogen <- function(data, max_order = 5L, criterion = c("aic", "bic", "lrt"),
                  lrt_alpha = 0.01,
                  action = NULL, actor = NULL, time = NULL, session = NULL,
                  time_threshold = 900, timezone = "UTC") {
  .ho_check_count(max_order, "max_order")
  if (!identical(criterion, c("aic", "bic", "lrt"))) {
    .hon_check_choice(criterion, c("aic", "bic", "lrt"), "criterion")
  }
  .hon_check_level(lrt_alpha, "lrt_alpha")
  data <- .ho_sequence_input(data, action = action, actor = actor,
                             time = time, session = session,
                             time_threshold = time_threshold,
                             timezone = timezone)
  data <- .hon_estimator_input(data)
  .ho_result(Nestimate::build_mogen(data, max_order = max_order,
                                    criterion = criterion,
                                    lrt_alpha = lrt_alpha))
}

#' Test the Markov order of sequences
#'
#' Tests the Markov order of sequences using sequential likelihood-ratio
#' tests. At each order `k`, the likelihood-ratio statistic G2 tests
#' whether the state `k` steps back provides additional information
#' about the next state, given the `k - 1` most recent states.
#'
#' The null distribution is obtained by permuting the next states
#' within each shorter context. Because overlapping windows within a
#' sequence may be dependent, the permutation p-values are approximate.
#' The selected order is increased as long as the successive tests
#' reject the null hypothesis.
#'
#' @inheritParams hon
#' @param data Sequences in any format described in [sequence-input].
#'   If a `netobject_group` object is supplied, a separate test is
#'   performed for each group.
#' @param max_order Integer. Maximum Markov order tested.
#'   Defaults to `3`.
#' @param n_perm Integer. Number of permutations per order.
#'   Defaults to `500`.
#' @param alpha Significance level used in sequential order selection.
#'   Defaults to `0.05`.
#' @param parallel Logical. Whether to perform permutations in parallel
#'   using `parallel::mclapply()`. Parallel execution is not available
#'   on Windows. Defaults to `FALSE`.
#' @param n_cores Integer. Number of cores to use when `parallel = TRUE`.
#'   Defaults to `2`.
#' @param seed Integer or `NULL`. Random seed for the permutations.
#' @return A `net_markov_order` object, or a `net_markov_order_group`
#'   object if `data` is a `netobject_group`. Use [hg_get()] to extract
#'   the test results for each order (`what = "orders"`, the default)
#'   or the permutation null distributions (`what = "null"`).
#' @seealso [mogen()], [memory()]
#' @examples
#' seqs <- list(c("a", "b", "a", "c", "a", "b"), c("b", "a", "c", "a", "b", "a"))
#' fit <- markov_order(seqs, max_order = 2L, n_perm = 20L, seed = 1L)
#' hg_get(fit)
#' @export
markov_order <- function(data, max_order = 3L, n_perm = 500L,
                            alpha = 0.05, parallel = FALSE, n_cores = 2L,
                            seed = NULL, action = NULL, actor = NULL,
                            time = NULL, session = NULL,
                            time_threshold = 900, timezone = "UTC") {
  .ho_check_count(max_order, "max_order")
  .ho_check_count(n_perm, "n_perm")
  .hon_check_level(alpha, "alpha")
  .hon_check_flag(parallel, "parallel")
  .ho_check_count(n_cores, "n_cores")
  if (!is.null(seed) &&
      !(is.numeric(seed) && length(seed) == 1L && is.finite(seed) &&
        abs(seed - round(seed)) < sqrt(.Machine$double.eps))) {
    .ho_bad_input("`seed` must be NULL or one whole number")
  }
  data <- .ho_sequence_input(data, action = action, actor = actor,
                             time = time, session = session,
                             time_threshold = time_threshold,
                             timezone = timezone,
                             models = "decode")
  data <- .hon_estimator_input(data, check_labels = FALSE, groups = TRUE)
  .ho_result(Nestimate::markov_order_test(data, max_order = max_order,
                                          n_perm = n_perm, alpha = alpha,
                                          parallel = parallel,
                                          n_cores = n_cores, seed = seed))
}

#' Path dependence by context
#'
#' Compares the observed next-state distribution for each context of
#' `order` consecutive states with the first-order prediction based on
#' the most recent state alone. The Kullback-Leibler divergence measures
#' the difference between the two distributions, the reduction in entropy
#' measures the additional information provided by the longer history,
#' and `flips` indicates whether the most likely next state changes.
#'
#' @inheritParams hon
#' @param order Integer of at least 2. Number of consecutive states on
#'   which to condition. For example, `2` uses two-state contexts such as
#'   `"a -> b"`, and `3` uses three-state contexts. In both cases, the
#'   observed distribution is compared with the first-order prediction.
#'   Defaults to `2`.
#' @param min_count Integer. Minimum number of observations required to
#'   retain a context. Defaults to `5`.
#' @param base Logarithm base used to calculate entropies and divergences.
#'   Defaults to `2`, expressing the results in bits.
#' @return A `net_path_dependence` object. Use [hg_get()] with
#'   `what = "contexts"` to obtain a table with one row per context,
#'   sorted by decreasing divergence.
#' @seealso [markov_order()], [mogen()]
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' # order = 2: two-state contexts ("a -> b")
#' pd <- memory(seqs, order = 2, min_count = 1)
#' hg_get(pd)
#' # order = 3: three-state contexts ("a -> b -> c")
#' hg_get(memory(seqs, order = 3, min_count = 1))
#' @export
memory <- function(data, order = 2L, min_count = 5L, base = 2,
                               action = NULL, actor = NULL, time = NULL,
                               session = NULL,
                               time_threshold = 900, timezone = "UTC") {
  .ho_check_count(order, "order", min = 2)
  .ho_check_count(min_count, "min_count")
  if (!(is.numeric(base) && length(base) == 1L && is.finite(base) &&
        base > 0 && abs(base - 1) > sqrt(.Machine$double.eps))) {
    .ho_bad_input("`base` must be one positive number other than 1")
  }
  data <- .ho_sequence_input(data, action = action, actor = actor,
                             time = time, session = session,
                             time_threshold = time_threshold,
                             timezone = timezone,
                             lists = "wide", models = "decode")
  .hon_check_sequence_source(data)
  # path_dependence() reads a gap as the end of a context already, so the
  # sequences are only checked, not split
  .hon_check_states(unlist(.hon_sequence_values(data), use.names = FALSE))
  .ho_result(Nestimate::path_dependence(data, order = order,
                                        min_count = min_count, base = base))
}

#' Markov stability of transition network states
#'
#' Calculates the persistence (self-transition probability), stationary
#' probability, return time, sojourn time, and mean first-passage times
#' to and from other states for each state of a first-order Markov chain.
#'
#' @inheritParams hon
#' @param data A row-stochastic transition matrix, a network object
#'   (`netobject`, `tna`, `cograph_network`, or `netobject_group`) whose
#'   weights represent the transition matrix, or sequences in any form
#'   described in [sequence-input], from which first-order transition
#'   probabilities are estimated.
#' @param normalize Logical. Whether to normalize the rows of the
#'   transition matrix to sum to one. Defaults to `TRUE`.
#' @return A `net_markov_stability` object. For a `netobject_group`,
#'   returns a `net_markov_stability_group` object containing a separate
#'   analysis for each group. Use [hg_get()] to extract the results:
#'   `what = "states"` (the default) returns one row per state,
#'   `"passage_time"` returns the mean first-passage times, and
#'   `"stationary"` returns the stationary distribution. For grouped
#'   results, the corresponding tables are combined with `group` as
#'   the first column.
#' @section Conditions:
#' The calculations require an irreducible Markov chain, meaning that
#' every state must be reachable from every other state. A reducible
#' chain may contain transient states, absorbing states that cannot
#' reach other states, or multiple closed communicating classes, as
#' can occur in pruned higher-order networks. In these cases, an error
#' of class `hypergraphs_not_ergodic`, a subclass of
#' `hypergraphs_bad_input`, is raised. The error identifies the
#' affected states and, for a `netobject_group`, the affected group.
#' @seealso [markov_order()]
#' @examples
#' P <- matrix(c(0.5, 0.3, 0.2,
#'               0.2, 0.5, 0.3,
#'               0.1, 0.4, 0.5), 3, 3, byrow = TRUE,
#'             dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
#' ms <- hg_markov_stability(P)
#' hg_get(ms, sort_by = "stationary")
#' hg_get(ms, what = "passage_time", from = "A")
#' @export
hg_markov_stability <- function(data, normalize = TRUE,
                                action = NULL, actor = NULL, time = NULL,
                                session = NULL,
                                time_threshold = 900, timezone = "UTC") {
  .hon_check_flag(normalize, "normalize")
  data <- .ho_sequence_input(data, action = action, actor = actor,
                             time = time, session = session,
                             time_threshold = time_threshold,
                             timezone = timezone,
                             lists = "wide")
  data <- .ho_unresult(data)
  if (inherits(data, "netobject_group")) {
    # one chain per group, each checked under its group's name
    labels <- names(data) %||% as.character(seq_along(data))
    Map(\(net, label) {
      .hms_check_irreducible(.hms_chain_structure(net, label), label)
    }, data, labels)
  } else {
    .hms_check_irreducible(.hms_chain_structure(.hms_support(data)))
  }
  .ho_result(Nestimate::markov_stability(data, normalize = normalize))
}

# Irreducibility depends only on which transitions are possible, so a matrix
# is checked on a row-normalised copy; the estimator then warns about (or
# refuses) unnormalised rows once, as `normalize` asks.
.hms_support <- function(data) {
  if (!is.matrix(data)) return(data)
  totals <- rowSums(data)
  data / ifelse(totals > 0, totals, 1)
}

# The chain's structure; a state with no outgoing transition (a dead end a
# pruned network can leave) is reported by the estimator with a plain error,
# raised here as hypergraphs_not_ergodic. Every other error passes unchanged.
.hms_chain_structure <- function(data, label = NULL) {
  tryCatch(Nestimate::chain_structure(data), error = function(e) {
    message <- conditionMessage(e)
    if (!grepl("no outgoing transitions", message, fixed = TRUE)) stop(e)
    dead_ends <- sub(".*for state\\(s\\): ([^.]*)\\..*", "\\1", message)
    stop(errorCondition(sprintf(paste0(
      "%sthe chain is not irreducible (no outgoing transition from: %s), so ",
      "its stationary distribution, return times and passage times are not ",
      "defined. Lower `min_freq` or `max_order` of the network."),
      .hms_group_prefix(label), dead_ends), class = c("hypergraphs_not_ergodic", "hypergraphs_bad_input"),
      call = NULL))
  })
}

# The stationary distribution, return and passage times exist only for an
# irreducible chain (Kemeny & Snell 1976); a chain that is not is refused
# with the states that break it.
.hms_check_irreducible <- function(structure, label = NULL) {
  if (isTRUE(structure$is_irreducible)) return(invisible(NULL))
  name_some <- function(states) {
    shown <- utils::head(states, 5L)
    paste0(paste(shown, collapse = ", "),
           if (length(states) > 5L) sprintf(" and %d more", length(states) - 5L))
  }
  kinds <- structure$classification
  transient <- names(kinds)[kinds == "transient"]
  absorbing <- structure$absorbing_states
  parts <- c(
    sprintf("%d recurrent classes", length(structure$recurrent_classes)),
    if (length(transient)) sprintf("transient: %s", name_some(transient)),
    if (length(absorbing)) sprintf("absorbing: %s", name_some(absorbing)))
  stop(errorCondition(sprintf(paste0(
    "%sthe chain is not irreducible (%s), so its stationary distribution, ",
    "return times and passage times are not defined. Lower `min_freq` or ",
    "`max_order` of the network, or analyse one recurrent class."),
    .hms_group_prefix(label), paste(parts, collapse = "; ")),
    class = c("hypergraphs_not_ergodic", "hypergraphs_bad_input"), call = NULL))
}

# "group <name>: " in front of a message about one group's chain.
.hms_group_prefix <- function(label) {
  if (is.null(label)) "" else sprintf("group \"%s\": ", label)
}
