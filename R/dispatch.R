# ---- One verb per idea: generics that dispatch on the input class ----
#
# hg_centrality(), hg_communities() and hypa() each name one idea and
# pick the estimator from the class of `x`: a memory network (net_hon) or a
# hypergraph (net_hg); hypa() also reads raw sequences. Each method keeps
# its own arguments and defaults. An argument that only the other method
# takes arrives in `...` and is refused by .ho_no_dots(), so a misplaced
# argument is an error, never silently ignored.

#' Refuse arguments that the chosen method does not take
#'
#' @param ... The method's `...`.
#' @param .for Human-readable description of the input the method serves.
#' @return `NULL`, invisibly; raises `hypergraphs_bad_input` when `...` is not
#'   empty.
#' @noRd
.ho_no_dots <- function(..., .for) {
  n <- ...length()
  if (n == 0L) return(invisible(NULL))
  nm <- ...names() %||% rep("", n)
  nm[!nzchar(nm)] <- "<unnamed>"
  .ho_bad_input(sprintf(
    "%s: not an argument for %s",
    paste0("`", nm, "`", collapse = ", "), .for))
}

#' Refuse an input class a dispatching verb has no method for
#'
#' @param x The input.
#' @param verb The verb name.
#' @param accepted What the verb accepts, for the message.
#' @noRd
.ho_no_method <- function(x, verb, accepted) {
  .ho_bad_input(sprintf(
    "%s() takes %s, not an object of class %s", verb, accepted,
    paste(sprintf("`%s`", class(x)), collapse = "/")))
}

#' Centralities of a hypergraph or a memory network
#'
#' Rank nodes in a hypergraph or states in a memory network. For example,
#' `type = "pagerank"` scores nodes by a random walk on hyperedges or
#' projects higher-order PageRank onto the states of a sequence.
#'
#' @param x A `net_hg` or a `net_hon`.
#' @param ... Choose options for the class of `x`. Use `sort_by` before
#'   limiting rows with `n` or `top`.
#'
#'   **Hypergraph** ([hg_centrality.net_hg()])
#'   \describe{
#'     \item{`type`}{One or more of `"clique"` (default), `"Z"`, `"H"`,
#'       `"pagerank"`, `"subhypergraph"` and `"katz"`. Z and H require
#'       hyperedges of equal size.}
#'     \item{`sort_by`}{Rank nodes by a requested measure, largest first,
#'       breaking ties by node name. `NULL` keeps node order.}
#'     \item{`n`}{Number of rows to keep after sorting. `Inf` returns all
#'       nodes.}
#'     \item{`normalize`}{Use unit Euclidean norm by default (`TRUE`). With
#'       `FALSE`, clique scores have maximum 1. PageRank always sums to 1 and
#'       subhypergraph scores stay on the log scale.}
#'     \item{`max_iter`}{Maximum number of Z or H iterations (default
#'       `1000`).}
#'     \item{`tol`}{Stop Z or H iteration when the L1 change falls below this
#'       tolerance (default `1e-8`).}
#'     \item{`damping`}{Probability of following a link in PageRank, between
#'       0 and 1 (default `0.85`).}
#'     \item{`edge_weights`}{For PageRank, one positive weight or one per
#'       hyperedge. `NULL` uses window counts when available, otherwise
#'       weights based on dispersion (unit weights for binary incidence).}
#'     \item{`alpha`}{Required for Katz centrality. Choose a positive value
#'       below the reciprocal of the largest adjacency eigenvalue.}
#'   }
#'
#'   **Memory network** ([hg_centrality.net_hon()])
#'   \describe{
#'     \item{`type`}{One or more of `"pagerank"`, `"betweenness"` and
#'       `"closeness"`. The default computes all three.}
#'     \item{`project`}{Return a row per state (`TRUE`, default) or per
#'       higher-order node (`FALSE`).}
#'     \item{`projection`}{When projecting PageRank, divide each score among
#'       path states (`"scaled"`, default), give it to the `"last"` or
#'       `"first"` state, or give each state the full score (`"all"`). The
#'       last option can increase the total above 1.}
#'     \item{`weighted`}{Use binary links for PageRank (`FALSE`, default) or
#'       the fitted edge weights (`TRUE`).}
#'     \item{`damping`}{PageRank link-following probability in (0, 1),
#'       default `0.85`.}
#'     \item{`max_iter`}{Maximum PageRank iterations (default `1000`).}
#'     \item{`tol`}{PageRank convergence tolerance (default `1e-12`).}
#'     \item{`max_paths`}{Betweenness stops with an error if it must
#'       enumerate more than this many shortest paths (default `1e6`).}
#'     \item{`sort_by`}{Requested measure to rank from largest to smallest.
#'       `NULL` orders by state or node name.}
#'     \item{`top`}{Number of rows after sorting. `NULL` returns all rows.}
#'   }
#' @return A base `data.frame`, one row per node (or per state), with one
#'   column per requested centrality. Any other input raises
#'   `hypergraphs_bad_input`.
#' @examples
#' hg <- text_hypergraph(c(a = "salt and soup", b = "soup and stars"))
#' hg_centrality(hg, type = c("clique", "pagerank"), sort_by = "pagerank", n = 2)
#'
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' hg_centrality(hon(seqs, max_order = 2), type = "pagerank",
#'               projection = "last", sort_by = "pagerank", top = 2)
#' @export
hg_centrality <- function(x, ...) {
  UseMethod("hg_centrality")
}

#' @rdname hg_centrality
#' @export
hg_centrality.default <- function(x, ...) {
  .ho_no_method(x, "hg_centrality",
                "a hypergraph (net_hg) or a memory network (net_hon)")
}

#' Communities of a hypergraph or a memory network
#'
#' For a hypergraph, fit several partitions and select the run with the
#' highest mean adjusted mutual information with the others. For a memory
#' network, find modules of state nodes and see which physical states
#' belong to more than one module.
#'
#' @param x A `net_hg` or a `net_hon`.
#' @param ... Use the options for the input network and algorithm.
#'   Both hypergraph algorithms require the suggested package igraph.
#'
#'   **Hypergraph runs** ([hg_communities.net_hg()])
#'   \describe{
#'     \item{`type`}{Use `"infomap"` on a pairwise projection (default) or
#'       `"irmm"` to reweight hyperedges and refit Louvain.}
#'     \item{`n_runs`}{Number of independent fits (default `50`).}
#'     \item{`seeds`}{One integer seed per fit. `NULL` uses
#'       `seq_len(n_runs)`.}
#'     \item{`parallel`}{Run fits in parallel if `TRUE` (default `FALSE`).
#'       Windows runs serially.}
#'     \item{`n_cores`}{Workers for parallel runs (default `2`).}
#'   }
#'
#'   **Infomap on a hypergraph** ([pairwise_network()])
#'   \describe{
#'     \item{`trials`}{Number of Infomap searches within each run (default
#'       `100`).}
#'     \item{`method`}{Project links between members (`"association"`,
#'       default) or from a source to members (`"citation"`).}
#'     \item{`duplicate_edges`}{Count repeated member sets each time
#'       (`"count"`, the default) or once (`"collapse"`).}
#'     \item{`self_association`}{For `"association"`, set `TRUE` to include a
#'       source-to-member term. The default is `FALSE`.}
#'     \item{`edge_source`}{Source node for each hyperedge, required for
#'       citation or self-association. `NULL` uses the `source` attribute.
#'       Supply a column name, a vector in edge order or named by edge, or a
#'       data frame with `edge` and `source` columns.}
#'     \item{`directed`}{For `"citation"`, keep link directions (`TRUE`) or
#'       use undirected flow (`FALSE`, default).}
#'   }
#'
#'   **IRMM on a hypergraph**
#'
#'   Omit the Infomap projection settings and `trials` for IRMM.
#'
#'   \describe{
#'     \item{`edge_weights`}{Initial positive weight, or one per hyperedge.
#'       `NULL` uses window counts if available and unit weights otherwise.}
#'     \item{`delta`}{Stop when the largest absolute weight change is at most
#'       this value (default `0.01`).}
#'     \item{`max_iter`}{Maximum number of reweighting passes (default `50`).
#'       Check `converged` in the `"runs"` table if a run reaches the limit.}
#'   }
#'
#'   **Memory network** ([hg_communities.net_hon()])
#'   \describe{
#'     \item{`partition`}{Search for modules (`NULL`, default) or evaluate a
#'       supplied partition. Give a vector named by state node or a data
#'       frame with `node` and `community` columns.}
#'     \item{`trials`}{Independent searches (default `10`). With a supplied
#'       partition only the first-order comparison uses these trials.}
#'     \item{`teleportation`}{Probability of teleportation in [0, 1), default
#'       `0.15`.}
#'     \item{`seed`}{Integer seed for random node order (default `1`).}
#'   }
#' @return An `hg_communities` object (hypergraph) or a
#'   `hypergraphs_memory_communities` object (memory network); read either with
#'   [hg_get()]. Any other input raises `hypergraphs_bad_input`.
#' @examples
#' if (requireNamespace("igraph", quietly = TRUE)) {
#'   members <- data.frame(node = letters[1:6], team = rep(1:2, each = 3))
#'   h <- hypergraph(members, node = "node", hyperedge = "team")
#'   fit <- hg_communities(h, n_runs = 2, seeds = 1:2, trials = 2,
#'                         method = "association", duplicate_edges = "collapse",
#'                         self_association = TRUE, edge_source = c("a", "d"))
#'   hg_get(fit, what = "runs", sort_by = "n_communities", top = 1)
#'   links <- hg_communities(h, method = "citation", directed = TRUE,
#'                           edge_source = c("a", "d"), n_runs = 2, trials = 2)
#'   irmm <- hg_communities(h, type = "irmm", n_runs = 2, max_iter = 50)
#'   hg_get(irmm, what = "runs", converged = TRUE)
#' }
#'
#' seqs <- list(c("a", "h", "b", "a", "h", "b", "a"),
#'              c("c", "h", "d", "c", "h", "d", "c"))
#' comm <- hg_communities(hon(seqs, max_order = 2L), trials = 2L)
#' hg_get(comm)
#' @export
hg_communities <- function(x, ...) {
  UseMethod("hg_communities")
}

#' @rdname hg_communities
#' @export
hg_communities.default <- function(x, ...) {
  .ho_no_method(x, "hg_communities",
                "a hypergraph (net_hg) or a memory network (net_hon)")
}

#' Permutation comparison of two groups
#'
#' Compare node centralities between groups of hyperedges or compare
#' transition probabilities between groups of sequences. Permutations
#' test the group differences. Hypergraph comparisons also report
#' bootstrap confidence intervals.
#'
#' @param x A group model from [hon()] with `group`, or a `net_hg`.
#' @param ... For a hypergraph, name the grouping attribute with `group`.
#'   For a memory network, fit [hon()] with `group` first.
#'
#'   **Both inputs**
#'   \describe{
#'     \item{`groups`}{Two group names in subtraction order (first minus
#'       second). Omit when there are exactly two groups.}
#'     \item{`n_perm`}{Number of label permutations, at least 2 (default
#'       `1000`).}
#'     \item{`alpha`}{Cutoff for the `significant` flag on Benjamini-Hochberg
#'       adjusted p-values (default `0.05`).}
#'     \item{`seed`}{Optional integer seed (default `NULL`) for reproducible
#'       resampling.}
#'   }
#'
#'   **Hypergraph** ([hg_compare.net_hg()])
#'   \describe{
#'     \item{`group`}{Required name of the hyperedge attribute holding group
#'       labels. Inspect attributes with `hg_get(x, what = "edge_data")`.}
#'     \item{`cluster`}{Attribute identifying independent clusters, such as
#'       students. Leave `NULL` for independent units.}
#'     \item{`unit`}{Attribute identifying units that carry a single group
#'       label, such as prompts containing several messages. Each unit must
#'       belong to one cluster. `NULL` treats each hyperedge as a unit.}
#'     \item{`type`}{One or more of `"degree"`, `"clique"` and `"pagerank"`.
#'       The default compares all three.}
#'     \item{`n_boot`}{Number of bootstrap draws, at least 2 (default
#'       `1000`).}
#'     \item{`level`}{Confidence level for the bootstrap intervals (default
#'       `0.95`).}
#'     \item{`damping`}{PageRank link-following probability (default
#'       `0.85`).}
#'   }
#'
#'   **Grouped memory networks** ([hg_compare.hypergraphs_memory_group()])
#'   \describe{
#'     \item{`parallel`}{Evaluate permutations in parallel when `TRUE`
#'       (default `FALSE`). Windows runs serially.}
#'     \item{`n_cores`}{Workers for parallel evaluation (default `2`).}
#'   }
#' @return A result object read with [hg_get()]: a `hypergraphs_comparison`
#'   for a group model, a `hypergraphs_hg_comparison` for a hypergraph. Any
#'   other input raises `hypergraphs_bad_input`.
#' @examples
#' moves <- data.frame(
#'   message = rep(paste0("m", 1:16), each = 2),
#'   code = rep(c("plan", "ask", "plan", "check", "ask", "check",
#'                "plan", "ask"), 4),
#'   level = rep(c("high", "high", "low", "low"), 8)
#' )
#' moves$student <- rep(paste0("s", 1:8), each = 4)
#' messages <- hypergraph(moves, node = "code", hyperedge = "message")
#' fit <- hg_compare(messages, group = "level", groups = c("high", "low"),
#'                   cluster = "student", n_perm = 99, n_boot = 99, seed = 1)
#' hg_get(fit, measure = "degree")
#'
#' paths <- c(rep(list(c("a", "b", "c", "a")), 4),
#'            rep(list(c("a", "b", "d", "a")), 4))
#' net <- hon(paths, group = rep(c("A", "B"), each = 4), max_order = 2)
#' hg_get(hg_compare(net, n_perm = 19, seed = 1), what = "global")
#' @export
hg_compare <- function(x, ...) {
  UseMethod("hg_compare")
}

#' @rdname hg_compare
#' @export
hg_compare.default <- function(x, ...) {
  .ho_no_method(x, "hg_compare", paste0(
    "a group model (hon(data, ..., group = <column or labels>)) ",
    "or a hypergraph (net_hg)"))
}

#' Hypergeometric anomalies of paths or of co-occurring node pairs
#'
#' Find node pairs that occur together unusually often or rarely in a
#' hypergraph, or paths with unusual counts in sequences. The reference
#' distribution preserves node strengths in expectation.
#'
#' @param x A hypergraph (`net_hg`), a long event table, a wide table,
#'   a list of sequences or a model carrying sequences. See [sequence-input].
#' @param ... Named scoring options for `hypa()`. The plot method accepts
#'   only the explicit arguments shown in Usage.
#'
#'   **Both inputs**
#'   \describe{
#'     \item{`min_count`}{Minimum observed count for an over-representation
#'       flag or expected count for an under-representation flag (positive
#'       integer, default `5`).}
#'     \item{`alpha`}{Threshold for adjusted tail scores, strictly between 0
#'       and 0.5 (default `0.05`).}
#'     \item{`p_adjust`}{A [stats::p.adjust()] method such as `"BH"` or
#'       `"none"` (default). Adjustment is separate for each tail and each
#'       path order. The strict upper tail excludes the observed count, so
#'       even adjusted over-representation flags are exploratory.}
#'   }
#'
#'   **Hypergraph pairs** ([hypa.net_hg()])
#'   \describe{
#'     \item{`top`}{Number of scored pairs to keep, strongest evidence of
#'       over-representation first. `NULL` keeps every scored pair. The
#'       separate `top` argument to `plot()` limits the displayed paths.}
#'   }
#'
#'   **Sequence paths** ([hypa.default()])
#'   \describe{
#'     \item{`order`}{One or more distinct positive integers. Order `2`
#'       (default) scores paths of three states.}
#'     \item{`type`}{Show `"all"` anomalies (default), `"over"` or `"under"`.
#'       This sets the default view for [hg_get()].}
#'     \item{`order_by`}{Rank anomalies by adjusted tail score (`"sig"`,
#'       default), deviation in observed-to-expected ratio (`"ratio"`),
#'       observed count (`"freq"`) or path name (`"path"`).}
#'     \item{`n`}{Maximum rows to print (default `10`). Read every
#'       scored path with `hg_get(fit, what = "scores")`.}
#'   }
#'
#'   **Long event tables** ([sequence-input])
#'   \describe{
#'     \item{`action`}{For a long event table, name the column of observed
#'       states. Leave the column arguments `NULL` for wide tables, lists or
#'       models.}
#'     \item{`actor`}{Column name or names identifying an actor. With `NULL`,
#'       events are pooled across actors.}
#'     \item{`time`}{Column of timestamps, Unix times or positions. The
#'       default `NULL` keeps row order.}
#'     \item{`session`}{Column name or names that separate sessions within
#'       each actor. The default `NULL` uses no session identifier.}
#'     \item{`time_threshold`}{Start a sequence when a time gap exceeds this
#'       many seconds. The default is `900` (15 minutes). Use `FALSE` to
#'       disable gap splitting.}
#'     \item{`timezone`}{Time zone for timestamps that lack one. The default
#'       is `"UTC"`.}
#'   }
#' @return For a `net_hg`, a base `data.frame` with one row per scored node
#'   pair, its observed and expected co-occurrence and the over- and
#'   under-representation p-values (see `hypa.net_hg()`). For sequences, a
#'   `net_hypa` object whose tables, the anomalous paths and every scored
#'   path, are read with [hg_get()] (see `hypa.default()`).
#' @references
#' LaRock, T., Nanumyan, V., Scholtes, I., Casiraghi, G., Eliassi-Rad, T.,
#' and Schweitzer, F. (2020). HYPA: Efficient detection of path anomalies in
#' time series data on networks. *Proceedings of the 2020 SIAM International
#' Conference on Data Mining*, 460-468. \doi{10.1137/1.9781611976236.52}
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' fit <- hypa(seqs, order = 2, min_count = 1, p_adjust = "BH")
#' hg_get(fit, what = "scores", top = 3)
#'
#' events <- data.frame(id = rep(1:2, each = 12), trial = rep(1:4, each = 6),
#'                      step = rep(1:6, 4), state = unlist(seqs))
#' fit <- hypa(events, action = "state", actor = "id", session = "trial",
#'             time = "step", order = 2, min_count = 1)
#' hg_get(fit, what = "scores", top = 3)
#'
#' h <- hypergraph_window(seqs, window = 3)
#' hypa(h, min_count = 1, top = 3)
#' @export
hypa <- function(x, ...) {
  UseMethod("hypa")
}

#' Path anomalies (HYPA) in sequences
#'
#' The sequence method of [hypa()]. Builds the De Bruijn graph of order
#' `order` from the sequences and scores every possible path of
#' `order + 1` states (every observed path, plus every unobserved path that
#' the observed transitions permit) against a hypergeometric null whose
#' propensities are fitted so that the expected counts preserve the in- and
#' out-strength of every De Bruijn node (LaRock et al. 2020). Paths observed
#' far more often than the null predicts are over-represented, far less
#' often under-represented. A path is under-represented when the lower
#' tail \eqn{P(X \le f)} of its observed count \eqn{f}, adjusted by
#' `p_adjust`, is below `alpha`, and otherwise over-represented when the
#' strict upper tail \eqn{P(X > f)}, adjusted the same way, is below
#' `alpha`.
#'
#' @param x Sequences in any form described in [sequence-input]: a long
#'   event table (with `action`), a wide data.frame, a list of vectors, or a
#'   model object carrying its sequences.
#' @param order Integer (or integer vector) of De Bruijn orders. Default
#'   `2`.
#' @param alpha Screening threshold for the anomaly labels, in (0, 0.5).
#'   Default `0.05`.
#' @param min_count Single whole number >= 1. A path is over-represented
#'   only if it is observed at least `min_count` times and under-represented
#'   only if it is expected at least `min_count` times, so a path that never
#'   occurs can still be under-represented. Default `5`.
#' @param p_adjust Multiplicity correction: any [stats::p.adjust] method or
#'   `"none"`. Default `"none"`: LaRock et al. (2020) classify against
#'   `alpha` without correction. Adjustments apply separately to each tail
#'   within each order over every possible path. The strict upper tail
#'   excludes the observed count. For discrete counts this can yield
#'   too many flags under the null, so `"BH"` does not guarantee false
#'   discovery rate control for over-represented paths.
#' @param type Which anomalous paths the printed result lists: `"all"`
#'   (default), `"over"` (paths observed more often than expected) or
#'   `"under"` (less often).
#' @param order_by How the printed paths are ordered: `"sig"` (default,
#'   smallest adjusted tail score for the flagged direction first), `"ratio"` (largest
#'   deviation first: highest observed/expected ratio for over-represented
#'   paths, lowest for under-represented ones), `"freq"` (most observed
#'   first) or `"path"` (alphabetical).
#' @param n Maximum number of rows printed for the selected view (default
#'   `10`). With `type = "all"`, the limit applies across both directions.
#'   `print(fit, n = NULL)` uses the limit set in `hypa()`. Set `top` in
#'   [hg_get()] to limit the returned rows.
#' @inheritParams hon
#' @param ... Leave empty for `hypa()` on sequences. The pair filter `top`
#'   raises `hypergraphs_bad_input` here. `print()` ignores extra arguments.
#' @return A `net_hypa` object (also a `cograph_network`) that prints the
#'   selected anomalous paths. `type`, `order_by` and `n` change only what is
#'   printed. `type` and `order_by` also set the default view for [hg_get()].
#'   Every path is scored. Read the
#'   tables with [hg_get()]: the anomalous paths (`what = "anomalies"`, the
#'   default), every scored path (`"scores"`), the over- or under-represented
#'   ones (`"over"`, `"under"`), or the anomalous paths as pathways
#'   (`"pathways"`).
#' @references
#' LaRock, T., Nanumyan, V., Scholtes, I., Casiraghi, G., Eliassi-Rad, T.,
#' and Schweitzer, F. (2020). HYPA: Efficient detection of path anomalies in
#' time series data on networks. *Proceedings of the 2020 SIAM International
#' Conference on Data Mining*, 460-468. \doi{10.1137/1.9781611976236.52}
#' @seealso [hypa.net_hg()] for the same null on hypergraph co-occurrence.
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' fit <- hypa(seqs, order = 2, min_count = 1, type = "over")
#' fit
#' hg_get(fit)
#' @export
hypa.default <- function(x, order = 2L, alpha = 0.05, min_count = 5L,
                            p_adjust = "none",
                            type = c("all", "over", "under"),
                            order_by = c("sig", "ratio", "freq", "path"),
                            n = 10L, action = NULL, actor = NULL,
                            time = NULL, session = NULL,
                            time_threshold = 900, timezone = "UTC", ...) {
  .ho_no_dots(..., .for = "sequences")
  type <- match.arg(type)
  order_by <- match.arg(order_by)
  # checked here so a bad value raises the package's classed condition;
  # the values themselves go to the estimator unchanged
  n <- .ho_check_count(n, "n")
  .ho_check_count(min_count, "min_count")
  .ho_check_number(alpha, "alpha", min = 0, max = 0.5)
  if (alpha <= 0 || alpha >= 0.5) {
    .ho_bad_input("`alpha` must be one number in (0, 0.5)")
  }
  if (!is.numeric(order) || is.factor(order) || !length(order) ||
      anyNA(order) || any(!is.finite(order)) || any(order < 1) ||
      any(order > .Machine$integer.max) || anyDuplicated(round(order)) ||
      any(abs(order - round(order)) > sqrt(.Machine$double.eps))) {
    .ho_bad_input("`order` must be one or more distinct positive integers in range")
  }
  if (!is.character(p_adjust) || length(p_adjust) != 1L || is.na(p_adjust) ||
      !p_adjust %in% stats::p.adjust.methods) {
    .ho_bad_input(sprintf("`p_adjust` must be one of %s",
                          paste(sprintf("\"%s\"", stats::p.adjust.methods),
                                collapse = ", ")))
  }
  data <- .ho_sequence_input(x, action = action, actor = actor, time = time,
                             session = session,
                             time_threshold = time_threshold,
                             timezone = timezone)
  if (inherits(data, c("netobject", "tna", "cograph_network")) &&
      is.null(data$data)) {
    .ho_bad_input(sprintf(paste0(
      "hypa() on sequences needs the sequences themselves: this %s carries ",
      "no sequence data ($data)"), class(data)[1L]))
  }
  data <- .hon_estimator_input(data)
  fit <- Nestimate::build_hypa(data, order = order, alpha = alpha,
                               min_count = min_count, p_adjust = p_adjust)
  structure(fit, class = c("hypergraphs_hypa", class(fit)),
            hypa_view = list(type = type, order_by = order_by,
                             n = as.integer(n)))
}

#' @rdname result-summary
#' @export
summary.hypergraphs_hypa <- function(object, ...) .ho_summary(object)

#' @rdname hypa.default
#' @export
print.hypergraphs_hypa <- function(x, n = NULL, ...) {
  view <- attr(x, "hypa_view")
  orders <- paste(x$order, collapse = ", ")
  cat(sprintf(paste0("Path anomalies (HYPA, order%s %s): %d of %d paths ",
                     "anomalous at alpha = %s (%d over, %d under, %s)\n"),
              if (length(x$order) == 1L) "" else "s", orders,
              x$n_anomalous, x$n_edges, format(x$alpha), x$n_over,
              x$n_under, x$p_adjust))
  .ho_print_table(x, n %||% view$n %||% 10L)
  invisible(x)
}

#' @rdname hg_get.net_hypa
#' @export
hg_get.hypergraphs_hypa <- function(x, ...) NextMethod()

#' @rdname hypa
#' @param y Unused.
#' @param top For `plot()`: the number of anomalous paths to plot, with the
#'   smallest adjusted tail scores first. Default `20`.
#' @return `plot()` of a HYPA on sequences returns a ggplot with one row per
#'   flagged path among the first `top`. A segment connects the count
#'   the null model expects (open circle) to the observed count (filled
#'   point), on a square-root axis, with over- and under-represented paths
#'   told apart by shape and colour.
#' @export
plot.hypergraphs_hypa <- function(x, y, top = 20L, ...) {
  .ho_no_dots(..., .for = "plot() of a HYPA result")
  top <- .ho_check_count(top, "top")
  paths <- hg_get(x)
  if (nrow(paths) == 0L) .ho_bad_input("no anomalous path to plot")
  paths <- utils::head(paths[.ho_order(paths$p_adj, paths$path), , drop = FALSE], top)
  paths$path <- factor(paths$path, levels = rev(paths$path))
  paths$direction <- factor(paths$direction, levels = c("over", "under"),
                            labels = c("more than expected", "fewer than expected"))
  ggplot2::ggplot(paths, ggplot2::aes(y = .data$path)) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$expected, xend = .data$count,
                                       yend = .data$path), colour = "#999999") +
    ggplot2::geom_point(ggplot2::aes(x = .data$expected), shape = 21,
                        fill = "white", colour = "#333333", size = 2.2) +
    ggplot2::geom_point(ggplot2::aes(x = .data$count, colour = .data$direction,
                                     shape = .data$direction), size = 2.6) +
    ggplot2::scale_colour_manual(values = c("#D55E00", "#0072B2"), drop = FALSE) +
    ggplot2::scale_shape_manual(values = c(17, 15), drop = FALSE) +
    ggplot2::scale_x_sqrt() +
    ggplot2::labs(x = "number of paths (open circle: expected; filled: observed)",
                  y = NULL, colour = NULL, shape = NULL,
                  title = sprintf("%d flagged paths ranked by adjusted tail score", nrow(paths))) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
}
