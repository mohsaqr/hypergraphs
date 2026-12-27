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

#' Centrality measures for hypergraphs and memory networks
#'
#' Compute centrality measures for the nodes of a hypergraph or the states
#' of a memory network. For example, PageRank measures the importance of
#' nodes through a random walk on hyperedges or projects higher-order
#' PageRank scores onto the states of a sequence.
#'
#' @param x A `net_hg` or `net_hon` object.
#' @param ... Additional arguments specific to the class of `x`, as
#'   described below. Use `sort_by` to rank the results before limiting
#'   the number of rows with `n` or `top`.
#'
#'   **Hypergraphs** ([hg_centrality.net_hg()])
#'   \describe{
#'     \item{`type`}{Character vector specifying one or more centrality
#'       measures: `"clique"` (default), `"Z"`, `"H"`, `"pagerank"`,
#'       `"subhypergraph"` or `"katz"`. Z and H centrality require
#'       hyperedges of equal size.}
#'     \item{`sort_by`}{Centrality measure by which to sort nodes in
#'       decreasing order. Ties are broken by node name. If `NULL`, the
#'       original node order is retained.}
#'     \item{`n`}{Number of rows to retain after sorting. Use `Inf` to
#'       return all nodes.}
#'     \item{`normalize`}{Logical. If `TRUE` (default), normalize scores
#'       to unit Euclidean norm. If `FALSE`, clique centrality scores
#'       have a maximum of 1. PageRank scores always sum to 1, and
#'       subhypergraph centrality scores remain on the log scale.}
#'     \item{`max_iter`}{Maximum number of iterations for Z and H
#'       centrality. Defaults to `1000`.}
#'     \item{`tol`}{Convergence tolerance for Z and H centrality.
#'       Iteration stops when the L1 change falls below this value.
#'       Defaults to `1e-8`.}
#'     \item{`damping`}{Probability of following a link in PageRank,
#'       between 0 and 1. Defaults to `0.85`.}
#'     \item{`edge_weights`}{Positive numeric scalar or vector of weights
#'       for PageRank, with one weight per hyperedge if a vector is
#'       supplied. If `NULL`, use window counts when available and
#'       dispersion-based weights otherwise. Binary incidence gives
#'       unit weights.}
#'     \item{`alpha`}{Attenuation parameter required for Katz centrality.
#'       Must be positive and less than the reciprocal of the largest
#'       eigenvalue of the adjacency matrix.}
#'   }
#'
#'   **Memory networks** ([hg_centrality.net_hon()])
#'   \describe{
#'     \item{`type`}{Character vector specifying one or more centrality
#'       measures: `"pagerank"`, `"betweenness"` or `"closeness"`.
#'       By default, all three measures are computed.}
#'     \item{`project`}{Logical. If `TRUE` (default), return one row per
#'       state. If `FALSE`, return one row per higher-order node.}
#'     \item{`projection`}{Method for projecting PageRank scores onto
#'       states. Use `"scaled"` (default) to divide each score among
#'       the states in its path, `"last"` or `"first"` to assign the
#'       score to the last or first state, respectively, or `"all"` to
#'       assign the full score to every state in the path. With `"all"`,
#'       the sum of the projected scores may exceed 1.}
#'     \item{`weighted`}{Logical. If `FALSE` (default), compute PageRank
#'       using binary links. If `TRUE`, use the fitted edge weights.}
#'     \item{`damping`}{Probability of following a link in PageRank.
#'       Must be strictly between 0 and 1. Defaults to `0.85`.}
#'     \item{`max_iter`}{Maximum number of PageRank iterations.
#'       Defaults to `1000`.}
#'     \item{`tol`}{Convergence tolerance for PageRank.
#'       Defaults to `1e-12`.}
#'     \item{`max_paths`}{Maximum number of shortest paths to enumerate
#'       when computing betweenness centrality. An error is raised if
#'       this limit is exceeded. Defaults to `1e6`.}
#'     \item{`sort_by`}{Centrality measure by which to sort the results
#'       in decreasing order. If `NULL`, sort by state or node name.}
#'     \item{`top`}{Number of rows to retain after sorting. If `NULL`,
#'       return all rows.}
#'   }
#' @return A base `data.frame` with one row per node or state and one
#'   column per requested centrality measure. An input of an unsupported
#'   class raises a `hypergraphs_bad_input` error.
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

#' Community detection in hypergraphs and memory networks
#'
#' Detect communities in a hypergraph or a memory network. For
#' hypergraphs, fit multiple community partitions and select the partition
#' with the highest mean adjusted mutual information with the other
#' partitions. For memory networks, identify modules of state nodes and
#' determine which physical states belong to multiple modules.
#'
#' @param x A `net_hg` or `net_hon` object.
#' @param ... Additional arguments specific to the input network and
#'   community detection algorithm, as described below. Both hypergraph
#'   algorithms require the suggested package \pkg{igraph}.
#'
#'   **Hypergraphs** ([hg_communities.net_hg()])
#'   \describe{
#'     \item{`type`}{Community detection algorithm. Use `"infomap"`
#'       (default) to apply Infomap to a pairwise projection, or `"irmm"`
#'       to iteratively reweight hyperedges and refit the partition using
#'       the Louvain algorithm.}
#'     \item{`n_runs`}{Number of independent fits.
#'       Defaults to `50`.}
#'     \item{`seeds`}{Integer vector containing one random seed per fit.
#'       If `NULL`, use `seq_len(n_runs)`.}
#'     \item{`parallel`}{Logical. If `TRUE`, run fits in parallel.
#'       Defaults to `FALSE`. On Windows, fits are always run serially.}
#'     \item{`n_cores`}{Number of workers for parallel execution.
#'       Defaults to `2`.}
#'   }
#'
#'   **Infomap for hypergraphs** ([pairwise_network()])
#'   \describe{
#'     \item{`trials`}{Number of Infomap searches within each run.
#'       Defaults to `100`.}
#'     \item{`method`}{Projection method. Use `"association"` (default)
#'       to create links between hyperedge members, or `"citation"` to
#'       create links from a source node to hyperedge members.}
#'     \item{`duplicate_edges`}{How to handle hyperedges with identical
#'       member sets. Use `"count"` (default) to count each occurrence,
#'       or `"collapse"` to count each distinct member set once.}
#'     \item{`self_association`}{Logical. For `"association"` projections,
#'       include a source-to-member term if `TRUE`.
#'       Defaults to `FALSE`.}
#'     \item{`edge_source`}{Source node for each hyperedge. Required for
#'       citation projections or self-association. Supply a column name,
#'       a vector in hyperedge order or named by hyperedge, or a data
#'       frame with `edge` and `source` columns. If `NULL`, use the
#'       `source` attribute.}
#'     \item{`directed`}{Logical. For `"citation"` projections, preserve
#'       link directions if `TRUE`, or use undirected flow if `FALSE`
#'       (default).}
#'   }
#'
#'   **IRMM for hypergraphs**
#'
#'   When using IRMM, omit the Infomap-specific projection arguments
#'   and `trials`.
#'
#'   \describe{
#'     \item{`edge_weights`}{Initial positive weight, supplied as a
#'       scalar or a vector with one weight per hyperedge. If `NULL`,
#'       use window counts when available and unit weights otherwise.}
#'     \item{`delta`}{Convergence tolerance for hyperedge weights.
#'       Iteration stops when the largest absolute change in weight is
#'       less than or equal to this value. Defaults to `0.01`.}
#'     \item{`max_iter`}{Maximum number of reweighting iterations.
#'       Defaults to `50`. If a run reaches this limit, check the
#'       `converged` column of the `"runs"` table to determine whether
#'       it has converged.}
#'   }
#'
#'   **Memory networks** ([hg_communities.net_hon()])
#'   \describe{
#'     \item{`partition`}{Community partition to evaluate. If `NULL`
#'       (default), search for modules. Otherwise, supply a vector
#'       named by state node or a data frame with `node` and
#'       `community` columns.}
#'     \item{`trials`}{Number of independent searches.
#'       Defaults to `10`. If a partition is supplied, these trials
#'       are used only for the first-order comparison.}
#'     \item{`teleportation`}{Teleportation probability. Must be greater
#'       than or equal to 0 and less than 1. Defaults to `0.15`.}
#'     \item{`seed`}{Integer seed used to randomize node order.
#'       Defaults to `1`.}
#'   }
#' @return An object of class `hg_communities` for a hypergraph or
#'   `hypergraphs_memory_communities` for a memory network. Use
#'   [hg_get()] to extract results from either object. An input of an
#'   unsupported class raises a `hypergraphs_bad_input` error.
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
#' # sequences simulated with four planted communities
#' ring_hon <- hon(ring_sequences, max_order = 2L)
#' comm <- hg_communities(ring_hon, trials = 2L, seed = 1)
#' hg_get(comm, what = "modules")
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

#' Permutation tests for differences between two groups
#'
#' Compare node centralities between groups of hyperedges or transition
#' probabilities between groups of sequences. Group differences are tested
#' using permutations of group labels. Hypergraph comparisons also provide
#' bootstrap confidence intervals.
#'
#' @param x A grouped memory network fitted with [hon()] using the `group`
#'   argument, or a hypergraph of class `net_hg`.
#' @param ... Additional arguments passed to the comparison method.
#'   The available arguments depend on the class of `x`.
#'
#'   **Arguments for both methods**
#'   \describe{
#'     \item{`groups`}{Two group names specifying the direction of the
#'       comparison (first group minus second group). May be omitted if
#'       there are exactly two groups.}
#'     \item{`n_perm`}{Number of permutations of group labels. Must be at
#'       least 2. Defaults to `1000`.}
#'     \item{`alpha`}{Significance threshold applied to Benjamini-Hochberg
#'       adjusted p-values to determine the `significant` flag.
#'       Defaults to `0.05`.}
#'     \item{`seed`}{An integer seed for reproducible resampling.
#'       Defaults to `NULL`.}
#'   }
#'
#'   **Hypergraph arguments** ([hg_compare.net_hg()])
#'   \describe{
#'     \item{`group`}{Name of the hyperedge attribute containing group
#'       labels. Required. Available attributes can be inspected with
#'       `hg_get(x, what = "edge_data")`.}
#'     \item{`cluster`}{Name of the attribute identifying independent
#'       clusters, such as students. Use `NULL` when units are independent.}
#'     \item{`unit`}{Name of the attribute identifying units that share a
#'       single group label, such as prompts containing multiple messages.
#'       Each unit must belong to a single cluster. Use `NULL` to treat
#'       each hyperedge as a separate unit.}
#'     \item{`type`}{One or more centrality measures: `"degree"`,
#'       `"clique"` and `"pagerank"`. By default, all three are compared.}
#'     \item{`n_boot`}{Number of bootstrap draws. Must be at least 2.
#'       Defaults to `1000`.}
#'     \item{`level`}{Confidence level for bootstrap confidence intervals.
#'       Defaults to `0.95`.}
#'     \item{`damping`}{Probability of following a link in PageRank.
#'       Defaults to `0.85`.}
#'   }
#'
#'   **Grouped memory network arguments**
#'   ([hg_compare.hypergraphs_memory_group()])
#'   \describe{
#'     \item{`parallel`}{Logical. If `TRUE`, permutations are evaluated in
#'       parallel. Defaults to `FALSE`. On Windows, permutations are
#'       always evaluated serially.}
#'     \item{`n_cores`}{Number of workers used for parallel evaluation.
#'       Defaults to `2`.}
#'   }
#' @return An object of class `hypergraphs_comparison` for a grouped memory
#'   network, or `hypergraphs_hg_comparison` for a hypergraph. Use [hg_get()]
#'   to extract the comparison results. Unsupported inputs raise a
#'   `hypergraphs_bad_input` error.
#' @examples
#' moves <- data.frame(
#'   message = rep(paste0("m", 1:16), each = 2),
#'   code = c("plan", "ask", "plan", "check", "ask", "check", "plan", "ask",
#'            "ask", "check", "plan", "check", "plan", "ask", "plan", "check",
#'            "plan", "ask", "plan", "ask", "ask", "check", "plan", "check",
#'            "ask", "check", "plan", "ask", "plan", "ask", "plan", "check"),
#'   student = rep(paste0("s", 1:4), each = 8),
#'   level = rep(c("high", "high", "low", "low"), 8)
#' )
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

#' Hypergeometric anomaly detection for paths and node pairs
#'
#' Identify node pairs that co-occur more or less often than expected in a
#' hypergraph, or paths that occur more or less often than expected in a
#' set of sequences. The reference distribution preserves node strengths
#' in expectation.
#'
#' @param x A hypergraph of class `net_hg`, a long event table, a wide
#'   table, a list of sequences or a model containing sequences.
#'   See [sequence-input] for supported sequence formats.
#' @param ... Additional named arguments controlling anomaly scoring in
#'   `hypa()`. The plot method accepts only the arguments listed explicitly
#'   in its usage.
#'
#'   **Arguments for both methods**
#'   \describe{
#'     \item{`min_count`}{Minimum observed count required to flag
#'       over-representation, or minimum expected count required to flag
#'       under-representation. Must be a positive integer.
#'       Defaults to `5`.}
#'     \item{`alpha`}{Threshold for adjusted tail scores. Must be strictly
#'       between 0 and 0.5. Defaults to `0.05`.}
#'     \item{`p_adjust`}{Multiple-testing adjustment method supported by
#'       [stats::p.adjust()], such as `"BH"` or `"none"`.
#'       Defaults to `"none"`. Adjustment is performed separately for each
#'       tail and path order. Because the strict upper tail excludes the
#'       observed count, over-representation flags should be interpreted
#'       as exploratory, even after adjustment.}
#'   }
#'
#'   **Hypergraph arguments** ([hypa.net_hg()])
#'   \describe{
#'     \item{`top`}{Number of scored node pairs to retain, ranked from
#'       strongest to weakest evidence of over-representation. Use `NULL`
#'       to retain all scored pairs. The separate `top` argument to
#'       `plot()` controls the number of paths displayed.}
#'   }
#'
#'   **Sequence arguments** ([hypa.default()])
#'   \describe{
#'     \item{`order`}{One or more distinct positive integers specifying
#'       the path orders to score. The default, `2`, corresponds to paths
#'       consisting of three states.}
#'     \item{`type`}{Type of anomaly to display: `"all"` (default),
#'       `"over"` for over-represented paths or `"under"` for
#'       under-represented paths. Determines the default view returned
#'       by [hg_get()].}
#'     \item{`order_by`}{Criterion used to rank anomalies: adjusted tail
#'       score (`"sig"`, the default), deviation in the observed-to-expected
#'       ratio (`"ratio"`), observed count (`"freq"`) or path name
#'       (`"path"`).}
#'     \item{`n`}{Maximum number of rows to print. Defaults to `10`.
#'       Use `hg_get(fit, what = "scores")` to retrieve all scored paths.}
#'   }
#'
#'   **Long event table arguments** ([sequence-input])
#'   \describe{
#'     \item{`action`}{Name of the column containing the observed states.
#'       Leave the column arguments set to `NULL` for wide tables, lists
#'       of sequences or models.}
#'     \item{`actor`}{Name of one or more columns identifying actors.
#'       If `NULL`, events are pooled across actors.}
#'     \item{`time`}{Name of the column containing timestamps, Unix times
#'       or event positions. The default, `NULL`, preserves the original
#'       row order.}
#'     \item{`session`}{Name of one or more columns identifying separate
#'       sessions within each actor. Defaults to `NULL`, which uses no
#'       session identifier.}
#'     \item{`time_threshold`}{Maximum time gap, in seconds, between
#'       consecutive events in a sequence. A new sequence begins when
#'       the gap exceeds this threshold. Defaults to `900` (15 minutes).
#'       Use `FALSE` to disable splitting by time gaps.}
#'     \item{`timezone`}{Time zone to use for timestamps without an
#'       explicit time zone. Defaults to `"UTC"`.}
#'   }
#' @return For a hypergraph of class `net_hg`, a base `data.frame` with
#'   one row per scored node pair, containing the observed and expected
#'   co-occurrence counts and the p-values for over- and
#'   under-representation. For sequence inputs, an object of class
#'   `net_hypa`. Use [hg_get()] to extract tables of anomalous paths or
#'   all scored paths.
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

#' Detect path anomalies (HYPA) in sequences
#'
#' The sequence method of [hypa()] constructs a De Bruijn graph of order
#' `order` from the input sequences and evaluates every possible path of
#' `order + 1` states. This includes both observed paths and unobserved
#' paths permitted by the observed transitions. Path counts are evaluated
#' against a hypergeometric null model whose propensities are fitted so
#' that the expected counts preserve the in-strength and out-strength of
#' each De Bruijn graph node.
#'
#' Paths that occur more or less frequently than expected under the null
#' model are classified as over-represented or under-represented,
#' respectively. A path is classified as under-represented if the lower
#' tail probability \eqn{P(X \le f)} for its observed count \eqn{f},
#' adjusted according to `p_adjust`, is below `alpha`. Otherwise, it is
#' classified as over-represented if the adjusted strict upper tail
#' probability \eqn{P(X > f)} is below `alpha`. Both classifications are
#' subject to the minimum count requirements specified by `min_count`.
#'
#' @param x Sequences in any format described in [sequence-input]: a long
#'   event table whose state column is named with `action`, a wide data frame, a list of
#'   vectors, or a model object containing its sequences.
#' @param order An integer or integer vector specifying the orders of the
#'   De Bruijn graphs. Default `2`.
#' @param alpha Threshold for classifying anomalous paths, strictly between
#'   0 and 0.5. Default `0.05`.
#' @param min_count A single whole number greater than or equal to 1.
#'   An over-represented path must have an observed count of at least
#'   `min_count`, whereas an under-represented path must have an expected
#'   count of at least `min_count`. Thus, a path that is never observed
#'   can still be classified as under-represented. Default `5`.
#' @param p_adjust Method for multiple testing adjustment. Any method
#'   supported by [stats::p.adjust], or `"none"` (default), which compares
#'   the unadjusted tail probabilities directly with `alpha`. Adjustments
#'   are applied separately to each tail and each order across all
#'   possible paths. The strict upper tail excludes the observed count.
#'   For discrete counts, this can result in too many paths being flagged
#'   under the null model. Consequently, `"BH"` does not guarantee false
#'   discovery rate control for over-represented paths.
#' @param type Which anomalous paths to display: `"all"` (default) for
#'   both directions, `"over"` for over-represented paths, or `"under"`
#'   for under-represented paths.
#' @param order_by How to order the displayed paths: `"sig"` (default)
#'   sorts by the adjusted tail score for the flagged direction,
#'   smallest first; `"ratio"` sorts by the observed-to-expected count
#'   ratio, highest first for over-represented paths and lowest first
#'   for under-represented paths; `"freq"` sorts by observed count,
#'   highest first; and `"path"` sorts paths alphabetically.
#' @param n Maximum number of rows to print for the selected view.
#'   Default `10`. When `type = "all"`, the limit applies to both
#'   directions combined. Use `print(fit, n = NULL)` to retain the limit
#'   specified in `hypa()`. To limit the number of rows returned by
#'   [hg_get()], use its `top` argument.
#' @inheritParams hon
#' @param ... Additional arguments. Must be empty when calling `hypa()`
#'   on sequences. The pair filter `top` is not supported and raises a
#'   `hypergraphs_bad_input` error. Extra arguments to `print()` are ignored.
#' @return An object of class `net_hypa`, which also inherits from
#'   `cograph_network`. Its print method displays the selected anomalous
#'   paths. The arguments `type`, `order_by` and `n` control the printed
#'   output without affecting which paths are scored. The arguments
#'   `type` and `order_by` also determine the default view returned by
#'   [hg_get()].
#'
#'   All possible paths are scored. Use [hg_get()] to retrieve anomalous
#'   paths (`what = "anomalies"`, the default), all scored paths
#'   (`"scores"`), over-represented paths (`"over"`), under-represented
#'   paths (`"under"`), or anomalous paths represented as pathways
#'   (`"pathways"`).
#' @seealso [hypa.net_hg()] for applying the same null model to hypergraph
#'   co-occurrences.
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
  .ho_cat(sprintf(paste0("Path anomalies (HYPA, order%s %s): %d of %s ",
                         "anomalous at alpha = %s (%d over, %d under; %s)\n"),
                  if (length(x$order) == 1L) "" else "s", orders,
                  x$n_anomalous, .ho_n(x$n_edges, "path"), format(x$alpha),
                  x$n_over, x$n_under,
                  if (identical(x$p_adjust, "none")) {
                    "p-values not adjusted"
                  } else {
                    sprintf("p-values adjusted by %s", x$p_adjust)
                  }))
  .ho_print_table(x, n %||% view$n %||% 10L)
  invisible(x)
}

#' @rdname hg_get.net_hypa
#' @export
hg_get.hypergraphs_hypa <- function(x, ...) NextMethod()

#' @rdname hypa
#' @param y Unused.
#' @param top Maximum number of anomalous paths to display in `plot()`,
#'   ordered by adjusted tail score, smallest first. Default `20`.
#' @return The `plot()` method for HYPA results obtained from sequences
#'   returns a `ggplot` object with one row per displayed anomalous path,
#'   up to `top` paths. For each path, a line segment connects the expected
#'   count (open circle) to the observed count (filled point). Counts are
#'   displayed on a square-root scale. Over-represented and
#'   under-represented paths are distinguished by shape and color.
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
