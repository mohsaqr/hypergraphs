# Partition agreement, clustering stability, and seed-label construction.

# Adjusted Rand index (Hubert & Arabie 1985) from two label vectors.
.thg_ari <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  if (n < 2L) return(1)
  sum_ij <- sum(choose(tab, 2))
  sum_a <- sum(choose(rowSums(tab), 2))
  sum_b <- sum(choose(colSums(tab), 2))
  expected <- sum_a * sum_b / choose(n, 2)
  denom <- (sum_a + sum_b) / 2 - expected
  # both partitions trivial (single cluster): identical by construction
  if (abs(denom) < sqrt(.Machine$double.eps)) return(1)
  (sum_ij - expected) / denom
}

# Information-theoretic partition agreement. The adjusted variant follows
# Vinh et al. (2010) and scikit-learn's arithmetic-mean normalization.
.thg_entropy <- function(margin) {
  p <- margin[margin > 0] / sum(margin)
  -sum(p * log(p))
}

.thg_mutual_information <- function(tab) {
  n <- sum(tab)
  rows <- rowSums(tab)
  cols <- colSums(tab)
  nz <- which(tab > 0, arr.ind = TRUE)
  if (!nrow(nz)) return(0)
  nij <- tab[nz]
  sum((nij / n) * log((nij * n) / (rows[nz[, 1L]] * cols[nz[, 2L]])))
}
# Expected mutual information under the hypergeometric (permutation) model
# (Vinh, Epps & Bailey 2010). Every (row margin, column margin) cell
# contributes a sum over its admissible n_ij; all cells are expanded into one
# vector so dhyper() is called once. The cell sums are folded left to right
# (Reduce) rather than with sum(), so the total is accumulated in the same
# order and precision as the cell-by-cell definition.
.thg_expected_mi <- function(tab) {
  n <- sum(tab)
  if (n < 2L) return(0)
  rows <- rowSums(tab)
  cols <- colSums(tab)
  ai <- rep(rows, each = length(cols))
  bj <- rep(cols, times = length(rows))
  lo <- pmax(1, ai + bj - n)
  hi <- pmin(ai, bj)
  keep <- lo <= hi
  if (!any(keep)) return(0)
  ai <- ai[keep]
  bj <- bj[keep]
  lo <- lo[keep]
  width <- hi[keep] - lo + 1
  cell <- rep(seq_along(ai), width)
  nij <- sequence(width, from = lo)
  a <- ai[cell]
  b <- bj[cell]
  term <- stats::dhyper(nij, a, n - a, b) * (nij / n) *
    log((nij * n) / (a * b))
  Reduce(`+`, vapply(split(term, cell), sum, numeric(1L)), 0)
}
.thg_ami <- function(a, b) {
  tab <- table(a, b)
  mi <- .thg_mutual_information(tab)
  emi <- .thg_expected_mi(tab)
  normalizer <- (.thg_entropy(rowSums(tab)) +
                   .thg_entropy(colSums(tab))) / 2
  denominator <- normalizer - emi
  # 0/0 when both labelings are all singletons: the entropies and the
  # expected information agree to rounding, not to the last bit
  if (abs(denominator) < sqrt(.Machine$double.eps)) return(1)
  (mi - emi) / denominator
}

.thg_nmi <- function(a, b) {
  tab <- table(a, b)
  normalizer <- (.thg_entropy(rowSums(tab)) +
                   .thg_entropy(colSums(tab))) / 2
  if (normalizer < .Machine$double.eps) return(1)
  .thg_mutual_information(tab) / normalizer
}

# Extract the label column from a tidy labeling: `predicted`
# (classification results) first, else `cluster` / `community`
# (clustering results: hg_cluster(); hg_communities(), hg_mmsbm()).
.thg_labeling <- function(x, arg, node = NULL, label = NULL) {
  # a fitted model is compared through its one-label-per-node table: a
  # community fit through its medoid partition, a mixed-membership fit
  # through each node's strongest community, a topic model through each
  # document's dominant topic, a text hypergraph through its document table
  x <- if (inherits(x, "hg_communities")) {
    hg_get(x, what = "medoid")
  } else if (inherits(x, "net_hg_mmsbm")) {
    hg_get(x, what = "nodes")
  } else if (inherits(x, "net_hg_topics")) {
    hg_get(x, what = "documents")
  } else if (inherits(x, "text_hypergraph")) {
    hg_get(x, what = "documents")
  } else {
    x
  }
  if (!is.data.frame(x)) {
    .thg_bad_input(sprintf(paste0(
      "`%s` must be a data.frame or a result of hg_cluster(), hg_classify(), ",
      "hg_communities(), hg_mmsbm(), hg_topics() or text_hypergraph(); ",
      "got an object of class %s"), arg, paste(class(x), collapse = "/")))
  }
  if (!is.null(node) &&
      !(is.character(node) && length(node) == 1L && !is.na(node))) {
    .thg_bad_input("`node` must be NULL or a single column name")
  }
  if (!is.null(label) &&
      !(is.character(label) && length(label) == 1L && !is.na(label))) {
    .thg_bad_input("`label` must be NULL or a single column name")
  }
  # a node is named `node`, or `doc` in the text family's document tables
  node <- node %||% c(intersect(c("node", "doc"), names(x)), "node")[[1L]]
  if (!node %in% names(x)) {
    stop(errorCondition(
      sprintf("`%s` has no `%s` column", arg, node),
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  column <- if (is.null(label)) {
    intersect(c("predicted", "cluster", "community", "topic", "block", "label"),
              names(x))
  } else {
    intersect(label, names(x))
  }
  if (length(column) == 0L) {
    stop(errorCondition(
      if (is.null(label)) {
        sprintf(paste0("`%s` has no `predicted`, `cluster`, `community`, `topic`, `block` or `label` ",
                       "column; pass a result from hg_cluster(), ",
                       "hg_classify(), a ",
                       "table of known labels, or name the column with `label`"), arg)
      } else {
        sprintf("`%s` has no `%s` column", arg, label)
      },
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  # node names are the join key: checked after coercion to character, so a
  # missing name never matches another missing name and two values that
  # print alike are caught as the duplicate they become
  nodes <- as.character(x[[node]])
  if (anyNA(nodes) || any(!nzchar(nodes))) {
    .thg_bad_input(sprintf(
      "`%s` has a missing or empty node name in column `%s`; every row of a labeling names its node",
      arg, node))
  }
  if (anyDuplicated(nodes)) {
    .thg_bad_input(sprintf(
      "`%s` names a node more than once in column `%s`; a labeling has one row per node",
      arg, node))
  }
  out <- data.frame(node = nodes,
                    label = as.character(x[[column[[1]]]]),
                    stringsAsFactors = FALSE)
  attr(out, "column") <- column[[1L]]
  out
}

# A column selector for `hg_agreement()`: one name applies to both
# labelings, two names apply to `x` and `y` in turn.
.thg_pair_selector <- function(value, arg) {
  if (is.null(value)) return(list(NULL, NULL))
  if (!is.character(value) || !length(value) %in% c(1L, 2L) || anyNA(value)) {
    .thg_bad_input(sprintf("`%s` must be one column name, or two (for `x` and `y`)", arg))
  }
  if (length(value) == 1L) list(value, value) else list(value[[1L]], value[[2L]])
}

# Coerce a `labels` argument to the named-character-vector contract the
# classifiers use internally. Accepts a named vector as-is, or a tidy
# data.frame with `node` plus a `label`, `cluster` or `predicted` column
# (first match wins), so a clustering or a subset of a corpus table can
# be passed directly.
.thg_labels_input <- function(labels) {
  if (!is.data.frame(labels)) return(labels)
  .ho_require(
    "a `labels` data.frame needs a `node` column and a `label`, `cluster`, `community` or `predicted` column" =
      "node" %in% names(labels) &&
        length(intersect(c("label", "cluster", "community", "predicted"),
                         names(labels))) > 0L
  )
  column <- intersect(c("label", "cluster", "community", "predicted"), names(labels))
  stats::setNames(as.character(labels[[column[[1]]]]),
                  as.character(labels$node))
}

#' Measure agreement between two labelings of the same nodes
#'
#' Compares two labelings, such as partitions returned by [hg_cluster()]
#' or predictions returned by [hg_classify()]. Labels are matched by node
#' name, and only nodes present in both labelings are compared.
#'
#' The agreement proportion (`agreement`) measures the fraction of nodes
#' with exactly matching labels. It is meaningful when both labelings use
#' the same set of labels, for example when comparing classifier predictions
#' with the clustering used to obtain its seed labels.
#'
#' The adjusted Rand index (`ari`), adjusted mutual information (`ami`)
#' and normalized mutual information (`nmi`) measure agreement independently
#' of label names. These measures are appropriate when comparing labelings
#' with arbitrary labels, such as two independently obtained clusterings.
#' The legal-hypergraphs workflow uses AMI to select the medoid of repeated
#' Infomap partitions.
#'
#' @param x,y Labelings supplied as data frames with one row per node,
#'   a node identifier column (`node`, or `doc` in document tables) and
#'   a label column. By default, the first available label column is
#'   selected from `predicted`, `cluster`, `community`, `topic`, `block`
#'   and `label`, in that order. Nodes are matched by name, and nodes
#'   present in only one labeling are omitted.
#'
#'   Fitted objects can also be supplied. The following tables are used
#'   to obtain a single label per node or document:
#'   \itemize{
#'     \item [hg_communities()] fitted to a hypergraph: the medoid
#'       partition (`what = "medoid"`).
#'     \item [hg_mmsbm()]: the strongest community membership of each
#'       node (`what = "nodes"`).
#'     \item [hg_topics()]: the dominant topic of each document
#'       (`what = "documents"`).
#'     \item [text_hypergraph()]: the document table, with a corpus
#'       column selected using `label`.
#'   }
#' @param node,label Character vectors specifying the node identifier
#'   and label columns, respectively. Supply a single column name if
#'   both labelings use the same name, or two column names corresponding
#'   to `x` and `y`, in that order.
#'
#'   If `node = NULL` (default), the `node` column is used if available,
#'   otherwise `doc`. If `label = NULL` (default), the label column is
#'   selected using the order described above.
#'
#'   For example, `hg_agreement(predictions, corpus,
#'   label = c("predicted", "year"))` compares predicted labels with
#'   the `year` column of the corpus.
#' @param what Type of result to return:
#'   \describe{
#'     \item{`"summary"`}{A one-row summary of agreement (default).}
#'     \item{`"table"`}{A contingency table of the matched labels in
#'       long format.}
#'     \item{`"mapping"`}{For each label in `x`, identifies the label
#'       in `y` with which it shares the most nodes. This is useful
#'       for examining how individual groups or topics change after
#'       reweighting or changing the estimation method.}
#'   }
#' @param method Character vector specifying one or more measures of
#'   agreement that are invariant to permutations of the labels:
#'   `"ari"` (default), `"ami"` or `"nmi"`. Ignored when `what = "table"`.
#' @return A base `data.frame` whose columns depend on `what`.
#'
#'   For `what = "summary"`, a single row with the following columns:
#'   \describe{
#'     \item{`n`}{Number of nodes compared.}
#'     \item{`agreement`}{Proportion of nodes with exactly matching labels.}
#'     \item{`aligned`}{Number of nodes assigned to the most frequent label
#'       in `y` within their respective group in `x`. This is the sum of
#'       the `overlap` column returned by `what = "mapping"` and measures
#'       how many nodes remain with the best-matching group, regardless
#'       of label names.}
#'     \item{`ari`, `ami`, `nmi`}{The agreement measures selected by
#'       `method`. If the labelings have only one node in common, these
#'       measures are undefined because they compare pairs of nodes.
#'       In this case, `NA` is returned for the requested measures and
#'       a `hypergraphs_undefined_statistic` warning is issued.}
#'   }
#'
#'   For `what = "table"`, one row per label pair, with columns:
#'   \describe{
#'     \item{`label_x`}{Label in `x`.}
#'     \item{`label_y`}{Label in `y`.}
#'     \item{`n`}{Number of nodes with this pair of labels.}
#'   }
#'
#'   For `what = "mapping"`, one row per label in `x`, in the natural
#'   order of `label_x`, with columns:
#'   \describe{
#'     \item{`label_x`}{Label in `x`.}
#'     \item{`n`}{Number of matched nodes with this label in `x`.}
#'     \item{`label_y`}{Label in `y` sharing the most nodes with `label_x`.}
#'     \item{`overlap`}{Number of nodes shared by the two labels.}
#'     \item{`share`}{Proportion of nodes with `label_x` assigned to
#'       the best-matching label in `y`, calculated as `overlap / n`.}
#'   }
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots",
#'   cooking_2 = "this soup recipe needs salt on a cold night",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars all night"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
#' topics <- hg_cluster(hg, k = 2, seed = 1)
#' fit <- hg_classify(hg, labels = c(cooking_1 = "Cluster 1",
#'                                   space_1 = "Cluster 2"))
#' hg_agreement(fit, topics)
#' hg_agreement(fit, topics, what = "table")
#' hg_agreement(fit, topics, what = "mapping")
#' # a labeling read from any table: name its label column
#' known <- data.frame(doc = c("cooking_1", "space_2"),
#'                     theme = c("cooking", "space"))
#' hg_agreement(topics, known, label = c("cluster", "theme"), what = "table")
#' @export
hg_agreement <- function(x, y, what = c("summary", "table", "mapping"),
                         method = "ari", node = NULL, label = NULL) {
  what <- .ho_match_what(what)
  method <- match.arg(method, c("ari", "ami", "nmi"), several.ok = TRUE)
  node <- .thg_pair_selector(node, "node")
  label <- .thg_pair_selector(label, "label")
  joined <- merge(.thg_labeling(x, "x", node[[1L]], label[[1L]]),
                  .thg_labeling(y, "y", node[[2L]], label[[2L]]),
                  by = "node", suffixes = c("_x", "_y"))
  unlabelled <- is.na(joined$label_x) | is.na(joined$label_y)
  if (any(unlabelled)) {
    # table()-based indices drop NA labels; drop them for every column alike
    warning(warningCondition(sprintf(
      "%d node(s) without a label in `x` or `y` are left out of the comparison",
      sum(unlabelled)), class = "hypergraphs_missing_labels", call = NULL))
    joined <- joined[!unlabelled, , drop = FALSE]
  }
  if (nrow(joined) == 0L) {
    stop(errorCondition(
      "`x` and `y` share no node names; nothing to compare",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  if (identical(what, "table")) {
    counts <- stats::aggregate(node ~ label_x + label_y, data = joined,
                               length)
    names(counts) <- c("label_x", "label_y", "n")
    ord <- counts[.ho_order(counts$label_x, counts$label_y), , drop = FALSE]
    rownames(ord) <- NULL
    return(ord)
  }
  if (identical(what, "mapping")) {
    cross <- table(joined$label_x, joined$label_y)
    best <- apply(cross, 1L, which.max)
    out <- data.frame(
      label_x = rownames(cross),
      n = as.integer(rowSums(cross)),
      label_y = colnames(cross)[best],
      overlap = as.integer(apply(cross, 1L, max)),
      stringsAsFactors = FALSE
    )
    out$share <- out$overlap / out$n
    out <- out[.ho_order(match(out$label_x, .thg_kw_natural(out$label_x))), ,
               drop = FALSE]
    rownames(out) <- NULL
    return(out)
  }
  cross <- table(joined$label_x, joined$label_y)
  out <- data.frame(
    n = nrow(joined),
    agreement = mean(joined$label_x == joined$label_y),
    aligned = as.integer(sum(apply(cross, 1L, max)))
  )
  # The indices compare how two labelings group pairs of nodes; one shared
  # node has no pair, so they are undefined there, not perfect (as in
  # hg_compare_communities()).
  defined <- nrow(joined) >= 2L
  if (!defined) {
    warning(warningCondition(paste0(
      "`x` and `y` share one node; the ARI, AMI and NMI compare pairs of ",
      "nodes and are NA"), class = "hypergraphs_undefined_statistic",
      call = NULL))
  }
  score <- function(metric) {
    if (defined) metric(joined$label_x, joined$label_y) else NA_real_
  }
  if ("ari" %in% method) out$ari <- score(.thg_ari)
  if ("ami" %in% method) out$ami <- score(.thg_ami)
  if ("nmi" %in% method) out$nmi <- score(.thg_nmi)
  out
}

#' Assess clustering stability across hypergraph resolutions
#'
#' Assess the stability of partitions obtained with [hg_cluster()] at
#' different numbers of clusters. Stability can be measured by subsampling
#' the nodes or by repeating the clustering with different random seeds.
#'
#' With `resample = "subset"` (the default), the full hypergraph is first
#' clustered at each specified value of `k`. Then, `n_boot` subsamples of
#' `floor(fraction * n)` nodes are drawn without replacement, where `n`
#' is the total number of nodes. For a document hypergraph, the nodes are
#' documents. Each sub-hypergraph is constructed by restricting the
#' hyperedges to the sampled nodes and removing empty hyperedges.
#' Incidence weights are retained, so that, for example, tf-idf weights
#' retain the inverse document frequencies of the full corpus.
#' Each sub-hypergraph is clustered using the same `k`, `type`, `seed`
#' and `nstart` as the full hypergraph.
#'
#' Each cluster in the full partition is restricted to the sampled nodes
#' and matched to the subsample cluster with the highest Jaccard
#' coefficient, \eqn{|A \cap B| / |A \cup B|}. The coefficient is zero
#' if none of the original cluster's nodes are sampled. The stability
#' of a cluster is its mean Jaccard coefficient across subsamples.
#' A stability of 0.5 or less indicates a dissolved cluster, whereas
#' a stability of 0.75 or greater indicates a stable cluster.
#'
#' Subsamples are drawn once after calling `set.seed(seed)` and are
#' reused for all values of `k`. The draws are identical to those from
#' `fpc::clusterboot(bootmethod = "subset", subtuning = floor(fraction * n),
#' seed = seed)`. See `seed` for the effect on the caller's random number
#' stream. With `resample = "seeds"`, `seed` is not used.
#'
#' Subsampling may produce a disconnected hypergraph, for example, by
#' leaving out a word that tied two groups of documents.
#' Because [hg_cluster()] cannot partition disconnected hypergraphs,
#' these runs are excluded from the stability calculations and counted
#' in `n_failed`. A warning of class
#' `hypergraphs_hypergraph_disconnected` reports the number of failed runs.
#' Runs with a tied Laplacian spectrum at `k` (see [hg_cluster()]) are
#' included in the stability calculations. A single warning of class
#' `hypergraphs_tied_spectrum` reports the affected values of `k` and
#' the number of runs with ties in the full hypergraph or its subsamples.
#'
#' The eigengap, \eqn{\lambda_{k+1} - \lambda_k}, is the difference
#' between consecutive eigenvalues of the full hypergraph's Laplacian.
#' It corresponds to the `gap` column returned by
#' `hg_cluster(what = "eigenvalues")`. The eigengap heuristic favors
#' values of `k` for which the gap is large relative to preceding gaps.
#' A large eigengap together with high cluster stability provides two
#' complementary indications of a suitable number of clusters.
#'
#' With `resample = "seeds"`, the full hypergraph is clustered twice
#' for each value of `k`, using the two k-means seeds specified in
#' `seeds`. The resulting partitions are compared to assess the
#' reproducibility of the clustering algorithm on the same embedding.
#' This method reproduces the behavior of the function before version
#' 0.6.0. It does not resample the nodes or assess sensitivity to changes
#' in the sample.
#'
#' @param hg A hypergraph created with [text_hypergraph()], or any
#'   hypergraphs `net_hg` object.
#' @param k A vector of numbers of clusters to test, each at least 2.
#' @param type The Laplacian type used by [hg_cluster()]: `"zhou"` or
#'   `"random_walk"`.
#' @param resample The stability assessment method: `"subset"` (default)
#'   for subsampling or `"seeds"` for comparing two k-means runs.
#' @param n_boot The number of subsamples (default `100L`).
#' @param fraction The proportion of nodes to include in each subsample,
#'   strictly between 0 and 1 (default `0.5`, as in `fpc::clusterboot()`).
#' @param seed A whole number that seeds the subsampling and the k-means
#'   starts of every fit, or `NULL` (the default) to draw that number from
#'   the current random number stream, so that a session seeded with
#'   `set.seed()` gives the same table each time. With a seed supplied, the
#'   caller's random number stream is restored on exit. With `NULL` it
#'   moves on by one draw.
#' @param what For `resample = "subset"`, the level of aggregation:
#'   `"k"` (default) for one row per resolution or `"clusters"` for
#'   one row per cluster at each resolution.
#' @param seeds For `resample = "seeds"`, two distinct k-means seeds
#'   (default `c(1L, 99L)`).
#' @param nstart The number of k-means starts per fit (default `25L`).
#' @return A base `data.frame` whose columns depend on `resample` and
#'   `what`.
#'
#'   For `resample = "subset"` and `what = "k"`, one row per resolution
#'   with the following columns:
#'
#'   - `k`: Number of clusters.
#'   - `n_runs`: Number of subsamples successfully scored.
#'   - `n_failed`: Number of subsamples that produced disconnected
#'     hypergraphs.
#'   - `mean_jaccard`: Mean stability across clusters.
#'   - `min_jaccard`: Minimum stability across clusters.
#'   - `n_stable`: Number of clusters with stability of at least 0.75.
#'   - `n_dissolved`: Number of clusters with stability of 0.5 or less.
#'   - `eigengap`: Laplacian eigengap at `k`.
#'
#'   For `resample = "subset"` and `what = "clusters"`, one row per
#'   cluster in the full partition at each resolution, with the
#'   following columns:
#'
#'   - `k`: Number of clusters.
#'   - `cluster`: Cluster label.
#'   - `size`: Number of nodes in the cluster.
#'   - `jaccard`: Cluster stability, equivalent to `subsetmean` in
#'     `fpc::clusterboot()`.
#'   - `n_dissolved`: Number of subsamples with a Jaccard coefficient
#'     of 0.5 or less, equivalent to `subsetbrd` in `fpc::clusterboot()`.
#'   - `n_recovered`: Number of subsamples with a Jaccard coefficient
#'     greater than 0.75, equivalent to `subsetrecover` in
#'     `fpc::clusterboot()`.
#'   - `n_runs`: Number of subsamples successfully scored.
#'
#'   For `resample = "seeds"`, one row per resolution with the following
#'   columns:
#'
#'   - `k`: Number of clusters.
#'   - `identical_partition`: Whether the two partitions are identical,
#'     including their cluster labels.
#'   - `ari`: Adjusted Rand index between the two partitions.
#'
#'   An error of class `hypergraphs_bad_input` is raised if `fraction`
#'   is outside the open interval (0, 1), a subsample is too small to
#'   contain `k` clusters, `n_boot` is non-positive, `seeds` does not
#'   contain two distinct whole numbers, or `what = "clusters"` is
#'   used with `resample = "seeds"`.
#' @examples
#' hg <- text_hypergraph(head(covid_abstracts, 40), column = "abstract",
#'                       id = "doc", stop_words = stop_words_en(),
#'                       min_count = 3)
#' hg_stability(hg, k = 2:4, n_boot = 20, seed = 1)
#' hg_stability(hg, k = 3, n_boot = 20, what = "clusters", seed = 1)
#' hg_stability(hg, k = 2, resample = "seeds")
#' @export
hg_stability <- function(hg, k, type = c("zhou", "random_walk"),
                         resample = c("subset", "seeds"), n_boot = 100L,
                         fraction = 0.5, seed = NULL,
                         what = c("k", "clusters"),
                         seeds = c(1L, 99L), nstart = 25L) {
  .thg_check_hg(hg)
  type <- match.arg(type)
  resample <- match.arg(resample)
  what <- .ho_match_what(what)
  if (!(is.numeric(k) && length(k) >= 1L && all(is.finite(k)) &&
        all(k >= 2) && all(abs(k - round(k)) < sqrt(.Machine$double.eps)))) {
    .thg_bad_input("`k` must be a vector of whole-number cluster counts, each at least 2")
  }
  if (identical(resample, "seeds")) {
    # compared exactly: all.equal() calls 1e9 and 1e9 + 1 equal
    whole <- is.numeric(seeds) && length(seeds) == 2L &&
      all(is.finite(seeds)) && all(seeds == round(seeds)) &&
      all(abs(seeds) <= .Machine$integer.max)
    if (!(whole && seeds[[1]] != seeds[[2]])) {
      .thg_bad_input("`seeds` must be two distinct whole numbers")
    }
    if (identical(what, "clusters")) {
      .thg_bad_input(paste0("`what = \"clusters\"` needs `resample = ",
                            "\"subset\"`; the seed check has one row per k"))
    }
    return(.thg_seed_stability(hg, k, type, seeds, nstart))
  }
  if (!is.numeric(fraction) || length(fraction) != 1L || is.na(fraction) ||
      fraction <= 0 || fraction >= 1) {
    .thg_bad_input("`fraction` must be a single number strictly between 0 and 1")
  }
  n_boot <- .ho_check_count(n_boot, "n_boot")
  .ho_check_seed(seed)
  n <- hg$n_nodes
  m <- floor(fraction * n)
  if (m <= max(k)) {
    .thg_bad_input(sprintf(
      "a subsample of floor(%s * %d) = %d nodes cannot hold k = %d clusters; raise `fraction`",
      format(fraction), n, m, max(k)))
  }

  # the subsamples, drawn once from `seed` and shared by every k. With
  # `seed = NULL` the seed is drawn from the caller's stream first, which
  # moves on by that draw; the stream as it then stands is restored on exit
  # (hg_cluster() also calls set.seed())
  seed <- .ho_resolve_seed(seed)
  .ho_local_seed(seed)
  draws <- lapply(seq_len(n_boot), \(b) sample(n, m))

  # a tie at k on the full hypergraph is reported in the one summary
  # warning below, with the subsamples' ties
  tied_full <- logical(length(k))
  full <- lapply(seq_along(k), \(i) {
    fit <- withCallingHandlers(
      hg_cluster(hg, k = k[[i]], type = type, seed = seed, nstart = nstart),
      hypergraphs_tied_spectrum = function(w) {
        tied_full[[i]] <<- TRUE
        invokeRestart("muffleWarning")
      })
    stats::setNames(fit$cluster, fit$node)[hg$nodes]
  })
  spectrum <- hg_cluster(hg, k = max(k), type = type, seed = seed,
                         nstart = nstart, what = "eigenvalues")

  # one list per subsample: for every k, the Jaccard of each full cluster
  # with its best-matching subsample cluster, or NULL when disconnected. A
  # subsample whose spectrum ties at k is still scored (an unidentified
  # partition is part of the instability measured here); its warning is
  # counted and reported once below rather than once per subsample.
  tied <- new.env(parent = emptyenv())
  tied$n <- integer(length(k))
  runs <- lapply(draws, \(draw) {
    sub <- .thg_restrict_nodes(hg, draw)
    lapply(seq_along(k), \(i) {
      fit <- withCallingHandlers(
        tryCatch(
          hg_cluster(sub, k = k[[i]], type = type, seed = seed,
                     nstart = nstart),
          hypergraphs_hypergraph_disconnected = function(e) NULL
        ),
        hypergraphs_tied_spectrum = function(w) {
          tied$n[[i]] <- tied$n[[i]] + 1L
          invokeRestart("muffleWarning")
        }
      )
      if (is.null(fit)) return(NULL)
      .thg_best_jaccard(full[[i]][sub$nodes],
                        stats::setNames(fit$cluster, fit$node)[sub$nodes],
                        .thg_kw_natural(unique(full[[i]])))
    })
  })

  per_k <- lapply(seq_along(k), \(i) {
    labels <- .thg_kw_natural(unique(full[[i]]))
    scored <- Filter(Negate(is.null), lapply(runs, `[[`, i))
    jaccard <- if (length(scored) > 0L) {
      matrix(unlist(scored), nrow = length(labels))
    } else {
      matrix(numeric(0), nrow = length(labels), ncol = 0L)
    }
    data.frame(
      k = k[[i]], cluster = labels,
      size = as.integer(table(factor(full[[i]], levels = labels))),
      jaccard = if (ncol(jaccard) > 0L) rowMeans(jaccard) else NA_real_,
      n_dissolved = as.integer(rowSums(jaccard <= 0.5)),
      n_recovered = as.integer(rowSums(jaccard > 0.75)),
      n_runs = ncol(jaccard),
      stringsAsFactors = FALSE
    )
  })
  n_failed <- vapply(per_k, \(d) n_boot - d$n_runs[[1L]], numeric(1))
  if (any(n_failed > 0)) {
    warning(warningCondition(
      sprintf(paste0("%s of %d subsamples disconnected the hypergraph and ",
                     "were not scored (k = %s)"),
              paste(unique(n_failed), collapse = "/"), as.integer(n_boot),
              paste(k[n_failed > 0], collapse = ", ")),
      class = "hypergraphs_hypergraph_disconnected", call = NULL
    ))
  }
  if (any(tied_full) || any(tied$n > 0L)) {
    parts <- c(
      if (any(tied_full)) sprintf("on the full hypergraph at k = %s",
                                  paste(k[tied_full], collapse = ", ")),
      if (any(tied$n > 0L)) sprintf(
        "in %s of %d subsamples at k = %s",
        paste(unique(tied$n[tied$n > 0L]), collapse = "/"),
        as.integer(n_boot), paste(k[tied$n > 0L], collapse = ", ")))
    warning(warningCondition(
      sprintf(paste0("the Laplacian spectrum tied %s, so those partitions ",
                     "depend on the eigensolver"),
              paste(parts, collapse = " and ")),
      class = "hypergraphs_tied_spectrum", call = NULL
    ))
  }
  if (identical(what, "clusters")) {
    out <- do.call(rbind, per_k)
    rownames(out) <- NULL
    return(out)
  }
  out <- data.frame(
    k = k,
    n_runs = vapply(per_k, \(d) d$n_runs[[1L]], integer(1)),
    n_failed = as.integer(n_failed),
    mean_jaccard = vapply(per_k, \(d) mean(d$jaccard), numeric(1)),
    min_jaccard = vapply(per_k, \(d) min(d$jaccard), numeric(1)),
    n_stable = vapply(per_k, \(d) sum(d$jaccard >= 0.75), integer(1)),
    n_dissolved = vapply(per_k, \(d) sum(d$jaccard <= 0.5), integer(1)),
    eigengap = spectrum$gap[match(k, spectrum$index)]
  )
  rownames(out) <- NULL
  out
}

# the pre-0.6.0 check: two k-means seeds on the full hypergraph
.thg_seed_stability <- function(hg, k, type, seeds, nstart) {
  rows <- lapply(k, \(kk) {
    a <- hg_cluster(hg, k = kk, type = type, seed = seeds[[1]],
                    nstart = nstart)
    b <- hg_cluster(hg, k = kk, type = type, seed = seeds[[2]],
                    nstart = nstart)
    joined <- merge(a, b, by = "node", suffixes = c("_a", "_b"))
    data.frame(k = kk,
               identical_partition = identical(a$cluster, b$cluster),
               ari = .thg_ari(joined$cluster_a, joined$cluster_b))
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Put back the random number stream saved as (had_seed, saved_seed).
.thg_rng_restore <- function(had_seed, saved_seed) {
  if (had_seed) {
    assign(".Random.seed", saved_seed, envir = globalenv())
  } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    rm(".Random.seed", envir = globalenv())
  }
}

# The sub-hypergraph on the nodes `index` (in that order): every hyperedge
# restricted to them, hyperedges left empty dropped, weights kept.
.thg_restrict_nodes <- function(hg, index) {
  incidence <- hg$incidence[index, , drop = FALSE]
  keep_edge <- as.numeric(Matrix::colSums(incidence != 0)) > 0
  .thg_rebuild(hg, incidence[, keep_edge, drop = FALSE], keep_edge)
}

# For each cluster label of `full` (named by node, restricted to the
# subsample), the largest Jaccard coefficient with a cluster of `sub`
# (Hennig 2007); 0 when the cluster has no member in the subsample.
.thg_best_jaccard <- function(full, sub, labels) {
  sub_labels <- unique(sub)
  vapply(labels, \(j) {
    a <- full == j
    max(vapply(sub_labels, \(l) {
      b <- sub == l
      union <- sum(a | b)
      if (union == 0L) 0 else sum(a & b) / union
    }, numeric(1)), 0)
  }, numeric(1))
}

#' Select labeled seed nodes from hypergraph clusters
#'
#' Select the `n` nodes with the highest stationary probability (`pi`)
#' under the hypergraph random walk in each cluster. These are the nodes
#' most frequently visited by the walk at stationarity. Ties are resolved
#' alphabetically by node name.
#'
#' The selected nodes can be used as labeled examples for label
#' propagation or classifier training with [hg_classify()].
#'
#' @param embedding A data frame returned by
#'   `hg_cluster(what = "embedding")`, containing the columns `node`,
#'   `cluster` and `pi`.
#' @param n The number of seed nodes to select per cluster (default `5L`).
#'   Clusters with fewer than `n` nodes contribute all their nodes.
#' @return A named character vector of cluster labels, with the names
#'   identifying the selected seed nodes. The vector can be passed
#'   directly to the `labels` argument of [hg_classify()].
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots",
#'   cooking_2 = "this soup recipe needs salt on a cold night",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars all night"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
#' pool <- hg_cluster(hg, k = 2, seed = 1, what = "embedding")
#' hg_seeds(pool, n = 1)
#' @export
hg_seeds <- function(embedding, n = 5L) {
  if (!(is.data.frame(embedding) &&
        all(c("node", "cluster", "pi") %in% names(embedding)))) {
    .thg_bad_input(paste0(
      "`embedding` must be the data.frame from hg_cluster(what = ",
      "\"embedding\") (columns `node`, `cluster`, `pi`)"))
  }
  n <- .ho_check_count(n, "n")
  chosen <- do.call(rbind, lapply(split(embedding, embedding$cluster), \(g)
    utils::head(g[.ho_order(-g$pi, g$node), , drop = FALSE], n)))
  stats::setNames(as.character(chosen$cluster), chosen$node)
}
