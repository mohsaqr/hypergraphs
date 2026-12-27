# Topic-level summaries of a clustered document hypergraph: sizes, quality
# (coherence and exclusivity of the owned vocabulary) and soft membership
# from the spectral embedding. Each verb returns a base data.frame with a
# class that carries a plot method; the data.frame is the data.

.thg_okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00",
                    "#CC79A7", "#999999", "#000000", "#F0E442")

# document -> cluster assignment as a factor in natural order, over hg$nodes
.thg_topic_groups <- function(hg, clusters) {
  .thg_check_hg(hg)
  assignment <- .thg_resolve_labels(hg, clusters, arg = "clusters")
  .ho_require(
    "`clusters` must be a data.frame or a named vector" =
      !is.null(names(assignment))
  )
  assignment <- .thg_known_assignment(assignment, hg$nodes, hg)
  groups <- factor(as.character(assignment)[match(hg$nodes,
                                                  names(assignment))])
  factor(groups, levels = .thg_kw_natural(levels(groups)))
}

#' Summarize topic sizes
#'
#' Computes the number and proportion of clustered documents assigned to
#' each cluster of a document hypergraph. If document weights are supplied,
#' such as repetition counts or citation counts, also computes the total
#' weight and weighted proportion of each cluster.
#'
#' @param hg The document hypergraph on which the clustering was computed.
#' @param clusters Cluster assignments specified as the tidy table returned
#'   by [hg_cluster()], with columns `node` and `cluster`, a named vector
#'   of cluster labels, or the name of a column in the hypergraph's
#'   document table.
#' @param weights A numeric vector of finite, non-negative document weights,
#'   named by document, with exactly one weight per clustered document.
#'   Defaults to `NULL`, in which case only unweighted sizes and
#'   proportions are computed.
#' @return A base `data.frame` of class `hypergraphs_topic_sizes` with one
#'   row per topic, in natural order, and the following columns:
#'   \describe{
#'     \item{`topic`}{Topic label.}
#'     \item{`n`}{Number of documents assigned to the topic.}
#'     \item{`share`}{Proportion of all clustered documents assigned to
#'       the topic.}
#'     \item{`weighted_n`}{Sum of document weights within the topic.}
#'     \item{`weighted_share`}{Proportion of the total weight of clustered
#'       documents assigned to the topic.}
#'   }
#'
#'   The columns `weighted_n` and `weighted_share` are included only when
#'   `weights` is supplied. If all clustered documents have zero weight,
#'   weighted proportions are undefined and returned as `NA`.
#'
#'   The `plot()` method displays topic proportions as horizontal bars,
#'   with weighted and unweighted proportions shown side by side when
#'   both are available.
#'
#'   The function raises a `hypergraphs_bad_input` error if any node names
#'   are unknown, a node is assigned to two different clusters, or the
#'   supplied weights do not provide exactly one finite, non-negative
#'   value for each clustered document.
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots",
#'   cooking_2 = "this soup recipe needs salt on a cold night",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars all night"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
#' topics <- hg_cluster(hg, k = 2, seed = 1)
#' hg_topic_sizes(hg, topics)
#' hg_topic_sizes(hg, topics, weights = c(cooking_1 = 3, cooking_2 = 1,
#'                                        space_1 = 1, space_2 = 1))
#' @export
hg_topic_sizes <- function(hg, clusters, weights = NULL) {
  groups <- .thg_topic_groups(hg, clusters)
  counts <- table(groups)
  out <- data.frame(
    topic = names(counts), n = as.integer(counts),
    share = as.numeric(counts) / sum(counts),
    stringsAsFactors = FALSE
  )
  if (!is.null(weights)) {
    assigned <- hg$nodes[!is.na(groups)]
    ok <- is.numeric(weights) && !is.null(names(weights)) &&
      all(assigned %in% names(weights))
    if (!ok) {
      stop(errorCondition(
        "`weights` must be a numeric vector named by every clustered document",
        class = "hypergraphs_bad_input", call = NULL
      ))
    }
    .ho_check_ids(names(weights), "names(weights)")
    assigned_weights <- .ho_check_weights(weights[assigned], "weights")
    weighted <- tapply(assigned_weights, groups[!is.na(groups)], sum)
    out$weighted_n <- as.numeric(weighted[out$topic])
    total <- sum(out$weighted_n)
    out$weighted_share <- if (total > 0) out$weighted_n / total else
      rep(NA_real_, nrow(out))
  }
  rownames(out) <- NULL
  class(out) <- c("hypergraphs_topic_sizes", "data.frame")
  out
}

#' @rdname hg_topic_sizes
#' @param x A table returned by the verb.
#' @param ... Unused; for S3 consistency.
#' @export
plot.hypergraphs_topic_sizes <- function(x, ...) {
  d <- .ho_plain(x)
  long <- data.frame(topic = d$topic, measure = "share", value = d$share,
                     stringsAsFactors = FALSE)
  if ("weighted_share" %in% names(d)) {
    long <- rbind(long, data.frame(topic = d$topic, measure = "weighted share",
                                   value = d$weighted_share,
                                   stringsAsFactors = FALSE))
  }
  long$topic <- factor(long$topic, levels = rev(d$topic))
  long$measure <- factor(long$measure, levels = unique(long$measure))
  long$label <- sprintf("%.1f%%", 100 * long$value)
  ggplot2::ggplot(long, ggplot2::aes(x = .data$value, y = .data$topic,
                                     fill = .data$measure)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8),
                      width = 0.75) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label),
                       position = ggplot2::position_dodge(width = 0.8),
                       hjust = -0.15, size = 3) +
    ggplot2::scale_fill_manual(values = .thg_okabe_ito[c(4L, 1L)],
                               name = NULL) +
    ggplot2::scale_x_continuous(labels = \(v) sprintf("%.0f%%", 100 * v),
                                expand = ggplot2::expansion(mult = c(0, .2))) +
    ggplot2::labs(x = "share of documents", y = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = if (nlevels(long$measure) > 1L) "top"
                   else "none")
}

#' Topic coherence and exclusivity
#'
#' Measures the coherence and exclusivity of the top words in each topic.
#' The measures allow topics derived from a document hypergraph to be
#' compared with topics from other models, such as LDA or STM, using the
#' same definitions and reference corpus. The documents in the hypergraph
#' form the reference corpus, and word occurrences are determined from
#' these documents.
#'
#' **Topic representation**
#'
#' Topics can be supplied as clusters of documents (`clusters`), ranked
#' lists of words (`words`), or both. Document clusters can be obtained from
#' [hg_cluster()] or supplied independently. Alternatively, topics can be
#' supplied as a mixed-membership model fitted by [hg_topics()].
#'
#' For a document cluster, the word probability distribution is estimated as
#' \eqn{\beta_{kw} = c_{kw} / \sum_v c_{kv}}, where \eqn{c_{kw}} is the
#' token count of word \eqn{w} in cluster \eqn{k}. The vocabulary consists
#' of words occurring in at least one clustered document.
#'
#' The top `n` words of each cluster are selected by either:
#' * `"probability"` (default): decreasing word probability
#'   \eqn{\beta_{kw}}, with ties resolved in vocabulary order. This is
#'   the ranking used by `stm`.
#' * `"share"`: decreasing proportion of each word's corpus count that
#'   occurs in the cluster, as in [hg_keywords()] with `sort_by = "share"`.
#'
#' Only words occurring in at least `min_docs` documents of the cluster
#' are eligible for selection. When `words` is supplied, the words are
#' scored in the supplied rank order.
#'
#' **Coherence**
#'
#' Coherence measures the tendency of a topic's top words to occur together
#' in documents. Let \eqn{D(v)} be the number of documents containing word
#' \eqn{v}, \eqn{D(v,u)} the number containing both words, \eqn{N} the total
#' number of documents, and \eqn{v_1, \dots, v_M} the top words in rank order.
#'
#' The available coherence measures are:
#'
#' * `"umass"` (default): UMass coherence, calculated as
#'   \eqn{\sum_{m=2}^{M} \sum_{l=1}^{m-1} \log\{(D(v_m, v_l) + \epsilon) /
#'   (D(v_l) + \epsilon)\}}.
#'   The sum is taken over all \eqn{M(M-1)/2} word pairs, conditioning on
#'   the higher-ranked word in each pair. Document counts are calculated
#'   over the entire corpus. The smoothing constant \eqn{\epsilon = 0.01}
#'   is added to both the numerator and denominator, matching
#'   `stm::semanticCoherence()`. The original UMass definition instead
#'   adds 1 to the numerator only. Values are non-positive, with values
#'   closer to zero indicating greater coherence.
#'
#' * `"npmi"`: mean normalized pointwise mutual information (NPMI) over
#'   all word pairs. For a pair of words, NPMI is calculated as
#'   \eqn{\log\{p(v,u) / (p(v)p(u))\} / -\log p(v,u)},
#'   where \eqn{p(v) = D(v)/N} and \eqn{p(v,u) = D(v,u)/N} are document
#'   occurrence and co-occurrence probabilities estimated over the entire
#'   corpus. A pair that never co-occurs is assigned the limiting value
#'   of -1, and a pair occurring in every document is assigned 1.
#'
#' * `"npmi_cluster"`: NPMI calculated using only the documents belonging
#'   to the cluster. Requires `clusters`. This measure rewards
#'   co-occurrence within a cluster regardless of word occurrences
#'   elsewhere in the corpus. It was the coherence measure used before
#'   version 0.6.0 and is not comparable with published NPMI values,
#'   which are computed over the whole corpus.
#'
#' **Exclusivity**
#'
#' Exclusivity measures how strongly a topic's top words are associated
#' with that topic relative to other topics. Its calculation requires
#' topic word distributions, and therefore `clusters`.
#'
#' The available exclusivity measures are:
#'
#' * `"frex"` (default): the sum of FREX scores over the top words.
#'   FREX combines a word's frequency and exclusivity ranks using a
#'   weighted harmonic mean. The frequency rank is based on
#'   \eqn{\beta_{kw}} and the exclusivity rank on
#'   \eqn{\beta_{kw} / \sum_j \beta_{jw}}. Both ranks are calculated
#'   as empirical cumulative distribution functions over the vocabulary.
#'   The FREX score is
#'   \eqn{1 / (w / \mathrm{ex} + (1 - w) / \mathrm{fr})},
#'   where \eqn{w} is the weight on exclusivity, specified by `frexw`.
#'   The calculation matches that used by `stm::exclusivity()`.
#'   Topic-level scores range from zero to `n`, with larger values
#'   indicating greater exclusivity.
#'
#' * `"share"`: the mean proportion of each top word's corpus count
#'   occurring in the cluster, calculated as
#'   \eqn{c_{kw} / \sum_j c_{jw}}. A value of 1 indicates that all
#'   occurrences of the top words belong to the cluster. This was the
#'   exclusivity measure used before version 0.6.0.
#'
#' * `"none"`: does not calculate exclusivity and returns `NA`. Use this
#'   option when supplying `words` without `clusters`.
#'
#' To reproduce the measures used before version 0.6.0, specify
#' `coherence = "npmi_cluster"`, `exclusivity = "share"`, and
#' `sort_by = "share"`.
#'
#' @param hg A bag-of-words document hypergraph constructed with
#'   [text_hypergraph()], using documents as nodes (the default).
#' @param clusters A data frame returned by [hg_cluster()], with columns
#'   `node` and `cluster`, or a named vector of cluster labels.
#'   Set to `NULL` when scoring only supplied topic words.
#' @param topics A mixed-membership topic model of `hg` fitted by
#'   [hg_topics()]. Each topic is scored using its most probable words.
#'   FREX is calculated from the model's topic-specific word distributions,
#'   \eqn{P(w \mid z)}, in the same way as for an STM fitted with `stm`.
#'   The returned topic size is the expected number of documents in the
#'   topic, calculated as the sum of its document-level topic proportions.
#'   Supply `topics` instead of `clusters` and `words`.
#' @param words Topic words supplied in one of two formats:
#'   * A data frame with columns `word` and `topic` (or `cluster`, allowing
#'     the output of [hg_keywords()] to be used directly). An optional
#'     `rank` column specifies the order of words within each topic.
#'     Otherwise, row order is used.
#'   * A character matrix with one column per topic and words in rank
#'     order within each column, as returned by `topicmodels::terms()`.
#'     Column names specify the topic labels.
#'
#'   All supplied words must occur in the vocabulary of `hg`. If `clusters`
#'   is also supplied, every topic label must be a cluster label.
#'   The default is `NULL`.
#' @param n Number of top words to score per topic. Defaults to `10`.
#' @param min_docs Minimum number of documents in a cluster in which a
#'   word must occur to be eligible for selection. Used only when
#'   `clusters` is supplied and `words` is not. Defaults to `1`.
#' @param coherence Coherence measure: `"umass"` (default), `"npmi"`, or
#'   `"npmi_cluster"`. See Details.
#' @param exclusivity Exclusivity measure: `"frex"` (default), `"share"`,
#'   or `"none"`. See Details.
#' @param sort_by Ranking criterion for selecting the top words of a
#'   cluster when `words` is not supplied: `"probability"` (default) or
#'   `"share"`. See Details.
#' @param frexw Weight assigned to exclusivity in the FREX calculation.
#'   Must be strictly between zero and one. Defaults to `0.7`, as in `stm`.
#' @return A base `data.frame` of class `hypergraphs_topic_quality`, with
#'   one row per topic and the following columns:
#'   * `topic`: topic label. Cluster labels and supplied topic labels
#'     are returned in natural order.
#'   * `size`: number of documents in the cluster, or expected number of
#'     documents when `topics` is supplied. `NA` when scoring only supplied
#'     topic words.
#'   * `n_words`: number of top words scored.
#'   * `coherence`: coherence score, or `NA` if fewer than two words
#'     are scored.
#'   * `exclusivity`: exclusivity score, or `NA` if no word is scored
#'     or `exclusivity = "none"`.
#'   * `coherence_type`: coherence measure used.
#'   * `exclusivity_type`: exclusivity measure used.
#'
#'   The `plot()` method plots exclusivity against coherence, with one
#'   labeled point per topic.
#'
#'   Raises an error of class `hypergraphs_bad_input` if node names are
#'   unknown, `words` is malformed, supplied words are outside the
#'   hypergraph vocabulary, supplied topic labels do not match cluster
#'   labels when both `words` and `clusters` are given, a measure requiring
#'   `clusters` is selected without supplying them, or the hypergraph
#'   nodes are not documents.
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots",
#'   cooking_2 = "this soup recipe needs salt on a cold night",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars all night"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
#' topics <- hg_cluster(hg, k = 2, seed = 1)
#' hg_topic_quality(hg, topics, n = 3)
#' hg_topic_quality(hg, topics, n = 3, coherence = "npmi")
#' # topic words from another model, scored on the same corpus
#' lda_words <- data.frame(topic = c("t1", "t1", "t2", "t2"),
#'                         word = c("soup", "salt", "telescope", "stars"))
#' hg_topic_quality(hg, words = lda_words, exclusivity = "none")
#' @export
hg_topic_quality <- function(hg, clusters = NULL, words = NULL, n = 10L,
                             min_docs = 1L,
                             coherence = c("umass", "npmi", "npmi_cluster"),
                             exclusivity = c("frex", "share", "none"),
                             sort_by = c("probability", "share"),
                             frexw = 0.7, topics = NULL) {
  .thg_check_hg(hg)
  layer <- hg$text
  if (!is.null(layer) && !(identical(layer$construction, "bag") &&
                           identical(layer$nodes, "doc"))) {
    .thg_bad_input(paste0("hg_topic_quality() needs a document hypergraph: ",
                          "text_hypergraph(construction = \"bag\", ",
                          "nodes = \"doc\")"))
  }
  coherence <- match.arg(coherence)
  exclusivity <- match.arg(exclusivity)
  sort_by <- match.arg(sort_by)
  n <- .ho_check_count(n, "n", allow_inf = TRUE)
  .ho_require(
    "`min_docs` must be a single number >= 1" =
      length(min_docs) == 1L && is.numeric(min_docs) && !is.na(min_docs) &&
        min_docs >= 1
  )
  if (!is.numeric(frexw) || length(frexw) != 1L || is.na(frexw) ||
      frexw <= 0 || frexw >= 1) {
    .thg_bad_input("`frexw` must be a single number strictly between 0 and 1")
  }
  if (!is.null(topics)) {
    return(.thg_topic_model_quality(hg, topics, clusters, words, n, min_docs,
                                    coherence, exclusivity, sort_by, frexw))
  }
  if (is.null(clusters) && is.null(words)) {
    .thg_bad_input("give `clusters`, `words`, or both")
  }
  if (is.null(clusters) && (identical(coherence, "npmi_cluster") ||
                            !identical(exclusivity, "none"))) {
    .thg_bad_input(paste0(
      "`coherence = \"npmi_cluster\"` and every `exclusivity` except ",
      "\"none\" need the cluster word distributions: give `clusters`, or ",
      "use exclusivity = \"none\""))
  }
  present <- .thg_presence(hg$incidence)
  vocabulary <- colnames(present)

  groups <- if (is.null(clusters)) NULL else .thg_topic_groups(hg, clusters)
  counts <- if (is.null(groups)) NULL else .thg_topic_counts(hg, groups)

  top <- if (!is.null(words)) {
    .thg_topic_words_input(words, vocabulary, n,
                           levels = if (is.null(groups)) NULL else levels(groups))
  } else if (identical(sort_by, "share")) {
    kw <- .ho_plain(hg_keywords(hg, clusters, n = n, type = "frequency",
                                    sort_by = "share", min_docs = min_docs))
    lapply(stats::setNames(levels(groups), levels(groups)),
           \(cl) kw$word[kw$cluster == cl])
  } else {
    .thg_topic_top_probability(counts, present, groups, n, min_docs)
  }

  rows <- lapply(names(top), \(topic) {
    top_words <- top[[topic]]
    docs <- if (is.null(groups)) NULL else
      hg$nodes[!is.na(groups) & groups == topic]
    coherence_value <- if (length(top_words) < 2L) {
      NA_real_
    } else {
      switch(coherence,
             umass = .thg_umass(.thg_present_words(present, top_words)),
             npmi = .thg_npmi(.thg_present_words(present, top_words)),
             npmi_cluster = .thg_npmi(.thg_present_words(present, top_words)[docs, , drop = FALSE]))
    }
    unclustered <- if (is.null(counts)) character(0) else
      setdiff(top_words, colnames(counts))
    exclusivity_value <- if (length(top_words) == 0L) {
      NA_real_
    } else if (length(unclustered) > 0L &&
               !identical(exclusivity, "none")) {
      warning(warningCondition(
        sprintf(paste0("topic \"%s\": %s occur(s) in no clustered document; ",
                       "its exclusivity is NA."), topic,
                paste(sprintf("\"%s\"", unclustered), collapse = ", ")),
        class = "hypergraphs_undefined_statistic"
      ))
      NA_real_
    } else {
      switch(exclusivity,
             frex = .thg_frex(counts, topic, top_words, frexw),
             share = .thg_word_share(counts, topic, top_words),
             none = NA_real_)
    }
    data.frame(
      topic = topic,
      size = if (is.null(groups)) NA_integer_ else length(docs),
      n_words = length(top_words),
      coherence = coherence_value, exclusivity = exclusivity_value,
      coherence_type = coherence, exclusivity_type = exclusivity,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  class(out) <- c("hypergraphs_topic_quality", "data.frame")
  out
}

# Quality of a fitted hg_topics() model: its top words by probability, FREX
# from its topic x word distributions (the matrix stm passes as beta).
.thg_topic_model_quality <- function(hg, topics, clusters, words, n, min_docs,
                                     coherence, exclusivity, sort_by, frexw) {
  if (!inherits(topics, "net_hg_topics")) {
    .thg_bad_input("`topics` must be a topic model fitted by hg_topics()")
  }
  if (!is.null(clusters) || !is.null(words)) {
    .thg_bad_input("give `topics` alone, without `clusters` or `words`")
  }
  if (identical(coherence, "npmi_cluster") ||
      !identical(sort_by, "probability") || !isTRUE(min_docs == 1)) {
    .thg_bad_input(paste0(
      "a topic model has no documents of its own and ranks its words by ",
      "probability: `coherence = \"npmi_cluster\"`, `sort_by = \"share\"` ",
      "and `min_docs` apply to `clusters` only"))
  }
  .tm_check_fitted_on(topics, hg)
  present <- .thg_presence(hg$incidence)
  table <- topics$words
  labels <- topics$topics$topic
  vocabulary <- unique(table$word)
  probability <- matrix(0, length(labels), length(vocabulary),
                        dimnames = list(labels, vocabulary))
  probability[cbind(match(table$topic, labels),
                    match(table$word, vocabulary))] <- table$probability
  probability <- probability[, colSums(probability) > 0, drop = FALSE]
  top <- lapply(stats::setNames(labels, labels), \(t) {
    ranked <- table[table$topic == t & table$probability > 0, , drop = FALSE]
    utils::head(ranked$word[.ho_order(ranked$rank)], n)
  })
  rows <- lapply(labels, \(topic) {
    top_words <- top[[topic]]
    coherence_value <- if (length(top_words) < 2L) {
      NA_real_
    } else {
      switch(coherence,
             umass = .thg_umass(.thg_present_words(present, top_words)),
             npmi = .thg_npmi(.thg_present_words(present, top_words)))
    }
    exclusivity_value <- switch(
      exclusivity,
      frex = .thg_frex(probability, topic, top_words, frexw),
      share = .thg_word_share(probability, topic, top_words),
      none = NA_real_)
    data.frame(
      topic = topic,
      size = topics$topics$documents[topics$topics$topic == topic],
      n_words = length(top_words),
      coherence = coherence_value, exclusivity = exclusivity_value,
      coherence_type = coherence, exclusivity_type = exclusivity,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  class(out) <- c("hypergraphs_topic_quality", "data.frame")
  out
}

# document x word presence (0/1) of an incidence matrix, kept sparse: a
# corpus vocabulary runs to tens of thousands of words, and quality reads
# only each topic's top words, which .thg_present_words() densifies.
.thg_presence <- function(incidence) {
  present <- methods::as(methods::as(methods::as(
    Matrix::Matrix(incidence, sparse = TRUE) != 0, "dMatrix"),
    "generalMatrix"), "CsparseMatrix")
  dimnames(present) <- dimnames(incidence)
  present
}

# the dense document x word presence of the given words
.thg_present_words <- function(present, words) {
  as.matrix(present[, words, drop = FALSE])
}

# cluster x word token counts over the words that occur in some clustered
# document (a word no cluster uses has no exclusivity: 0 / 0)
.thg_topic_counts <- function(hg, groups) {
  scope <- .thg_kw_scope(hg)
  counts <- .thg_kw_aggregate(groups, .thg_kw_counts(hg, scope))
  counts[, colSums(counts) > 0, drop = FALSE]
}

# top words by the cluster's word distribution: count descending, ties in
# vocabulary order (what order(decreasing = TRUE) does on stm's beta),
# keeping words found in at least `min_docs` of the cluster's documents
.thg_topic_top_probability <- function(counts, present, groups, n, min_docs) {
  support <- .thg_kw_aggregate(groups, present[, colnames(counts),
                                               drop = FALSE])
  lapply(stats::setNames(rownames(counts), rownames(counts)), \(cl) {
    # drop = FALSE and renamed: one vocabulary word would lose its name
    row <- stats::setNames(as.numeric(counts[cl, , drop = FALSE]),
                           colnames(counts))
    ord <- .ho_order(-row, seq_along(row))
    eligible <- row[ord] > 0 & support[cl, ord] >= min_docs
    names(row)[utils::head(ord[eligible], n)]
  })
}

# a (topic, word[, rank]) table -> named list of word vectors in rank order
.thg_topic_words_input <- function(words, vocabulary, n, levels = NULL) {
  # topicmodels::terms(): one column per topic, rows in rank order
  if (is.matrix(words) && is.character(words)) {
    labels <- colnames(words) %||% paste("Topic", seq_len(ncol(words)))
    words <- data.frame(topic = rep(labels, each = nrow(words)),
                        word = as.vector(words),
                        rank = rep(seq_len(nrow(words)), times = ncol(words)),
                        stringsAsFactors = FALSE)
  }
  # hg_keywords() output labels its topics `cluster`
  if (is.data.frame(words) && !"topic" %in% names(words) &&
      "cluster" %in% names(words)) {
    words$topic <- words$cluster
  }
  if (!is.data.frame(words) || !all(c("topic", "word") %in% names(words)) ||
      nrow(words) == 0L) {
    .thg_bad_input(paste0("`words` must be a non-empty data.frame with ",
                          "columns `word` and `topic` (or `cluster`), or a ",
                          "character matrix with one column per topic"))
  }
  topic <- as.character(words$topic)
  word <- as.character(words$word)
  rank <- if ("rank" %in% names(words)) words$rank else seq_along(word)
  if (anyNA(topic) || anyNA(word) || !is.numeric(rank) || anyNA(rank)) {
    .thg_bad_input("`words` has missing topics, words or ranks")
  }
  if (anyDuplicated(paste(topic, word, sep = "\r")) > 0L) {
    .thg_bad_input("`words` lists a word twice within one topic")
  }
  unknown <- setdiff(word, vocabulary)
  if (length(unknown) > 0L) {
    .thg_bad_input(sprintf("words not in the vocabulary of `hg`: %s",
                           paste(utils::head(unknown, 10L), collapse = ", ")))
  }
  topics <- .thg_kw_natural(unique(topic))
  if (!is.null(levels)) {
    stray <- setdiff(topics, levels)
    if (length(stray) > 0L) {
      .thg_bad_input(sprintf("topics of `words` that are not cluster labels: %s",
                             paste(stray, collapse = ", ")))
    }
    topics <- levels
  }
  lapply(stats::setNames(topics, topics), \(t) {
    in_topic <- topic == t
    utils::head(word[in_topic][.ho_order(rank[in_topic])], n)
  })
}

# UMass coherence (Mimno et al. 2011) in stm's form: the columns of
# `present` are the top words in rank order; sum over pairs m > l of
# log((D(m, l) + 0.01) / (D(l) + 0.01)) on the whole corpus.
.thg_umass <- function(present) {
  co <- crossprod(present)
  pairs <- which(lower.tri(co), arr.ind = TRUE)  # row m > column l
  sum(log(co[pairs] + 0.01) - log(diag(co)[pairs[, 2L]] + 0.01))
}

# FREX (Bischof & Airoldi 2012) summed over `top_words`, exactly as
# stm::exclusivity(): empirical-CDF ranks of exclusivity and frequency over
# the vocabulary, combined by a weighted harmonic mean.
.thg_frex <- function(counts, topic, top_words, frexw) {
  beta <- counts / rowSums(counts)
  share <- sweep(beta, 2L, colSums(beta), `/`)
  n_vocab <- ncol(beta)
  ex <- rank(share[topic, , drop = FALSE]) / n_vocab
  fr <- rank(beta[topic, , drop = FALSE]) / n_vocab
  frex <- stats::setNames(1 / (frexw / ex + (1 - frexw) / fr), colnames(beta))
  sum(frex[top_words])
}

# mean share of each top word's corpus count that falls in the cluster
.thg_word_share <- function(counts, topic, top_words) {
  total <- colSums(counts)
  mean(counts[topic, top_words] / total[top_words])
}

# mean pairwise NPMI of the columns of a document x word presence matrix
.thg_npmi <- function(present) {
  present <- as.matrix(present)
  n_docs <- nrow(present)
  n_words <- ncol(present)
  if (n_words < 2L || n_docs == 0L) {
    return(NA_real_)
  }
  p <- colSums(present) / n_docs
  joint <- crossprod(present) / n_docs
  pairs <- which(upper.tri(joint), arr.ind = TRUE)
  p_ij <- joint[pairs]
  p_i <- p[pairs[, 1L]]
  p_j <- p[pairs[, 2L]]
  npmi <- ifelse(p_ij > 0,
                 log(p_ij / (p_i * p_j)) / (-log(p_ij)),
                 -1)
  # a pair present in every document has p_ij = 1 and NPMI 1 by convention
  npmi[p_ij >= 1] <- 1
  mean(npmi)
}

#' @rdname hg_topic_quality
#' @param x A table returned by the verb.
#' @param ... Unused; for S3 consistency.
#' @export
plot.hypergraphs_topic_quality <- function(x, ...) {
  d <- .ho_plain(x)
  coherence_label <- switch(d$coherence_type[[1L]] %||% "npmi_cluster",
                            umass = "coherence (UMass, sum over word pairs)",
                            npmi = "coherence (mean NPMI of top words)",
                            "coherence (mean in-topic NPMI of top words)")
  exclusivity_label <- switch(d$exclusivity_type[[1L]] %||% "share",
                              frex = "exclusivity (FREX, sum over top words)",
                              none = "exclusivity (not computed)",
                              "exclusivity (mean share of top words)")
  sized <- !all(is.na(d$size))
  d$exclusivity_shown <- ifelse(is.na(d$exclusivity), 0, d$exclusivity)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$coherence,
                                       y = .data$exclusivity_shown))
  p <- if (sized) {
    p + ggplot2::geom_point(ggplot2::aes(size = .data$size),
                            colour = .thg_okabe_ito[4L], alpha = 0.8) +
      ggplot2::scale_size_area(max_size = 10, name = "documents")
  } else {
    p + ggplot2::geom_point(colour = .thg_okabe_ito[4L], size = 3)
  }
  p +
    ggplot2::geom_text(ggplot2::aes(label = .data$topic), vjust = -0.9,
                       size = 3) +
    ggplot2::labs(x = coherence_label, y = exclusivity_label) +
    ggplot2::theme_minimal(base_size = 12)
}

#' Soft topic membership from the spectral embedding
#'
#' Calculates soft topic memberships from a hard partition of documents.
#' Each document is assigned a membership weight for every topic based
#' on its distance from the topic centers in the spectral embedding.
#'
#' Documents are embedded using the same hypergraph Laplacian as
#' [hg_cluster()], with the same `type` and `edge_weights` arguments.
#' Each topic center is the mean position of the documents assigned to
#' that topic.
#'
#' Membership weights are calculated using fuzzy c-means with a fuzziness
#' parameter of 2. A document's membership in a topic is proportional to
#' the inverse squared distance between the document and the topic
#' center. Weights are normalized to sum to one across all topics for
#' each document.
#'
#' A document located exactly at a topic center has membership 1 in
#' that topic. If several topic centers coincide at the document's
#' position, membership is divided equally among them. With two topics,
#' a document halfway between their centers has membership 0.5 in each.
#'
#' Membership weights depend on the number of topics `k`. Uniform
#' membership corresponds to `1 / k`, so individual weights may be
#' relatively small when there are many topics, even for documents with
#' a clear preference for one topic. Interpret the weights as measures
#' of relative association rather than probabilities of topic membership.
#' For example, weights of 0.15 and 0.11 indicate that a document's
#' membership in the first topic is approximately 1.4 times its
#' membership in the second.
#'
#' @param hg The document hypergraph used to obtain the clustering.
#' @param clusters A data frame returned by [hg_cluster()], with columns
#'   `node` and `cluster`, or a named vector of cluster labels.
#' @inheritParams hg_cluster
#' @return A base `data.frame` of class `hypergraphs_membership`, with
#'   one row per document and topic combination and the following columns:
#'   * `node`: document node name.
#'   * `cluster`: cluster label from the hard partition.
#'   * `topic`: topic label for which membership is calculated.
#'   * `membership`: soft membership weight. Weights sum to one across
#'     all topics for each document.
#'
#'   The `plot()` method shows, for each topic, the distribution of
#'   membership weights of the documents assigned to that topic.
#'   Weights concentrated near 1 indicate a compact topic, whereas
#'   weights extending towards 0.5 indicate overlap with neighboring
#'   topics.
#'
#'   Raises an error of class `hypergraphs_bad_input` if unknown node
#'   names are supplied.
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots",
#'   cooking_2 = "this soup recipe needs salt on a cold night",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars all night"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
#' topics <- hg_cluster(hg, k = 2, seed = 1)
#' hg_membership(hg, topics)
#' @export
hg_membership <- function(hg, clusters, type = c("zhou", "random_walk"),
                          edge_weights = NULL) {
  type <- match.arg(type)
  groups <- .thg_topic_groups(hg, clusters)
  k <- nlevels(groups)
  embedding <- hg_cluster(hg, k = k, type = type, edge_weights = edge_weights,
                          seed = 1L, what = "embedding")
  dims <- grep("^dim", names(embedding), value = TRUE)
  x <- as.matrix(embedding[, dims, drop = FALSE])
  rownames(x) <- embedding$node
  group_of <- groups[match(embedding$node, hg$nodes)]
  keep <- !is.na(group_of)
  x <- x[keep, , drop = FALSE]
  group_of <- droplevels(group_of[keep])
  centres <- do.call(rbind, lapply(levels(group_of), \(cl) {
    colMeans(x[group_of == cl, , drop = FALSE])
  }))
  # squared distances of every document to every centre, then the fuzzy
  # c-means membership with fuzziness 2: u_ik = 1 / sum_j (d_ik / d_jk)^2
  d2 <- outer(rowSums(x^2), rowSums(centres^2), `+`) - 2 * x %*% t(centres)
  d2 <- pmax(d2, 0)
  at_centre <- d2 < .Machine$double.eps
  inv <- 1 / pmax(d2, .Machine$double.eps)
  membership <- inv / rowSums(inv)
  # a document at a centre belongs to it alone; at several coincident
  # centres it is shared equally among them, so every row sums to one
  on_centre <- rowSums(at_centre) > 0
  membership[on_centre, ] <- at_centre[on_centre, , drop = FALSE] /
    rowSums(at_centre[on_centre, , drop = FALSE])
  out <- data.frame(
    node = rep(rownames(x), times = ncol(membership)),
    cluster = rep(as.character(group_of), times = ncol(membership)),
    topic = rep(levels(group_of), each = nrow(membership)),
    membership = as.numeric(membership),
    stringsAsFactors = FALSE
  )
  out <- out[.ho_order(match(out$node, rownames(x)),
                   match(out$topic, levels(group_of))), , drop = FALSE]
  rownames(out) <- NULL
  class(out) <- c("hypergraphs_membership", "data.frame")
  out
}

#' @rdname hg_membership
#' @param x A table returned by the verb.
#' @param ... Unused; for S3 consistency.
#' @export
plot.hypergraphs_membership <- function(x, ...) {
  d <- .ho_plain(x)
  own <- d[d$cluster == d$topic, , drop = FALSE]
  own$topic <- factor(own$topic, levels = rev(.thg_kw_natural(unique(own$topic))))
  ggplot2::ggplot(own, ggplot2::aes(x = .data$membership, y = .data$topic)) +
    ggplot2::geom_boxplot(fill = .thg_okabe_ito[2L], colour = "grey30",
                          outlier.size = 0.8, width = 0.6) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "membership of a topic's documents in that topic",
                  y = NULL) +
    ggplot2::theme_minimal(base_size = 12)
}

#' Joint clustering of nodes and hyperedges
#'
#' Partitions the nodes and hyperedges of a hypergraph simultaneously
#' using spectral co-clustering. For a document-word hypergraph, each
#' co-cluster consists of a set of documents and a set of words that
#' characterize them.
#'
#' Let \eqn{A} be the incidence matrix, with nodes as rows, hyperedges as
#' columns and entries given by the stored incidence weights (counts or
#' tf-idf weights for a [text_hypergraph()]). Let \eqn{D_1} and \eqn{D_2}
#' be the diagonal matrices of row and column sums, respectively.
#' The normalized incidence matrix
#' \eqn{A_n = D_1^{-1/2} A D_2^{-1/2}} is decomposed using singular
#' value decomposition (SVD).
#'
#' After discarding the leading singular pair, the next
#' \eqn{\ell = \lceil \log_2 k \rceil} left and right singular vectors,
#' collected in matrices \eqn{U} and \eqn{V}, define the joint embedding
#' \eqn{Z = [D_1^{-1/2} U;\ D_2^{-1/2} V]}.
#' The embedding contains one row per node and one row per hyperedge.
#' K-means clustering of these rows produces `k` co-clusters.
#'
#' For a binary incidence matrix with unit hyperedge weights, the node
#' embedding spans the same space as the hypergraph Laplacian eigenvectors
#' used by [hg_cluster()]: the squared singular values equal one minus
#' the corresponding Laplacian eigenvalues. Co-clustering therefore
#' extends the same spectral partition to both sides of the bipartite
#' graph. With other weights, the two methods differ because the
#' Laplacian uses only the binary incidence pattern.
#'
#' A co-cluster may contain only nodes or only hyperedges.
#'
#' @param hg A hypergraph of class `net_hg`, such as one created by
#'   [text_hypergraph()]. All nodes and hyperedges must be non-empty.
#' @param k Number of co-clusters. An integer greater than or equal to 2.
#' @param seed A single integer specifying the random seed for k-means.
#'   If supplied, the caller's random number generator state is restored
#'   on exit. The default, `NULL`, uses the current random number stream.
#' @param nstart Number of random starts for k-means. Defaults to `25L`.
#' @param what Character string specifying the output: `"clusters"`
#'   (default) for cluster assignments only, or `"embedding"` for cluster
#'   assignments and embedding coordinates.
#' @section Identified partitions:
#' The leading singular pair is discarded and the next
#' \eqn{\ell = \lceil \log_2 k \rceil} pairs are used for clustering.
#' The resulting spectral subspace is uniquely determined only if the
#' retained singular values are separated from the discarded ones.
#'
#' A disconnected hypergraph has a leading singular value of 1 for
#' each connected component. Likewise, a tie between the last retained
#' singular value and the first subsequent discarded value allows
#' rotations between the corresponding singular vectors. In either
#' case, the resulting partition depends on the SVD routine.
#' A warning of class `hypergraphs_tied_spectrum` identifies the tied
#' singular values.
#'
#' For disconnected hypergraphs, cluster each connected component
#' separately.
#'
#' @param role Character string specifying which rows to return:
#'   `"all"` (default) for both nodes and hyperedges, `"node"` for nodes
#'   (documents in a document-word hypergraph), or `"hyperedge"` for
#'   hyperedges (words in a document-word hypergraph).
#' @return A base `data.frame` with one row per node followed by one row
#'   per hyperedge, subject to filtering by `role`. The columns are:
#'   \describe{
#'     \item{`node`}{Node or hyperedge name.}
#'     \item{`role`}{Either `"node"` or `"hyperedge"`.}
#'     \item{`cluster`}{Cluster label (`"Cluster 1"`, `"Cluster 2"`, etc.),
#'       numbered in order of first appearance.}
#'   }
#'   If `what = "embedding"`, the data frame also contains the embedding
#'   coordinates in columns `dim1`, ..., `dimL`.
#'
#'   An error of class `hypergraphs_bad_input` is raised if:
#'   \itemize{
#'     \item `k` is not a whole number between 2 and the total number
#'       of nodes and hyperedges.
#'     \item The incidence matrix has fewer than \eqn{\ell + 1} singular
#'       pairs. For an \eqn{m \times n} incidence matrix, this requires
#'       \eqn{\ell + 1 \le \min(m, n)}, or equivalently
#'       \eqn{k \le 2^{\min(m, n) - 1}}.
#'     \item The embedding contains fewer than `k` distinct rows.
#'     \item The hypergraph contains an empty node or hyperedge, for
#'       which the normalization is undefined because its degree is zero.
#'   }
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots",
#'   cooking_2 = "this soup recipe needs salt on a cold night",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars all night"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
#' hg_cocluster(hg, k = 2, seed = 1)
#' hg_cocluster(hg, k = 2, seed = 1, role = "hyperedge")
#' @export
hg_cocluster <- function(hg, k, seed = NULL, nstart = 25L,
                         what = c("clusters", "embedding"),
                         role = c("all", "node", "hyperedge")) {
  .thg_check_hg(hg)
  what <- .ho_match_what(what)
  role <- match.arg(role)
  incidence <- hg$incidence
  n_rows <- nrow(incidence) + ncol(incidence)
  k <- .ho_check_count(k, "k", min = 2, max = max(2, n_rows))
  nstart <- .ho_check_count(nstart, "nstart")
  .ho_check_seed(seed)
  # Multipartition needs ceiling(log2(k)) singular pairs beyond the trivial
  # one, and an m x n incidence has only min(m, n) pairs in all
  n_vectors <- as.integer(ceiling(log2(k)))
  if (k > n_rows || n_vectors + 1L > min(dim(incidence))) {
    .thg_bad_input(sprintf(paste0(
      "`k` = %d co-clusters need %d non-trivial singular vectors, but a ",
      "%d x %d incidence has %d; the largest supported `k` is %d"),
      k, n_vectors, nrow(incidence), ncol(incidence),
      max(min(dim(incidence)) - 1L, 0L),
      min(n_rows, 2^max(min(dim(incidence)) - 1L, 0L))))
  }
  row_sum <- as.numeric(Matrix::rowSums(incidence))
  col_sum <- as.numeric(Matrix::colSums(incidence))
  if (any(row_sum <= 0) || any(col_sum <= 0)) {
    .thg_bad_input(paste0("co-clustering needs every node and hyperedge to ",
                          "carry positive weight; drop empty ones first"))
  }
  scaled <- Matrix::Diagonal(x = 1 / sqrt(row_sum)) %*% incidence %*%
    Matrix::Diagonal(x = 1 / sqrt(col_sum))
  # one pair more than is used, where the incidence has it, so that a tie
  # at the edge of the kept pairs can be seen
  n_pairs <- min(n_vectors + 2L, min(dim(incidence)))
  decomposition <- if (methods::is(incidence, "sparseMatrix") &&
                       n_pairs < min(dim(incidence))) {
    RSpectra::svds(scaled, k = n_pairs)
  } else {
    svd(as.matrix(scaled), nu = n_pairs, nv = n_pairs)
  }
  .thg_cocluster_check_spectrum(decomposition$d, n_vectors)
  keep <- seq_len(n_vectors) + 1L   # drop the trivial leading pair
  u <- decomposition$u[, keep, drop = FALSE]
  v <- decomposition$v[, keep, drop = FALSE]
  # fix each singular pair's sign (largest |u| entry positive) so the
  # embedding is reproducible across SVD backends
  flip <- apply(u, 2L, \(col) sign(col[which.max(abs(col))]))
  u <- sweep(u, 2L, flip, `*`)
  v <- sweep(v, 2L, flip, `*`)
  z <- rbind(u / sqrt(row_sum), v / sqrt(col_sum))
  colnames(z) <- paste0("dim", seq_len(n_vectors))
  names_out <- c(hg$nodes,
                 colnames(incidence) %||% paste0("e", seq_len(ncol(incidence))))

  if (nrow(unique(z)) < k) {
    .thg_bad_input(sprintf(paste0(
      "the embedding has fewer distinct rows than `k` = %d co-clusters; ",
      "lower `k`"), k))
  }
  # a seed is set for this call and the caller's stream restored on exit;
  # `seed = NULL` draws from (and advances) the caller's stream, as documented
  if (!is.null(seed)) .ho_local_seed(seed)
  fit <- .ho_kmeans(z, k, nstart = nstart, iter.max = 100L)
  # deterministic labels: "Cluster 1" is the first row's cluster, and so on
  relabel <- match(fit$cluster, unique(fit$cluster))
  out <- data.frame(
    node = names_out,
    role = rep(c("node", "hyperedge"), c(nrow(incidence), ncol(incidence))),
    cluster = paste("Cluster", relabel),
    stringsAsFactors = FALSE
  )
  if (identical(what, "embedding")) {
    out <- cbind(out, as.data.frame(z, row.names = NULL))
  }
  if (!identical(role, "all")) {
    out <- out[out$role == role, , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

# The kept singular pairs 2..(l + 1) are identified only when value 1 is
# simple (a connected hypergraph) and value l + 1 is apart from value l + 2.
.thg_cocluster_check_spectrum <- function(d, n_vectors) {
  close <- function(a, b) abs(a - b) < sqrt(.Machine$double.eps) * max(1, abs(a))
  tied_top <- length(d) >= 2L && close(d[[1L]], d[[2L]])
  last <- n_vectors + 1L
  tied_end <- length(d) > last && close(d[[last]], d[[last + 1L]])
  if (tied_top || tied_end) {
    at <- if (tied_top) c(1L, 2L) else c(last, last + 1L)
    warning(warningCondition(sprintf(paste0(
      "singular values %d and %d of the scaled incidence coincide (%.6g)%s, ",
      "so the singular vectors do not identify the co-clusters and the ",
      "partition depends on the SVD routine"), at[[1L]], at[[2L]],
      d[[at[[1L]]]],
      if (tied_top) ": the hypergraph is not connected" else ""),
      class = "hypergraphs_tied_spectrum", call = NULL))
  }
  invisible(NULL)
}
