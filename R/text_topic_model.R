# ---- Mixed-membership topic model: KL non-negative matrix factorization ----
#
# hg_topics() factorizes the document-word counts of a hypergraph, X ~ W H,
# with non-negative W (documents x topics) and H (topics x words), by the
# multiplicative updates that minimise the generalised Kullback-Leibler
# divergence (Lee & Seung 1999, 2001). With that divergence the fit is the
# maximum-likelihood solution of probabilistic latent semantic analysis
# (Hofmann 1999; Gaussier & Goutte 2005): after normalisation a row of W is
# a document's distribution over topics and a row of H a topic's
# distribution over words. The updates follow scikit-learn's multiplicative
# solver for beta = 1 (W then H in each step, the model's values floored at
# the float32 machine epsilon where the data are non-zero, and word weights
# below the double epsilon set to zero), so the two agree step for step;
# the local oracle checks that.
#
# The fit depends on its random start. Every start is kept, the best one
# (lowest divergence) is reported, and the others are compared with it by
# the average Jaccard agreement of the topics' ranked top words, topics
# matched one to one by the Hungarian method (Greene, O'Callaghan &
# Cunningham 2014).

# The float32 machine epsilon, the floor scikit-learn applies.
.TM_EPSILON <- 1.1920928955078125e-07

# Document-word counts of a hypergraph as a sparse documents x words matrix.
# A text hypergraph carries its counts in the text layer, whatever its
# orientation or weighting: per document for the bag construction, per
# sentence (summed to the document here) for the sentence construction.
# Window and kNN hyperedges keep no per-document counts and are refused.
# Any other hypergraph uses its incidence, nodes as documents and
# hyperedges as words.
.tm_counts <- function(hg) {
  layer <- hg$text
  if (!is.null(layer)) {
    w <- layer$weights
    if (identical(layer$construction, "sentence")) {
      w <- data.frame(doc = layer$sentences$doc[match(w$edge,
                                                      layer$sentences$edge)],
                      word = w$word, count = w$weight)
    } else if (!all(c("doc", "word", "count") %in% names(w))) {
      .thg_bad_input(sprintf(paste0(
        "a text hypergraph built with construction = \"%s\" keeps no ",
        "document-word counts; build it with construction = \"bag\" or ",
        "\"sentence\" to fit topics"), layer$construction))
    }
    docs <- .ho_sort(unique(as.character(w$doc)))
    words <- .ho_sort(unique(as.character(w$word)))
    return(Matrix::sparseMatrix(
      i = match(w$doc, docs), j = match(w$word, words),
      x = as.numeric(w$count), dims = c(length(docs), length(words)),
      dimnames = list(docs, words)))
  }
  # Matrix() first: as() on a base matrix needs the Matrix namespace loaded.
  # A square incidence must stay a general matrix, not a symmetric one.
  inc <- methods::as(methods::as(
    Matrix::Matrix(hg$incidence + 0, sparse = TRUE, doDiag = FALSE),
    "generalMatrix"), "CsparseMatrix")
  dimnames(inc) <- list(hg$nodes, colnames(hg$incidence) %||%
                          sprintf("h%d", seq_len(ncol(inc))))
  inc
}

# The model's value W H at the non-zero cells of X, floored as scikit-learn
# does. The factors are stored transposed (topics x documents, topics x
# words) so that a cell reads two contiguous columns.
.tm_fitted <- function(Wt, Htt, i, j) {
  pmax(colSums(Wt[, i, drop = FALSE] * Htt[, j, drop = FALSE]), .TM_EPSILON)
}

# Generalised KL divergence D(X || W H) over every cell: the non-zero cells
# contribute x log(x / wh) - x, and every cell contributes its wh. The
# logarithm is taken on the positive cells only (0 log 0 = 0), so a zero
# stored explicitly in a sparse matrix cannot turn the sum into NaN.
.tm_divergence <- function(x, wh, Wt, Htt) {
  positive <- x > 0
  sum(x[positive] * log(x[positive] / wh[positive])) - sum(x) +
    sum(rowSums(Wt) * rowSums(Htt))
}

# One fit from given starting factors (Wt: k x documents, Htt: k x words),
# each step updating W and then H as scikit-learn's multiplicative solver
# does for beta = 1. The divergence is checked every `check_every` steps.
# Multiplicative updates are sequential by construction: each step reads
# the factors the previous step produced, so the loop cannot be vectorised.
.tm_fit <- function(X, Wt, Htt, max_iter, tol, check_every = 10L) {
  # explicit zeros are dropped, so the stored cells are the non-zero cells
  # the updates and the divergence are defined on
  X <- Matrix::drop0(methods::as(X, "CsparseMatrix"))
  i <- X@i + 1L
  j <- rep.int(seq_len(ncol(X)), diff(X@p))
  x <- X@x
  ratio <- X
  floor_zero <- function(v) {
    v[v == 0] <- .TM_EPSILON
    v
  }
  previous <- .tm_divergence(x, .tm_fitted(Wt, Htt, i, j), Wt, Htt)
  current <- previous
  converged <- FALSE
  iterations <- 0L
  for (step in seq_len(max_iter)) {
    iterations <- step
    ratio@x <- x / .tm_fitted(Wt, Htt, i, j)
    Wt <- Wt * as.matrix(Matrix::tcrossprod(Htt, ratio)) /
      floor_zero(rowSums(Htt))
    ratio@x <- x / .tm_fitted(Wt, Htt, i, j)
    Htt <- Htt * as.matrix(Wt %*% ratio) / floor_zero(rowSums(Wt))
    # word weights that underflow the double epsilon are set to zero, the
    # stabilisation scikit-learn applies to H for this divergence
    Htt[Htt < .Machine$double.eps] <- 0
    if (step %% check_every == 0L || step == max_iter) {
      current <- .tm_divergence(x, .tm_fitted(Wt, Htt, i, j), Wt, Htt)
      if (tol > 0 && abs(previous - current) <= tol * abs(previous)) {
        converged <- TRUE
        break
      }
      previous <- current
    }
  }
  list(W = t(Wt), Ht = t(Htt), divergence = current,
       iterations = iterations, converged = converged)
}

# Starting factors: uniform on (0.5, 1.5) scaled so that W H has the mean of
# X, drawn from the caller's (already seeded) stream.
.tm_start <- function(X, k) {
  scale <- sqrt(sum(X) / (prod(dim(X)) * k))
  list(Wt = matrix(stats::runif(k * nrow(X), 0.5, 1.5) * scale, k, nrow(X)),
       Htt = matrix(stats::runif(k * ncol(X), 0.5, 1.5) * scale, k, ncol(X)))
}

# Average Jaccard of two ranked word lists (Greene et al. 2014): the mean,
# over depths 1..t, of the Jaccard coefficient of the two top-d sets.
.tm_average_jaccard <- function(a, b) {
  depth <- min(length(a), length(b))
  mean(vapply(seq_len(depth), \(d) {
    top_a <- a[seq_len(d)]
    top_b <- b[seq_len(d)]
    length(intersect(top_a, top_b)) / length(union(top_a, top_b))
  }, numeric(1L)))
}

# The Hungarian method (Kuhn 1955; Munkres 1957) for a square cost matrix:
# the permutation p minimising sum(cost[i, p[i]]). Shortest augmenting
# paths with row and column potentials; each augmentation reads the
# potentials the previous one left, so the loops are sequential.
.tm_hungarian <- function(cost) {
  n <- nrow(cost)
  .ho_require("`cost` must be a square numeric matrix" =
              is.matrix(cost) && is.numeric(cost) && ncol(cost) == n)
  u <- numeric(n + 1L)
  v <- numeric(n + 1L)
  match_col <- integer(n + 1L)   # row matched to each column (0 = none)
  way <- integer(n + 1L)
  for (row in seq_len(n)) {
    match_col[1L] <- row
    col0 <- 1L
    minv <- rep(Inf, n + 1L)
    used <- rep(FALSE, n + 1L)
    repeat {
      used[col0] <- TRUE
      row0 <- match_col[col0]
      delta <- Inf
      col1 <- 0L
      for (col in 2:(n + 1L)) {
        if (!used[col]) {
          reduced <- cost[row0, col - 1L] - u[row0 + 1L] - v[col]
          if (reduced < minv[col]) {
            minv[col] <- reduced
            way[col] <- col0
          }
          if (minv[col] < delta) {
            delta <- minv[col]
            col1 <- col
          }
        }
      }
      for (col in seq_len(n + 1L)) {
        if (used[col]) {
          u[match_col[col] + 1L] <- u[match_col[col] + 1L] + delta
          v[col] <- v[col] - delta
        } else {
          minv[col] <- minv[col] - delta
        }
      }
      col0 <- col1
      if (match_col[col0] == 0L) break
    }
    repeat {
      col1 <- way[col0]
      match_col[col0] <- match_col[col1]
      col0 <- col1
      if (col0 == 1L) break
    }
  }
  assignment <- integer(n)
  assignment[match_col[2:(n + 1L)]] <- seq_len(n)
  assignment
}

# Ranked top words of every topic of a fit (columns of Ht).
.tm_top_words <- function(Ht, words, depth) {
  lapply(seq_len(ncol(Ht)), \(t) words[.ho_order(-Ht[, t], words)][seq_len(depth)])
}

# Agreement of a fit with the reference: topics matched one to one by the
# Hungarian method on their average Jaccard, then averaged. Returns the
# mean agreement and the matched agreement of every reference topic.
# Average Jaccard of every reference topic against every other topic, all
# pairs at once: word w is in the first d words of both lists exactly when
# its rank in each is at most d, so the overlaps at depth d are one product
# of rank indicators. Each cell is then averaged with mean(), as
# .tm_average_jaccard() does pair by pair. Top-word lists hold distinct
# words, so |a u b| = 2d - |a n b|.
.tm_similarity <- function(reference, other) {
  depth <- min(lengths(c(reference, other)))
  vocabulary <- unique(c(unlist(reference), unlist(other)))
  ranks <- function(tops) {
    out <- matrix(Inf, length(tops), length(vocabulary))
    rows <- rep(seq_along(tops), each = depth)
    words <- unlist(lapply(tops, \(t) t[seq_len(depth)]))
    out[cbind(rows, match(words, vocabulary))] <- rep(seq_len(depth),
                                                      length(tops))
    out
  }
  ref_rank <- ranks(reference)
  other_rank <- ranks(other)
  # one topics x topics slice per depth (vapply() would drop a 1 x 1 slice
  # to a vector)
  jaccard <- array(unlist(lapply(seq_len(depth), \(d) {
    shared <- tcrossprod((ref_rank <= d) * 1, (other_rank <= d) * 1)
    shared / (2 * d - shared)
  })), c(length(reference), length(other), depth))
  apply(jaccard, c(1L, 2L), mean)
}
.tm_agreement <- function(reference, other) {
  k <- length(reference)
  similarity <- .tm_similarity(reference, other)
  matched <- .tm_hungarian(max(similarity) - similarity)
  per_topic <- similarity[cbind(seq_len(k), matched)]
  list(mean = mean(per_topic), per_topic = per_topic)
}

#' Fit a mixed-membership topic model to a hypergraph
#'
#' Fits a topic model in which each document is represented as a mixture
#' of topics and each topic as a probability distribution over words.
#'
#' The document-word count matrix \eqn{X} is approximated by the product
#' \eqn{W H}, where \eqn{W} is a non-negative document-by-topic matrix
#' and \eqn{H} is a non-negative topic-by-word matrix. Multiplicative
#' updates minimize the generalized Kullback-Leibler divergence between
#' \eqn{X} and \eqn{W H}. This formulation corresponds to maximum-likelihood
#' estimation in probabilistic latent semantic analysis.
#'
#' To obtain the document-specific topic shares \eqn{P(z \mid d)}, each
#' column of \eqn{W} is multiplied by the corresponding topic's total
#' word mass \eqn{\sum_w H_{zw}}, and the resulting rows are normalized
#' to sum to one. Normalizing the rows of \eqn{H} gives the topic-specific
#' word probabilities \eqn{P(w \mid z)}. Unlike this model, latent
#' Dirichlet allocation (LDA) places Dirichlet priors on these
#' distributions.
#'
#' Because the fit depends on its random initialization, the model is
#' fitted from `nstart` random starts. The fit with the lowest divergence
#' is retained. The topics from each remaining fit are matched one-to-one
#' to those of the retained fit using the Hungarian method, with the
#' average Jaccard coefficient over the ranked lists of the top `depth`
#' words as the similarity measure. The coefficients of the matched
#' topics are averaged to measure agreement between fits. A high topic
#' `agreement` indicates that similar topics were recovered across
#' random starts.
#'
#' For text hypergraphs created by [text_hypergraph()], the model uses
#' document-word counts regardless of node orientation or incidence
#' weighting. For sentence hypergraphs, sentence-level counts are
#' aggregated by document. Window and kNN text hypergraphs do not retain
#' document-word counts and raise `hypergraphs_bad_input`. For other
#' hypergraphs, the model uses the incidence matrix, treating nodes as
#' documents and hyperedges as words.
#'
#' @param hg A `net_hg` or `text_hypergraph` object.
#' @param k Number of topics. A whole number of at least 2 and strictly
#'   less than both the number of documents and the number of words.
#' @param nstart Number of random starts (default `10`).
#' @param max_iter Maximum number of multiplicative updates per start
#'   (default `1000`).
#' @param tol Relative convergence tolerance for the divergence
#'   (default `1e-5`). Convergence is reached when the relative change
#'   in divergence between successive checks, performed every ten
#'   updates, falls below this value. Set to `0` to run every start for
#'   `max_iter` updates.
#' @param depth Number of top-ranked words per topic to compare across
#'   random starts (default `10`).
#' @param seed A whole number that seeds the first start, or `NULL` (the
#'   default) to draw that number from the current random number stream, so
#'   that a session seeded with `set.seed()` gives the same fit each time.
#'   Start `r` uses `seed + r - 1`, which must not pass the largest
#'   integer. With a seed supplied, the caller's
#'   random number stream is restored on exit. With `NULL` it moves on by
#'   one draw. The seed that was used is stored in the result.
#' @param parallel Logical. If `TRUE`, run the starts in parallel using
#'   `parallel::mclapply()` (not available on Windows). Each start uses
#'   its own seed, so parallel and serial execution give identical
#'   results. Default `FALSE`.
#' @param n_cores Number of cores to use when `parallel = TRUE`
#'   (default `2`).
#' @return A `net_hg_topics` object. Use [hg_get()] to extract the
#'   following tables by specifying `what`:
#'   \describe{
#'     \item{`"topics"` (default)}{One row per topic, with columns
#'       `topic`, `prevalence` (mean topic share across documents),
#'       `documents` (sum of topic shares, representing the expected
#'       number of documents), `agreement` (mean matched average
#'       Jaccard coefficient across the other starts) and `top_words`.}
#'     \item{`"shares"`}{One row per document and topic, with columns
#'       `node`, `topic` and `share`. Shares sum to one within each
#'       document.}
#'     \item{`"words"`}{One row per topic and word, with columns `topic`,
#'       `rank`, `word` and `probability`. Returns the `n` highest-ranked
#'       words per topic.}
#'     \item{`"documents"`}{One row per document, identifying the topic
#'       with the largest share. Columns are `node`, `topic` and `share`.}
#'     \item{`"restarts"`}{One row per random start, with columns `run`,
#'       `divergence`, `iterations`, `converged`, `best` and `agreement`.}
#'     \item{`"prevalence"`}{Requires `group`. Returns one row per topic
#'       and document group, with columns `topic`, `group`, `prevalence`
#'       (mean topic share within the group), `documents` (sum of topic
#'       shares within the group), `n` (number of documents in the group)
#'       and `top_words`. This table describes topic prevalence by
#'       a grouping covariate.}
#'   }
#'
#'   The `print()` method displays the topics, `summary()` displays all
#'   tables, and `plot()` displays the top words of each topic by
#'   default.
#'
#'   A start that reaches `max_iter` without converging issues a
#'   `hypergraphs_no_converge` warning.
#' @section Conditions:
#' `hypergraphs_bad_input` is raised if `hg` is not a hypergraph, `k`
#' is outside the permitted range, or any control argument is invalid.
#' @seealso [hg_topic_quality()] for evaluating topic quality based on
#'   topic words, and [hg_cluster()] for partitioning documents into
#'   clusters.
#' @examples
#' corpus <- c(
#'   a = "soup salt onion soup broth", b = "salt soup broth onion",
#'   c = "stars sky moon night", d = "sky stars night moon moon",
#'   e = "soup stars salt sky night broth")
#' fit <- hg_topics(text_hypergraph(corpus), k = 2, nstart = 3, seed = 1)
#' fit
#' shares <- hg_get(fit, what = "shares")
#' shares$share <- round(shares$share, 3)
#' shares
#' hg_get(fit, what = "words", n = 4)
#' @export
hg_topics <- function(hg, k, nstart = 10L, max_iter = 1000L, tol = 1e-5,
                      depth = 10L, seed = NULL, parallel = FALSE,
                      n_cores = 2L) {
  .thg_check_hg(hg)
  whole <- function(v, low) {
    is.numeric(v) && length(v) == 1L && is.finite(v) && v >= low &&
      v == round(v)
  }
  X <- .tm_counts(hg)
  if (any(!is.finite(X@x)) || any(X@x < 0)) {
    .thg_bad_input(paste0("the document-word counts of `hg` must be finite ",
                          "and non-negative"))
  }
  if (!whole(k, 2) || k >= min(dim(X))) {
    .thg_bad_input(sprintf(paste0(
      "`k` must be a whole number from 2 to %d (smaller than the numbers of ",
      "documents and words)"), min(dim(X)) - 1L))
  }
  if (!whole(nstart, 1) || !whole(max_iter, 1) || !whole(depth, 1) ||
      !(is.null(seed) || whole(seed, -.Machine$integer.max))) {
    .thg_bad_input(paste0("`nstart`, `max_iter` and `depth` must be whole ",
                          "numbers of at least 1, and `seed` NULL or a whole ",
                          "number"))
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0) {
    .thg_bad_input("`tol` must be a single non-negative number")
  }
  # every start's seed is checked here, before a worker is started
  .ho_check_seed(seed, nstart)
  k <- as.integer(k)
  depth <- as.integer(min(depth, ncol(X)))
  # with `seed = NULL` the seed is drawn before the stream is saved, so the
  # caller's stream moves on by that draw and by nothing else
  seed <- .ho_resolve_seed(seed)
  old_seed <- if (exists(".Random.seed", envir = globalenv())) {
    get(".Random.seed", envir = globalenv())
  }
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = globalenv())) {
        rm(".Random.seed", envir = globalenv())
      }
    } else {
      assign(".Random.seed", old_seed, envir = globalenv())
    }
  }, add = TRUE)
  # every start seeds itself, so the parallel run reproduces the serial one
  one_start <- \(r) {
    set.seed(.ho_run_seed(seed, r))
    start <- .tm_start(X, k)
    .tm_fit(X, start$Wt, start$Htt, as.integer(max_iter), tol)
  }
  runs <- seq_len(as.integer(nstart))
  fits <- .ho_apply(runs, one_start, parallel = parallel, n_cores = n_cores)
  converged <- vapply(fits, \(f) f$converged, logical(1L))
  divergence <- vapply(fits, \(f) f$divergence, numeric(1L))
  best <- which.min(divergence)
  if (tol > 0 && !converged[best]) {
    warning(warningCondition(sprintf(paste0(
      "the kept start did not converge in %d updates (tol = %g); raise ",
      "`max_iter`"), max_iter, tol),
      class = "hypergraphs_no_converge", call = NULL))
  }
  words <- colnames(X)
  tops <- lapply(fits, \(f) .tm_top_words(f$Ht, words, depth))
  agreements <- lapply(seq_along(fits), \(r) .tm_agreement(tops[[best]],
                                                          tops[[r]]))
  others <- setdiff(seq_along(fits), best)
  topic_agreement <- if (length(others)) {
    rowMeans(matrix(unlist(lapply(agreements[others], `[[`, "per_topic")),
                    nrow = k))
  } else {
    rep(NA_real_, k)
  }
  documents <- if (is.null(hg$text)) NULL else
    .ho_plain(hg_get(hg, what = "documents"))
  .tm_result(fits[[best]], X, k, topic_agreement, fits, divergence, best,
             converged, agreements, others, documents,
             list(k = k, nstart = as.integer(nstart),
                  max_iter = as.integer(max_iter), tol = tol, depth = depth,
                  seed = as.integer(seed)))
}

# Assemble the result: topics ordered by prevalence, shares and word
# probabilities normalised, tables built once.
.tm_result <- function(fit, X, k, topic_agreement, fits, divergence, best,
                       converged, agreements, others, documents, params) {
  W <- fit$W
  Ht <- fit$Ht
  word_totals <- colSums(Ht)
  # P(z | d): W scaled by each topic's word mass, normalised per document
  mass <- W * matrix(word_totals, nrow(W), k, byrow = TRUE)
  doc_totals <- rowSums(mass)
  shares <- mass / ifelse(doc_totals > 0, doc_totals, 1)
  # P(w | z)
  probabilities <- Ht / matrix(ifelse(word_totals > 0, word_totals, 1),
                               nrow(Ht), k, byrow = TRUE)
  order_topics <- .ho_order(-colMeans(shares), seq_len(k))
  shares <- shares[, order_topics, drop = FALSE]
  probabilities <- probabilities[, order_topics, drop = FALSE]
  topic_agreement <- topic_agreement[order_topics]
  labels <- sprintf("Topic %d", seq_len(k))
  docs <- rownames(X)
  words <- colnames(X)
  share_table <- data.frame(
    node = rep(docs, times = k),
    topic = rep(labels, each = length(docs)),
    share = as.vector(shares), stringsAsFactors = FALSE)
  share_table <- share_table[.ho_order(match(share_table$node, docs),
                                   match(share_table$topic, labels)), ]
  rownames(share_table) <- NULL
  word_table <- do.call(rbind, lapply(seq_len(k), \(t) {
    ranked <- .ho_order(-probabilities[, t], words)
    data.frame(topic = labels[t], rank = seq_along(ranked),
               word = words[ranked], probability = probabilities[ranked, t],
               stringsAsFactors = FALSE)
  }))
  rownames(word_table) <- NULL
  top_words <- vapply(seq_len(k), \(t) {
    topic_words <- word_table$word[word_table$topic == labels[t]]
    paste(utils::head(topic_words, 5L), collapse = ", ")
  }, character(1L))
  topic_table <- data.frame(
    topic = labels, prevalence = colMeans(shares),
    documents = colSums(shares), agreement = topic_agreement,
    top_words = top_words, stringsAsFactors = FALSE)
  dominant <- max.col(shares, ties.method = "first")
  document_table <- data.frame(
    node = docs, topic = labels[dominant],
    share = shares[cbind(seq_along(docs), dominant)],
    stringsAsFactors = FALSE)
  restarts <- data.frame(
    run = seq_along(fits), divergence = divergence,
    iterations = vapply(fits, \(f) f$iterations, integer(1L)),
    converged = converged, best = seq_along(fits) == best,
    agreement = vapply(agreements, `[[`, numeric(1L), "mean"))
  structure(list(topics = topic_table, shares = share_table,
                 words = word_table, documents = document_table,
                 restarts = restarts, documents_table = documents,
                 n_documents = length(docs),
                 n_words = length(words), params = params,
                 corpus = .tm_signature(X)),
            class = "net_hg_topics")
}

# What identifies the corpus a model was fitted on: its document ids, its
# words, and the token total of each (named, so a reordering of the same
# corpus matches).
.tm_signature <- function(X) {
  list(documents = stats::setNames(as.numeric(Matrix::rowSums(X)),
                                   rownames(X)),
       words = stats::setNames(as.numeric(Matrix::colSums(X)), colnames(X)))
}

# Refuse a topic model that was not fitted on `hg`: the same documents and
# words (in any order) with the same token totals. A model saved before the
# signature was kept is checked on its document ids and words only.
.tm_check_fitted_on <- function(topics, hg) {
  current <- .tm_signature(.tm_counts(hg))
  same_set <- function(a, b) {
    length(a) == length(b) && setequal(a, b) && anyDuplicated(a) == 0L
  }
  same_totals <- function(a, b) {
    isTRUE(all.equal(unname(a[names(b)]), unname(b)))
  }
  fitted <- topics$corpus
  ok <- if (is.null(fitted)) {
    same_set(unique(topics$shares$node), names(current$documents)) &&
      same_set(unique(topics$words$word), names(current$words))
  } else {
    same_set(names(fitted$documents), names(current$documents)) &&
      same_set(names(fitted$words), names(current$words)) &&
      same_totals(fitted$documents, current$documents) &&
      same_totals(fitted$words, current$words)
  }
  if (!ok) {
    .thg_bad_input(paste0("`topics` was not fitted on `hg`: their documents, ",
                          "words or counts differ"))
  }
  invisible(topics)
}

#' @rdname hg_topics
#' @param x A `net_hg_topics` object.
#' @param what Table to return: `"topics"` (default), `"shares"`,
#'   `"words"`, `"documents"`, `"restarts"` or `"prevalence"`. The
#'   prevalence table gives the mean topic shares within the document
#'   groups specified by `group`.
#' @param n Number of words per topic for `hg_get(what = "words")`
#'   (default `10`), number of rows to display for `print()`
#'   (default `10`), or number of words to display per topic for
#'   `plot(type = "words")` (default `8`).
#' @param topic Topic labels to retain, such as `"Topic 3"`. Applicable
#'   only when `what` is `"shares"`, `"words"` or `"prevalence"`.
#'   Using `topic` with any other value of `what` raises
#'   `hypergraphs_bad_input`.
#' @param group Document grouping for `what = "prevalence"`. Specify
#'   groups as the name of a column in the document table of the
#'   modeled text hypergraph (e.g. `group = "period"`), a named
#'   character vector whose names are document IDs, or a data frame
#'   containing a `node` column and a `label`, `cluster`, `community`
#'   or `predicted` column. Documents without an assigned group are
#'   excluded.
#' @param top Maximum number of rows to return, retaining the first
#'   `top` rows of the table.
#' @param ... Additional arguments. Must be empty for [hg_get()];
#'   unknown arguments raise `hypergraphs_bad_input`. Other methods
#'   documented on this page ignore additional arguments.
#' @export
hg_get.net_hg_topics <- function(x, what = c("topics", "shares", "words",
                                             "documents", "restarts",
                                             "prevalence"), ...,
                                 n = 10L, topic = NULL, group = NULL,
                                 top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_hg_topics`")
  what <- .ho_match_what(what)
  if (identical(what, "prevalence")) {
    return(.ho_top(.tm_prevalence(x, group, topic), top))
  }
  if (!is.null(group)) {
    .thg_bad_input("`group` applies only to `what = \"prevalence\"`")
  }
  if (!is.null(topic) && !what %in% c("shares", "words")) {
    .thg_bad_input(paste0("`topic` applies only to `what = \"shares\"`, ",
                          "`\"words\"` and `\"prevalence\"`"))
  }
  out <- x[[what]]
  if (!is.null(topic)) {
    if (!all(topic %in% x$topics$topic)) {
      .thg_bad_input(sprintf("`topic` must be among %s",
                             paste(x$topics$topic, collapse = ", ")))
    }
    out <- out[out$topic %in% topic, , drop = FALSE]
  }
  if (identical(what, "words")) {
    n <- .ho_check_count(n, "n", allow_inf = TRUE)
    out <- out[out$rank <= n, , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}

# Topic prevalence by group (Roberts et al. 2014): the mean share of each
# topic over the documents of each group, with the summed shares (the
# expected number of documents) and the group size. One row per topic and
# group, topics in the model's order.
.tm_prevalence <- function(x, group, topic) {
  if (is.null(group)) {
    .thg_bad_input("`what = \"prevalence\"` needs `group`, the group of each document")
  }
  groups <- if (is.character(group) && length(group) == 1L &&
                is.null(names(group))) {
    documents <- x$documents_table
    if (!is.data.frame(documents) || !group %in% names(documents)) {
      .thg_bad_input(sprintf(paste0("`group` = \"%s\" must name a column of ",
                                    "the modeled hypergraph's document table"),
                             group))
    }
    stats::setNames(as.character(documents[[group]]), documents$doc)
  } else {
    .thg_labels_input(group)
  }
  if (!is.character(groups) || is.null(names(groups)) ||
      anyNA(names(groups))) {
    .thg_bad_input("`group` must be a named character vector or a data.frame with a `node` column")
  }
  groups <- .thg_check_assignment(groups, "group")
  shares <- x$shares
  shares$group <- unname(groups[as.character(shares$node)])
  shares <- shares[!is.na(shares$group), , drop = FALSE]
  if (nrow(shares) == 0L) {
    .thg_bad_input("no document of the model has a group in `group`")
  }
  if (!is.null(topic)) {
    if (!all(topic %in% x$topics$topic)) {
      .thg_bad_input(sprintf("`topic` must be among %s",
                             paste(x$topics$topic, collapse = ", ")))
    }
    shares <- shares[shares$topic %in% topic, , drop = FALSE]
  }
  means <- stats::aggregate(share ~ topic + group, data = shares, FUN = mean)
  sums <- stats::aggregate(share ~ topic + group, data = shares, FUN = sum)
  sizes <- tapply(shares$node, shares$group, \(v) length(unique(v)))
  out <- data.frame(topic = means$topic, group = means$group,
                    prevalence = means$share, documents = sums$share,
                    n = as.integer(sizes[means$group]))
  out <- merge(out, x$topics[c("topic", "top_words")], by = "topic",
               sort = FALSE)
  out <- out[.ho_order(match(out$topic, x$topics$topic), out$group), ,
             drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @rdname hg_topics
#' @export
print.net_hg_topics <- function(x, n = 10L, ...) {
  kept <- x$restarts[x$restarts$best, , drop = FALSE]
  .ho_cat(sprintf(paste0("Topic model (KL factorization): %d topics, %s, %s; ",
                         "best of %s (divergence %.6g, %s)\n"),
                  x$params$k, .ho_n(x$n_documents, "document"),
                  .ho_n(x$n_words, "word"), .ho_n(nrow(x$restarts), "start"),
                  kept$divergence,
                  if (isTRUE(kept$converged)) "converged" else "not converged"))
  .ho_print_table(x, n)
  invisible(x)
}

#' @rdname result-summary
#' @export
summary.net_hg_topics <- function(object, ...) .ho_summary(object)

#' @rdname hg_topics
#' @param y Unused.
#' @param type Plot type: `"words"` (default) displays the `n` most
#'   probable words of each topic, and `"prevalence"` displays the
#'   mean share of each topic within the document groups specified
#'   by `group`.
#' @return The `plot()` method returns a ggplot object. With
#'   `type = "words"`, the plot shows the `n` most probable words
#'   of each topic in a separate panel. With `type = "prevalence"`,
#'   the plot shows one bar per topic and document group, with topics
#'   labeled by their top words.
#' @export
plot.net_hg_topics <- function(x, y, n = 8L, type = c("words", "prevalence"),
                               group = NULL, ...) {
  type <- match.arg(type)
  if (identical(type, "prevalence")) {
    return(.tm_plot_prevalence(x, group))
  }
  if (!is.null(group)) {
    .thg_bad_input("`group` applies only to `type = \"prevalence\"`")
  }
  words <- hg_get(x, what = "words", n = n)
  words$label <- factor(paste(words$topic, words$word, sep = "\r"),
                        levels = rev(paste(words$topic, words$word,
                                           sep = "\r")))
  words$topic <- factor(words$topic, levels = x$topics$topic)
  ggplot2::ggplot(words, ggplot2::aes(x = .data$probability,
                                      y = .data$label)) +
    ggplot2::geom_col(fill = "#0072B2", width = 0.7) +
    ggplot2::facet_wrap(ggplot2::vars(.data$topic), scales = "free",
                        ncol = 4) +
    ggplot2::scale_y_discrete(labels = \(l) sub(".*\r", "", l)) +
    ggplot2::labs(x = "word probability", y = NULL) +
    ggplot2::theme_minimal(base_size = 11)
}

# Topic prevalence by group as dodged bars, one row per topic labelled by
# its top three words, groups told apart by fill and by a point shape.
.tm_plot_prevalence <- function(x, group) {
  prevalence <- hg_get(x, what = "prevalence", group = group)
  words <- vapply(strsplit(prevalence$top_words, ", ", fixed = TRUE),
                  \(w) paste(utils::head(w, 3L), collapse = ", "),
                  character(1L))
  prevalence$name <- sprintf("%s: %s", prevalence$topic, words)
  order_names <- unique(prevalence$name[.ho_order(
    stats::ave(prevalence$prevalence, prevalence$name, FUN = mean)
  )])
  prevalence$name <- factor(prevalence$name, levels = order_names)
  groups <- .ho_sort(unique(prevalence$group))
  palette <- c("#E69F00", "#0072B2", "#009E73", "#D55E00", "#CC79A7",
               "#56B4E9", "#F0E442", "#999999", "#000000")
  colours <- stats::setNames(rep_len(palette, length(groups)), groups)
  shapes <- stats::setNames(rep_len(c(16, 17, 15, 18, 3, 4, 8, 1, 2),
                                    length(groups)), groups)
  # a column name titles the legend; a vector or table of groups does not
  legend <- if (is.character(group) && length(group) == 1L &&
                is.null(names(group))) group else "group"
  dodge <- ggplot2::position_dodge(width = 0.8)
  ggplot2::ggplot(prevalence, ggplot2::aes(x = .data$prevalence,
                                           y = .data$name,
                                           fill = .data$group,
                                           shape = .data$group)) +
    ggplot2::geom_col(position = dodge, width = 0.8) +
    ggplot2::geom_point(position = dodge, size = 1.8, colour = "black") +
    ggplot2::scale_fill_manual(values = colours) +
    ggplot2::scale_shape_manual(values = shapes) +
    ggplot2::labs(x = "mean share of the topic in the documents", y = NULL,
                  fill = legend, shape = legend) +
    ggplot2::theme_minimal(base_size = 12)
}

#' Compare topic models by coherence and exclusivity
#'
#' Fits a topic model with [hg_topics()] for each number of topics in `k`.
#' Models are evaluated by their mean semantic coherence (UMass) and mean
#' exclusivity (FREX), computed by [hg_topic_quality()] using the `n` most
#' probable words in each topic. This is the same diagnostic used by
#' `stm::searchK()`.
#'
#' Increasing the number of topics generally improves exclusivity at the
#' expense of coherence, so there is no single optimal number of topics.
#' To help choose among candidate models, the function identifies those
#' on the frontier of the two measures. A model is on the frontier if no
#' other model has both a higher mean coherence and a higher mean
#' exclusivity.
#'
#' @inheritParams hg_topics
#' @param k Numeric vector of at least two whole numbers specifying the
#'   numbers of topics to compare.
#' @param nstart Number of random starts for each number of topics.
#'   Defaults to `1`.
#' @param n Number of most probable words per topic used to compute
#'   coherence and exclusivity. Defaults to `10`.
#' @param frexw Weight assigned to exclusivity in the FREX measure.
#'   Must be strictly between 0 and 1. Defaults to `0.7`.
#' @param seed A whole number that seeds the starts of every fit, or `NULL`
#'   (the default) to draw that number from the current random number
#'   stream, so that a session seeded with `set.seed()` gives the same
#'   table each time. Every number of topics is fitted from the same seed.
#'   With a seed supplied, the caller's random number stream is restored on
#'   exit. With `NULL` it moves on by one draw.
#' @param parallel Logical indicating whether to fit models for different
#'   numbers of topics in parallel using `parallel::mclapply()`.
#'   Parallel execution is not supported on Windows. Each fit sets its
#'   own random seed, ensuring identical results in serial and parallel
#'   execution. Defaults to `FALSE`.
#' @param n_cores Number of cores to use when `parallel = TRUE`.
#'   Defaults to `2`.
#' @return A base `data.frame` of class `hypergraphs_topic_search` with
#'   one row per number of topics and the following columns:
#'   \describe{
#'     \item{`k`}{Number of topics.}
#'     \item{`coherence`}{Mean semantic coherence across topics.}
#'     \item{`exclusivity`}{Mean exclusivity across topics.}
#'     \item{`divergence`}{Divergence of the retained fit.}
#'     \item{`agreement`}{Mean topic agreement across random starts.
#'       `NA` if `nstart = 1`.}
#'     \item{`converged`}{Whether the retained fit converged.}
#'     \item{`frontier`}{Whether the model lies on the coherence-exclusivity
#'       frontier.}
#'   }
#'
#'   The `plot()` method plots exclusivity against coherence, with one
#'   labeled point per number of topics. Points on the frontier are filled
#'   and connected by a line.
#'
#'   The function signals the same conditions as [hg_topics()]. If any
#'   retained fits fail to converge, a single `hypergraphs_no_converge`
#'   warning identifies the affected values of `k`, regardless of whether
#'   parallel execution is used.
#' @seealso [hg_topics()], [hg_topic_quality()].
#' @examples
#' corpus <- c(
#'   a = "soup salt onion soup broth", b = "salt soup broth onion",
#'   c = "stars sky moon night", d = "sky stars night moon moon",
#'   e = "soup stars salt sky night broth", f = "onion salt stars broth")
#' search <- hg_topic_search(text_hypergraph(corpus), k = 2:3, nstart = 2,
#'                           n = 4, seed = 1)
#' search
#' @export
hg_topic_search <- function(hg, k, nstart = 1L, n = 10L, frexw = 0.7,
                            max_iter = 1000L, tol = 1e-5, seed = NULL,
                            parallel = FALSE, n_cores = 2L) {
  .thg_check_hg(hg)
  # the seeds of the starts are checked here: an error raised in a forked
  # worker would reach the caller as a failed parallel run
  if (!is.numeric(nstart) || length(nstart) != 1L || !is.finite(nstart) ||
      nstart != round(nstart) || nstart < 1) {
    .thg_bad_input("`nstart` must be one whole number of at least 1")
  }
  .ho_check_seed(seed, nstart)
  if (!is.numeric(k) || length(k) < 2L || anyNA(k) || !all(is.finite(k)) ||
      any(k != round(k)) || anyDuplicated(k) > 0L) {
    .thg_bad_input("`k` must hold at least two distinct whole numbers")
  }
  k <- .ho_sort(as.integer(k))
  # one seed for every fit, drawn here when none is given: a forked worker
  # holds a copy of the caller's stream, so each fit would draw the same one
  seed <- .ho_resolve_seed(seed)
  # hg_topics() warns when its kept start does not converge; a warning
  # raised in a forked worker never reaches the caller, so each fit's own
  # warning is muffled and one warning naming every such `k` is raised here,
  # the same serially and in parallel (the `converged` column carries it)
  one_k <- \(topics) {
    fit <- withCallingHandlers(
      hg_topics(hg, k = topics, nstart = nstart, max_iter = max_iter,
                tol = tol, depth = n, seed = seed),
      hypergraphs_no_converge = \(w) invokeRestart("muffleWarning"))
    quality <- hg_topic_quality(hg, topics = fit, n = n, frexw = frexw)
    kept <- fit$restarts[fit$restarts$best, , drop = FALSE]
    data.frame(k = topics, coherence = mean(quality$coherence),
               exclusivity = mean(quality$exclusivity),
               divergence = kept$divergence,
               agreement = mean(fit$topics$agreement),
               converged = kept$converged)
  }
  rows <- .ho_apply(k, one_k, parallel = parallel, n_cores = n_cores)
  out <- do.call(rbind, rows)
  dominated <- vapply(seq_len(nrow(out)), \(r) {
    any(out$coherence > out$coherence[r] &
          out$exclusivity > out$exclusivity[r])
  }, logical(1L))
  out$frontier <- !dominated
  rownames(out) <- NULL
  if (tol > 0 && !all(out$converged)) {
    warning(warningCondition(sprintf(paste0(
      "the kept start did not converge in %d updates (tol = %g) for k = %s; ",
      "raise `max_iter`"), as.integer(max_iter), tol,
      paste(out$k[!out$converged], collapse = ", ")),
      class = "hypergraphs_no_converge", call = NULL))
  }
  class(out) <- c("hypergraphs_topic_search", "data.frame")
  out
}

#' @rdname hg_topic_search
#' @param x A table returned by the verb.
#' @param ... Unused.
#' @export
plot.hypergraphs_topic_search <- function(x, ...) {
  d <- .ho_plain(x)
  d$model <- ifelse(d$frontier, "on the frontier", "dominated")
  frontier <- d[d$frontier, , drop = FALSE]
  frontier <- frontier[.ho_order(frontier$coherence), , drop = FALSE]
  ggplot2::ggplot(d, ggplot2::aes(x = .data$coherence,
                                  y = .data$exclusivity)) +
    ggplot2::geom_line(data = frontier, colour = "#0072B2") +
    ggplot2::geom_point(ggplot2::aes(shape = .data$model), size = 3,
                        colour = "#0072B2", fill = "#0072B2") +
    ggplot2::scale_shape_manual(values = c("on the frontier" = 21,
                                           dominated = 1), name = NULL) +
    ggplot2::geom_text(ggplot2::aes(label = .data$k), vjust = -1,
                       size = 3.5) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.05, 0.12))) +
    ggplot2::labs(x = "mean coherence (UMass)",
                  y = "mean exclusivity (FREX)") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
}
