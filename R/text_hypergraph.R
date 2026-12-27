# Constructor: corpus -> weighted text hypergraph, in four constructions.
.thg_sparse_threshold <- 1e6

# Storage rule for the bag and sentence constructions: sparse once the
# incidence would exceed .thg_sparse_threshold cells. Both counts arrive as
# integers, so the product is taken in double -- a corpus large enough to need
# the sparse path is exactly the one whose integer product overflows to NA,
# and NA would fall through `isTRUE()` and send the largest corpora down the
# dense path.
.thg_choose_sparse <- function(n_docs, n_vocab, construction) {
  .ho_require(
    "`n_docs` must be a single count" =
      length(n_docs) == 1L && is.finite(n_docs) && n_docs >= 0,
    "`n_vocab` must be a single count" =
      length(n_vocab) == 1L && is.finite(n_vocab) && n_vocab >= 0
  )
  construction %in% c("bag", "sentence") &&
    as.double(n_docs) * as.double(n_vocab) >= .thg_sparse_threshold
}
#
# "bag": the bipartite document-word incidence (Hayashi et al. 2020 analyze
# documents as vertices with words as hyperedges; HyperGAT-style uses the
# reverse orientation). "window": sliding/tumbling token windows as
# hyperedges over words (the HyperGAT Sec. 3.2 sequential construction, our
# weighted extension). "knn": documents plus their k nearest embedding
# neighbors as hyperedges (the tier-3 -> tier-2 bridge, via knn_hypergraph()).
# All spectral and structural machinery lives in the hypergraph family; this
# file owns tokenization, weighting, and the tidy text-facing surface.

# Tokenize a character vector into a list of word vectors: lowercase
# (optionally), normalize curly apostrophes (U+2019, written escaped so the
# source stays ASCII) so possessives stay one token, split on non-letter
# runs, trim edge apostrophes, drop empties.
.thg_tokenize <- function(text, lowercase) {
  if (isTRUE(lowercase)) {
    text <- tolower(text)
  }
  text <- gsub("\u2019", "'", text)
  # letters and their combining marks, so a decomposed accent or a vowel
  # sign does not split a word
  tokens <- strsplit(text, "(*UCP)[^\\p{L}\\p{M}']+", perl = TRUE)
  lapply(tokens, \(x) {
    x <- gsub("^'+|'+$", "", x)
    x[nzchar(x)]
  })
}

# Split a delimited term field (author keywords, descriptors, tags) into
# one term per piece: the term is the whole phrase between separators, its
# internal whitespace (including no-break spaces) collapsed, and the
# punctuation and spaces at its edges trimmed -- exports leave dashes,
# quotes and stray periods there ("- covid-19", "'becoming'") -- while
# internal hyphens and apostrophes stay ("k-12", "teachers' work").
# Lowercased when asked. Repeats within a document count once each time
# they occur, as words do.
.thg_split_terms <- function(text, separator, lowercase) {
  if (isTRUE(lowercase)) {
    text <- tolower(text)
  }
  text <- gsub("\u2019", "'", text)
  edge <- "^[[:punct:][:space:]\u00a0\u2013\u2014\u2018\u201c\u201d\u00ab\u00bb]+|[[:punct:][:space:]\u00a0\u2013\u2014\u2018\u201c\u201d\u00ab\u00bb]+$"
  lapply(strsplit(text, separator, fixed = TRUE), \(x) {
    x <- gsub("[[:space:]\u00a0]+", " ", x, perl = TRUE)
    x <- gsub(edge, "", x, perl = TRUE)
    x[nzchar(x)]
  })
}

# Text that claims to be UTF-8 -- marked so, or unmarked in a UTF-8 locale --
# but holds bytes that are not UTF-8 (a Latin-1 file read as UTF-8) makes
# tolower(), gsub() and strsplit() stop with an unclassed error naming no
# document. It is refused up front, naming the documents, with the repair.
# A string marked "latin1" is valid text and passes; R converts it.
.thg_check_utf8 <- function(text, ids, arg = "x") {
  encoding <- Encoding(text)
  claims_utf8 <- encoding == "UTF-8" |
    (encoding == "unknown" & isTRUE(l10n_info()[["UTF-8"]]))
  invalid <- claims_utf8 & !validUTF8(text)
  if (any(invalid)) {
    .thg_bad_input(sprintf(paste0(
      "%d text(s) of `%s` are not valid UTF-8: %s; re-encode them first, ",
      "e.g. iconv(text, from = \"latin1\", to = \"UTF-8\")"),
      sum(invalid), arg,
      paste(utils::head(ids[invalid], 5L), collapse = ", ")))
  }
  invisible(text)
}

# Drop tokens shorter than `min_chars`. `min_chars = 1` is a no-op, so the
# default costs nothing.
.thg_drop_short <- function(tokens, min_chars) {
  if (min_chars <= 1L) return(tokens)
  lapply(tokens, \(x) x[nchar(x) >= min_chars])
}

# Window one token sequence: sliding (step 1, full windows; a sequence
# shorter than the window is one whole-sequence window) or tumbling
# (consecutive chunks of `window`, trailing partial chunk included). Each window becomes its sorted set of
# distinct words.
.thg_window_sets <- function(toks, window, mode) {
  n <- length(toks)
  wins <- if (identical(mode, "tumbling")) {
    unname(split(toks, ceiling(seq_along(toks) / window)))
  } else if (n <= window) {
    list(toks)
  } else {
    lapply(seq_len(n - window + 1L), \(i) toks[seq.int(i, length.out = window)])
  }
  lapply(wins, \(win) .ho_sort(unique(win)))
}
# Which words survive the vocabulary filters. Ranking is by decreasing corpus
# count with ties broken alphabetically, so the kept set is deterministic and
# every filter is a prefix of the same ranking: min_count trims the rare tail,
# max_words caps the head, coverage keeps the shortest prefix carrying that
# share of all tokens.
.thg_keep_vocabulary <- function(total, min_count = 1L, max_words = Inf,
                                 coverage = 1) {
  stopifnot(
    "internal: `total` must be a named count vector" =
      length(total) > 0L && !is.null(names(total))
  )
  counts <- as.numeric(total)
  ranked <- .ho_order(-counts, names(total))
  counts <- counts[ranked]
  words <- names(total)[ranked]

  keep <- counts >= min_count
  if (is.finite(max_words)) {
    keep <- keep & seq_along(counts) <= max_words
  }
  # cumulative token share; the tolerance keeps coverage = 1 from dropping the
  # last word to floating-point error in cumsum()/sum()
  share <- cumsum(counts) / sum(counts)
  reached <- which(share >= coverage - sqrt(.Machine$double.eps))
  if (length(reached) > 0L) {
    keep <- keep & seq_along(counts) <= reached[[1L]]
  }
  .ho_sort(words[keep])
}


#' Build a weighted hypergraph from a text corpus
#'
#' Tokenizes a text corpus using deterministic base R operations and constructs
#' a weighted hypergraph using [hypergraph_membership()], with an additional
#' text layer containing information about the corpus.
#'
#' Four hypergraph constructions are available:
#'
#' * `construction = "bag"` (default): constructs a hypergraph from
#'   document-word incidence. With `nodes = "doc"`, documents are vertices
#'   and each word defines a hyperedge connecting the documents in which
#'   it occurs. This orientation is suitable for document clustering and
#'   transductive classification. With `nodes = "word"`, words are vertices
#'   and each document defines a hyperedge connecting its constituent words.
#' * `construction = "window"`: words are vertices, and each distinct set
#'   of words occurring together in a token window defines a hyperedge.
#'   Hyperedges are identified by their sorted word sets and weighted by
#'   the number of windows with the same word set. Windows do not cross
#'   document boundaries. With `window_mode = "sliding"`, the window
#'   advances one token at a time; documents shorter than `window` form
#'   a single window. With `window_mode = "tumbling"`, documents are divided
#'   into consecutive, non-overlapping windows, including any final partial
#'   window. This construction provides a text interface to
#'   [hypergraph_window()]. The two constructions have been verified to
#'   produce identical incidence matrices for token sequences without
#'   repeated words within windows, except when handling documents shorter
#'   than the window size or trailing partial windows. Hyperedges in the
#'   text construction are named by their word content, and repeated
#'   occurrences of a word within a window are collapsed into a single
#'   membership.
#' * `construction = "sentence"`: words are vertices and sentences define
#'   hyperedges. Documents are split at `.`, `!`, `?`, and `;`. Each
#'   sentence containing at least one retained token defines a hyperedge
#'   named `<doc>#<sentence>`. Incidence weights are the number of
#'   occurrences of each word in the sentence. This construction captures
#'   sentence-level rather than document-level word co-occurrence and is
#'   used by [hg_keywords()] with `type = "sentence_centrality"`.
#' * `construction = "knn"`: documents are vertices, and each document
#'   together with its `k` nearest neighbors in an embedding space defines
#'   a hyperedge. Incidence weights are based on cosine similarity; see
#'   [knn_hypergraph()]. Document embeddings may be supplied directly
#'   through `embeddings` or computed using the `sbert` package, if
#'   installed. Model downloads require explicit user confirmation.
#'
#' Tokens consist of maximal sequences of letters, including internal
#' apostrophes. Digits and other punctuation act as token separators.
#'
#' For the bag construction, `weight = "tfidf"` uses the smoothed
#' term frequency-inverse document frequency formula
#' `tf * (log((1 + N) / (1 + df)) + 1)`, where `tf` is the raw term
#' frequency, `N` is the number of documents, and `df` is the number of
#' documents containing the word. The smoothed inverse document frequency
#' is always positive, so observed incidences retain nonzero weights and
#' vertices are not disconnected as a result of weighting.
#'
#' Filtering by `stop_words` and `min_count` takes place before constructing
#' token windows. Removing a token therefore closes the gap it leaves in
#' the token sequence.
#'
#' @param x A character vector of documents or a `data.frame` containing
#'   a text column.
#' @param column Name of the text column when `x` is a `data.frame`.
#' @param id Optional name of a document identifier column when `x` is a
#'   `data.frame`. Identifiers must be unique and non-missing. For a named
#'   character vector, the names are used by default. Otherwise, identifiers
#'   are generated as `"doc_1"`, `"doc_2"`, and so on.
#' @param construction Hypergraph construction method: `"bag"` (default),
#'   `"window"`, `"sentence"`, or `"knn"`. See Details.
#' @param nodes Entities to use as vertices in the bag construction:
#'   `"doc"` (default) for documents or `"word"` for words. Ignored for
#'   the window and knn constructions, which use words and documents as
#'   vertices, respectively.
#' @param weight Term weighting method for the bag construction:
#'   `"n"` (default) for raw counts or `"tfidf"` for smoothed
#'   term frequency-inverse document frequency. The window construction
#'   always uses window counts, the sentence construction uses word counts
#'   within sentences, and the knn construction uses cosine similarity.
#' @param stop_words Optional character vector of words to exclude after
#'   tokenization. Matching is performed on lowercased words when
#'   `lowercase = TRUE`. See [stop_words_en()]. Not applicable to the knn
#'   construction.
#' @param min_count Minimum number of occurrences of a word across the
#'   corpus for it to be retained. The default, `1L`, retains all observed
#'   words. Not applicable to the knn construction.
#' @param max_words Maximum number of words to retain, selected in
#'   decreasing order of corpus frequency, with ties broken alphabetically.
#'   The default, `Inf`, imposes no limit. Removing infrequent words can
#'   improve scalability for large corpora, particularly when each word
#'   defines a hyperedge, because rare words often contribute relatively
#'   little information while accounting for a large proportion of the
#'   vocabulary.
#' @param coverage Proportion of corpus tokens to retain, specified as a
#'   number in `(0, 1]`. Retains the smallest set of the most frequent
#'   words whose cumulative frequency reaches the specified proportion.
#'   The default, `1`, retains the entire vocabulary; `0.99` retains the
#'   words accounting for at least 99% of all tokens. When combined with
#'   `max_words` and `min_count`, the most restrictive criteria apply.
#'   Documents containing no remaining tokens are dropped with a
#'   `hypergraphs_dropped_documents` warning.
#' @param min_chars Minimum number of characters in a word for it to be
#'   retained. The default, `1L`, imposes no additional length restriction.
#'   Larger values can remove isolated letters and short fragments arising
#'   from initials, enumerations, and hyphenated line breaks. Not applicable
#'   to the knn construction.
#' @param lowercase Logical. Whether to convert text to lowercase before
#'   tokenization. Defaults to `TRUE`.
#' @param separator Optional term separator for the bag construction.
#'   The default, `NULL`, tokenizes text into individual words. A separator
#'   such as `";"` instead interprets the text as a delimited list of terms.
#'   Each trimmed term is treated as a single unit, including multiword
#'   phrases such as `"higher education"`. This is useful for constructing
#'   hypergraphs from author keywords in bibliographic data: each keyword
#'   defines a hyperedge connecting its associated documents when
#'   `nodes = "doc"`. This representation supports co-word analysis.
#'   When a separator is supplied, `stop_words` specifies whole terms to
#'   exclude and `min_count` specifies their minimum corpus frequency.
#' @param window Window size in tokens for the window construction.
#'   Defaults to `3L`.
#' @param window_mode Windowing method for the window construction:
#'   `"sliding"` (default) or `"tumbling"`.
#' @param k Number of nearest neighbors per hyperedge for the knn
#'   construction. Defaults to `10L`.
#' @param embeddings Numeric matrix of document embeddings for the knn
#'   construction, with one row per document. Row names must match the
#'   document identifiers, or rows must follow the order of the input
#'   documents. If `NULL` (default), document embeddings are computed
#'   using the `sbert` package.
#' @param model Model argument passed to `sbert::encode()` when computing
#'   document embeddings. The default, `NULL`, uses the default model
#'   provided by `sbert`.
#' @param sparse Logical or `NULL`. Whether to store the incidence matrix
#'   as a sparse `Matrix::dgCMatrix` for the bag and sentence constructions.
#'   The default, `NULL`, selects a sparse representation when the
#'   document-by-word incidence matrix would contain at least one million
#'   cells and a dense representation otherwise. Sparse representations
#'   support corpora containing tens of thousands of documents.
#'   [hg_cluster()], [hg_classify()], [hg_pagerank()], and [hg_measures()]
#'   use sparse operators whose results have been verified against their
#'   dense counterparts. Tensor centrality measures and the null test
#'   currently require a dense representation.
#'
#' @return An object of class `c("text_hypergraph", "net_hg")`, constructed
#'   using [hypergraph_membership()] and containing an additional `text`
#'   field that stores the corpus tables. The object is compatible with
#'   all hypergraph operations in the hypergraphs package, including
#'   [hg_measures()], [hg_centrality()], [hg_cluster()], and [hg_classify()].
#'   Use [hg_get.text_hypergraph()] to retrieve the tidy incidence weight
#'   table or its `what` argument to retrieve the document and vocabulary
#'   tables.
#'
#' @section Conditions:
#' Input `data.frame` columns other than those specified by `column` and
#' `id` are retained as document metadata. If a column name conflicts with
#' a reserved document table column (`doc` or, for token-based constructions,
#' `n_tokens` and `n_types`), it is renamed to `input_<name>` and a
#' `hypergraphs_renamed_column` warning is issued.
#'
#' The following error conditions may be raised:
#'
#' * `hypergraphs_bad_input`: invalid arguments, including arguments
#'   specific to the bag construction supplied to other constructions,
#'   metadata column names for which the corresponding `input_<name>`
#'   name is already in use, or text that is not valid UTF-8. Invalid text
#'   encoding can be converted using [iconv()].
#' * `hypergraphs_empty_corpus`: no documents remain after tokenization
#'   and filtering.
#' * `hypergraphs_missing_embeddings`: the knn construction is requested
#'   without supplied embeddings and the `sbert` package is not installed.
#'
#' A `hypergraphs_dropped_documents` warning is issued when some documents
#' contain no tokens after tokenization and filtering and are removed
#' from the corpus.
#'
#' @examples
#' corpus <- c(
#'   cooking_1 = "Simmer the soup with onions and carrots",
#'   cooking_2 = "This soup recipe needs a pinch of salt",
#'   space_1   = "The telescope revealed a distant galaxy",
#'   space_2   = "Astronomers aimed the telescope at the night sky"
#' )
#' hg <- text_hypergraph(corpus, weight = "tfidf")
#' hg
#' hg_get(hg)
#'
#' win <- text_hypergraph(corpus, construction = "window", window = 3)
#' win
#'
#' # knn from precomputed embeddings (sbert-free, offline)
#' emb <- matrix(c(1, 0,  0.9, 0.1,  0, 1,  0.1, 0.9),
#'               nrow = 4, byrow = TRUE,
#'               dimnames = list(names(corpus), NULL))
#' text_hypergraph(corpus, construction = "knn", k = 1, embeddings = emb)
#' @export
text_hypergraph <- function(x, column = NULL, id = NULL,
                            construction = c("bag", "window", "sentence",
                                             "knn"),
                            nodes = c("doc", "word"),
                            weight = c("n", "tfidf"),
                            stop_words = NULL,
                            min_count = 1L,
                            max_words = Inf,
                            coverage = 1,
                            min_chars = 1L,
                            lowercase = TRUE,
                            window = 3L,
                            window_mode = c("sliding", "tumbling"),
                            k = 10L,
                            embeddings = NULL,
                            model = NULL,
                            sparse = NULL,
                            separator = NULL) {
  construction <- match.arg(construction)
  nodes <- match.arg(nodes)
  .ho_require("`sparse` must be NULL, TRUE or FALSE" =
              is.null(sparse) || isTRUE(sparse) || isFALSE(sparse))
  if (isTRUE(sparse) && !construction %in% c("bag", "sentence")) {
    stop(errorCondition(
      "`sparse = TRUE` currently supports the bag and sentence constructions only",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  weight <- match.arg(weight)
  window_mode <- match.arg(window_mode)
  .ho_require(
    "`x` must be a character vector or a data.frame" =
      is.character(x) || is.data.frame(x),
    "`stop_words` must be NULL or a character vector" =
      is.null(stop_words) || is.character(stop_words),
    "`min_count` must be a single count >= 1" =
      length(min_count) == 1L && is.finite(min_count) && min_count >= 1,
    "`max_words` must be a single count >= 1, or Inf" =
      length(max_words) == 1L && is.numeric(max_words) && !is.na(max_words) &&
        max_words >= 1,
    "`coverage` must be a single share in (0, 1]" =
      length(coverage) == 1L && is.numeric(coverage) && is.finite(coverage) &&
        coverage > 0 && coverage <= 1,
    "`min_chars` must be a single count >= 1" =
      length(min_chars) == 1L && is.finite(min_chars) && min_chars >= 1,
    "`lowercase` must be TRUE or FALSE" =
      isTRUE(lowercase) || isFALSE(lowercase),
    "`window` must be a single whole number >= 2" =
      length(window) == 1L && is.numeric(window) && is.finite(window) &&
        window >= 2 && window == round(window)
  )
  # the tokens are lowercased, so the stop words must be too
  if (isTRUE(lowercase) && !is.null(stop_words)) {
    stop_words <- tolower(stop_words)
  }
  # the tokenizer writes the typographic apostrophe as "'"
  if (!is.null(stop_words)) stop_words <- gsub("\u2019", "'", stop_words)
  if (!is.null(separator)) {
    if (!is.character(separator) || length(separator) != 1L ||
        is.na(separator) || !nzchar(separator)) {
      .thg_bad_input("`separator` must be a single non-empty string")
    }
    if (!identical(construction, "bag")) {
      .thg_bad_input("`separator` applies only to `construction = \"bag\"`")
    }
  }

  if (is.data.frame(x)) {
    if (is.null(column) || !is.character(column) || length(column) != 1L ||
        !column %in% names(x)) {
      stop(errorCondition(
        "when `x` is a data.frame, `column` must name one of its columns",
        class = "hypergraphs_bad_input", call = NULL
      ))
    }
    text <- as.character(x[[column]])
    if (is.null(id)) {
      doc_id <- sprintf("doc_%d", seq_len(nrow(x)))
    } else {
      if (!is.character(id) || length(id) != 1L || !id %in% names(x)) {
        stop(errorCondition(
          "`id` must name a column of `x`",
          class = "hypergraphs_bad_input", call = NULL
        ))
      }
      doc_id <- as.character(x[[id]])
      if (anyNA(doc_id) || anyDuplicated(doc_id) > 0L ||
          !all(nzchar(doc_id))) {
        stop(errorCondition(
          sprintf("`%s` must hold unique, non-missing, non-empty document IDs", id),
          class = "hypergraphs_bad_input", call = NULL
        ))
      }
    }
    meta <- x[setdiff(names(x), c(column, id))]
    # the document table's own columns cannot also be metadata: a second
    # `n_tokens` column would make `labels = "n_tokens"` read the computed
    # counts instead of the input's values
    reserved <- if (identical(construction, "knn")) "doc" else
      c("doc", "n_tokens", "n_types")
    # so such a column is kept as metadata under `input_<name>`, and the
    # renaming is announced
    clash <- intersect(names(meta), reserved)
    if (length(clash) > 0L) {
      renamed <- paste0("input_", clash)
      if (any(renamed %in% names(meta))) {
        .thg_bad_input(sprintf(paste0(
          "column(s) %s of `x` collide with the document table's own ",
          "column(s), and %s are taken too; rename them"),
          paste0("`", clash, "`", collapse = ", "),
          paste0("`", renamed, "`", collapse = ", ")))
      }
      names(meta)[match(clash, names(meta))] <- renamed
      warning(warningCondition(sprintf(paste0(
        "column(s) %s of `x` share a name with the document table's own ",
        "column(s) and are kept as metadata %s"),
        paste0("`", clash, "`", collapse = ", "),
        paste0("`", renamed, "`", collapse = ", ")),
        class = "hypergraphs_renamed_column", call = NULL))
    }
  } else {
    text <- x
    doc_id <- names(x) %||% sprintf("doc_%d", seq_along(x))
    if (anyNA(doc_id) || anyDuplicated(doc_id) > 0L || !all(nzchar(doc_id))) {
      stop(errorCondition(
        "names of `x` must be unique, non-empty document IDs",
        class = "hypergraphs_bad_input", call = NULL
      ))
    }
    meta <- NULL
  }
  text[is.na(text)] <- ""
  .thg_check_utf8(text, doc_id)

  if (identical(construction, "knn")) {
    return(.thg_knn_text(text, doc_id, meta, k = k, embeddings = embeddings,
                         model = model, stop_words = stop_words,
                         min_count = min_count, min_chars = min_chars,
                         max_words = max_words, coverage = coverage,
                         weight = weight))
  }

  sentence_tokens <- NULL
  if (identical(construction, "sentence")) {
    # split first, tokenize each sentence, drop empty sentences; the
    # document's tokens are the concatenation so the shared count /
    # min_count / vocabulary pipeline below applies unchanged
    sentence_tokens <- lapply(strsplit(text, "[.!?;]+"), \(pieces) {
      toks <- .thg_tokenize(pieces, lowercase = lowercase)
      if (!is.null(stop_words)) {
        toks <- lapply(toks, \(x) x[!x %in% stop_words])
      }
      toks <- .thg_drop_short(toks, min_chars)
      toks[lengths(toks) > 0L]
    })
    tokens <- lapply(sentence_tokens,
                     \(s) unlist(s, use.names = FALSE) %||% character(0))
  } else {
    tokens <- if (is.null(separator)) {
      .thg_tokenize(text, lowercase = lowercase)
    } else {
      .thg_split_terms(text, separator, lowercase = lowercase)
    }
    if (!is.null(stop_words)) {
      tokens <- lapply(tokens, \(x) x[!x %in% stop_words])
    }
    tokens <- .thg_drop_short(tokens, min_chars)
  }

  words <- unlist(tokens, use.names = FALSE) %||% character(0)
  if (length(words) == 0L) {
    stop(errorCondition(
      "no document contains any token after tokenization and filtering",
      class = "hypergraphs_empty_corpus", call = NULL
    ))
  }
  long <- data.frame(
    doc = rep(doc_id, lengths(tokens)),
    word = words,
    n = 1L
  )
  counts <- stats::aggregate(n ~ doc + word, data = long, FUN = sum)

  # min_count, max_words and coverage are one filter over one ranking
  total <- tapply(counts$n, counts$word, sum)
  keep <- .thg_keep_vocabulary(total, min_count = min_count,
                               max_words = max_words, coverage = coverage)
  if (length(keep) == 0L) {
    stop(errorCondition(
      sprintf(
        "no word survives `min_count = %d`, `max_words = %s` and `coverage = %g`",
        as.integer(min_count), format(max_words), coverage
      ),
      class = "hypergraphs_empty_corpus", call = NULL
    ))
  }
  vocabulary_full <- length(total)
  token_share <- sum(as.numeric(total[keep])) / sum(as.numeric(total))
  if (length(keep) < vocabulary_full) {
    counts <- counts[counts$word %in% keep, , drop = FALSE]
    tokens <- lapply(tokens, \(t) t[t %in% keep])
    if (!is.null(sentence_tokens)) {
      sentence_tokens <- lapply(sentence_tokens, \(doc) {
        doc <- lapply(doc, \(t) t[t %in% keep])
        doc[lengths(doc) > 0L]
      })
    }
    message(sprintf(
      "vocabulary pruned to %d of %d words, retaining %.2f%% of tokens",
      length(keep), vocabulary_full, 100 * token_share
    ))
  }

  kept_docs <- doc_id[doc_id %in% counts$doc]
  dropped <- setdiff(doc_id, kept_docs)
  if (length(dropped) > 0L) {
    warning(warningCondition(
      sprintf(
        "%d document(s) had no remaining tokens and were dropped: %s",
        length(dropped), paste(dropped, collapse = ", ")
      ),
      class = "hypergraphs_dropped_documents"
    ))
  }

  n_docs <- length(kept_docs)
  doc_freq <- tapply(counts$doc, counts$word, \(d) length(unique(d)))
  vocabulary <- data.frame(
    word = names(doc_freq),
    count = as.integer(tapply(counts$n, counts$word, sum)),
    doc_freq = as.integer(doc_freq)
  )
  vocabulary <- vocabulary[.ho_order(vocabulary$word), , drop = FALSE]
  rownames(vocabulary) <- NULL

  # storage: sparse when the incidence would exceed a million cells, dense
  # otherwise (the dense engines cover every algorithm; the sparse ones the
  # spectral / transductive core)
  if (is.null(sparse)) {
    sparse <- .thg_choose_sparse(n_docs, nrow(vocabulary), construction)
  }

  n_windows <- NULL
  sentences <- NULL
  if (identical(construction, "sentence")) {
    if (identical(weight, "tfidf")) {
      stop(errorCondition(
        "`weight = \"tfidf\"` applies to the bag construction only; sentence hyperedges are weighted by in-sentence counts",
        class = "hypergraphs_bad_input", call = NULL
      ))
    }
    names(sentence_tokens) <- doc_id
    sentence_tokens <- sentence_tokens[kept_docs]
    edge_doc <- rep(kept_docs, lengths(sentence_tokens))
    edge_index <- unlist(lapply(lengths(sentence_tokens), seq_len),
                         use.names = FALSE)
    edge_id <- paste0(edge_doc, "#", edge_index)
    flat <- unlist(sentence_tokens, recursive = FALSE, use.names = FALSE)
    sent_long <- data.frame(
      edge = rep(edge_id, lengths(flat)),
      word = unlist(flat, use.names = FALSE),
      n = 1L
    )
    sent_counts <- stats::aggregate(n ~ edge + word, data = sent_long,
                                    FUN = sum)
    sent_counts$w <- as.numeric(sent_counts$n)
    builder <- if (isTRUE(sparse)) .thg_sparse_bipartite else
      hypergraph_membership
    hg <- builder(sent_counts, node = "word", hyperedge = "edge", weight = "w")
    weights <- data.frame(edge = sent_counts$edge, word = sent_counts$word,
                          weight = sent_counts$w)
    weights <- weights[.ho_order(weights$edge, weights$word), , drop = FALSE]
    rownames(weights) <- NULL
    sentences <- data.frame(edge = edge_id, doc = edge_doc,
                            sentence = edge_index,
                            n_tokens = lengths(flat),
                            stringsAsFactors = FALSE)
    nodes <- "word"
  } else if (identical(construction, "window")) {
    if (identical(weight, "tfidf")) {
      stop(errorCondition(
        "`weight = \"tfidf\"` applies to the bag construction only; windowed hyperedges are weighted by window counts",
        class = "hypergraphs_bad_input", call = NULL
      ))
    }
    doc_tokens <- tokens[lengths(tokens) > 0L]
    sets <- unlist(lapply(doc_tokens, .thg_window_sets, window = window,
                          mode = window_mode),
                   recursive = FALSE)
    n_windows <- length(sets)
    keys <- vapply(sets, paste, character(1), collapse = "+")
    win_long <- data.frame(
      edge = rep(keys, lengths(sets)),
      word = unlist(sets, use.names = FALSE),
      n = 1L
    )
    win_counts <- stats::aggregate(n ~ edge + word, data = win_long,
                                   FUN = sum)
    win_counts$w <- as.numeric(win_counts$n)
    hg <- hypergraph_membership(win_counts, node = "word",
                                      hyperedge = "edge", weight = "w")
    # the number of windows with this word set is the hyperedge weight, as
    # in hypergraph_window()
    hg$window_counts <- as.integer(table(keys)[colnames(hg$incidence)])
    weights <- data.frame(edge = win_counts$edge, word = win_counts$word,
                          weight = win_counts$w)
    weights <- weights[.ho_order(weights$edge, weights$word), , drop = FALSE]
    rownames(weights) <- NULL
    nodes <- "word"
  } else {
    if (identical(weight, "tfidf")) {
      idf <- log((1 + n_docs) / (1 + doc_freq)) + 1
      vocabulary$idf <- as.numeric(idf[vocabulary$word])
      counts$w <- counts$n * as.numeric(idf[counts$word])
    } else {
      counts$w <- as.numeric(counts$n)
    }
    stopifnot("internal: non-positive weights produced" = all(counts$w > 0))
    builder <- if (isTRUE(sparse)) .thg_sparse_bipartite else
      hypergraph_membership
    hg <- if (identical(nodes, "doc")) {
      builder(counts, node = "doc", hyperedge = "word", weight = "w")
    } else {
      builder(counts, node = "word", hyperedge = "doc", weight = "w")
    }
    weights <- data.frame(doc = counts$doc, word = counts$word,
                          count = counts$n, weight = counts$w)
    weights <- weights[.ho_order(weights$doc, weights$word), , drop = FALSE]
    rownames(weights) <- NULL
  }

  n_tokens <- tapply(counts$n, counts$doc, sum)
  n_types <- tapply(counts$word, counts$doc, \(w) length(unique(w)))
  documents <- data.frame(
    doc = kept_docs,
    n_tokens = as.integer(n_tokens[kept_docs]),
    n_types = as.integer(n_types[kept_docs])
  )
  if (!is.null(meta) && ncol(meta) > 0L) {
    meta_kept <- meta[match(kept_docs, doc_id), , drop = FALSE]
    rownames(meta_kept) <- NULL
    documents <- cbind(documents, meta_kept)
  }
  rownames(documents) <- NULL

  hg$text <- list(
    documents = documents,
    vocabulary = vocabulary,
    weights = weights,
    construction = construction,
    nodes = nodes,
    sentences = sentences,
    weighting = switch(construction, window = "window_count",
                       sentence = "sentence_count", weight),
    window = if (identical(construction, "window")) as.integer(window) else NULL,
    window_mode = if (identical(construction, "window")) window_mode else NULL,
    n_windows = n_windows,
    n_dropped = length(dropped),
    dropped = dropped,
    min_count = as.integer(min_count),
    max_words = max_words,
    coverage = coverage,
    n_vocabulary_full = vocabulary_full,
    token_share = token_share
  )
  class(hg) <- c("text_hypergraph", class(hg))
  hg
}

# The knn construction: documents as vertices, each document plus its k
# nearest embedding neighbors as one cosine-weighted hyperedge.
.thg_knn_text <- function(text, doc_id, meta, k, embeddings, model,
                          stop_words, min_count, min_chars, max_words,
                          coverage, weight) {
  if (!is.null(stop_words) || min_count > 1L || min_chars > 1L ||
      is.finite(max_words) || coverage < 1 ||
      identical(weight, "tfidf")) {
    stop(errorCondition(
      "`stop_words`, `min_count`, `min_chars`, `max_words`, `coverage`, and `weight` apply to token-based constructions, not construction = \"knn\"",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  if (is.null(embeddings)) {
    if (!requireNamespace("sbert", quietly = TRUE)) {
      stop(errorCondition(
        "construction = \"knn\" needs an `embeddings` matrix, or the sbert package installed to compute one",
        class = "hypergraphs_missing_embeddings", call = NULL
      ))
    }
    embeddings <- sbert::encode(text, model = model)
    rownames(embeddings) <- doc_id
  } else {
    .ho_require(
      "`embeddings` must be a numeric matrix" =
        is.matrix(embeddings) && is.numeric(embeddings)
    )
    if (is.null(rownames(embeddings))) {
      if (nrow(embeddings) != length(doc_id)) {
        stop(errorCondition(
          sprintf(
            "`embeddings` has %d rows but the corpus has %d documents",
            nrow(embeddings), length(doc_id)
          ),
          class = "hypergraphs_bad_input", call = NULL
        ))
      }
      rownames(embeddings) <- doc_id
    } else {
      .ho_check_ids(rownames(embeddings), "rownames(embeddings)")
      if (!setequal(rownames(embeddings), doc_id)) {
        stop(errorCondition(
          "rownames of `embeddings` must match the document IDs",
          class = "hypergraphs_bad_input", call = NULL
        ))
      }
      embeddings <- embeddings[doc_id, , drop = FALSE]
    }
  }

  hg <- knn_hypergraph(embeddings, k = k, weight = "cosine")

  documents <- data.frame(doc = doc_id)
  if (!is.null(meta) && ncol(meta) > 0L) {
    meta_reset <- meta
    rownames(meta_reset) <- NULL
    documents <- cbind(documents, meta_reset)
  }

  nz <- which(hg$incidence != 0, arr.ind = TRUE)
  weights <- data.frame(
    doc = rownames(hg$incidence)[nz[, "row"]],
    edge = colnames(hg$incidence)[nz[, "col"]],
    weight = as.numeric(hg$incidence[nz])
  )
  weights <- weights[.ho_order(weights$edge, weights$doc), , drop = FALSE]
  rownames(weights) <- NULL

  hg$text <- list(
    documents = documents,
    vocabulary = data.frame(word = character(0), count = integer(0),
                            doc_freq = integer(0)),
    weights = weights,
    construction = "knn",
    nodes = "doc",
    weighting = "cosine",
    k = as.integer(k),
    n_dropped = 0L
  )
  class(hg) <- c("text_hypergraph", class(hg))
  hg
}

#' Print a text hypergraph
#'
#' @param x A [text_hypergraph()] object.
#' @param n Number of rows to print from the default table. Defaults to `10`.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @examples
#' hg <- text_hypergraph(c(a = "salt and soup", b = "soup and stars",
#'                         c = "stars and salt"))
#' print(hg, n = 3)
#' @export
print.text_hypergraph <- function(x, n = 10L, ...) {
  head_line <- switch(x$text$construction,
    bag = sprintf(
      "Text hypergraph: %s, %s (%s as nodes, weight = %s)",
      .ho_n(nrow(x$text$documents), "document"),
      .ho_n(nrow(x$text$vocabulary), "word"),
      if (identical(x$text$nodes, "doc")) "documents" else "words",
      x$text$weighting
    ),
    window = sprintf(
      "Text hypergraph: %s, %s (windowed hyperedges: w = %d, %s, %s)",
      .ho_n(nrow(x$text$documents), "document"),
      .ho_n(nrow(x$text$vocabulary), "word"),
      x$text$window, x$text$window_mode, .ho_n(x$text$n_windows, "window")
    ),
    sentence = sprintf(
      "Text hypergraph: %s, %s (sentence hyperedges: %s)",
      .ho_n(nrow(x$text$documents), "document"),
      .ho_n(nrow(x$text$vocabulary), "word"),
      .ho_n(nrow(x$text$sentences), "sentence")
    ),
    knn = sprintf(
      "Text hypergraph: %s (kNN embedding hyperedges: k = %d, cosine)",
      .ho_n(nrow(x$text$documents), "document"), x$text$k
    )
  )
  .ho_cat(head_line, "\n", sep = "")
  size <- as.integer(sub("size_", "", names(x$size_distribution)))
  sizes <- rep(size, x$size_distribution)
  kind <- switch(x$text$construction,
    bag = if (identical(x$text$nodes, "doc")) "words" else "documents",
    window = "distinct windows",
    sentence = "sentences",
    knn = "kNN neighborhoods"
  )
  # a subset can leave no hyperedge, which has no size to report
  .ho_cat(if (!length(sizes)) {
    sprintf("Hyperedges: 0 (%s)\n", kind)
  } else if (min(sizes) == max(sizes)) {
    sprintf("Hyperedges: %d (%s); size %d\n", x$n_hyperedges, kind,
            min(sizes))
  } else {
    sprintf("Hyperedges: %d (%s); sizes %d-%d, median %g\n", x$n_hyperedges,
            kind, min(sizes), max(sizes), stats::median(sizes))
  })
  .ho_print_table(x, n)
  invisible(x)
}

#' Extract tables from a text hypergraph
#'
#' @param x A [text_hypergraph()] object.
#' @param what Table to return. One of:
#'   - `"weights"` (default): the membership and weight table. Its
#'     structure depends on the construction method:
#'     - Bag: one row per document-word pair, with columns `doc`, `word`,
#'       `count` and `weight`.
#'     - Window: one row per window content-word membership, with columns
#'       `edge`, `word` and `weight` (window count).
#'     - Sentence: one row per sentence-word membership, with columns
#'       `edge`, `word` and `weight` (word count within the sentence).
#'     - knn: one row per hyperedge membership, with columns `doc`,
#'       `edge` and `weight` (cosine similarity).
#'   - `"sentences"`: one row per sentence hyperedge, with columns `edge`,
#'     `doc`, `sentence` and `n_tokens`. Available only for the sentence
#'     construction.
#'   - `"documents"`: one row per document, including `n_tokens` and
#'     `n_types` for token-based constructions and any metadata columns
#'     retained from the input.
#'   - `"vocabulary"`: one row per word, with columns `word`, `count`
#'     and `doc_freq`, and an additional `idf` column under tf-idf
#'     weighting. Returns an empty table for the knn construction,
#'     which has no token layer.
#' @param node For `"documents"`, document identifiers to retain, either
#'   as a vector of identifiers or as a table containing a `node` column,
#'   such as the predictions returned by [hg_classify()]. Documents are
#'   returned in the specified order.
#' @param sort_by For `"vocabulary"`, column by which to sort: `"count"`
#'   (total word occurrences) or `"doc_freq"` (number of documents
#'   containing the word). Rows are sorted in decreasing order, with
#'   ties broken by word.
#' @param top Number of rows to retain from the beginning of the returned
#'   table.
#' @param ... Must be empty. Unknown arguments raise `hypergraphs_bad_input`.
#' @return A base `data.frame` with the structure described in `what`.
#' @examples
#' hg <- text_hypergraph(c(a = "salt and soup", b = "soup and stars"))
#' hg_get(hg)
#' hg_get(hg, what = "documents")
#' hg_get(hg, what = "documents", node = "b")
#' @export
hg_get.text_hypergraph <- function(x, what = c("weights", "documents",
                                               "vocabulary", "sentences"),
                                   node = NULL, sort_by = NULL, top = NULL,
                                   ...) {
  .ho_no_dots(..., .for = "hg_get() on a `text_hypergraph`")
  what <- .ho_match_what(what)
  # every filter is checked against `what` before any is applied, and they
  # compose: node, then sort_by, then top
  if (!is.null(sort_by) && !identical(what, "vocabulary")) {
    .thg_bad_input("`sort_by` applies only to `what = \"vocabulary\"`")
  }
  if (!is.null(node) && !identical(what, "documents")) {
    .thg_bad_input("`node` applies only to `what = \"documents\"`")
  }
  if (identical(what, "sentences") && is.null(x$text$sentences)) {
    stop(errorCondition(
      "`what = \"sentences\"` needs construction = \"sentence\"",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  out <- x$text[[what]]
  if (!is.null(node)) {
    out <- out[match(.thg_node_filter(node), out$doc), , drop = FALSE]
    out <- out[!is.na(out$doc), , drop = FALSE]
    rownames(out) <- NULL
  }
  if (!is.null(sort_by)) {
    sort_by <- match.arg(sort_by, c("count", "doc_freq"))
    out <- out[.ho_order(-out[[sort_by]], out$word), , drop = FALSE]
    rownames(out) <- NULL
  }
  .ho_top(out, top)
}
