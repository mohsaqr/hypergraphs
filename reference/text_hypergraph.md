# Build a weighted hypergraph from a text corpus

Tokenizes a text corpus using deterministic base R operations and
constructs a weighted hypergraph using
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
with an additional text layer containing information about the corpus.

## Usage

``` r
text_hypergraph(
  x,
  column = NULL,
  id = NULL,
  construction = c("bag", "window", "sentence", "knn"),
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
  separator = NULL
)
```

## Arguments

- x:

  A character vector of documents or a `data.frame` containing a text
  column.

- column:

  Name of the text column when `x` is a `data.frame`.

- id:

  Optional name of a document identifier column when `x` is a
  `data.frame`. Identifiers must be unique and non-missing. For a named
  character vector, the names are used by default. Otherwise,
  identifiers are generated as `"doc_1"`, `"doc_2"`, and so on.

- construction:

  Hypergraph construction method: `"bag"` (default), `"window"`,
  `"sentence"`, or `"knn"`. See Details.

- nodes:

  Entities to use as vertices in the bag construction: `"doc"` (default)
  for documents or `"word"` for words. Ignored for the window and knn
  constructions, which use words and documents as vertices,
  respectively.

- weight:

  Term weighting method for the bag construction: `"n"` (default) for
  raw counts or `"tfidf"` for smoothed term frequency-inverse document
  frequency. The window construction always uses window counts, the
  sentence construction uses word counts within sentences, and the knn
  construction uses cosine similarity.

- stop_words:

  Optional character vector of words to exclude after tokenization.
  Matching is performed on lowercased words when `lowercase = TRUE`. See
  [`stop_words_en()`](https://pak.dynasite.org/hypergraphs/reference/stop_words_en.md).
  Not applicable to the knn construction.

- min_count:

  Minimum number of occurrences of a word across the corpus for it to be
  retained. The default, `1L`, retains all observed words. Not
  applicable to the knn construction.

- max_words:

  Maximum number of words to retain, selected in decreasing order of
  corpus frequency, with ties broken alphabetically. The default, `Inf`,
  imposes no limit. Removing infrequent words can improve scalability
  for large corpora, particularly when each word defines a hyperedge,
  because rare words often contribute relatively little information
  while accounting for a large proportion of the vocabulary.

- coverage:

  Proportion of corpus tokens to retain, specified as a number in
  `(0, 1]`. Retains the smallest set of the most frequent words whose
  cumulative frequency reaches the specified proportion. The default,
  `1`, retains the entire vocabulary; `0.99` retains the words
  accounting for at least 99% of all tokens. When combined with
  `max_words` and `min_count`, the most restrictive criteria apply.
  Documents containing no remaining tokens are dropped with a
  `hypergraphs_dropped_documents` warning.

- min_chars:

  Minimum number of characters in a word for it to be retained. The
  default, `1L`, imposes no additional length restriction. Larger values
  can remove isolated letters and short fragments arising from initials,
  enumerations, and hyphenated line breaks. Not applicable to the knn
  construction.

- lowercase:

  Logical. Whether to convert text to lowercase before tokenization.
  Defaults to `TRUE`.

- window:

  Window size in tokens for the window construction. Defaults to `3L`.

- window_mode:

  Windowing method for the window construction: `"sliding"` (default) or
  `"tumbling"`.

- k:

  Number of nearest neighbors per hyperedge for the knn construction.
  Defaults to `10L`.

- embeddings:

  Numeric matrix of document embeddings for the knn construction, with
  one row per document. Row names must match the document identifiers,
  or rows must follow the order of the input documents. If `NULL`
  (default), document embeddings are computed using the `sbert` package.

- model:

  Model argument passed to
  [`sbert::encode()`](https://sonsoles.me/sbert/reference/encode.html)
  when computing document embeddings. The default, `NULL`, uses the
  default model provided by `sbert`.

- sparse:

  Logical or `NULL`. Whether to store the incidence matrix as a sparse
  `Matrix::dgCMatrix` for the bag and sentence constructions. The
  default, `NULL`, selects a sparse representation when the
  document-by-word incidence matrix would contain at least one million
  cells and a dense representation otherwise. Sparse representations
  support corpora containing tens of thousands of documents.
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
  [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md),
  [`hg_pagerank()`](https://pak.dynasite.org/hypergraphs/reference/hg_pagerank.md),
  and
  [`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
  use sparse operators whose results have been verified against their
  dense counterparts. Tensor centrality measures and the null test
  currently require a dense representation.

- separator:

  Optional term separator for the bag construction. The default, `NULL`,
  tokenizes text into individual words. A separator such as `";"`
  instead interprets the text as a delimited list of terms. Each trimmed
  term is treated as a single unit, including multiword phrases such as
  `"higher education"`. This is useful for constructing hypergraphs from
  author keywords in bibliographic data: each keyword defines a
  hyperedge connecting its associated documents when `nodes = "doc"`.
  This representation supports co-word analysis. When a separator is
  supplied, `stop_words` specifies whole terms to exclude and
  `min_count` specifies their minimum corpus frequency.

## Value

An object of class `c("text_hypergraph", "net_hg")`, constructed using
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
and containing an additional `text` field that stores the corpus tables.
The object is compatible with all hypergraph operations in the
hypergraphs package, including
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md),
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md),
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
and
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md).
Use
[`hg_get.text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.text_hypergraph.md)
to retrieve the tidy incidence weight table or its `what` argument to
retrieve the document and vocabulary tables.

## Details

Four hypergraph constructions are available:

- `construction = "bag"` (default): constructs a hypergraph from
  document-word incidence. With `nodes = "doc"`, documents are vertices
  and each word defines a hyperedge connecting the documents in which it
  occurs. This orientation is suitable for document clustering and
  transductive classification. With `nodes = "word"`, words are vertices
  and each document defines a hyperedge connecting its constituent
  words.

- `construction = "window"`: words are vertices, and each distinct set
  of words occurring together in a token window defines a hyperedge.
  Hyperedges are identified by their sorted word sets and weighted by
  the number of windows with the same word set. Windows do not cross
  document boundaries. With `window_mode = "sliding"`, the window
  advances one token at a time; documents shorter than `window` form a
  single window. With `window_mode = "tumbling"`, documents are divided
  into consecutive, non-overlapping windows, including any final partial
  window. This construction provides a text interface to
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md).
  The two constructions have been verified to produce identical
  incidence matrices for token sequences without repeated words within
  windows, except when handling documents shorter than the window size
  or trailing partial windows. Hyperedges in the text construction are
  named by their word content, and repeated occurrences of a word within
  a window are collapsed into a single membership.

- `construction = "sentence"`: words are vertices and sentences define
  hyperedges. Documents are split at `.`, `!`, `?`, and `;`. Each
  sentence containing at least one retained token defines a hyperedge
  named `<doc>#<sentence>`. Incidence weights are the number of
  occurrences of each word in the sentence. This construction captures
  sentence-level rather than document-level word co-occurrence and is
  used by
  [`hg_keywords()`](https://pak.dynasite.org/hypergraphs/reference/hg_keywords.md)
  with `type = "sentence_centrality"`.

- `construction = "knn"`: documents are vertices, and each document
  together with its `k` nearest neighbors in an embedding space defines
  a hyperedge. Incidence weights are based on cosine similarity; see
  [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md).
  Document embeddings may be supplied directly through `embeddings` or
  computed using the `sbert` package, if installed. Model downloads
  require explicit user confirmation.

Tokens consist of maximal sequences of letters, including internal
apostrophes. Digits and other punctuation act as token separators.

For the bag construction, `weight = "tfidf"` uses the smoothed term
frequency-inverse document frequency formula
`tf * (log((1 + N) / (1 + df)) + 1)`, where `tf` is the raw term
frequency, `N` is the number of documents, and `df` is the number of
documents containing the word. The smoothed inverse document frequency
is always positive, so observed incidences retain nonzero weights and
vertices are not disconnected as a result of weighting.

Filtering by `stop_words` and `min_count` takes place before
constructing token windows. Removing a token therefore closes the gap it
leaves in the token sequence.

## Conditions

Input `data.frame` columns other than those specified by `column` and
`id` are retained as document metadata. If a column name conflicts with
a reserved document table column (`doc` or, for token-based
constructions, `n_tokens` and `n_types`), it is renamed to
`input_<name>` and a `hypergraphs_renamed_column` warning is issued.

The following error conditions may be raised:

- `hypergraphs_bad_input`: invalid arguments, including arguments
  specific to the bag construction supplied to other constructions,
  metadata column names for which the corresponding `input_<name>` name
  is already in use, or text that is not valid UTF-8. Invalid text
  encoding can be converted using
  [`iconv()`](https://rdrr.io/r/base/iconv.html).

- `hypergraphs_empty_corpus`: no documents remain after tokenization and
  filtering.

- `hypergraphs_missing_embeddings`: the knn construction is requested
  without supplied embeddings and the `sbert` package is not installed.

A `hypergraphs_dropped_documents` warning is issued when some documents
contain no tokens after tokenization and filtering and are removed from
the corpus.

## Examples

``` r
corpus <- c(
  cooking_1 = "Simmer the soup with onions and carrots",
  cooking_2 = "This soup recipe needs a pinch of salt",
  space_1   = "The telescope revealed a distant galaxy",
  space_2   = "Astronomers aimed the telescope at the night sky"
)
hg <- text_hypergraph(corpus, weight = "tfidf")
hg
#> Text hypergraph: 4 documents, 23 words (documents as nodes, weight = tfidf)
#> Hyperedges: 23 (words); sizes 1-3, median 1
#>        doc    word count   weight
#>  cooking_1     and     1 1.916291
#>  cooking_1 carrots     1 1.916291
#>  cooking_1  onions     1 1.916291
#>  cooking_1  simmer     1 1.916291
#>  cooking_1    soup     1 1.510826
#>  cooking_1     the     1 1.223144
#>  cooking_1    with     1 1.916291
#>  cooking_2       a     1 1.510826
#>  cooking_2   needs     1 1.916291
#>  cooking_2      of     1 1.916291
#> ... 18 more rows
hg_get(hg)
#>          doc        word count   weight
#> 1  cooking_1         and     1 1.916291
#> 2  cooking_1     carrots     1 1.916291
#> 3  cooking_1      onions     1 1.916291
#> 4  cooking_1      simmer     1 1.916291
#> 5  cooking_1        soup     1 1.510826
#> 6  cooking_1         the     1 1.223144
#> 7  cooking_1        with     1 1.916291
#> 8  cooking_2           a     1 1.510826
#> 9  cooking_2       needs     1 1.916291
#> 10 cooking_2          of     1 1.916291
#> 11 cooking_2       pinch     1 1.916291
#> 12 cooking_2      recipe     1 1.916291
#> 13 cooking_2        salt     1 1.916291
#> 14 cooking_2        soup     1 1.510826
#> 15 cooking_2        this     1 1.916291
#> 16   space_1           a     1 1.510826
#> 17   space_1     distant     1 1.916291
#> 18   space_1      galaxy     1 1.916291
#> 19   space_1    revealed     1 1.916291
#> 20   space_1   telescope     1 1.510826
#> 21   space_1         the     1 1.223144
#> 22   space_2       aimed     1 1.916291
#> 23   space_2 astronomers     1 1.916291
#> 24   space_2          at     1 1.916291
#> 25   space_2       night     1 1.916291
#> 26   space_2         sky     1 1.916291
#> 27   space_2   telescope     1 1.510826
#> 28   space_2         the     2 2.446287

win <- text_hypergraph(corpus, construction = "window", window = 3)
win
#> Text hypergraph: 4 documents, 23 words (windowed hyperedges: w = 3, sliding, 21 windows)
#> Hyperedges: 20 (distinct windows); sizes 3-3, median 3
#>                edge     word weight
#>    a+distant+galaxy        a      1
#>    a+distant+galaxy  distant      1
#>    a+distant+galaxy   galaxy      1
#>  a+distant+revealed        a      1
#>  a+distant+revealed  distant      1
#>  a+distant+revealed revealed      1
#>       a+needs+pinch        a      1
#>       a+needs+pinch    needs      1
#>       a+needs+pinch    pinch      1
#>      a+needs+recipe        a      1
#> ... 50 more rows

# knn from precomputed embeddings (sbert-free, offline)
emb <- matrix(c(1, 0,  0.9, 0.1,  0, 1,  0.1, 0.9),
              nrow = 4, byrow = TRUE,
              dimnames = list(names(corpus), NULL))
text_hypergraph(corpus, construction = "knn", k = 1, embeddings = emb)
#> Text hypergraph: 4 documents (kNN embedding hyperedges: k = 1, cosine)
#> Hyperedges: 4 (kNN neighborhoods); sizes 2-2, median 2
#>        doc      edge    weight
#>  cooking_1 cooking_1 1.0000000
#>  cooking_2 cooking_1 0.9938837
#>  cooking_1 cooking_2 0.9938837
#>  cooking_2 cooking_2 1.0000000
#>    space_1   space_1 1.0000000
#>    space_2   space_1 0.9938837
#>    space_1   space_2 0.9938837
#>    space_2   space_2 1.0000000
```
