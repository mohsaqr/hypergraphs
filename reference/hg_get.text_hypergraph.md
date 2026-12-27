# Extract tables from a text hypergraph

Extract tables from a text hypergraph

## Usage

``` r
# S3 method for class 'text_hypergraph'
hg_get(
  x,
  what = c("weights", "documents", "vocabulary", "sentences"),
  node = NULL,
  sort_by = NULL,
  top = NULL,
  ...
)
```

## Arguments

- x:

  A
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
  object.

- what:

  Table to return. One of:

  - `"weights"` (default): the membership and weight table. Its
    structure depends on the construction method:

    - Bag: one row per document-word pair, with columns `doc`, `word`,
      `count` and `weight`.

    - Window: one row per window content-word membership, with columns
      `edge`, `word` and `weight` (window count).

    - Sentence: one row per sentence-word membership, with columns
      `edge`, `word` and `weight` (word count within the sentence).

    - knn: one row per hyperedge membership, with columns `doc`, `edge`
      and `weight` (cosine similarity).

  - `"sentences"`: one row per sentence hyperedge, with columns `edge`,
    `doc`, `sentence` and `n_tokens`. Available only for the sentence
    construction.

  - `"documents"`: one row per document, including `n_tokens` and
    `n_types` for token-based constructions and any metadata columns
    retained from the input.

  - `"vocabulary"`: one row per word, with columns `word`, `count` and
    `doc_freq`, and an additional `idf` column under tf-idf weighting.
    Returns an empty table for the knn construction, which has no token
    layer.

- node:

  For `"documents"`, document identifiers to retain, either as a vector
  of identifiers or as a table containing a `node` column, such as the
  predictions returned by
  [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md).
  Documents are returned in the specified order.

- sort_by:

  For `"vocabulary"`, column by which to sort: `"count"` (total word
  occurrences) or `"doc_freq"` (number of documents containing the
  word). Rows are sorted in decreasing order, with ties broken by word.

- top:

  Number of rows to retain from the beginning of the returned table.

- ...:

  Must be empty. Unknown arguments raise `hypergraphs_bad_input`.

## Value

A base `data.frame` with the structure described in `what`.

## Examples

``` r
hg <- text_hypergraph(c(a = "salt and soup", b = "soup and stars"))
hg_get(hg)
#>   doc  word count weight
#> 1   a   and     1      1
#> 2   a  salt     1      1
#> 3   a  soup     1      1
#> 4   b   and     1      1
#> 5   b  soup     1      1
#> 6   b stars     1      1
hg_get(hg, what = "documents")
#>   doc n_tokens n_types
#> 1   a        3       3
#> 2   b        3       3
hg_get(hg, what = "documents", node = "b")
#>   doc n_tokens n_types
#> 1   b        3       3
```
