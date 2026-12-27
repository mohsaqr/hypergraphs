# Characteristic words by cluster

Identify the characteristic words of each cluster by ranking its
hyperedges (words in a
[`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
with `nodes = "doc"`). Words can be ranked using four scoring methods or
scores supplied from an external model. This allows clusters obtained
with
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
to be described in terms of their vocabulary.

## Usage

``` r
hg_keywords(
  hg,
  clusters,
  n = 10L,
  type = NULL,
  sort_by = c("score", "share"),
  min_docs = 1L,
  centrality = c("pagerank", "clique", "Z", "H"),
  scores = NULL,
  collapse = FALSE
)

# S3 method for class 'hypergraphs_keywords'
print(x, ...)

# S3 method for class 'hypergraphs_keywords'
plot(x, value = c("score", "share"), label = TRUE, ncol = NULL, ...)
```

## Arguments

- hg:

  The hypergraph used to compute the clustering, or a sentence
  hypergraph of the same documents (see Sentence scope).

- clusters:

  Cluster membership specified as a table returned by
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
  (with columns `node` and `cluster`), a named vector of cluster labels,
  or the name of a column in the hypergraph's document table. The latter
  allows characteristic words to be computed directly for groups defined
  by a document variable, such as `"period"`.

- n:

  Maximum number of keywords to return per cluster for each score type.
  Defaults to `10`. Use `Inf` to return all eligible words.

- type:

  Character vector specifying the scoring methods: `"mass"`,
  `"frequency"`, `"ctfidf"` or `"centrality"`. If several methods are
  specified, results are returned separately for each. Defaults to
  `"mass"`, or to no internal scoring method when only external `scores`
  are requested.

- sort_by:

  Ranking criterion. Use `"score"` (default) to identify words with the
  highest scores within each cluster, or `"share"` to identify words
  whose total score is concentrated in that cluster. Ties are broken
  using the other criterion and then alphabetical order.

- min_docs:

  Minimum number of documents in a cluster in which a word must occur to
  be included. Defaults to `1`. Increasing this value when
  `sort_by = "share"` helps exclude rare words that appear distinctive
  only because they occur once.

- centrality:

  Centrality measure passed to
  [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
  when `type = "centrality"`: `"pagerank"` (default), `"clique"`, `"Z"`
  or `"H"`. PageRank uses incidence weights and, unlike clique
  centrality, does not assign tied scores to all words occurring in
  every document. The `"Z"` and `"H"` measures require the
  document-level word hypergraph of each cluster to be uniform;
  otherwise, an error of class `hypergraphs_nonuniform_hypergraph` is
  raised.

- scores:

  A data frame of external word scores with columns `node`, `word` and
  one numeric column containing finite values. Scores are summed within
  each cluster and returned as a separate score type. Multiple rows for
  the same document and word contribute to the summed score but count as
  a single document in `n_docs`.

- collapse:

  Logical. If `TRUE`, return one row per score type and cluster, with
  keywords combined into a comma-separated string for display. If
  `FALSE` (default), return one row per keyword within each score type
  and cluster.

- x:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`print()`](https://rdrr.io/r/base/print.html), a table returned by
  `hg_keywords()`.

- ...:

  Unused. Included for consistency with the S3 generics.

- value:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the
  variable represented by bar lengths: `"score"` (default) or `"share"`.
  Use the same variable as specified in `sort_by`.

- label:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), logical
  indicating whether to display the value at the end of each bar.
  Defaults to `TRUE`.

- ncol:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the
  number of panels per row. By default, there is one column per score
  type and one row per cluster. When plotting a single score type for
  many clusters, several panels can be arranged in each row using, for
  example, `ncol = 4`.

## Value

A base `data.frame` of class `hypergraphs_keywords`, with one row per
score type, cluster and keyword, and the following columns:

- `type`: score type.

- `cluster`: cluster label.

- `size`: number of documents in the cluster.

- `rank`: rank of the word within the score type and cluster, according
  to `sort_by`.

- `word`: keyword.

- `score`: score of the word within the cluster.

- `share`: score of the word within the cluster divided by its total
  score across all clusters.

- `n_docs`: number of documents in the cluster containing the word.

Only words with a positive score that occur in at least `min_docs`
documents within the cluster are returned. Clusters without eligible
words have no rows in either the long or collapsed result. If no cluster
contains eligible words, an empty data frame with the same columns is
returned.

With `collapse = TRUE`, the result contains one row per score type and
cluster, with columns `type`, `cluster`, `size` and `words`. The print
method displays this collapsed representation, truncated to the console
width, without changing the underlying long-format data.

An error of class `hypergraphs_bad_input` is raised for unknown node
names, scoring methods requiring unavailable token-level information,
malformed external score tables, bag-of-words hypergraphs with
`nodes = "word"` (whose hyperedges represent documents rather than
words), and hypergraphs with `construction = "knn"` (whose hyperedges
represent document neighbourhoods).

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
ggplot object with horizontal bars representing `value` for each
keyword. By default, panels are arranged by cluster in rows and score
type in columns, with a separate word axis for each panel. Bars are
coloured by score type using the Okabe-Ito palette. The method requires
a long-format table and raises an error of class `hypergraphs_bad_input`
if given a collapsed table.

## Details

The following scoring methods are available:

- `"mass"` (default): the sum of the incidence weights of a word across
  the documents in the cluster. These weights are tf-idf weights when
  `weight = "tfidf"` and token counts when `weight = "n"`. Applicable to
  any hypergraph.

- `"frequency"`: the total number of occurrences of a word in the
  documents in the cluster, regardless of the incidence weighting.

- `"ctfidf"`: class-based tf-idf, as used in BERTopic. The L1-normalised
  term frequency within the cluster is multiplied by `log(A / f_w + 1)`,
  where `f_w` is the frequency of the word in the corpus and `A` is the
  average number of tokens per cluster, truncated to an integer.

- `"centrality"`: the centrality of a word in the word hypergraph of the
  cluster, with words as nodes, documents as hyperedges, and the
  original incidence weights. Centrality is computed by
  [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
  using the measure specified in `centrality`.

The `"frequency"`, `"ctfidf"` and `"centrality"` methods require
token-level information, as stored in a bag-of-words document hypergraph
(`construction = "bag"`, `nodes = "doc"`). Sentence hypergraphs are
handled as described below. An error of class `hypergraphs_bad_input` is
raised if the required information is unavailable.

**Sentence scope.** When `hg` is a sentence hypergraph
(`construction = "sentence"`), cluster membership is still specified at
the document level, but scores are computed using the sentences of the
documents in each cluster. Word associations are thus based on
co-occurrence within sentences rather than documents. The `"mass"` and
`"frequency"` methods sum counts within sentences, whereas
`"centrality"` measures word centrality in a hypergraph whose hyperedges
are the sentences in the cluster.

**External scores.** Scores obtained from another model can be supplied
as a data frame containing the columns `node`, `word` and one numeric
score column. Scores are summed for each word within each cluster and
returned as a separate score type named after the numeric column.

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots",
  cooking_2 = "this soup recipe needs salt on a cold night",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars all night"
), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
topics <- hg_cluster(hg, k = 2, seed = 1)
hg_keywords(hg, topics, n = 3)
#>  type cluster   size words                  
#>  mass Cluster 1 2    soup, carrots, cold    
#>  mass Cluster 2 2    stars, telescope, aimed
#> 6 rows in the returned long table (rank, score, share, n_docs)
hg_keywords(hg, topics, n = 3, type = "ctfidf")
#>  type   cluster   size words                  
#>  ctfidf Cluster 1 2    soup, carrots, cold    
#>  ctfidf Cluster 2 2    stars, telescope, aimed
#> 6 rows in the returned long table (rank, score, share, n_docs)
words <- hg_keywords(hg, topics, n = 4,
                     type = c("frequency", "ctfidf", "centrality"))
plot(words)

# distinctive rather than heavy vocabulary: rank by share, with support
hg_keywords(hg, topics, n = 3, sort_by = "share", min_docs = 1)
#>  type cluster   size words                  
#>  mass Cluster 1 2    soup, carrots, cold    
#>  mass Cluster 2 2    stars, telescope, aimed
#> 6 rows in the returned long table (rank, score, share, n_docs)
```
