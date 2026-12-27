# Summarise topic sizes

Computes the number and proportion of clustered documents assigned to
each cluster of a document hypergraph. If document weights are supplied,
such as repetition counts or citation counts, also computes the total
weight and weighted proportion of each cluster.

## Usage

``` r
hg_topic_sizes(hg, clusters, weights = NULL)

# S3 method for class 'hypergraphs_topic_sizes'
plot(x, ...)
```

## Arguments

- hg:

  The document hypergraph on which the clustering was computed.

- clusters:

  Cluster assignments specified as the tidy table returned by
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
  with columns `node` and `cluster`, a named vector of cluster labels,
  or the name of a column in the hypergraph's document table.

- weights:

  A numeric vector of finite, non-negative document weights, named by
  document, with exactly one weight per clustered document. Defaults to
  `NULL`, in which case only unweighted sizes and proportions are
  computed.

- x:

  A table returned by the verb.

- ...:

  Unused; for S3 consistency.

## Value

A base `data.frame` of class `hypergraphs_topic_sizes` with one row per
topic, in natural order, and the following columns:

- `topic`:

  Topic label.

- `n`:

  Number of documents assigned to the topic.

- `share`:

  Proportion of all clustered documents assigned to the topic.

- `weighted_n`:

  Sum of document weights within the topic.

- `weighted_share`:

  Proportion of the total weight of clustered documents assigned to the
  topic.

The columns `weighted_n` and `weighted_share` are included only when
`weights` is supplied. If all clustered documents have zero weight,
weighted proportions are undefined and returned as `NA`.

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
displays topic proportions as horizontal bars, with weighted and
unweighted proportions shown side by side when both are available.

The function raises a `hypergraphs_bad_input` error if any node names
are unknown, a node is assigned to two different clusters, or the
supplied weights do not provide exactly one finite, non-negative value
for each clustered document.

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots",
  cooking_2 = "this soup recipe needs salt on a cold night",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars all night"
), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
topics <- hg_cluster(hg, k = 2, seed = 1)
hg_topic_sizes(hg, topics)
#>       topic n share
#> 1 Cluster 1 2   0.5
#> 2 Cluster 2 2   0.5
hg_topic_sizes(hg, topics, weights = c(cooking_1 = 3, cooking_2 = 1,
                                       space_1 = 1, space_2 = 1))
#>       topic n share weighted_n weighted_share
#> 1 Cluster 1 2   0.5          4      0.6666667
#> 2 Cluster 2 2   0.5          2      0.3333333
```
