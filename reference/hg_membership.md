# Soft topic membership from the spectral embedding

Calculates soft topic memberships from a hard partition of documents.
Each document is assigned a membership weight for every topic based on
its distance from the topic centres in the spectral embedding.

## Usage

``` r
hg_membership(
  hg,
  clusters,
  type = c("zhou", "random_walk"),
  edge_weights = NULL
)

# S3 method for class 'hypergraphs_membership'
plot(x, ...)
```

## Arguments

- hg:

  The document hypergraph used to obtain the clustering.

- clusters:

  A data frame returned by
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
  with columns `node` and `cluster`, or a named vector of cluster
  labels.

- type:

  Type of Laplacian, as in
  [`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md):
  `"zhou"` or `"random_walk"`.

- edge_weights:

  A positive number or a vector of positive numbers with one value per
  hyperedge. If `NULL` (default),
  [`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md)
  uses window counts where available, and otherwise uses unit weights
  for `"zhou"` or dispersion-based weights for `"random_walk"`. For
  document hypergraphs created with `weight = "tfidf"`, use `"idf"` to
  reduce the contribution of words shared by many documents.

- x:

  A table returned by the verb.

- ...:

  Unused; for S3 consistency.

## Value

A base `data.frame` of class `hypergraphs_membership`, with one row per
document and topic combination and the following columns:

- `node`: document node name.

- `cluster`: cluster label from the hard partition.

- `topic`: topic label for which membership is calculated.

- `membership`: soft membership weight. Weights sum to one across all
  topics for each document.

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
shows, for each topic, the distribution of membership weights of the
documents assigned to that topic. Weights concentrated near 1 indicate a
compact topic, whereas weights extending towards 0.5 indicate overlap
with neighbouring topics.

Raises an error of class `hypergraphs_bad_input` if unknown node names
are supplied.

## Details

Documents are embedded using the same hypergraph Laplacian as
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
with the same `type` and `edge_weights` arguments. Each topic centre is
the mean position of the documents assigned to that topic.

Membership weights are calculated using fuzzy c-means with a fuzziness
parameter of 2. A document's membership in a topic is proportional to
the inverse squared distance between the document and the topic centre.
Weights are normalised to sum to one across all topics for each
document.

A document located exactly at a topic centre has membership 1 in that
topic. If several topic centres coincide at the document's position,
membership is divided equally among them. With two topics, a document
halfway between their centres has membership 0.5 in each.

Membership weights depend on the number of topics `k`. Uniform
membership corresponds to `1 / k`, so individual weights may be
relatively small when there are many topics, even for documents with a
clear preference for one topic. Interpret the weights as measures of
relative association rather than probabilities of topic membership. For
example, weights of 0.15 and 0.11 indicate that a document's membership
in the first topic is approximately 1.4 times its membership in the
second.

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots",
  cooking_2 = "this soup recipe needs salt on a cold night",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars all night"
), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
topics <- hg_cluster(hg, k = 2, seed = 1)
hg_membership(hg, topics)
#>        node   cluster     topic  membership
#> 1 cooking_1 Cluster 1 Cluster 1 0.981830203
#> 2 cooking_1 Cluster 1 Cluster 2 0.018169797
#> 3 cooking_2 Cluster 1 Cluster 1 0.971963064
#> 4 cooking_2 Cluster 1 Cluster 2 0.028036936
#> 5   space_1 Cluster 2 Cluster 1 0.005819465
#> 6   space_1 Cluster 2 Cluster 2 0.994180535
#> 7   space_2 Cluster 2 Cluster 1 0.007346161
#> 8   space_2 Cluster 2 Cluster 2 0.992653839
```
