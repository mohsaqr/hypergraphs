# Network of topics

Constructs a network of topics in a document hypergraph, with one node
per topic and an undirected, weighted edge between each pair of related
topics. Topics can be defined by a partition of the documents or by a
mixed-membership topic model.

## Usage

``` r
topic_network(
  hg,
  clusters = NULL,
  topics = NULL,
  threshold = NULL,
  cutoff = 0.01,
  similarity = c("none", "association", "cosine", "jaccard", "inclusion", "equivalence"),
  what = c("edges", "network")
)

hg_relations(
  hg,
  clusters,
  similarity = c("none", "association", "cosine", "jaccard", "inclusion", "equivalence"),
  what = c("edges", "network")
)
```

## Arguments

- hg:

  The document hypergraph from which the topics were obtained.

- clusters:

  A partition of the documents, specified as the tidy table returned by
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
  (with columns `node` and `cluster`), a named vector of cluster labels,
  or the name of a column in the hypergraph's document table.

- topics:

  A mixed-membership topic model fitted to `hg` with
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md).
  Supply exactly one of `clusters` and `topics`.

- threshold:

  Numeric value in `(0, 1]` specifying the minimum topic share required
  for a topic to be considered present in a document. Applies only to
  topic models. If `NULL` (the default), topics are related by the
  correlation of their shares across documents.

- cutoff:

  Minimum correlation that a pair of topics must exceed to be retained.
  Applies only to topic models when `threshold` is `NULL`. Defaults to
  `0.01`, as in `stm::topicCorr()`.

- similarity:

  Similarity measure for count networks: `"none"` (the default,
  retaining raw counts), `"association"`, `"cosine"`, `"jaccard"`,
  `"inclusion"` or `"equivalence"`.

- what:

  Output format: `"edges"` (the default) returns an edge list;
  `"network"` returns a `cograph_network` constructed with
  [`cograph::as_cograph()`](https://sonsoles.me/cograph/reference/as_cograph.html),
  with topic sizes stored in the `size` column of the node table.

## Value

If `what = "edges"`, a base `data.frame` with columns `source`, `target`
and `weight`, and one row per pair of topics with a positive edge
weight. Pairs are represented in the natural order of the topics.

If `what = "network"`, a `cograph_network` with one node per topic (node
columns `label`, `name` and `size`) and one undirected, weighted edge
per connected pair of topics. Topics without edges are also included.
The `size` column contains the number of documents in each cluster, the
number of documents in which each topic is present, or, for a topic
model without `threshold`, the expected number of documents per topic.

Raises a `hypergraphs_bad_input` error if node names are unknown,
neither or both of `clusters` and `topics` are supplied, the topic model
was not fitted to `hg`, `threshold` or `cutoff` is invalid, or a
similarity measure is requested for a correlation network.

When constructing a correlation network, topics whose shares are
constant across documents have undefined correlations with other topics.
They are retained as isolated nodes, and a `hypergraphs_constant_topics`
warning is issued.

## Details

For a partition (`clusters`), edge weights measure word co-occurrence
across topics. For each pair of topics, the weight is the sum over all
words of the product of the number of documents in each topic containing
that word. This is the full-counting method used by bibnets for keyword
co-occurrence networks.

For a topic model fitted with
[`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md)
(`topics`), edge weights measure how strongly topics co-occur across
documents. If `threshold` is `NULL`, the weight is the correlation
between the two topics' shares across documents. Only pairs with a
correlation greater than `cutoff` are retained, as in the simple
correlation method of `stm::topicCorr()`. If `threshold` is supplied, a
topic is considered present in a document when its share is at least
`threshold`. The edge weight is then the number of documents in which
both topics are present.

For count networks obtained from a partition or a thresholded topic
model, edge weights can be normalized using the similarity measures
implemented in bibnets' `normalize()`. The diagonal contains the topic
totals, based on document counts for words in a partition or document
counts for topics in a thresholded model. Let `D_i` denote the diagonal
entry for topic i and `A_ij` the raw count for topics i and j. The
available measures are:

- `"association"`: `A_ij / (D_i D_j)`.

- `"cosine"`: `A_ij / sqrt(D_i D_j)`.

- `"jaccard"`: `A_ij / (D_i + D_j - A_ij)`.

- `"inclusion"`: `A_ij / min(D_i, D_j)`.

- `"equivalence"`: `A_ij^2 / (D_i D_j)`.

The pairwise topic network is a projection of the topic combinations
constructed by
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
from the same topic model. In the latter representation, each document
connects all the topics it contains through a single hyperedge.

`hg_relations()` is the earlier name of `topic_network()` for a
clustering, with its earlier arguments
`(hg, clusters, similarity, what)`, kept so that scripts using it run
unchanged. It returns what
`topic_network(hg, clusters = clusters, similarity = similarity, what = what)`
returns.

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots",
  cooking_2 = "this soup recipe needs salt on a cold night",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars all night"
), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
topics <- hg_cluster(hg, k = 2, seed = 1)
topic_network(hg, clusters = topics)
#>      source    target weight
#> 1 Cluster 1 Cluster 2      1
topic_network(hg, clusters = topics, similarity = "cosine")
#>      source    target     weight
#> 1 Cluster 1 Cluster 2 0.07715167

corpus <- c(
  a = "soup salt onion soup broth", b = "salt soup broth onion",
  c = "stars sky moon night", d = "sky stars night moon moon",
  e = "soup stars salt sky night broth", f = "onion salt stars broth")
corpus_hg <- text_hypergraph(corpus)
model <- hg_topics(corpus_hg, k = 2, nstart = 2, seed = 1)
topic_network(corpus_hg, topics = model, threshold = 0.2)
#>    source  target weight
#> 1 Topic 1 Topic 2      1
```
