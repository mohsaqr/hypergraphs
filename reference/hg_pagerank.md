# Hypergraph PageRank with edge-dependent vertex weights

Computes PageRank scores for the vertices of a weighted hypergraph using
a random walk with edge-dependent vertex weights.

## Usage

``` r
hg_pagerank(
  hg,
  damping = 0.85,
  personalized = NULL,
  edge_weights = NULL,
  sort_by = NULL,
  n = Inf,
  max_iter = 1000L,
  tol = 1e-12
)
```

## Arguments

- hg:

  A `net_hg` hypergraph, such as one created by
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
  or
  [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md).
  The hypergraph must be connected when `damping = 1`. An isolated
  vertex, for example one retained through `nodes =` or filtering,
  redistributes its probability mass according to the teleportation
  distribution at every step and receives mass only through
  teleportation, as in `hg_centrality(type = "pagerank")`.

- damping:

  Probability of following the hypergraph random walk. A single number
  in `(0, 1]`, defaulting to `0.85`. The teleportation probability is
  `1 - damping`. Setting `damping = 1` gives the stationary distribution
  of the undamped random walk, which is unique only for a connected
  hypergraph.

- personalized:

  An optional specification of the teleportation distribution. A
  character vector of vertex names specifies uniform teleportation over
  the distinct vertices listed. A named numeric vector specifies finite,
  non-negative teleportation weights for some or all vertices, with each
  vertex name occurring at most once. Vertices not specified have zero
  teleportation probability. If `NULL` (the default), teleportation is
  uniform over all vertices.

- edge_weights:

  Positive numeric hyperedge weights, supplied either as one value per
  hyperedge or as a single value recycled across all hyperedges. If
  `NULL` (the default), window counts are used for window hypergraphs
  when available. Otherwise, the weight of each hyperedge is one plus
  the population standard deviation of its nonzero incidence weights, as
  in the Laplacian methods. This gives unit hyperedge weights for binary
  incidence matrices.

- sort_by:

  If `NULL` (the default), results are returned in vertex order. If
  `"pagerank"`, results are sorted by decreasing PageRank score, with
  ties broken by vertex name.

- n:

  Maximum number of rows to return after sorting. A single whole number
  of at least 1, or `Inf` (the default) to return all rows.

- max_iter, tol:

  Maximum number of power iterations and convergence tolerance in the L1
  norm, respectively. `max_iter` must be a whole number of at least 1,
  and `tol` must be positive.

## Value

A base `data.frame` with columns `node` and `pagerank` and one row per
vertex, subject to `n`. PageRank scores are non-negative and sum to 1
across all vertices.

## Details

At each step of the random walk, an incident hyperedge is selected with
probability proportional to its hyperedge weight. A member vertex is
then selected with probability proportional to its incidence weight
within that hyperedge. These incidence weights may vary across
hyperedges; for example, they may represent the tf-idf weights of words
in individual documents.

With probability `damping`, the walker follows the hypergraph random
walk. With probability `1 - damping`, it moves directly to a vertex
sampled from the teleportation distribution, which may be uniform or
personalized. PageRank scores are given by the stationary distribution
of the resulting process.

With edge-independent vertex weights, the hypergraph random walk is
equivalent to a random walk on a weighted clique-expansion graph.
Edge-dependent weights are therefore necessary, but not sufficient, for
the walk to capture information beyond that represented by the clique
expansion. The edge-independent case has been tested against the
corresponding graph stationary distribution.

With `damping = 1` and the default `edge_weights`, the result is the
stationary distribution of the edge-dependent vertex-weighted random
walk used by
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md).
This equivalence has been verified against
[`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md)
to a tolerance of `1e-12`. With uniform teleportation, the PageRank
scores agree with those returned by `hg_centrality(type = "pagerank")`.

## Conditions

An error of class `hypergraphs_bad_input` is raised for invalid inputs,
including non-finite teleportation weights, duplicated names in a named
`personalized` vector, and unknown vertex names.

An error of class `hypergraphs_hypergraph_disconnected` is raised if
`damping = 1` is used with a disconnected hypergraph.

If convergence to the specified tolerance is not achieved within
`max_iter` iterations, a warning of class `hypergraphs_no_converge` is
issued and the PageRank scores from the last iteration are returned.

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots",
  cooking_2 = "this soup recipe needs salt on a cold night",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars all night"
), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"),
   weight = "tfidf")
hg_pagerank(hg, sort_by = "pagerank")
#>        node  pagerank
#> 1 cooking_2 0.2819453
#> 2   space_1 0.2478410
#> 3   space_2 0.2459361
#> 4 cooking_1 0.2242776
hg_pagerank(hg, personalized = c(cooking_1 = 1), sort_by = "pagerank")
#>        node   pagerank
#> 1 cooking_1 0.65606771
#> 2 cooking_2 0.25577437
#> 3   space_2 0.05757252
#> 4   space_1 0.03058540
```
