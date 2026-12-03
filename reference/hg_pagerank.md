# Hypergraph PageRank with edge-dependent vertex weights

Ranks the vertices of a weighted hypergraph by the stationary importance
of the Chitra & Raphael (2019) random walk: from a vertex, pick an
incident hyperedge with probability proportional to its edge weight,
then land on a member vertex with probability proportional to that
vertex's *edge-dependent* incidence weight (for a text hypergraph, e.g.,
the tf-idf of the word in the document). Damping and an optional
personalization vector turn the stationary distribution into PageRank
(Page et al. 1999): with probability `damping` the walker follows the
hypergraph walk, otherwise it teleports.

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

  A
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
  [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md),
  or any hypergraphs `net_hg` (connected when `damping = 1`). A vertex
  in no hyperedge (left by `nodes =` or by filtering) sends its mass to
  the teleport distribution at every step, so it receives teleport mass
  only, as in `hg_centrality(type = "pagerank")`.

- damping:

  Probability of following the hypergraph walk (default `0.85`);
  `1 - damping` is the teleport probability. Must be in `(0, 1]`;
  `damping = 1` gives the pure stationary distribution, which is unique
  only on a connected hypergraph: a disconnected one raises
  `hypergraphs_hypergraph_disconnected`.

- personalized:

  Optional restart preference: a character vector of vertex names
  (uniform teleport over exactly those vertices; a name given twice
  counts once), or a named vector of finite non-negative teleport
  weights over (a subset of) the vertex names, each name at most once;
  unnamed vertices get teleport probability 0. `NULL` (default)
  teleports uniformly.

- edge_weights:

  Positive hyperedge weights (one per hyperedge, or a single number
  recycled to every hyperedge), or `NULL` (default): a window
  hypergraph's window counts when present, otherwise the Hayashi et al.
  heuristic used by the Laplacian engines (the population standard
  deviation of each edge's non-zero vertex weights plus one, which
  reduces to unit weights on a binary incidence).

- sort_by:

  `NULL` (default, vertex order) or `"pagerank"` to sort descending
  (ties broken by vertex name).

- n:

  Return only the first `n` rows after sorting: a whole number of at
  least 1, or `Inf` (default) for all.

- max_iter, tol:

  Power-iteration cap (a whole number of at least 1) and L1 convergence
  tolerance (a positive number).

## Value

A base `data.frame`, one row per vertex, with columns `node` and
`pagerank` (non-negative, summing to 1).

## Details

Chitra & Raphael prove that with edge-*independent* vertex weights the
walk collapses to a random walk on a weighted clique-expansion graph —
so edge-dependent weights are necessary for this walk to carry
information beyond that graph reduction; they are not sufficient on
their own (the edge-independent case is tested against the graph
stationary distribution). With `damping = 1` and default `edge_weights`,
the result equals the stationary distribution of the Hayashi et al.
(2020) EDVW walk used by
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
(tested at `1e-12` against
[`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md)),
and with uniform teleportation it equals
`hg_centrality(type = "pagerank")` (tested).

## Conditions

Raises `hypergraphs_bad_input` for broken contracts (including a
non-finite, duplicated or unknown `personalized` entry),
`hypergraphs_hypergraph_disconnected` for `damping = 1` on a
disconnected hypergraph, and warns with `hypergraphs_no_converge`
(returning the last iterate) when `max_iter` is reached before `tol`.

## References

Chitra, U., & Raphael, B. J. (2019). Random walks on hypergraphs with
edge-dependent vertex weights. *ICML 2019*.

Hayashi, K., Aksoy, S. G., Park, C. H., & Park, H. (2020). Hypergraph
random walks, Laplacians, and clustering. *CIKM 2020*.
[doi:10.1145/3340531.3412034](https://doi.org/10.1145/3340531.3412034)

Page, L., Brin, S., Motwani, R., & Winograd, T. (1999). The PageRank
citation ranking: Bringing order to the web. Stanford InfoLab.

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
