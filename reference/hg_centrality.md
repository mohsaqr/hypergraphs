# Centralities of a hypergraph or a memory network

Rank nodes in a hypergraph or states in a memory network. For example,
`type = "pagerank"` scores nodes by a random walk on hyperedges or
projects higher-order PageRank onto the states of a sequence.

## Usage

``` r
hg_centrality(x, ...)

# Default S3 method
hg_centrality(x, ...)
```

## Arguments

- x:

  A `net_hg` or a `net_hon`.

- ...:

  Choose options for the class of `x`. Use `sort_by` before limiting
  rows with `n` or `top`.

  **Hypergraph**
  ([`hg_centrality.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.net_hg.md))

  `type`

  :   One or more of `"clique"` (default), `"Z"`, `"H"`, `"pagerank"`,
      `"subhypergraph"` and `"katz"`. Z and H require hyperedges of
      equal size.

  `sort_by`

  :   Rank nodes by a requested measure, largest first, breaking ties by
      node name. `NULL` keeps node order.

  `n`

  :   Number of rows to keep after sorting. `Inf` returns all nodes.

  `normalize`

  :   Use unit Euclidean norm by default (`TRUE`). With `FALSE`, clique
      scores have maximum 1. PageRank always sums to 1 and subhypergraph
      scores stay on the log scale.

  `max_iter`

  :   Maximum number of Z or H iterations (default `1000`).

  `tol`

  :   Stop Z or H iteration when the L1 change falls below this
      tolerance (default `1e-8`).

  `damping`

  :   Probability of following a link in PageRank, between 0 and 1
      (default `0.85`).

  `edge_weights`

  :   For PageRank, one positive weight or one per hyperedge. `NULL`
      uses window counts when available, otherwise weights based on
      dispersion (unit weights for binary incidence).

  `alpha`

  :   Required for Katz centrality. Choose a positive value below the
      reciprocal of the largest adjacency eigenvalue.

  **Memory network**
  ([`hg_centrality.net_hon()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.net_hon.md))

  `type`

  :   One or more of `"pagerank"`, `"betweenness"` and `"closeness"`.
      The default computes all three.

  `project`

  :   Return a row per state (`TRUE`, default) or per higher-order node
      (`FALSE`).

  `projection`

  :   When projecting PageRank, divide each score among path states
      (`"scaled"`, default), give it to the `"last"` or `"first"` state,
      or give each state the full score (`"all"`). The last option can
      increase the total above 1.

  `weighted`

  :   Use binary links for PageRank (`FALSE`, default) or the fitted
      edge weights (`TRUE`).

  `damping`

  :   PageRank link-following probability in (0, 1), default `0.85`.

  `max_iter`

  :   Maximum PageRank iterations (default `1000`).

  `tol`

  :   PageRank convergence tolerance (default `1e-12`).

  `max_paths`

  :   Betweenness stops with an error if it must enumerate more than
      this many shortest paths (default `1e6`).

  `sort_by`

  :   Requested measure to rank from largest to smallest. `NULL` orders
      by state or node name.

  `top`

  :   Number of rows after sorting. `NULL` returns all rows.

## Value

A base `data.frame`, one row per node (or per state), with one column
per requested centrality. Any other input raises
`hypergraphs_bad_input`.

## Examples

``` r
hg <- text_hypergraph(c(a = "salt and soup", b = "soup and stars"))
hg_centrality(hg, type = c("clique", "pagerank"), sort_by = "pagerank", n = 2)
#>   node    clique pagerank
#> 1    a 0.7071068      0.5
#> 2    b 0.7071068      0.5

seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
hg_centrality(hon(seqs, max_order = 2), type = "pagerank",
              projection = "last", sort_by = "pagerank", top = 2)
#>   state  pagerank
#> 1     b 0.3222546
#> 2     a 0.1719145
```
