# Centrality measures for hypergraphs and memory networks

Compute centrality measures for the nodes of a hypergraph or the states
of a memory network. For example, PageRank measures the importance of
nodes through a random walk on hyperedges or projects higher-order
PageRank scores onto the states of a sequence.

## Usage

``` r
hg_centrality(x, ...)

# Default S3 method
hg_centrality(x, ...)
```

## Arguments

- x:

  A `net_hg` or `net_hon` object.

- ...:

  Additional arguments specific to the class of `x`, as described below.
  Use `sort_by` to rank the results before limiting the number of rows
  with `n` or `top`.

  **Hypergraphs**
  ([`hg_centrality.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.net_hg.md))

  `type`

  :   Character vector specifying one or more centrality measures:
      `"clique"` (default), `"Z"`, `"H"`, `"pagerank"`,
      `"subhypergraph"` or `"katz"`. Z and H centrality require
      hyperedges of equal size.

  `sort_by`

  :   Centrality measure by which to sort nodes in decreasing order.
      Ties are broken by node name. If `NULL`, the original node order
      is retained.

  `n`

  :   Number of rows to retain after sorting. Use `Inf` to return all
      nodes.

  `normalize`

  :   Logical. If `TRUE` (default), normalize scores to unit Euclidean
      norm. If `FALSE`, clique centrality scores have a maximum of 1.
      PageRank scores always sum to 1, and subhypergraph centrality
      scores remain on the log scale.

  `max_iter`

  :   Maximum number of iterations for Z and H centrality. Defaults to
      `1000`.

  `tol`

  :   Convergence tolerance for Z and H centrality. Iteration stops when
      the L1 change falls below this value. Defaults to `1e-8`.

  `damping`

  :   Probability of following a link in PageRank, between 0 and 1.
      Defaults to `0.85`.

  `edge_weights`

  :   Positive numeric scalar or vector of weights for PageRank, with
      one weight per hyperedge if a vector is supplied. If `NULL`, use
      window counts when available and dispersion-based weights
      otherwise. Binary incidence gives unit weights.

  `alpha`

  :   Attenuation parameter required for Katz centrality. Must be
      positive and less than the reciprocal of the largest eigenvalue of
      the adjacency matrix.

  **Memory networks**
  ([`hg_centrality.net_hon()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.net_hon.md))

  `type`

  :   Character vector specifying one or more centrality measures:
      `"pagerank"`, `"betweenness"` or `"closeness"`. By default, all
      three measures are computed.

  `project`

  :   Logical. If `TRUE` (default), return one row per state. If
      `FALSE`, return one row per higher-order node.

  `projection`

  :   Method for projecting PageRank scores onto states. Use `"scaled"`
      (default) to divide each score among the states in its path,
      `"last"` or `"first"` to assign the score to the last or first
      state, respectively, or `"all"` to assign the full score to every
      state in the path. With `"all"`, the sum of the projected scores
      may exceed 1.

  `weighted`

  :   Logical. If `FALSE` (default), compute PageRank using binary
      links. If `TRUE`, use the fitted edge weights.

  `damping`

  :   Probability of following a link in PageRank. Must be strictly
      between 0 and 1. Defaults to `0.85`.

  `max_iter`

  :   Maximum number of PageRank iterations. Defaults to `1000`.

  `tol`

  :   Convergence tolerance for PageRank. Defaults to `1e-12`.

  `max_paths`

  :   Maximum number of shortest paths to enumerate when computing
      betweenness centrality. An error is raised if this limit is
      exceeded. Defaults to `1e6`.

  `sort_by`

  :   Centrality measure by which to sort the results in decreasing
      order. If `NULL`, sort by state or node name.

  `top`

  :   Number of rows to retain after sorting. If `NULL`, return all
      rows.

## Value

A base `data.frame` with one row per node or state and one column per
requested centrality measure. An input of an unsupported class raises a
`hypergraphs_bad_input` error.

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
