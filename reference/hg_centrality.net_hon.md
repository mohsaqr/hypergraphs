# Higher-order centralities with first-order projection

The memory-network method of
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
computes centrality measures on the higher-order topology of a
[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) network
and, by default, projects them onto its first-order states.

## Usage

``` r
# S3 method for class 'net_hon'
hg_centrality(
  x,
  type = c("pagerank", "betweenness", "closeness"),
  project = TRUE,
  projection = c("scaled", "last", "first", "all"),
  damping = 0.85,
  weighted = FALSE,
  max_iter = 1000L,
  tol = 1e-12,
  max_paths = 1e+06,
  sort_by = NULL,
  top = NULL,
  ...
)
```

## Arguments

- x:

  A `net_hon` object returned by
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md).

- type:

  Character vector specifying the centrality measures to compute. Any
  subset of `c("pagerank", "betweenness", "closeness")`. By default, all
  three measures are computed.

- project:

  Logical. If `TRUE` (the default), return one row per first-order
  state. If `FALSE`, return one row per higher-order node, with
  centralities computed directly on the directed higher-order topology.
  The latter identifies central contexts rather than individual states.

- projection:

  Character string specifying how a higher-order node's PageRank is
  distributed among the states of its path when `project = TRUE`.
  Possible values are:

  `"scaled"`

  :   Divide the PageRank equally among the states of the path. This is
      the default and preserves a total PageRank of one.

  `"last"`

  :   Assign the entire PageRank to the last state of the path,
      representing the currently occupied state.

  `"first"`

  :   Assign the entire PageRank to the first state of the path.

  `"all"`

  :   Assign the full PageRank to every state in the path. The projected
      values no longer sum to one.

  This argument is ignored for betweenness and closeness, whose
  projected values are defined directly on first-order states.

- damping:

  Numeric PageRank damping factor strictly between zero and one.
  Defaults to `0.85`.

- weighted:

  Logical. If `FALSE` (the default), compute PageRank on the unweighted
  higher-order topology. If `TRUE`, use the edge weights in
  `hon$matrix`.

- max_iter:

  Maximum number of PageRank iterations. Defaults to `1000`.

- tol:

  Positive convergence tolerance for PageRank. Iteration stops when the
  sum of absolute changes in PageRank falls below this value. Defaults
  to `1e-12`.

- max_paths:

  Integer specifying the maximum number of shortest paths that may be
  enumerated when computing betweenness. If this limit is exceeded, a
  `hypergraphs_too_many_paths` error is raised rather than truncating
  the enumeration. Defaults to `1e6`.

- sort_by:

  `NULL` (the default) or one of the centrality measures specified in
  `type`. If `NULL`, rows are ordered alphabetically by state or node.
  Otherwise, rows are ordered by decreasing centrality, with ties broken
  alphabetically by state or node.

- top:

  Integer or `NULL`. Maximum number of rows to return. Applied after
  filtering and sorting, allowing the highest-ranked rows to be selected
  using `sort_by`. Defaults to `NULL`, which returns all rows.

- ...:

  Must be empty. Supplying an argument specific to the hypergraph method
  raises a `hypergraphs_bad_input` error.

## Value

A `data.frame` with one row per first-order state when `project = TRUE`,
or one row per higher-order node when `project = FALSE`. The columns
include the identifiers and the requested centrality measures:

- state:

  First-order state (when `project = TRUE`).

- node, order:

  Higher-order node and its order (when `project = FALSE`).

- pagerank:

  PageRank computed on the higher-order topology and, if requested,
  projected onto first-order states.

- betweenness:

  Fraction of shortest paths passing through the state or node. For
  first-order states, shortest paths are determined by the higher-order
  topology.

- closeness:

  Incoming harmonic closeness, defined as the sum of inverse distances
  to the state or node. For first-order states, distances are those
  implied by the higher-order topology.

Row ordering is deterministic and is controlled by `sort_by`.

## Details

Higher-order nodes encode the context in which a state was reached.
Consequently, centralities computed on a higher-order network may rank
states differently from those computed on the first-order transition
network. Such differences indicate that memory affects the structure of
flow as well as the prediction of transitions.

The centrality measures follow the conventions of pathpy 2.2.0,
generalised to the variable-order networks produced by
[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md). The
order of a higher-order node is the number of states in the path it
represents. A first-order distance is obtained from the corresponding
higher-order hop count by adding the order of the starting node minus
one. For networks of uniform order, this generalisation reduces to the
original fixed-order formulas.

## See also

[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
[`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md),
[`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)

## Examples

``` r
seqs <- c(
  replicate(6, rep(c("a", "b", "c"), 4), simplify = FALSE),
  replicate(6, rep(c("x", "b", "d"), 4), simplify = FALSE)
)
hon <- hon(seqs, max_order = 2)
hg_centrality(hon)
#>   state  pagerank betweenness closeness
#> 1     a 0.2428728           1       1.5
#> 2     b 0.1813376           2       3.0
#> 3     c 0.1664584           1       1.5
#> 4     d 0.1664584           1       1.5
#> 5     x 0.2428728           1       1.5

# Which contexts, rather than which states, carry the flow?
hg_centrality(hon, type = "pagerank", project = FALSE)
#>     node order   pagerank
#> 1      a     1 0.16291823
#> 2 a -> b     2 0.15990907
#> 3      b     1 0.02142857
#> 4      c     1 0.16645842
#> 5      d     1 0.16645842
#> 6      x     1 0.16291823
#> 7 x -> b     2 0.15990907
```
