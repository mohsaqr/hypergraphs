# Community detection in hypergraphs and memory networks

Detect communities in a hypergraph or a memory network. For hypergraphs,
fit multiple community partitions and select the partition with the
highest mean adjusted mutual information with the other partitions. For
memory networks, identify modules of state nodes and determine which
physical states belong to multiple modules.

## Usage

``` r
hg_communities(x, ...)

# Default S3 method
hg_communities(x, ...)
```

## Arguments

- x:

  A `net_hg` or `net_hon` object.

- ...:

  Additional arguments specific to the input network and community
  detection algorithm, as described below. Both hypergraph algorithms
  require the suggested package igraph.

  **Hypergraphs**
  ([`hg_communities.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.net_hg.md))

  `type`

  :   Community detection algorithm. Use `"infomap"` (default) to apply
      Infomap to a pairwise projection, or `"irmm"` to iteratively
      reweight hyperedges and refit the partition using the Louvain
      algorithm.

  `n_runs`

  :   Number of independent fits. Defaults to `50`.

  `seeds`

  :   Integer vector containing one random seed per fit. If `NULL`, use
      `seq_len(n_runs)`.

  `parallel`

  :   Logical. If `TRUE`, run fits in parallel. Defaults to `FALSE`. On
      Windows, fits are always run serially.

  `n_cores`

  :   Number of workers for parallel execution. Defaults to `2`.

  **Infomap for hypergraphs**
  ([`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md))

  `trials`

  :   Number of Infomap searches within each run. Defaults to `100`.

  `method`

  :   Projection method. Use `"association"` (default) to create links
      between hyperedge members, or `"citation"` to create links from a
      source node to hyperedge members.

  `duplicate_edges`

  :   How to handle hyperedges with identical member sets. Use `"count"`
      (default) to count each occurrence, or `"collapse"` to count each
      distinct member set once.

  `self_association`

  :   Logical. For `"association"` projections, include a
      source-to-member term if `TRUE`. Defaults to `FALSE`.

  `edge_source`

  :   Source node for each hyperedge. Required for citation projections
      or self-association. Supply a column name, a vector in hyperedge
      order or named by hyperedge, or a data frame with `edge` and
      `source` columns. If `NULL`, use the `source` attribute.

  `directed`

  :   Logical. For `"citation"` projections, preserve link directions if
      `TRUE`, or use undirected flow if `FALSE` (default).

  **IRMM for hypergraphs**

  When using IRMM, omit the Infomap-specific projection arguments and
  `trials`.

  `edge_weights`

  :   Initial positive weight, supplied as a scalar or a vector with one
      weight per hyperedge. If `NULL`, use window counts when available
      and unit weights otherwise.

  `delta`

  :   Convergence tolerance for hyperedge weights. Iteration stops when
      the largest absolute change in weight is less than or equal to
      this value. Defaults to `0.01`.

  `max_iter`

  :   Maximum number of reweighting iterations. Defaults to `50`. If a
      run reaches this limit, check the `converged` column of the
      `"runs"` table to determine whether it has converged.

  **Memory networks**
  ([`hg_communities.net_hon()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.net_hon.md))

  `partition`

  :   Community partition to evaluate. If `NULL` (default), search for
      modules. Otherwise, supply a vector named by state node or a data
      frame with `node` and `community` columns.

  `trials`

  :   Number of independent searches. Defaults to `10`. If a partition
      is supplied, these trials are used only for the first-order
      comparison.

  `teleportation`

  :   Teleportation probability. Must be greater than or equal to 0 and
      less than 1. Defaults to `0.15`.

  `seed`

  :   Integer seed used to randomize node order. Defaults to `1`.

## Value

An object of class `hg_communities` for a hypergraph or
`hypergraphs_memory_communities` for a memory network. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract results from either object. An input of an unsupported class
raises a `hypergraphs_bad_input` error.

## Examples

``` r
if (requireNamespace("igraph", quietly = TRUE)) {
  members <- data.frame(node = letters[1:6], team = rep(1:2, each = 3))
  h <- hypergraph(members, node = "node", hyperedge = "team")
  fit <- hg_communities(h, n_runs = 2, seeds = 1:2, trials = 2,
                        method = "association", duplicate_edges = "collapse",
                        self_association = TRUE, edge_source = c("a", "d"))
  hg_get(fit, what = "runs", sort_by = "n_communities", top = 1)
  links <- hg_communities(h, method = "citation", directed = TRUE,
                          edge_source = c("a", "d"), n_runs = 2, trials = 2)
  irmm <- hg_communities(h, type = "irmm", n_runs = 2, max_iter = 50)
  hg_get(irmm, what = "runs", converged = TRUE)
}
#>   run seed n_communities iterations converged max_weight_change modularity
#> 1   1    1             2          8      TRUE       0.008300781       0.25
#> 2   2    2             2          8      TRUE       0.008300781       0.25

# sequences simulated with four planted communities
ring_hon <- hon(ring_sequences, max_order = 2L)
comm <- hg_communities(ring_hon, trials = 2L, seed = 1)
hg_get(comm, what = "modules")
#>   community n_nodes n_states      flow   exit_flow  enter_flow
#> 1         1       8        4 0.2603994 0.006126658 0.011853231
#> 2         2       8        4 0.2512280 0.006850177 0.011201047
#> 3         3       8        4 0.2454728 0.006344436 0.009832029
#> 4         4       8        4 0.2428998 0.007792179 0.010893810
#> 5         5       1        1 0.0000000 0.004166667 0.000000000
#> 6         6       1        1 0.0000000 0.004166667 0.000000000
#> 7         7       1        1 0.0000000 0.004166667 0.000000000
#> 8         8       1        1 0.0000000 0.004166667 0.000000000
```
