# Communities of a hypergraph or a memory network

For a hypergraph, fit several partitions and select the run with the
highest mean adjusted mutual information with the others. For a memory
network, find modules of state nodes and see which physical states
belong to more than one module.

## Usage

``` r
hg_communities(x, ...)

# Default S3 method
hg_communities(x, ...)
```

## Arguments

- x:

  A `net_hg` or a `net_hon`.

- ...:

  Use the options for the input network and algorithm. Both hypergraph
  algorithms require the suggested package igraph.

  **Hypergraph runs**
  ([`hg_communities.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.net_hg.md))

  `type`

  :   Use `"infomap"` on a pairwise projection (default) or `"irmm"` to
      reweight hyperedges and refit Louvain.

  `n_runs`

  :   Number of independent fits (default `50`).

  `seeds`

  :   One integer seed per fit. `NULL` uses `seq_len(n_runs)`.

  `parallel`

  :   Run fits in parallel if `TRUE` (default `FALSE`). Windows runs
      serially.

  `n_cores`

  :   Workers for parallel runs (default `2`).

  **Infomap on a hypergraph**
  ([`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md))

  `trials`

  :   Number of Infomap searches within each run (default `100`).

  `method`

  :   Project links between members (`"association"`, default) or from a
      source to members (`"citation"`).

  `duplicate_edges`

  :   Count repeated member sets each time (`"count"`, the default) or
      once (`"collapse"`).

  `self_association`

  :   For `"association"`, set `TRUE` to include a source-to-member
      term. The default is `FALSE`.

  `edge_source`

  :   Source node for each hyperedge, required for citation or
      self-association. `NULL` uses the `source` attribute. Supply a
      column name, a vector in edge order or named by edge, or a data
      frame with `edge` and `source` columns.

  `directed`

  :   For `"citation"`, keep link directions (`TRUE`) or use undirected
      flow (`FALSE`, default).

  **IRMM on a hypergraph**

  Omit the Infomap projection settings and `trials` for IRMM.

  `edge_weights`

  :   Initial positive weight, or one per hyperedge. `NULL` uses window
      counts if available and unit weights otherwise.

  `delta`

  :   Stop when the largest absolute weight change is at most this value
      (default `0.01`).

  `max_iter`

  :   Maximum number of reweighting passes (default `50`). Check
      `converged` in the `"runs"` table if a run reaches the limit.

  **Memory network**
  ([`hg_communities.net_hon()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.net_hon.md))

  `partition`

  :   Search for modules (`NULL`, default) or evaluate a supplied
      partition. Give a vector named by state node or a data frame with
      `node` and `community` columns.

  `trials`

  :   Independent searches (default `10`). With a supplied partition
      only the first-order comparison uses these trials.

  `teleportation`

  :   Probability of teleportation in \[0, 1), default `0.15`.

  `seed`

  :   Integer seed for random node order (default `1`).

## Value

An `hg_communities` object (hypergraph) or a
`hypergraphs_memory_communities` object (memory network); read either
with
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).
Any other input raises `hypergraphs_bad_input`.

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

seqs <- list(c("a", "h", "b", "a", "h", "b", "a"),
             c("c", "h", "d", "c", "h", "d", "c"))
comm <- hg_communities(hon(seqs, max_order = 2L), trials = 2L)
hg_get(comm)
#>   node state community      flow
#> 1    a     a         1 0.1669582
#> 2    b     b         1 0.1611273
#> 3    c     c         1 0.1669582
#> 4    d     d         1 0.1611273
#> 5    h     h         1 0.3438290
```
