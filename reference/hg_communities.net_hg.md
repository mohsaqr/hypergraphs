# Stable community detection in hypergraphs

The hypergraph method of
[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md).
Detects communities using repeated runs of Infomap on a pairwise
projection of the hypergraph or iteratively reweighted modularity
maximization (IRMM). Computes adjusted mutual information (AMI),
adjusted Rand index (ARI) and normalized mutual information (NMI) for
every pair of partitions. The partition with the largest sum of pairwise
AMI scores is selected as the medoid.

## Usage

``` r
# S3 method for class 'net_hg'
hg_communities(
  x,
  n_runs = 50L,
  trials = 100L,
  seeds = NULL,
  method = c("association", "citation"),
  duplicate_edges = c("count", "collapse"),
  self_association = FALSE,
  edge_source = NULL,
  directed = FALSE,
  type = c("infomap", "irmm"),
  delta = 0.01,
  max_iter = 50L,
  edge_weights = NULL,
  parallel = FALSE,
  n_cores = 2L,
  ...
)
```

## Arguments

- x:

  A static `net_hg` object.

- n_runs:

  Number of independent seeded runs of Infomap or IRMM. Defaults to 50.

- trials:

  Number of Infomap trials per run. Defaults to 100.

- seeds:

  Integer vector of seeds for the independent runs. If `NULL`, uses
  `seq_len(n_runs)`.

- method:

  Pairwise projection used by Infomap. One of:

  - `"association"` (default): the normalized association graph,
    corresponding to the hypergraph-derived representations `bh`, `bhs`,
    `mh` and `mhs`.

  - `"citation"`: the source-to-member graph, corresponding to the
    classic graph representations `bg` and `mg`, or their undirected
    variants `bgu` and `mgu` when `directed = FALSE`.

  See
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

- duplicate_edges:

  How to handle hyperedges with identical member sets. Use `"count"`
  (default) to count every occurrence or `"collapse"` to count each
  distinct member set once.

- self_association:

  Logical. For `method = "association"`, whether to include a
  source-to-member term. Defaults to `FALSE`.

- edge_source:

  Source node of each hyperedge. Required for the citation projection or
  when `self_association = TRUE`. If `NULL`, uses the `source`
  attribute. Supply a column name, a vector in hyperedge order, a vector
  named by hyperedge, or a data frame with `edge` and `source` columns.

- directed:

  Logical. For `method = "citation"`, whether Infomap uses directed flow
  on the source-to-member graph. Defaults to `FALSE`.

- type:

  Community detection algorithm. One of:

  - `"infomap"` (default): Infomap on the pairwise projection specified
    by `method`.

  - `"irmm"`: iteratively reweighted modularity maximization. Applies
    Louvain community detection to the random-walk clique reduction \\A
    = H W (D_e - I)^{-1} H^T\\. Each hyperedge is then assigned a new
    weight \\w'(e) = \frac{1}{m}\sum\_{i=1}^{c} \frac{\delta(e) +
    c}{k_i(e) + 1}\\, which is averaged with its previous weight. This
    process continues until the largest weight change is at most `delta`
    or `max_iter` is reached.

  IRMM operates directly on the hypergraph. The arguments `trials`,
  `method`, `duplicate_edges`, `self_association`, `edge_source` and
  `directed` do not apply and, if supplied, raise a
  `hypergraphs_bad_input` error. Each of the `n_runs` runs is a complete
  IRMM fit. The Louvain steps use R's random number generator with the
  seed assigned to that run. The caller's RNG state is restored after
  fitting. The igraph package is required for IRMM.

- delta:

  Convergence threshold for `type = "irmm"`. Reweighting stops when no
  hyperedge weight changes by more than `delta` in a single pass.
  Defaults to 0.01.

- max_iter:

  Maximum number of reweighting passes for `type = "irmm"`. Defaults
  to 50. A run that reaches this limit is marked as `converged = FALSE`
  in the `"runs"` table and raises one `hypergraphs_no_converge`
  warning.

- edge_weights:

  Initial positive hyperedge weights for `type = "irmm"`. Supply one
  weight per hyperedge or a single weight to be recycled. If `NULL`,
  uses the window counts of a
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
  object, or unit weights otherwise.

- parallel:

  Logical. Whether to execute the `n_runs` independent runs in parallel
  using
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html).
  Defaults to `FALSE`. On Windows, runs are executed serially. Each run
  uses its corresponding seed in `seeds`, so parallel and serial
  execution produce identical results.

- n_cores:

  Integer. Number of cores to use when `parallel = TRUE`. Defaults to 2.

- ...:

  Must be empty. Supplying an argument supported only by the
  memory-network method raises a `hypergraphs_bad_input` error.

## Value

An `hg_communities` object with
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods. By
default,
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns the medoid partition, with one row per node and its assigned
`community`. The `what` argument also provides access to individual
partitions, run summaries, community sizes and pairwise AMI, ARI and NMI
scores. See
[`hg_get.hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.hg_communities.md).

For Infomap, the `"runs"` table contains the following columns:

- `run`: run identifier.

- `seed`: random seed used for the run.

- `n_communities`: number of detected communities.

- `codelength`: two-level map equation codelength, in bits, of the
  resulting partition.

Codelength is computed using the flow model implemented in Infomap 2.x.
For undirected graphs, node flow is proportional to node strength, with
no teleportation. For directed graphs, node flow is based on PageRank
with a teleportation probability of 0.15 and teleportation targets
weighted by outgoing node strength. Teleportation is unrecorded, so only
steps along links contribute to the encoding.

For undirected graphs, partitions are obtained from igraph's Infomap
implementation. Its reported codelength, which includes teleportation
even for undirected graphs, is not used. For directed graphs, the
initial partition from igraph is refined by moving nodes between
communities using the flow model described above. For directed graphs
with at most 500 nodes, each run also searches for a partition starting
with one community per node and retains the partition with the shorter
codelength.

For IRMM, the `"runs"` table contains the following columns:

- `run`: run identifier.

- `seed`: random seed used for the run.

- `n_communities`: number of detected communities.

- `iterations`: number of reweighting passes.

- `converged`: whether the convergence threshold was reached.

- `max_weight_change`: largest hyperedge weight change in the final
  pass.

- `modularity`: linear hypergraph modularity, as computed by
  [`hg_modularity()`](https://pak.dynasite.org/hypergraphs/reference/hg_modularity.md).

For IRMM, `projection` contains the final reweighted clique reduction of
the medoid run. Calling `hg_get(fit, what = "weights")` returns one row
per hyperedge, with columns `edge`, `size`, `initial_weight` and
`weight`, where `weight` is the final weight from the medoid run.

## Details

By default, Infomap is run on the normalized association graph using 50
independent seeds and 100 trials per seed.

## See also

[`hg_modularity()`](https://pak.dynasite.org/hypergraphs/reference/hg_modularity.md)
for computing the modularity of a partition.

## Examples

``` r
dat <- data.frame(
  member = c("a", "b", "c", "a", "b", "c", "x", "y", "z", "x", "y", "z"),
  edge = rep(paste0("e", 1:4), each = 3)
)
h <- hypergraph_membership(dat, node = "member", hyperedge = "edge")
if (requireNamespace("igraph", quietly = TRUE)) {
  fit <- hg_communities(h, n_runs = 2, trials = 2, seeds = 1:2)
  hg_get(fit)
  irmm <- hg_communities(h, type = "irmm", n_runs = 3, seeds = 1:3)
  hg_get(irmm)
  hg_get(irmm, what = "runs")
}
#>   run seed n_communities iterations converged max_weight_change modularity
#> 1   1    1             2          6      TRUE       0.008789062       0.25
#> 2   2    2             2          6      TRUE       0.008789062       0.25
#> 3   3    3             2          6      TRUE       0.008789062       0.25
```
