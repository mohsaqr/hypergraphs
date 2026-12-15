# Stable Infomap communities of a hypergraph projection

The hypergraph method of
[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md).
Builds the normalized association graph of Coupette et al. (2024), runs
Infomap repeatedly, compares every pair of partitions with AMI, ARI and
NMI, and returns the run with the largest summed AMI as the medoid. The
paper uses 50 seeds and 100 Infomap trials per seed, which are the
defaults.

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

  A static `net_hg`.

- n_runs:

  Number of independent seeded Infomap or IRMM runs (default 50).

- trials:

  Infomap trials within each run (default 100).

- seeds:

  Integer seeds. `NULL` uses `seq_len(n_runs)`.

- method:

  Which graph Infomap runs on: the `"association"` projection (default;
  the paper's hypergraph-derived representations `bh`, `bhs`, `mh`,
  `mhs`) or the `"citation"` projection (its classic graph
  representations `bg`, `mg`, and with `directed = FALSE` their
  undirected variants `bgu`, `mgu`). See
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

- duplicate_edges:

  Count repeated member sets each time (`"count"`, the default) or once
  (`"collapse"`).

- self_association:

  For `"association"`, set `TRUE` to include a source-to-member term.
  The default is `FALSE`.

- edge_source:

  Source node for each hyperedge, required for citation or
  self-association. `NULL` uses the `source` attribute. Supply a column
  name, a vector in edge order or named by edge, or a data frame with
  `edge` and `source` columns.

- directed:

  For `method = "citation"`: run Infomap with directed flow on the
  source-to-member graph? Default `FALSE`.

- type:

  The community algorithm: `"infomap"` (default; Infomap on the
  projection chosen by `method`, as in Coupette et al. 2024) or `"irmm"`
  (iteratively reweighted modularity maximisation, Kumar et al. 2020:
  Louvain on the random-walk clique reduction \\A = H W (D_e - I)^{-1}
  H^T\\, then every hyperedge is reweighted to \\w'(e) =
  \frac{1}{m}\sum\_{i=1}^{c} \frac{\delta(e) + c}{k_i(e) + 1}\\ and
  averaged with its previous weight, until the largest weight change is
  at most `delta`). IRMM reads the hypergraph directly, so `trials`,
  `method`, `duplicate_edges`, `self_association`, `edge_source` and
  `directed` do not apply to it and raise `hypergraphs_bad_input` when
  supplied. Each of the `n_runs` runs is one full IRMM fit whose Louvain
  steps draw from R's RNG under that run's seed (the caller's RNG state
  is restored); igraph is required.

- delta:

  For `type = "irmm"`: stop when no hyperedge weight changes by more
  than `delta` in a pass (default 0.01, the paper's threshold).

- max_iter:

  For `type = "irmm"`: maximum reweighting passes (default 50). A run
  that hits it is flagged `converged = FALSE` in the `"runs"` table and
  raises one `hypergraphs_no_converge` warning.

- edge_weights:

  For `type = "irmm"`: initial positive hyperedge weights (one per
  hyperedge, or one value recycled). `NULL` uses the window counts of a
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
  else unit weights.

- parallel:

  Logical. Run the `n_runs` independent runs with
  [`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html) (not
  on Windows, where they run serially). Default `FALSE`. Every run is
  seeded by its own entry of `seeds`, so the result is identical to the
  serial one.

- n_cores:

  Integer. Cores when `parallel = TRUE` (default 2).

- ...:

  Must be empty: an argument that only the memory-network method takes
  raises `hypergraphs_bad_input`.

## Value

An `hg_communities` object with `print` and `plot` methods.
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns the medoid partition, one row per node with its `community`, and
through `what` every run's partition, the runs, the community sizes and
the AMI, ARI and NMI between runs (see
[`hg_get.hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.hg_communities.md)).
For Infomap the `"runs"` table has `run`, `seed`, `n_communities` and
`codelength`: the two-level map equation (Rosvall & Bergstrom 2008), in
bits, of that run's partition, with the flow model of current Infomap
(the authors' code, `infomap` 2.x). Undirected graphs need no
teleportation: node flow is strength over total strength. With
`directed = TRUE` the flow is PageRank with teleportation 0.15 to nodes
in proportion to their out-weight, unrecorded (Lambiotte & Rosvall
2012): only link steps are encoded. The partition comes from igraph's
Infomap; igraph's own codelength (which records teleportation also on
undirected graphs) is not reported. For `type = "irmm"` it has `run`,
`seed`, `n_communities`, `iterations`, `converged`, `max_weight_change`
and `modularity` (the linear hypergraph modularity of
[`hg_modularity()`](https://pak.dynasite.org/hypergraphs/reference/hg_modularity.md)),
`projection` is the reweighted clique reduction of the medoid run, and
`hg_get(fit, what = "weights")` gives one row per hyperedge with `edge`,
`size`, `initial_weight` and the medoid run's final `weight`.

## References

Rosvall, M., & Bergstrom, C. T. (2008). Maps of random walks on complex
networks reveal community structure. *Proceedings of the National
Academy of Sciences*, 105(4), 1118-1123.
[doi:10.1073/pnas.0706851105](https://doi.org/10.1073/pnas.0706851105)

Lambiotte, R., & Rosvall, M. (2012). Ranking and clustering of nodes in
networks with smart teleportation. *Physical Review E*, 85(5), 056107.
[doi:10.1103/PhysRevE.85.056107](https://doi.org/10.1103/PhysRevE.85.056107)

Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs.
*Philosophical Transactions of the Royal Society A*, 382(2270),
20230141.
[doi:10.1098/rsta.2023.0141](https://doi.org/10.1098/rsta.2023.0141)

Kumar, T., Vaidyanathan, S., Ananthapadmanabhan, H., Parthasarathy, S.,
& Ravindran, B. (2020). Hypergraph clustering by iteratively reweighted
modularity maximization. *Applied Network Science*, 5, 52.
[doi:10.1007/s41109-020-00300-3](https://doi.org/10.1007/s41109-020-00300-3)

Blondel, V. D., Guillaume, J.-L., Lambiotte, R., & Lefebvre, E. (2008).
Fast unfolding of communities in large networks. *Journal of Statistical
Mechanics*, 2008(10), P10008.
[doi:10.1088/1742-5468/2008/10/P10008](https://doi.org/10.1088/1742-5468/2008/10/P10008)

## See also

[`hg_modularity()`](https://pak.dynasite.org/hypergraphs/reference/hg_modularity.md)
to score any partition.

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
