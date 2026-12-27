# Assess clustering stability across hypergraph resolutions

Assess the stability of partitions obtained with
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
at different numbers of clusters. Stability can be measured by
subsampling the nodes or by repeating the clustering with different
random seeds.

## Usage

``` r
hg_stability(
  hg,
  k,
  type = c("zhou", "random_walk"),
  resample = c("subset", "seeds"),
  n_boot = 100L,
  fraction = 0.5,
  seed = NULL,
  what = c("k", "clusters"),
  seeds = c(1L, 99L),
  nstart = 25L
)
```

## Arguments

- hg:

  A hypergraph created with
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
  or any hypergraphs `net_hg` object.

- k:

  A vector of numbers of clusters to test, each at least 2.

- type:

  The Laplacian type used by
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md):
  `"zhou"` or `"random_walk"`.

- resample:

  The stability assessment method: `"subset"` (default) for subsampling
  or `"seeds"` for comparing two k-means runs.

- n_boot:

  The number of subsamples (default `100L`).

- fraction:

  The proportion of nodes to include in each subsample, strictly between
  0 and 1 (default `0.5`, as in `fpc::clusterboot()`).

- seed:

  A whole number that seeds the subsampling and the k-means starts of
  every fit, or `NULL` (the default) to draw that number from the
  current random number stream, so that a session seeded with
  [`set.seed()`](https://rdrr.io/r/base/Random.html) gives the same
  table each time. With a seed supplied, the caller's random number
  stream is restored on exit. With `NULL` it moves on by one draw.

- what:

  For `resample = "subset"`, the level of aggregation: `"k"` (default)
  for one row per resolution or `"clusters"` for one row per cluster at
  each resolution.

- seeds:

  For `resample = "seeds"`, two distinct k-means seeds (default
  `c(1L, 99L)`).

- nstart:

  The number of k-means starts per fit (default `25L`).

## Value

A base `data.frame` whose columns depend on `resample` and `what`.

For `resample = "subset"` and `what = "k"`, one row per resolution with
the following columns:

- `k`: Number of clusters.

- `n_runs`: Number of subsamples successfully scored.

- `n_failed`: Number of subsamples that produced disconnected
  hypergraphs.

- `mean_jaccard`: Mean stability across clusters.

- `min_jaccard`: Minimum stability across clusters.

- `n_stable`: Number of clusters with stability of at least 0.75.

- `n_dissolved`: Number of clusters with stability of 0.5 or less.

- `eigengap`: Laplacian eigengap at `k`.

For `resample = "subset"` and `what = "clusters"`, one row per cluster
in the full partition at each resolution, with the following columns:

- `k`: Number of clusters.

- `cluster`: Cluster label.

- `size`: Number of nodes in the cluster.

- `jaccard`: Cluster stability, equivalent to `subsetmean` in
  `fpc::clusterboot()`.

- `n_dissolved`: Number of subsamples with a Jaccard coefficient of 0.5
  or less, equivalent to `subsetbrd` in `fpc::clusterboot()`.

- `n_recovered`: Number of subsamples with a Jaccard coefficient greater
  than 0.75, equivalent to `subsetrecover` in `fpc::clusterboot()`.

- `n_runs`: Number of subsamples successfully scored.

For `resample = "seeds"`, one row per resolution with the following
columns:

- `k`: Number of clusters.

- `identical_partition`: Whether the two partitions are identical,
  including their cluster labels.

- `ari`: Adjusted Rand index between the two partitions.

An error of class `hypergraphs_bad_input` is raised if `fraction` is
outside the open interval (0, 1), a subsample is too small to contain
`k` clusters, `n_boot` is non-positive, `seeds` does not contain two
distinct whole numbers, or `what = "clusters"` is used with
`resample = "seeds"`.

## Details

With `resample = "subset"` (the default), the full hypergraph is first
clustered at each specified value of `k`. Then, `n_boot` subsamples of
`floor(fraction * n)` nodes are drawn without replacement, where `n` is
the total number of nodes. For a document hypergraph, the nodes are
documents. Each sub-hypergraph is constructed by restricting the
hyperedges to the sampled nodes and removing empty hyperedges. Incidence
weights are retained, so that, for example, tf-idf weights retain the
inverse document frequencies of the full corpus. Each sub-hypergraph is
clustered using the same `k`, `type`, `seed` and `nstart` as the full
hypergraph.

Each cluster in the full partition is restricted to the sampled nodes
and matched to the subsample cluster with the highest Jaccard
coefficient, \\\|A \cap B\| / \|A \cup B\|\\. The coefficient is zero if
none of the original cluster's nodes are sampled. The stability of a
cluster is its mean Jaccard coefficient across subsamples. A stability
of 0.5 or less indicates a dissolved cluster, whereas a stability of
0.75 or greater indicates a stable cluster.

Subsamples are drawn once after calling `set.seed(seed)` and are reused
for all values of `k`. The draws are identical to those from
`fpc::clusterboot(bootmethod = "subset", subtuning = floor(fraction * n), seed = seed)`.
See `seed` for the effect on the caller's random number stream. With
`resample = "seeds"`, `seed` is not used.

Subsampling may produce a disconnected hypergraph, for example, by
leaving out a word that tied two groups of documents. Because
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
cannot partition disconnected hypergraphs, these runs are excluded from
the stability calculations and counted in `n_failed`. A warning of class
`hypergraphs_hypergraph_disconnected` reports the number of failed runs.
Runs with a tied Laplacian spectrum at `k` (see
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md))
are included in the stability calculations. A single warning of class
`hypergraphs_tied_spectrum` reports the affected values of `k` and the
number of runs with ties in the full hypergraph or its subsamples.

The eigengap, \\\lambda\_{k+1} - \lambda_k\\, is the difference between
consecutive eigenvalues of the full hypergraph's Laplacian. It
corresponds to the `gap` column returned by
`hg_cluster(what = "eigenvalues")`. The eigengap heuristic favors values
of `k` for which the gap is large relative to preceding gaps. A large
eigengap together with high cluster stability provides two complementary
indications of a suitable number of clusters.

With `resample = "seeds"`, the full hypergraph is clustered twice for
each value of `k`, using the two k-means seeds specified in `seeds`. The
resulting partitions are compared to assess the reproducibility of the
clustering algorithm on the same embedding. This method reproduces the
behavior of the function before version 0.6.0. It does not resample the
nodes or assess sensitivity to changes in the sample.

## Examples

``` r
hg <- text_hypergraph(head(covid_abstracts, 40), column = "abstract",
                      id = "doc", stop_words = stop_words_en(),
                      min_count = 3)
#> vocabulary pruned to 360 of 1652 words, retaining 58.59% of tokens
hg_stability(hg, k = 2:4, n_boot = 20, seed = 1)
#>   k n_runs n_failed mean_jaccard min_jaccard n_stable n_dissolved   eigengap
#> 1 2     20        0    0.6010900   0.5806215        0           0 0.01302486
#> 2 3     20        0    0.5524471   0.4963394        0           1 0.01858627
#> 3 4     20        0    0.5950212   0.4436508        0           1 0.01636168
hg_stability(hg, k = 3, n_boot = 20, what = "clusters", seed = 1)
#>   k   cluster size   jaccard n_dissolved n_recovered n_runs
#> 1 3 Cluster 1   16 0.5814574          10           5     20
#> 2 3 Cluster 2   13 0.5795446           9           5     20
#> 3 3 Cluster 3   11 0.4963394          14           3     20
hg_stability(hg, k = 2, resample = "seeds")
#>   k identical_partition ari
#> 1 2                TRUE   1
```
