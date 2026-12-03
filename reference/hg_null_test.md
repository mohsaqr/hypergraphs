# Degree-preserving null-model test of hypergraph structure

Tests whether an observed structural statistic exceeds what the degree
sequences alone imply. The null model fixes both margins of the binary
membership (every vertex keeps its hyperdegree, every hyperedge its
size) and randomizes the memberships by checkerboard swaps (Gotelli
2000) – a sequential MCMC with burn-in `10 * nnz` swap attempts and
thinning `nnz` between samples, `nnz` being the number of memberships.
Statistics are evaluated on the binarized hypergraph (weights carry no
meaning under this null). `"pairwise_participation"` equals the value of
`hg_measures(hg, what = "summary")`. The density and the mean hyperedge
size are not tested. The swap and assignment nulls keep the number of
vertices, the number of hyperedges and the hyperedge sizes, so both
statistics are constant under them, and under the configuration null
they change only when stub matching collapses a membership. They are
read with
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md).

## Usage

``` r
hg_null_test(
  hg,
  statistic = c("pairwise_participation", "avg_jaccard", "repeated_edges",
    "repeated_pairs"),
  method = c("swap", "configuration", "assignment"),
  n = 199L,
  seed = NULL,
  alternative = c("two_sided", "greater", "less")
)
```

## Arguments

- hg:

  A
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
  [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md),
  or any hypergraphs `net_hg`.

- statistic:

  Statistics to test; any of `"pairwise_participation"`, `"avg_jaccard"`
  (mean pairwise edge Jaccard), `"repeated_edges"` (hyperedges whose
  member set already occurred: the paper's repeated collaboration trios)
  and `"repeated_pairs"` (member pairs counted with multiplicity minus
  the distinct co-occurring pairs: its repeated collaboration pairs).
  Several allowed.

- method:

  Which null. `"swap"` (default) is the checkerboard swap chain above:
  both margins are preserved *exactly*, and no vertex may repeat within
  a hyperedge. `"configuration"` draws independent stub-matchings
  (Chodrow 2020), the standard higher-order configuration model: vertex
  stubs are matched uniformly at random to hyperedge slots, so margins
  hold only up to collapse (a vertex whose stubs land twice in one
  hyperedge loses a degree). `"assignment"` is the degree-ordered
  assignment Coupette et al. (2024) use for their repeated-collaboration
  test: vertices in decreasing degree each choose their hyperedges
  without replacement among those with a free slot, so both margins hold
  exactly and no vertex repeats within a hyperedge, at the price of a
  draw that is not uniform over configurations. `"swap"` is the stricter
  null; use `"configuration"` to compare against the higher-order
  network literature, which reports it.

- n:

  Number of null samples: one whole number \>= 19 (default `199L`).

- seed:

  `NULL` (default: the current random stream) or one whole number
  seeding the null draws; set it for a reproducible test. The caller's
  random number stream is restored on exit.

- alternative:

  `"two_sided"` (default), `"greater"`, or `"less"`.

## Value

A base `data.frame`, one row per statistic: `statistic`, `observed`,
`null_mean`, `null_lo`, `null_hi`, `z`, `p_value`, `n`, `method`.

## Details

The permutation p-value is `(1 + extreme) / (n + 1)` (Phipson & Smyth
2010), two-sided by default around the null mean. `null_lo` and
`null_hi` are the 2.5% and 97.5% null quantiles, which place the
observed value within the null distribution.

## Conditions

Raises `hypergraphs_bad_input` for broken contracts, including an `n`
that is not one whole number \>= 19, a `seed` that is not `NULL` or one
whole number, and a request for `"density"` or `"avg_edge_size"` (see
Description), whatever the storage of the incidence matrix.
`"avg_jaccard"` on fewer than two hyperedges is undefined in every null
draw as well (the nulls keep the hyperedge count), so its row is `NA` in
every column but `statistic`, `n` and `method`, with a
`hypergraphs_undefined_statistic` warning; the other requested
statistics are tested as usual. `method = "configuration"` signals a
`hypergraphs_configuration_collapse` warning when stub matching
collapses more than 1% of memberships on average, which happens whenever
hyperedges are large relative to the vertex set – the usual case in the
document orientation. A hypergraph stored as a sparse matrix
(`sparse = TRUE`) raises `hypergraphs_sparse_unsupported`.

## References

Gotelli, N. J. (2000). Null model analysis of species co-occurrence
patterns. *Ecology*, 81(9), 2606-2621.

Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
zero. *Statistical Applications in Genetics and Molecular Biology*,
9(1), Article 39.
[doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)

Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs.
*Philosophical Transactions of the Royal Society A*, 382(2270),
20230141.
[doi:10.1098/rsta.2023.0141](https://doi.org/10.1098/rsta.2023.0141)

Chodrow, P. S. (2020). Configuration models of random hypergraphs.
*Journal of Complex Networks*, 8(3), cnaa018.
[doi:10.1093/comnet/cnaa018](https://doi.org/10.1093/comnet/cnaa018)

## Examples

``` r
hg <- text_hypergraph(c(
  a = "salt and soup and onions",
  b = "soup and salt",
  c = "stars and sky and salt",
  d = "stars and sky"
))
hg_null_test(hg, statistic = "pairwise_participation", n = 49, seed = 1)
#>                statistic observed null_mean null_lo null_hi  z p_value  n
#> 1 pairwise_participation        1         1       1       1 NA       1 49
#>   method
#> 1   swap
```
