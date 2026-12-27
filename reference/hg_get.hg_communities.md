# Inspect and plot hypergraph community detection results

Extracts tables, prints results and plots communities from an ensemble
of community detection runs obtained with
[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md).

## Usage

``` r
# S3 method for class 'hg_communities'
print(x, n = 10L, ...)

# S3 method for class 'hg_communities'
hg_get(
  x,
  what = c("medoid", "partitions", "runs", "sizes", "ami", "ari", "nmi", "weights"),
  ...,
  converged = NULL,
  sort_by = NULL,
  top = NULL
)

# S3 method for class 'hg_communities'
plot(x, ...)
```

## Arguments

- x:

  An `hg_communities` object.

- n:

  Number of rows of the default table to print. Default `10`.

- ...:

  Additional graphical arguments passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) to override
  the default network style. See
  [`plot.net_hg_pairwise()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg_pairwise.md)
  for additional style settings. Must be empty for
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).
  Ignored by [`print()`](https://rdrr.io/r/base/print.html).

  **Community plot settings**

  `label_cex`

  :   Size multiplier for node labels drawn with a halo (default `0.8`).

  `labels`

  :   If `FALSE` (default), node names are drawn with a halo by the
      package. If `TRUE`, labels are drawn by
      [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html).

  `layout`

  :   Node layout (default `"oval"`).

  `node_fill`

  :   Node fill colour (default `"#B3DDF5"`).

  `node_size`

  :   Node size (default `7.5`).

  `edge_color`

  :   Edge colour (default `"#5A5A5A"`).

  `edge_alpha`

  :   Edge opacity (default `0.55`).

  `edge_width_range`

  :   Minimum and maximum edge widths (default `c(0.4, 6)`). With the
      default `edge_scale_mode = "sqrt"`, edge widths are scaled by the
      square root of the edge weights.

- what:

  Character string specifying the table to return. One of:

  `"medoid"`

  :   One row per node, giving its community assignment in the
      AMI-medoid run (default).

  `"partitions"`

  :   One row per node and run, with columns `node`, `community`, `run`
      and `seed`.

  `"runs"`

  :   One row per run. For Infomap fits, the columns are `run`, `seed`,
      `n_communities` and `codelength`.

  `"sizes"`

  :   One row per community in the medoid partition, with columns
      `community` and `n_nodes`.

  `"ami"`, `"ari"`, `"nmi"`

  :   Pairwise similarities between runs. Each table contains one row
      per distinct pair of runs, excluding the diagonal, with columns
      `run_a`, `run_b` and the corresponding similarity measure.

  `"weights"`

  :   Weights from an IRMM fit. Available only for IRMM fits.

- converged:

  Logical value used to filter the runs table of an IRMM fit
  (`what = "runs"`). If `TRUE`, retain runs whose weights converged. If
  `FALSE`, retain runs that reached `max_iter`. The default, `NULL`,
  retains all runs.

- sort_by:

  Character string specifying a numeric column by which to sort the runs
  table (`what = "runs"`): `"modularity"`, `"n_communities"` or
  `"iterations"`. Runs are sorted in decreasing order, with ties broken
  by run number. The default, `NULL`, preserves the original run order.

- top:

  Number of rows to return from the beginning of the selected table,
  after filtering and sorting. The default, `NULL`, returns all rows.

## Value

[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns a base data frame containing the requested table. An error of
class `hypergraphs_bad_input` is raised if `converged` or `sort_by` is
used with a table other than `"runs"`, or if `converged` is used with an
Infomap fit.

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns `x`
invisibly after plotting the projection in the style of
[`plot.net_hg_pairwise()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg_pairwise.md).
Each community in the medoid partition is shown as a shaded region
surrounding its nodes, with a legend below the plot.

## Examples

``` r
dat <- data.frame(
  member = c("a", "b", "c", "a", "b", "c", "x", "y", "z", "x", "y", "z"),
  edge = rep(paste0("e", 1:4), each = 3)
)
h <- hypergraph_membership(dat, node = "member", hyperedge = "edge")
if (requireNamespace("igraph", quietly = TRUE)) {
  fit <- hg_communities(h, n_runs = 2, trials = 2, seeds = 1:2)
  hg_get(fit, what = "runs")
  hg_get(fit, what = "runs", sort_by = "n_communities", top = 1)
}
#>   run seed n_communities codelength
#> 1   1    1             2   1.584963
```
