# Empirical distribution of a hypergraph measure

The table returned by
[`hg_edges()`](https://pak.dynasite.org/hypergraphs/reference/hg_edges.md)
and
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
with `what = "distribution"`: one row per distinct observed value with
its count, proportion and complementary cumulative share, the CCDF that
the descriptive figures of Coupette et al. (2024) draw on a logarithmic
axis. A grouping column (`time`, `s`) present in the table gives one
curve per group.

## Usage

``` r
# S3 method for class 'hypergraphs_distribution'
plot(x, log = TRUE, ...)
```

## Arguments

- x:

  A `hypergraphs_distribution` table.

- log:

  Draw the CCDF on a logarithmic y axis (default `TRUE`).

- ...:

  Unused; for S3 consistency.

## Value

A ggplot object.

## Examples

``` r
hg <- hypergraph_membership(data.frame(node = c("a", "b", "c", "a", "c", "d"),
                                  hyperedge = c(1, 1, 1, 2, 2, 2)),
                       node = "node", hyperedge = "hyperedge")
plot(hg_edges(hg, what = "distribution"))
#> `geom_path()`: Each group consists of only one observation.
#> ℹ Do you need to adjust the group aesthetic?
```
