# Plot the empirical distribution of a hypergraph measure

Plots the complementary cumulative distribution function (CCDF) of a
hypergraph measure returned by
[`hg_edges()`](https://pak.dynasite.org/hypergraphs/reference/hg_edges.md)
or
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
with `what = "distribution"`.

## Usage

``` r
# S3 method for class 'hypergraphs_distribution'
plot(x, log = TRUE, ...)
```

## Arguments

- x:

  A table of class `hypergraphs_distribution`.

- log:

  Logical. If `TRUE` (default), plot the CCDF on a logarithmic y-axis.

- ...:

  Unused. Included for consistency with the S3 generic.

## Value

A ggplot object.

## Details

The input table contains one row per distinct observed value, with its
count, proportion and complementary cumulative proportion. The CCDF is
plotted on a logarithmic y-axis by default. If the table contains a
grouping column (`time` or `s`), a separate curve is plotted for each
group.

## Examples

``` r
hg <- hypergraph_membership(
  data.frame(node = c("a", "b", "c", "a", "c", "d", "b", "d", "e"),
             hyperedge = c(1, 1, 1, 2, 2, 3, 3, 3, 3)),
  node = "node", hyperedge = "hyperedge"
)
sizes <- hg_edges(hg, what = "distribution")
sizes
#>   value n proportion      ccdf
#> 1     2 1  0.3333333 1.0000000
#> 2     3 2  0.6666667 0.6666667
plot(sizes)
```
