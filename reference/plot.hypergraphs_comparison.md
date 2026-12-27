# Plot a memory-network comparison

Plots the difference in probability between groups for each rule edge,
with the largest absolute differences shown first. Statistical
significance, based on BH-adjusted p-values, is indicated by both colour
and point shape.

## Usage

``` r
# S3 method for class 'hypergraphs_comparison'
plot(x, top = 20L, ...)
```

## Arguments

- x:

  A `hypergraphs_comparison` object.

- top:

  Integer. Number of edges to plot, selected in decreasing order of
  absolute probability difference. Defaults to `20`.

- ...:

  Additional arguments, ignored.

## Value

A `ggplot` object, returned invisibly. If no rule is estimated in both
groups, there are no differences to plot and a
`hypergraphs_empty_result` error is raised.

## Examples

``` r
set.seed(1)
first_order <- replicate(6, sample(c("a", "b", "c"), 12, replace = TRUE),
                         simplify = FALSE)
second_order <- replicate(6, rep(c("a", "b", "c", "b"), 3),
                          simplify = FALSE)
by_group <- hon(c(first_order, second_order),
                group = rep(c("first", "second"), each = 6), max_order = 2)
comparison <- hg_compare(by_group, n_perm = 99, seed = 1)
plot(comparison, top = 10)
```
