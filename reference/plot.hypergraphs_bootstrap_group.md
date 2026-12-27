# Plot bootstrap results for one group of a memory network

Draws a forest plot of the bootstrap results for a selected group using
[`plot.hypergraphs_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/plot.hypergraphs_bootstrap.md).

## Usage

``` r
# S3 method for class 'hypergraphs_bootstrap_group'
plot(x, group = NULL, top = 20L, ...)
```

## Arguments

- x:

  A `hypergraphs_bootstrap_group` object obtained by applying
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  to a grouped model created by
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) with
  the `group` argument.

- group:

  Name of the group to plot. May be omitted if the bootstrap object
  contains only one group. Otherwise, a group must be specified. A
  missing required group or an unknown group name causes a
  `hypergraphs_bad_input` error.

- top:

  Integer specifying the number of edges to display, selected in
  decreasing order of count. Defaults to `20`.

- ...:

  Additional arguments passed to
  [`plot.hypergraphs_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/plot.hypergraphs_bootstrap.md).

## Value

Invisibly returns the ggplot object for the selected group.

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b"), c("a", "b", "c", "a", "b"),
             c("x", "b", "d", "x", "b"), c("x", "b", "d", "x", "b"))
by_group <- hon(seqs, group = c("g1", "g1", "g2", "g2"), max_order = 2)
boot <- hg_bootstrap(by_group, n_boot = 20, seed = 1)
plot(boot, group = "g2", top = 5)
```
