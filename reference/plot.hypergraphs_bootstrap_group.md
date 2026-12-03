# Plot one group of a grouped memory-network bootstrap

Draws the forest plot of
[`plot.hypergraphs_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/plot.hypergraphs_bootstrap.md)
for one group of a bootstrap of a group model.

## Usage

``` r
# S3 method for class 'hypergraphs_bootstrap_group'
plot(x, group = NULL, top = 20L, ...)
```

## Arguments

- x:

  A `hypergraphs_bootstrap_group` from
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  on a group model from
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) with
  `group`.

- group:

  The name of the group to plot. May be omitted when the bootstrap has
  one group; otherwise required. A missing or unknown group raises
  `hypergraphs_bad_input`.

- top:

  Integer. Number of edges to show (by descending count). Default `20`.

- ...:

  Passed to
  [`plot.hypergraphs_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/plot.hypergraphs_bootstrap.md).

## Value

The ggplot object of that group's plot, invisibly.

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b"), c("a", "b", "c", "a", "b"),
             c("x", "b", "d", "x", "b"), c("x", "b", "d", "x", "b"))
by_group <- hon(seqs, group = c("g1", "g1", "g2", "g2"), max_order = 2)
boot <- hg_bootstrap(by_group, n_boot = 20, seed = 1)
plot(boot, group = "g2", top = 5)
```
