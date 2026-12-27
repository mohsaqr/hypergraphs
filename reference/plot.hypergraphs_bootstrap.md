# Plot bootstrap results for a memory network

Draws a forest plot of rule-edge probabilities and their bootstrap
percentile intervals, with the most frequent edges shown first. Rule
order is indicated by both colour (using the Okabe-Ito palette) and
point shape.

## Usage

``` r
# S3 method for class 'hypergraphs_bootstrap'
plot(x, top = 20L, ...)
```

## Arguments

- x:

  A `hypergraphs_bootstrap` object.

- top:

  Integer. Number of edges to plot, selected in decreasing order of
  count. Defaults to `20`.

- ...:

  Additional arguments, ignored.

## Value

A `ggplot` object, returned invisibly.

## Examples

``` r
seqs <- list(
  c("a", "b", "c", "a", "b", "c"),
  c("x", "b", "d", "x", "b", "d"),
  c("a", "b", "c", "a", "b", "c"),
  c("x", "b", "d", "x", "b", "d")
)
bs <- hg_bootstrap(seqs, n_boot = 50, max_order = 2, seed = 1)
plot(bs, top = 10)
```
