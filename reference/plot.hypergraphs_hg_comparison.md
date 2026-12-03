# Plot a hypergraph comparison

The difference of every node, first group minus second, with its
bootstrap interval, one panel per measure. Significance (BH-adjusted) is
shown by both colour and point shape.

## Usage

``` r
# S3 method for class 'hypergraphs_hg_comparison'
plot(x, ...)
```

## Arguments

- x:

  A `hypergraphs_hg_comparison` object.

- ...:

  Additional arguments (ignored).

## Value

A ggplot object, invisibly.

## Examples

``` r
moves <- data.frame(
  message = rep(paste0("m", 1:16), each = 2),
  code = rep(c("plan", "ask", "plan", "check", "ask", "check",
               "plan", "ask"), 4),
  student = rep(paste0("s", 1:4), each = 8),
  level = rep(c("high", "high", "low", "low"), 8)
)
messages <- hypergraph(moves, node = "code", hyperedge = "message")
plot(hg_compare(messages, group = "level", n_perm = 99, n_boot = 99,
                seed = 1))
```
