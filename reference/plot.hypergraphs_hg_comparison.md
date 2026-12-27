# Plot a hypergraph comparison

Plots the difference in centrality between the first and second groups
for each node, together with its bootstrap confidence interval. Each
centrality measure is displayed in a separate panel. Statistical
significance, based on Benjamini-Hochberg-adjusted p-values, is
indicated by both point color and shape.

## Usage

``` r
# S3 method for class 'hypergraphs_hg_comparison'
plot(x, ...)
```

## Arguments

- x:

  An object of class `hypergraphs_hg_comparison`.

- ...:

  Additional arguments. Ignored.

## Value

A `ggplot` object, invisibly.

## Examples

``` r
moves <- data.frame(
  message = rep(paste0("m", 1:16), each = 2),
  code = c("plan", "ask", "plan", "check", "ask", "check", "plan", "ask",
           "ask", "check", "plan", "check", "plan", "ask", "plan", "check",
           "plan", "ask", "plan", "ask", "ask", "check", "plan", "check",
           "ask", "check", "plan", "ask", "plan", "ask", "plan", "check"),
  student = rep(paste0("s", 1:4), each = 8),
  level = rep(c("high", "high", "low", "low"), 8)
)
messages <- hypergraph(moves, node = "code", hyperedge = "message")
plot(hg_compare(messages, group = "level", n_perm = 99, n_boot = 99,
                seed = 1))
```
