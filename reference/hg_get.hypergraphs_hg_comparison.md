# Table of a hypergraph comparison

Table of a hypergraph comparison

## Usage

``` r
# S3 method for class 'hypergraphs_hg_comparison'
hg_get(
  x,
  what = NULL,
  ...,
  measure = NULL,
  significant = FALSE,
  sort_by = NULL,
  top = NULL
)
```

## Arguments

- x:

  A `hypergraphs_hg_comparison` from
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  on a hypergraph.

- what:

  `NULL` or `"nodes"` (the only table): one row per node and measure.

- ...:

  Must be empty: an argument this method does not take raises
  `hypergraphs_bad_input`.

- measure:

  `NULL` (default, every measure) or the measures to keep.

- significant:

  Logical. `TRUE` keeps the rows whose adjusted p-value falls below the
  object's `alpha`. Default `FALSE`.

- sort_by:

  `NULL` (measure, then node; default), `"abs_diff"` (largest absolute
  difference first) or `"p_adj"` (smallest first), ties broken by
  measure and node.

- top:

  Integer or `NULL`. The first `top` rows, after the filters and
  `sort_by`.

## Value

A data.frame, one row per node and measure; see
[`hg_compare.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.net_hg.md)
for the columns.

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
comparison <- hg_compare(messages, group = "level", cluster = "student",
                         n_perm = 99, n_boot = 99, seed = 1)
hg_get(comparison, sort_by = "abs_diff", top = 3)
#>   node  measure  high    low    diff   lower   upper p_value p_adj significant
#> 1  ask   degree 1.000 0.5000  0.5000  0.5000  0.5000    0.15 0.225       FALSE
#> 2 plan   degree 0.500 1.0000 -0.5000 -0.5000 -0.5000    0.12 0.225       FALSE
#> 3  ask pagerank 0.475 0.2625  0.2125  0.2125  0.2125    0.03 0.135       FALSE
#>   higher
#> 1   high
#> 2    low
#> 3   high
```
