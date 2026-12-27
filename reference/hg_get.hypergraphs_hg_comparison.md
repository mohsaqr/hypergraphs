# Extract results from a hypergraph comparison

Extract results from a hypergraph comparison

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

  An object of class `hypergraphs_hg_comparison`, returned by
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  when applied to a hypergraph.

- what:

  `NULL` or `"nodes"`. Both return the node comparison table, with one
  row per node and centrality measure.

- ...:

  Must be empty. Unsupported arguments raise `hypergraphs_bad_input`.

- measure:

  Character vector specifying the centrality measures to retain. If
  `NULL` (the default), all measures are retained.

- significant:

  Logical. If `TRUE`, retain only rows with adjusted p-values below the
  significance level (`alpha`) of the comparison object. Defaults to
  `FALSE`.

- sort_by:

  Specifies the sorting order. One of `NULL` (the default), which sorts
  by measure and then node; `"abs_diff"`, which sorts by decreasing
  absolute difference; or `"p_adj"`, which sorts by increasing adjusted
  p-value. Ties are resolved by measure and then node.

- top:

  Integer specifying the maximum number of rows to return after
  filtering and sorting. If `NULL`, all remaining rows are returned.

## Value

A `data.frame` with one row per node and centrality measure. See
[`hg_compare.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.net_hg.md)
for a description of the columns.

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
