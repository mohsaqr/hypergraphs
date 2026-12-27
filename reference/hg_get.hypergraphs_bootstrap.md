# Extract a higher-order network bootstrap inference table

Extract a higher-order network bootstrap inference table

## Usage

``` r
# S3 method for class 'hypergraphs_bootstrap'
hg_get(
  x,
  what = "edges",
  ...,
  min_support = NULL,
  order_min = NULL,
  sort_by = NULL,
  top = NULL
)
```

## Arguments

- x:

  A `hypergraphs_bootstrap` object returned by
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md).

- what:

  Character string specifying the table to return. The only supported
  value is `"edges"`, which returns one row per rule edge.

- ...:

  Must be empty. Supplying an unsupported argument raises a
  `hypergraphs_bad_input` error.

- min_support:

  Numeric value between zero and one (inclusive) or `NULL`. Retain only
  rule edges whose bootstrap support is greater than or equal to this
  value. Use `NULL` to disable filtering by support.

- order_min:

  Integer or `NULL`. Retain only rule edges whose order is greater than
  or equal to this value. For example, use `2` to exclude first-order
  rules. Use `NULL` to disable filtering by order.

- sort_by:

  Character string or `NULL`. One of `"count"`, `"probability"` or
  `"support"` to sort in decreasing order of the specified column. Ties
  are resolved by `from` and `to` to ensure a deterministic row order.
  The default, `NULL`, sorts by `order`, `from` and `to`.

- top:

  Integer or `NULL`. Maximum number of rows to return after filtering
  and sorting. The default, `NULL`, returns all rows.

## Value

A data frame with one row per selected rule edge and columns `from`,
`to`, `order`, `count`, `probability`, `ci_lower`, `ci_upper`, `support`
and `n_boot_used`.

## Examples

``` r
seqs <- list(
  c("a", "b", "c", "a", "b", "c"),
  c("x", "b", "d", "x", "b", "d"),
  c("a", "b", "c", "a", "b", "c"),
  c("x", "b", "d", "x", "b", "d")
)
bs <- hg_bootstrap(seqs, n_boot = 50, max_order = 2, seed = 1)
hg_get(bs, sort_by = "support", top = 6)
#>   from to order count probability ci_lower ci_upper support n_boot_used
#> 1    b  c     1     4         0.5  0.00000  0.94375    1.00          50
#> 2    b  d     1     4         0.5  0.05625  1.00000    1.00          50
#> 3    d  x     1     2         1.0  1.00000  1.00000    0.96          48
#> 4    x  b     1     4         1.0  1.00000  1.00000    0.96          48
#> 5    a  b     1     4         1.0  1.00000  1.00000    0.94          47
#> 6    c  a     1     2         1.0  1.00000  1.00000    0.94          47
```
