# Inference table of a memory-network bootstrap

Inference table of a memory-network bootstrap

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

  A `hypergraphs_bootstrap` object from
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md).

- what:

  `"edges"`, the only table: one row per rule edge.

- ...:

  Must be empty: an argument this method does not take raises
  `hypergraphs_bad_input`.

- min_support:

  Numeric in `[0, 1]` or NULL. Keep only rule edges with at least this
  bootstrap support.

- order_min:

  Integer or NULL. Keep only rule edges of at least this order (e.g. `2`
  for the genuinely higher-order rules).

- sort_by:

  `NULL` (order/from/to, default), `"count"`, `"probability"`, or
  `"support"` - sort the table by that column, largest first (ties
  broken by from/to so the order is deterministic).

- top:

  Integer or `NULL`. Return only the first `top` rows, applied after any
  filter and after `sort_by`, so `sort_by` and `top` compose. Default
  `NULL` returns every row.

## Value

A data.frame, one row per rule edge: `from`, `to`, `order`, `count`,
`probability`, `ci_lower`, `ci_upper`, `support`, `n_boot_used`.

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
