# Tables of grouped memory networks and bootstraps

Select and rank rows within each group, then stack the results with a
`group` column first.

## Usage

``` r
# S3 method for class 'hypergraphs_memory_group'
print(x, n = 10L, ...)

# S3 method for class 'hypergraphs_memory_group'
hg_get(x, ...)

# S3 method for class 'hypergraphs_bootstrap_group'
print(x, n = 10L, ...)

# S3 method for class 'hypergraphs_bootstrap_group'
hg_get(x, ...)
```

## Arguments

- x:

  A grouped
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) fit
  or its grouped
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  result.

- n:

  Number of rows of the default table to print. Default `10`.

- ...:

  Ignored by [`print()`](https://rdrr.io/r/base/print.html). For
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
  each group uses the options for its own fit.

  **Grouped networks and bootstraps**

  `what`

  :   For
      [`hg_get.net_hon()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.net_hon.md),
      choose `"rules"` (default), `"nodes"` or `"pathways"`. For
      [`hg_get.hypergraphs_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.hypergraphs_bootstrap.md),
      use `"edges"` (default).

  `order_min`

  :   Minimum order for rules and bootstrap edges (default all).

  `sort_by`

  :   Rank rules or bootstrap edges by `"count"` or `"probability"`, or
      edges by `"support"` (default original order).

  `top`

  :   Rows per group after filtering and sorting (default all).

  `min_support`

  :   Minimum bootstrap support from 0 to 1 (default all edges).

  `min_count`

  :   Minimum rule count for pathways (default `1`).

  `min_prob`

  :   Minimum rule probability for pathways (default `0`).

  `order`

  :   Single context order for pathways (default all).

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.

A data.frame: `group`, then the columns of the requested table.

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b"), c("a", "b", "c", "a", "b"),
             c("x", "b", "d", "x", "b"), c("x", "b", "d", "x", "b"))
by_group <- hon(seqs, group = c("g1", "g1", "g2", "g2"), max_order = 2)
by_group
#> Memory networks by group: 2 groups (g1: 2 sequences, g2: 2 sequences)
#>  group   path from to count probability from_order to_order
#>     g1 a -> b    a  b     4           1          1        1
#>     g1 b -> c    b  c     2           1          1        1
#>     g1 c -> a    c  a     2           1          1        1
#>     g2 b -> d    b  d     2           1          1        1
#>     g2 d -> x    d  x     2           1          1        1
#>     g2 x -> b    x  b     4           1          1        1
hg_get(by_group, top = 3)
#>   group   path from to count probability from_order to_order
#> 1    g1 a -> b    a  b     4           1          1        1
#> 2    g1 b -> c    b  c     2           1          1        1
#> 3    g1 c -> a    c  a     2           1          1        1
#> 4    g2 b -> d    b  d     2           1          1        1
#> 5    g2 d -> x    d  x     2           1          1        1
#> 6    g2 x -> b    x  b     4           1          1        1
```
