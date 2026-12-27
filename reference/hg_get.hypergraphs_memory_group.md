# Extract tables from grouped memory networks and bootstrap results

Filter and rank rows separately within each group, then combine the
resulting tables into a single data frame with a leading `group` column.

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
  arguments are applied separately to each group's fitted object.

  **Grouped memory networks and bootstrap results**

  `what`

  :   Table to return. For
      [`hg_get.net_hon()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.net_hon.md),
      choose `"rules"` (default), `"nodes"`, or `"pathways"`. For
      [`hg_get.hypergraphs_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.hypergraphs_bootstrap.md),
      use `"edges"` (default).

  `order_min`

  :   Minimum order of rules or bootstrap edges to retain. By default,
      all orders are included.

  `sort_by`

  :   Variable used to rank rows within each group. Use `"count"` or
      `"probability"` for rules and bootstrap edges, or `"support"` for
      bootstrap edges. By default, the original row order is retained.

  `top`

  :   Maximum number of rows to retain per group after filtering and
      sorting. By default, all rows are retained.

  `min_support`

  :   Minimum bootstrap support required to retain an edge, ranging from
      0 to 1. By default, all edges are included.

  `min_count`

  :   Minimum rule count for pathways. Defaults to `1`.

  `min_prob`

  :   Minimum rule probability for pathways. Defaults to `0`.

  `order`

  :   A single context order for which to return pathways. By default,
      all context orders are included.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.

A data frame with a leading `group` column, followed by the columns of
the requested table.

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
