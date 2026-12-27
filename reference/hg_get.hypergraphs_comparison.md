# Extract tables from a memory-network comparison

Extract tables from a memory-network comparison

## Usage

``` r
# S3 method for class 'hypergraphs_comparison'
hg_get(
  x,
  what = c("edges", "global"),
  ...,
  significant = FALSE,
  sort_by = NULL,
  top = NULL
)
```

## Arguments

- x:

  A `hypergraphs_comparison` object returned by
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md).

- what:

  Character string specifying the table to return. `"edges"` (the
  default) returns one row per pooled rule edge. `"global"` returns a
  single row containing the global permutation test results: `statistic`
  (the weighted mean absolute difference), `p_value`, `n_comparable`
  (the number of rules estimated in both groups), `n_rules` and
  `n_perm_used` (the number of permutations for which the statistic is
  defined).

- ...:

  Must be empty. Unrecognised arguments raise a `hypergraphs_bad_input`
  error.

- significant:

  Logical. If `TRUE`, retain only edges with an adjusted p-value below
  the object's `alpha`. Defaults to `FALSE`, which retains all edges.

- sort_by:

  Specifies how rows are sorted. `NULL` (the default) sorts by order,
  `from` and `to`. `"abs_diff"` and `"count"` sort by decreasing
  absolute difference and count, respectively. `"p_adj"` sorts by
  increasing adjusted p-value. Ties are broken by `from` and `to`.

- top:

  Integer or `NULL`. Number of rows to retain after filtering and
  sorting. Defaults to `NULL`, which retains all rows.

## Value

A data frame with one row per pooled rule edge for `what = "edges"` (see
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
for the columns), or a single row for `what = "global"`.

## Examples

``` r
set.seed(1)
first_order <- replicate(6, sample(c("a", "b", "c"), 12, replace = TRUE),
                         simplify = FALSE)
second_order <- replicate(6, rep(c("a", "b", "c", "b"), 3),
                          simplify = FALSE)
by_group <- hon(c(first_order, second_order),
                group = rep(c("first", "second"), each = 6), max_order = 2)
comparison <- hg_compare(by_group, n_perm = 99, seed = 1)
hg_get(comparison, sort_by = "p_adj", top = 6)
#>   from to order count count_first count_second probability_first
#> 1    a  b     1    23           5           18         0.2500000
#> 2    a  c     1     8           8            0         0.4000000
#> 3    b  b     1    14          14            0         0.5384615
#> 4    b  c     1    24           6           18         0.2307692
#> 5    c  a     1     6           6            0         0.3000000
#> 6    c  b     1    26           8           18         0.4000000
#>   probability_second       diff p_value      p_adj significant n_perm_used
#> 1                1.0 -0.7500000    0.01 0.01333333        TRUE          99
#> 2                0.0  0.4000000    0.01 0.01333333        TRUE          99
#> 3                0.0  0.5384615    0.01 0.01333333        TRUE          99
#> 4                0.6 -0.3692308    0.01 0.01333333        TRUE          99
#> 5                0.0  0.3000000    0.01 0.01333333        TRUE          99
#> 6                1.0 -0.6000000    0.01 0.01333333        TRUE          99
hg_get(comparison, what = "global")
#>   statistic p_value n_comparable n_rules n_perm_used
#> 1 0.4814188    0.01           12      12          99
```
