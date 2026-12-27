# Extract context-level statistics from a path-dependence analysis

Extract context-level statistics from a path-dependence analysis

## Usage

``` r
# S3 method for class 'net_path_dependence'
hg_get(
  x,
  what = "contexts",
  ...,
  min_count = NULL,
  flips = NULL,
  sort_by = "kl",
  top = NULL
)
```

## Arguments

- x:

  A `net_path_dependence` object returned by
  [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md).

- what:

  Character string specifying the table to return. Currently, only
  `"contexts"` is supported.

- ...:

  Must be empty. Unknown arguments raise `hypergraphs_bad_input`.

- min_count:

  Integer specifying the minimum number of observations required to
  include a context, or `NULL` to impose no minimum.

- flips:

  Logical or `NULL`. If `TRUE`, retain only contexts for which the most
  probable next state differs from the first-order prediction. If
  `FALSE`, retain only contexts for which the predictions agree. The
  default, `NULL`, retains all contexts.

- sort_by:

  If `"kl"` (the default), sort contexts by decreasing Kullback-Leibler
  divergence between the order-k and first-order distributions. If
  `NULL`, retain the construction order.

- top:

  Integer specifying the maximum number of rows to return after
  filtering and sorting. The default, `NULL`, returns all rows. Invalid
  values of `min_count`, `flips`, `sort_by` or `top` raise
  `hypergraphs_bad_input`.

## Value

A `data.frame` with one row per context and the following columns:

- `context`:

  The sequence of states defining the context.

- `count`:

  The number of times the context was observed.

- `entropy_first_order`:

  The entropy of the next-state distribution conditional on the last
  state of the context.

- `entropy_order_k`:

  The entropy of the next-state distribution conditional on the entire
  context.

- `entropy_drop`:

  The difference between `entropy_first_order` and `entropy_order_k`.

- `kl`:

  The Kullback-Leibler divergence of the order-k next-state distribution
  from the first-order distribution.

- `top_first_order`:

  The most probable next state under the first-order distribution.

- `top_order_k`:

  The most probable next state under the order-k distribution.

- `flips`:

  Logical indicating whether `top_first_order` and `top_order_k` differ.

## Examples

``` r
# one sequence per row
wide <- data.frame(t1 = c("a", "x", "a", "x"), t2 = c("b", "b", "b", "b"),
                   t3 = c("c", "d", "c", "d"), t4 = c("a", "x", "a", "x"),
                   t5 = c("b", "b", "b", "b"), t6 = c("c", "d", "c", "d"))
pd <- memory(wide, order = 2, min_count = 1)
hg_get(pd)
#>   context count entropy_first_order entropy_order_k entropy_drop kl
#> 1  a -> b     4                   1               0            1  1
#> 2  x -> b     4                   1               0            1  1
#> 3  b -> c     2                   0               0            0  0
#> 4  b -> d     2                   0               0            0  0
#> 5  c -> a     2                   0               0            0  0
#> 6  d -> x     2                   0               0            0  0
#>   top_first_order top_order_k flips
#> 1               c           c FALSE
#> 2               c           d  TRUE
#> 3               a           a FALSE
#> 4               x           x FALSE
#> 5               b           b FALSE
#> 6               b           b FALSE
hg_get(pd, flips = TRUE)
#>   context count entropy_first_order entropy_order_k entropy_drop kl
#> 1  x -> b     4                   1               0            1  1
#>   top_first_order top_order_k flips
#> 1               c           d  TRUE
```
