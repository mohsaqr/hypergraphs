# Extract tables from a multi-order generative model

Extract tables from a multi-order generative model

## Usage

``` r
# S3 method for class 'net_mogen'
hg_get(
  x,
  what = c("orders", "transitions", "paths", "pathways"),
  ...,
  order = NULL,
  k = 2L,
  min_count = 1L,
  top = NULL
)
```

## Arguments

- x:

  A `net_mogen` object returned by
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md).

- what:

  Character string specifying the table to return: `"orders"` (the
  default) for model selection statistics by order, `"transitions"` for
  fitted transition probabilities in a model layer, `"paths"` for
  observed path frequencies, or `"pathways"` for layer transitions
  represented as pathways (e.g., `"a b -> c"`). Pathways can be
  converted to simplices using
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md).

- ...:

  For `what = "pathways"`, `min_prob` specifies the minimum transition
  probability to include (default `0`). Other additional arguments raise
  `hypergraphs_bad_input`.

- order:

  Integer specifying the model layer to extract when
  `what = "transitions"` or `"pathways"`. Must be between `0` and the
  highest order of the model, inclusive. The default, `NULL`, uses the
  selected order. Both tables are empty for order `0`, as this layer has
  no memory or transitions. Supplying `order`, `k` or `min_count` for a
  table to which the argument does not apply raises
  `hypergraphs_bad_input`.

- k:

  Integer vector specifying the path lengths, measured in states, when
  `what = "paths"`. Each length must be between `2` and one more than
  the highest order of the model, inclusive. For example, use `k = 3`
  for paths of three states or `k = 2:4` for paths of two to four
  states. The default, `2`, corresponds to single transitions.

- min_count:

  Integer specifying the minimum number of observations required to
  include a transition when `what = "transitions"` or `"pathways"`.
  Defaults to `1`.

- top:

  Integer specifying the maximum number of rows to return after
  filtering. The default, `NULL`, returns all rows.

## Value

A `data.frame` with columns depending on `what`:

- `"orders"`:

  One row per candidate model order, with columns `order`,
  `log_likelihood`, `aic`, `bic`, `df`, `layer_df`, `p_value` and
  `optimal`. The logical column `optimal` is `TRUE` for the selected
  order.

- `"transitions"`:

  One row per transition, with columns `path`, `count`, `probability`,
  `from` and `to`.

- `"paths"`:

  One row per distinct observed path of each length specified by `k`,
  with columns `k`, `path`, `count` and `proportion`. The proportion is
  the fraction of all observed paths of length `k` accounted for by that
  path, rounded to four decimal places. Rows are grouped by path length
  and sorted by decreasing frequency, with ties resolved alphabetically.
  The `top` argument applies separately to each path length.

- `"pathways"`:

  One row per transition, with a single column, `pathway`.

In the model selection table, `layer_df` is the number of free
parameters in the layer of the given order. It is calculated as the
number of paths of `order` transitions allowed by the observed
first-order network, minus the number of rows in the layer's transition
matrix. For a complete network, this reduces to the number of free
parameters in a Markov chain of order \\k\\, \\\|V\|^k (\|V\| - 1)\\.
The column `df` gives the sum of `layer_df` over all layers from order 0
to `order`.

The column `p_value` contains the p-value of the likelihood-ratio test
comparing the model of highest order `order` with the model of highest
order `order - 1`, using `layer_df` degrees of freedom. It is `NA` at
orders 0 and 1, where the models are not nested, or when the test
statistic or `layer_df` is non-positive.

When `criterion = "lrt"`, the selected order is the highest order with a
`p_value` below `lrt_alpha`, or 1 if no such order exists.

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
mg <- mogen(seqs, max_order = 2)
hg_get(mg)
#>   order log_likelihood      aic      bic df layer_df    p_value optimal
#> 1     0     -37.457050 82.91410 87.62631  4        4         NA   FALSE
#> 2     1     -12.712215 35.42443 41.31470  5        1         NA   FALSE
#> 3     2      -7.167038 28.33408 36.58045  7        2 0.00390625    TRUE
hg_get(mg, what = "transitions", top = 5)
#>          path count probability   from to
#> 1 a -> b -> c     4           1 a -> b  c
#> 2 x -> b -> d     4           1 x -> b  d
#> 3 c -> a -> b     2           1 c -> a  b
#> 4 b -> c -> a     2           1 b -> c  a
#> 5 b -> d -> x     2           1 b -> d  x
hg_get(mg, what = "paths", k = 3)
#>   k        path count proportion
#> 1 3 a -> b -> c     4      0.250
#> 2 3 x -> b -> d     4      0.250
#> 3 3 b -> c -> a     2      0.125
#> 4 3 b -> d -> x     2      0.125
#> 5 3 c -> a -> b     2      0.125
#> 6 3 d -> x -> b     2      0.125
```
