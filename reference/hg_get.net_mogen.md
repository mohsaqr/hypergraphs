# Tables of a multi-order generative model

Tables of a multi-order generative model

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

  A `net_mogen` object from
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md).

- what:

  `"orders"` (default) for the per-order model-selection table,
  `"transitions"` for the fitted transition probabilities of one layer,
  `"paths"` for the frequency of every observed path of `k` states, or
  `"pathways"` for the layer's transitions written as pathways
  (`"a b -> c"`), the form
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)
  turns into simplices.

- ...:

  For `what = "pathways"`, `min_prob` sets the minimum transition
  probability (default `0`). Other extra arguments raise
  `hypergraphs_bad_input`.

- order:

  Integer or `NULL`. For `what = "transitions"` and `"pathways"`: which
  layer to read, a whole number from `0` to the model's highest order.
  Default `NULL` uses the selected order. The order-0 layer has no
  memory and no transitions, so at order 0 both tables have no rows.
  `order`, `k` and `min_count` given with a table they do not apply to
  raise `hypergraphs_bad_input`.

- k:

  Integer vector, for `what = "paths"`: the path length or lengths in
  states, each between `2` and the model's highest order plus one, e.g.
  `k = 3` or `k = 2:4`. Default `2` (single transitions).

- min_count:

  Integer, for `what = "transitions"` and `"pathways"`: drop transitions
  observed fewer times. Default `1`.

- top:

  Integer or `NULL`. Return only the first `top` rows, applied after any
  filter. Default `NULL` returns every row.

## Value

A data.frame. For `what = "orders"`, one row per candidate order:
`order`, `log_likelihood`, `aic`, `bic`, `df`, `layer_df`, `p_value` and
`optimal` (logical, `TRUE` for the selected order). `layer_df` counts
the parameters of the order's own layer: one per path of `order`
transitions the observed first-order network allows, less one per row of
the layer's transition matrix (Scholtes 2017, Eq. 7 and its footnote: on
a complete network this is the Markov chain count \\\|V\|^k (\|V\| -
1)\\). `df` sums `layer_df` over orders 0 to `order` (Eq. 8). `p_value`
is the likelihood-ratio test of the model of highest order `order`
against the one of highest order `order - 1`, on `layer_df` degrees of
freedom (Scholtes 2017, Eq. 6); it is `NA` at orders 0 and 1, where the
models are not nested, and where the statistic or `layer_df` is not
positive. With `criterion = "lrt"` the selected order is the highest
whose `p_value` is below `lrt_alpha`, and 1 if there is none. For
`what = "transitions"`, one row per transition: `path`, `count`,
`probability`, `from`, `to`. For `what = "paths"`, one row per distinct
path of each length in `k` (`top` applies within each length), grouped
by length and most frequent first (ties alphabetical): `k`, `path`,
`count`, `proportion` (share of all `k`-state paths, rounded to 4
decimals). For `what = "pathways"`, one row per transition with the
column `pathway`.

## References

Scholtes, I. (2017). When is a network a network? Multi-order graphical
model selection in pathways and temporal networks. *Proceedings of KDD
2017*, 1037–1046.
[doi:10.1145/3097983.3098145](https://doi.org/10.1145/3097983.3098145)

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
