# Fit a multi-order generative model (MOGen) to sequences

Fits Markov chains of orders 0 through `max_order` as layers of a single
multi-order model. The layers are represented by higher-order de Bruijn
graphs. The optimal order is selected by balancing model fit against
model complexity.

## Usage

``` r
mogen(
  data,
  max_order = 5L,
  criterion = c("aic", "bic", "lrt"),
  lrt_alpha = 0.01,
  action = NULL,
  actor = NULL,
  time = NULL,
  session = NULL,
  time_threshold = 900,
  timezone = "UTC"
)
```

## Arguments

- data:

  Sequences in any format described in
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md):
  a long event table (with `action` specified), a wide data frame, a
  list of vectors, or a model object containing its sequences.

- max_order:

  Integer. Maximum Markov order tested. Defaults to `5`. If this exceeds
  the length of the longest sequence minus one, it is reduced to that
  limit and a message is issued.

- criterion:

  Model selection criterion: `"aic"` (default) for the Akaike
  information criterion, `"bic"` for the Bayesian information criterion,
  or `"lrt"` for the likelihood-ratio test.

- lrt_alpha:

  Significance level for the likelihood-ratio test. Must be strictly
  between 0 and 1. Defaults to `0.01`.

- action:

  Name of the column containing the observed states in a long event
  table. Leave the column arguments at `NULL` when supplying a wide data
  frame, a list, or a model object.

- actor:

  Column name or names identifying actors. If `NULL`, the default,
  events are pooled across actors.

- time:

  Name of the column containing timestamps, Unix times, or positions. If
  `NULL`, the default, the original row order is used.

- session:

  Column name or names identifying sessions within each actor. If
  `NULL`, the default, no session identifier is used.

- time_threshold:

  Maximum time gap, in seconds, between consecutive events in a
  sequence. A longer gap starts a new sequence. Defaults to `900` (15
  minutes). Set to `FALSE` to disable splitting by time gaps.

- timezone:

  Time zone to use for timestamps without time zone information.
  Defaults to `"UTC"`.

## Value

A `net_mogen` object, which also inherits from `cograph_network`. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract the order selection table (`what = "orders"`, the default),
fitted transitions for a model layer (`what = "transitions"`), path
counts (`what = "paths"`, with `k` specified), or pathways
(`what = "pathways"`).

## Details

The implementation follows the multi-order modelling approach used by
pathpy's `MultiOrderModel`. Unlike the MOGen formulation with explicit
start and end states, this implementation does not add such states to
the model.

## See also

[`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
[`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)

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
hg_get(mg, what = "paths", k = 3)
#>   k        path count proportion
#> 1 3 a -> b -> c     4      0.250
#> 2 3 x -> b -> d     4      0.250
#> 3 3 b -> c -> a     2      0.125
#> 4 3 b -> d -> x     2      0.125
#> 5 3 c -> a -> b     2      0.125
#> 6 3 d -> x -> b     2      0.125
```
