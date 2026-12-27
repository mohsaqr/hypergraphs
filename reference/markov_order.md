# Test the Markov order of sequences

Tests the Markov order of sequences using sequential likelihood-ratio
tests. At each order `k`, the likelihood-ratio statistic G2 tests
whether the state `k` steps back provides additional information about
the next state, given the `k - 1` most recent states.

## Usage

``` r
markov_order(
  data,
  max_order = 3L,
  n_perm = 500L,
  alpha = 0.05,
  parallel = FALSE,
  n_cores = 2L,
  seed = NULL,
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
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md).
  If a `netobject_group` object is supplied, a separate test is
  performed for each group.

- max_order:

  Integer. Maximum Markov order tested. Defaults to `3`.

- n_perm:

  Integer. Number of permutations per order. Defaults to `500`.

- alpha:

  Significance level used in sequential order selection. Defaults to
  `0.05`.

- parallel:

  Logical. Whether to perform permutations in parallel using
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html).
  Parallel execution is not available on Windows. Defaults to `FALSE`.

- n_cores:

  Integer. Number of cores to use when `parallel = TRUE`. Defaults to
  `2`.

- seed:

  Integer or `NULL`. Random seed for the permutations.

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

A `net_markov_order` object, or a `net_markov_order_group` object if
`data` is a `netobject_group`. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract the test results for each order (`what = "orders"`, the
default) or the permutation null distributions (`what = "null"`).

## Details

The null distribution is obtained by permuting the next states within
each shorter context. Because overlapping windows within a sequence may
be dependent, the permutation p-values are approximate. The selected
order is increased as long as the successive tests reject the null
hypothesis.

## See also

[`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
[`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)

## Examples

``` r
seqs <- list(c("a", "b", "a", "c", "a", "b"), c("b", "a", "c", "a", "b", "a"))
fit <- markov_order(seqs, max_order = 2L, n_perm = 20L, seed = 1L)
hg_get(fit)
#>   order log_likelihood      aic      bic df        g2    p_value p_asymptotic
#> 1     0     -12.136851 28.27370 29.24352 NA        NA         NA           NA
#> 2     1      -5.156818 16.31364 17.76836  4 13.862944 0.04761905  0.007745578
#> 3     2      -2.302585 14.60517 17.02970  1  5.545177 0.52380952  0.018531678
#>   significant
#> 1          NA
#> 2        TRUE
#> 3       FALSE
```
