# Path dependence by context

Compares the observed next-state distribution for each context of
`order` consecutive states with the first-order prediction based on the
most recent state alone. The Kullback-Leibler divergence measures the
difference between the two distributions, the reduction in entropy
measures the additional information provided by the longer history, and
`flips` indicates whether the most likely next state changes.

## Usage

``` r
memory(
  data,
  order = 2L,
  min_count = 5L,
  base = 2,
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

- order:

  Integer of at least 2. Number of consecutive states on which to
  condition. For example, `2` uses two-state contexts such as
  `"a -> b"`, and `3` uses three-state contexts. In both cases, the
  observed distribution is compared with the first-order prediction.
  Defaults to `2`.

- min_count:

  Integer. Minimum number of observations required to retain a context.
  Defaults to `5`.

- base:

  Logarithm base used to calculate entropies and divergences. Defaults
  to `2`, expressing the results in bits.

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

A `net_path_dependence` object. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
with `what = "contexts"` to obtain a table with one row per context,
sorted by decreasing divergence.

## See also

[`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
[`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
# order = 2: two-state contexts ("a -> b")
pd <- memory(seqs, order = 2, min_count = 1)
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
# order = 3: three-state contexts ("a -> b -> c")
hg_get(memory(seqs, order = 3, min_count = 1))
#>       context count entropy_first_order entropy_order_k entropy_drop kl
#> 1 c -> a -> b     2                   1               0            1  1
#> 2 d -> x -> b     2                   1               0            1  1
#> 3 a -> b -> c     2                   0               0            0  0
#> 4 b -> c -> a     2                   0               0            0  0
#> 5 b -> d -> x     2                   0               0            0  0
#> 6 x -> b -> d     2                   0               0            0  0
#>   top_first_order top_order_k flips
#> 1               c           c FALSE
#> 2               c           d  TRUE
#> 3               a           a FALSE
#> 4               b           b FALSE
#> 5               b           b FALSE
#> 6               x           x FALSE
```
