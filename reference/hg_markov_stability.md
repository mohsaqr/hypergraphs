# Markov stability of transition network states

Calculates the persistence (self-transition probability), stationary
probability, return time, sojourn time, and mean first-passage times to
and from other states for each state of a first-order Markov chain.

## Usage

``` r
hg_markov_stability(
  data,
  normalize = TRUE,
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

  A row-stochastic transition matrix, a network object (`netobject`,
  `tna`, `cograph_network`, or `netobject_group`) whose weights
  represent the transition matrix, or sequences in any form described in
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md),
  from which first-order transition probabilities are estimated.

- normalize:

  Logical. Whether to normalize the rows of the transition matrix to sum
  to one. Defaults to `TRUE`.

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

A `net_markov_stability` object. For a `netobject_group`, returns a
`net_markov_stability_group` object containing a separate analysis for
each group. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract the results: `what = "states"` (the default) returns one row
per state, `"passage_time"` returns the mean first-passage times, and
`"stationary"` returns the stationary distribution. For grouped results,
the corresponding tables are combined with `group` as the first column.

## Conditions

The calculations require an irreducible Markov chain, meaning that every
state must be reachable from every other state. A reducible chain may
contain transient states, absorbing states that cannot reach other
states, or multiple closed communicating classes, as can occur in pruned
higher-order networks. In these cases, an error of class
`hypergraphs_not_ergodic`, a subclass of `hypergraphs_bad_input`, is
raised. The error identifies the affected states and, for a
`netobject_group`, the affected group.

## See also

[`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md)

## Examples

``` r
P <- matrix(c(0.5, 0.3, 0.2,
              0.2, 0.5, 0.3,
              0.1, 0.4, 0.5), 3, 3, byrow = TRUE,
            dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
ms <- hg_markov_stability(P)
hg_get(ms, sort_by = "stationary")
#>   state persistence stationary return_time sojourn_time avg_time_to_others
#> 1     B         0.5     0.4182        2.39            2               4.92
#> 2     C         0.5     0.3455        2.89            2               4.77
#> 3     A         0.5     0.2364        4.23            2               3.63
#>   avg_time_from_others
#> 1                 2.83
#> 2                 3.95
#> 3                 6.54
hg_get(ms, what = "passage_time", from = "A")
#>   from to    steps
#> 1    A  A 4.230769
#> 2    A  B 3.043478
#> 3    A  C 4.210526
```
