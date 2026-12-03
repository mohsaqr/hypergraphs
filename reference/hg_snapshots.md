# Extract a sequence of temporal-hypergraph snapshots

Snapshots on a measurement grid with Dynet's meaning: `start` and `end`
bound the measured period (default: the observation window), `step` is
how often to look, `window` how much time each look covers, and `at`
names instants directly. Without `step` and `at`, the grid is the event
times of the hypergraph, each looked at as a point.

## Usage

``` r
hg_snapshots(
  x,
  start = NULL,
  end = NULL,
  step = NULL,
  window = NULL,
  mode = c("active", "cumulative"),
  at = NULL,
  multiedges = TRUE
)

# S3 method for class 'net_hg_snapshots'
print(x, n = 10L, ...)

# S3 method for class 'net_hg_snapshots'
hg_get(x, what = NULL, ...)
```

## Arguments

- x:

  A `net_hg_snapshots` list (for `print` and `hg_get`).

- start, end:

  Bounds of the measured period, as numbers on the hypergraph's clock or
  dates for a calendar hypergraph. Default: the observation window.

- step:

  How often to measure, in the hypergraph's time unit. `NULL` (default)
  measures at every event time.

- window:

  How much time each measurement covers. Defaults to `step` when a step
  is given (a partition of the period) and to `0` otherwise (a point
  sample); larger than `step` gives a rolling window; `"all"` measures
  the whole period as one window.

- mode:

  `"active"` (default) or `"cumulative"`, see Description.

- at:

  Instants to measure instead of a grid; may be a vector.

- multiedges:

  Keep distinct edge identities with identical member sets? `TRUE`
  matches a multi-hypergraph; `FALSE` collapses them to one edge and
  records their counts in `edge_multiplicity`.

- n:

  Number of snapshots to print. Default `10`.

- ...:

  Ignored.

## Value

A named list of `net_hg` objects with class `net_hg_snapshots`, named by
the window starts on the hypergraph's clock.

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly,
after printing the number of snapshots, the window and one row per
snapshot for the first `n`.

[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns a base data.frame with one row per snapshot: `snapshot` (its
name in the list), `time` (the window start on the hypergraph's clock),
`datetime` for a calendar hypergraph, `n_nodes`, `n_hyperedges` and
`n_distinct_sets`.

## Examples

``` r
seats <- data.frame(
  case = rep(c("A", "B", "C"), each = 3),
  arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3", "p1", "a4", "a5"),
  constituted = rep(c(1, 2, 4), each = 3), concluded = rep(c(4, 3, 6), each = 3)
)
thg <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
                           start = "constituted", end = "concluded")
yearly <- hg_snapshots(thg, step = 2)
names(yearly)
#> [1] "1" "3" "5"
```
