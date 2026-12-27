# Extract a sequence of snapshots of a temporal hypergraph

Extract snapshots at regularly spaced times or at explicitly specified
time points. Following Dynet's measurement conventions, `start` and
`end` define the measurement period, `step` specifies the spacing
between measurements, and `window` determines the duration of each
measurement. Alternatively, use `at` to specify measurement times
directly.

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

  For `hg_snapshots()`, a temporal hypergraph created by
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md).
  For [`print()`](https://rdrr.io/r/base/print.html) and
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
  a `net_hg_snapshots` object returned by `hg_snapshots()`.

- start, end:

  Start and end of the measurement period, given as numbers on the
  hypergraph's time scale or as dates for a calendar hypergraph.
  Defaults to the observation period.

- step:

  Interval between consecutive measurements, expressed in the
  hypergraph's time unit. The default, `NULL`, selects event times.

- window:

  Width of each measurement window. Defaults to `step` when specified,
  partitioning the measurement period into consecutive windows, and to
  `0` otherwise, producing point-in-time snapshots. A width greater than
  `step` produces overlapping rolling windows. Use `"all"` to measure
  the entire period in a single window.

- mode:

  Use `"active"` to include memberships active within each window or
  `"cumulative"` to include earlier memberships as well. See
  [`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md)
  for details.

- at:

  A single time value or a vector of time values specifying the
  measurement times instead of a measurement grid.

- multiedges:

  Logical. If `TRUE`, retain distinct hyperedges with identical member
  sets, as in a multi-hypergraph. If `FALSE`, combine them into a single
  hyperedge, named after the first of them. The number of hyperedges it
  replaces is the column `multiplicity` of
  `hg_get(snapshot, what = "edges")`. A hyperedge that is combined with
  no other keeps its membership weights; in a combined hyperedge the
  weight of a member is the mean of its weights in the hyperedges it
  replaces, so the snapshot of an unweighted hypergraph is unweighted.

- n:

  Number of snapshots to display. Defaults to `10`.

- ...:

  Additional arguments. Ignored by
  [`print()`](https://rdrr.io/r/base/print.html); must be empty for
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).

- what:

  Use the default, `NULL`, to retrieve the table of snapshot sizes, the
  only table available for this object.

## Value

A named list of `net_hg` objects with class `net_hg_snapshots`. List
elements are named by the start times of their respective windows on the
hypergraph's time scale.

The [`print()`](https://rdrr.io/r/base/print.html) method displays the
number of snapshots, the measurement window, and one row for each of the
first `n` snapshots. It returns `x` invisibly.

[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns a base data.frame with one row per snapshot: `snapshot` (its
name in the list), `time` (the window start on the hypergraph's clock),
`datetime` for a calendar hypergraph, `n_nodes`, `n_hyperedges` and
`n_distinct_sets`.

## Details

If neither `step` nor `at` is specified, point-in-time snapshots are
extracted at each event time of the hypergraph.

## Examples

``` r
seats <- data.frame(
  case = rep(c("A", "B", "C"), each = 3),
  arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3", "p1", "a4", "a5"),
  constituted = rep(c(1, 2, 4), each = 3),
  concluded = rep(c(4, 3, 6), each = 3)
)
thg <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
                           start = "constituted", end = "concluded")
yearly <- hg_snapshots(thg, step = 2)
hg_get(yearly)
#>   snapshot time n_nodes n_hyperedges n_distinct_sets
#> 1        1    1       5            2               2
#> 2        3    3       7            3               3
#> 3        5    5       3            1               1
```
