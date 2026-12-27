# Extract a snapshot of a temporal hypergraph

A snapshot is a static `net_hg` containing the hyperedges selected
within a given time window. With `mode = "active"`, interval hyperedges
are active throughout their closed intervals, and contact hyperedges are
active at their event times.

## Usage

``` r
hg_snapshot(
  x,
  at = NULL,
  window = 0,
  mode = c("active", "cumulative"),
  multiedges = TRUE
)
```

## Arguments

- x:

  A temporal hypergraph created by
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md).

- at:

  A single time value, given as a number on the hypergraph's time scale
  or as a date for a calendar hypergraph. The default, `NULL`,
  corresponds to the end of the observation period.

- window:

  Width of the time window, expressed in the hypergraph's time unit. The
  default, `0`, selects the instant `at`. A positive width defines the
  half-open interval `[at, at + window)`. Use `"all"` to cover the
  entire observation period.

- mode:

  Character string specifying which hyperedges to include: `"active"`
  (default) or `"cumulative"`. See Description.

- multiedges:

  Logical. If `TRUE`, retain distinct hyperedges with identical member
  sets, as in a multi-hypergraph. If `FALSE`, combine them into a single
  hyperedge, named after the first of them. The number of hyperedges it
  replaces is the column `multiplicity` of
  `hg_get(snapshot, what = "edges")`. A hyperedge that is combined with
  no other keeps its membership weights; in a combined hyperedge the
  weight of a member is the mean of its weights in the hyperedges it
  replaces, so the snapshot of an unweighted hypergraph is unweighted.

## Value

A static `net_hg` object compatible with all hypergraph operations in
the hypergraphs package. Its `params` component records `at`, `window`,
`temporal_mode`, and the hypergraph's time scale.

## Details

With `mode = "cumulative"`, the snapshot includes all hyperedges that
have started by the end of the window, providing a growing view of a
contact log. If `at` is not specified, the result is a static aggregate
of the entire observed hypergraph.

## Examples

``` r
seats <- data.frame(
  case = c("A", "A", "A", "B", "B", "B"),
  arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3"),
  constituted = c(1, 1, 1, 2, 2, 2), concluded = c(4, 4, 4, 5, 5, 5)
)
thg <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
                           start = "constituted", end = "concluded")
hg_snapshot(thg, at = 3)
#> Hypergraph: 5 nodes, 2 hyperedges (sizes 3: 2)
#> Source: group membership (node = arbitrator, hyperedge = case)
#>  hyperedge size    members
#>          A    3 a1, a2, p1
#>          B    3 a1, a3, p2
hg_snapshot(thg, mode = "cumulative")
#> Hypergraph: 5 nodes, 2 hyperedges (sizes 3: 2)
#> Source: group membership (node = arbitrator, hyperedge = case)
#>  hyperedge size    members
#>          A    3 a1, a2, p1
#>          B    3 a1, a3, p2
```
