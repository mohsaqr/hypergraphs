# s-Betweenness and s-closeness centrality of hyperedges

Compute hyperedge centrality using the unweighted s-line graph, in which
each vertex represents a hyperedge and two vertices are adjacent if
their hyperedges share at least `s` vertices. Betweenness and closeness
are computed from shortest paths in this graph. Setting `s = 1` gives
hyperedge 1-betweenness and 1-closeness.

## Usage

``` r
hg_edge_centrality(
  hg,
  s = 1L,
  measure = c("betweenness", "closeness"),
  normalized = TRUE,
  top = NULL,
  start = NULL,
  end = NULL,
  step = NULL,
  window = NULL,
  at = NULL,
  snapshot_mode = c("active", "cumulative"),
  multiedges = TRUE
)
```

## Arguments

- hg:

  A static `net_hg` object or a
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md)
  object.

- s:

  One or more positive integers specifying the minimum number of shared
  vertices.

- measure:

  One or both of `"betweenness"` and `"closeness"`.

- normalized:

  Whether to normalize centrality scores. Following the NetworkX and
  HypergraphX conventions, undirected betweenness is scaled by
  `2 / ((n - 1) * (n - 2))`, where `n` is the number of vertices in the
  line graph. Closeness uses the Wasserman–Faust correction for
  disconnected line graphs.

- top:

  Optional number of hyperedges with the highest centrality scores to
  retain for each combination of time, `s` and measure.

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

- at:

  A single time value or a vector of time values specifying the
  measurement times instead of a measurement grid.

- snapshot_mode:

  For temporal hypergraphs, include only memberships active within each
  snapshot window (`"active"`, the default) or also include earlier
  memberships (`"cumulative"`). The arguments `start`, `end`, `step`,
  `window` and `at` are interpreted as in
  [`hg_snapshots()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshots.md).
  Omit the time arguments for static hypergraphs.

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

A tidy data frame with columns `edge`, `s`, `measure` and `value`. For
temporal hypergraphs, an additional leading column, `time`, gives the
snapshot time as a date for calendar-based hypergraphs or a numeric
value otherwise.

## Examples

``` r
h <- hypergraph_membership(
  data.frame(member = c("a", "b", "c", "b", "c", "d"),
             event = rep(c("e1", "e2"), each = 3)),
  node = "member", hyperedge = "event"
)
hg_edge_centrality(h, s = 1)
#>   edge s     measure value
#> 1   e1 1 betweenness     0
#> 2   e2 1 betweenness     0
#> 3   e1 1   closeness     1
#> 4   e2 1   closeness     1
```
