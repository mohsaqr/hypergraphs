# s-betweenness and s-closeness centrality of hyperedges

Hyperedges become vertices in the unweighted s-line graph: two are
adjacent when they share at least `s` nodes. Betweenness and closeness
are then ordinary shortest-path vertex centralities on that graph. At
`s = 1` these are the paper's hyperedge 1-betweenness and 1-closeness.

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

  A static `net_hg` or a
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md).

- s:

  One or more positive integer intersection thresholds.

- measure:

  Any of `"betweenness"` and `"closeness"`.

- normalized:

  Use NetworkX/HypergraphX normalization: undirected betweenness is
  scaled by `2 / ((n - 1) * (n - 2))`, and closeness uses the
  Wasserman–Faust correction for disconnected line graphs.

- top:

  Optional number of highest-scoring hyperedges to retain per
  `(time, s, measure)` group.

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

- at:

  Instants to measure instead of a grid; may be a vector.

- snapshot_mode:

  For temporal input, count memberships active in each window
  (`"active"`, default) or include earlier memberships (`"cumulative"`).
  Use `start`, `end`, `step`, `window` and `at` as in
  [`hg_snapshots()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshots.md).
  Omit the time settings for a static hypergraph.

- multiedges:

  Keep distinct edge identities with identical member sets? `TRUE`
  matches a multi-hypergraph; `FALSE` collapses them to one edge and
  records their counts in `edge_multiplicity`.

## Value

A tidy data frame with `edge`, `s`, `measure`, and `value`; temporal
input adds a leading `time` column, the snapshot time: a date for a
calendar hypergraph, the number on its clock otherwise.

## References

Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs.
*Philosophical Transactions of the Royal Society A*, 382(2270),
20230141.
[doi:10.1098/rsta.2023.0141](https://doi.org/10.1098/rsta.2023.0141)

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
