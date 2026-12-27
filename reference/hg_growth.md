# Growth of a temporal hypergraph over time

Measures the numbers of nodes and hyperedges in a temporal hypergraph
over a grid of time windows. Hyperedges are counted both with
multiplicity (`n_edges`) and as distinct sets of members
(`n_edges_distinct`), allowing the growth of the multi-hypergraph and
binary hypergraph representations to be compared.

## Usage

``` r
hg_growth(
  x,
  start = NULL,
  end = NULL,
  step = NULL,
  window = NULL,
  at = NULL,
  mode = c("active", "cumulative"),
  components = FALSE
)

# S3 method for class 'hypergraphs_series'
plot(x, columns = NULL, facets = TRUE, ...)
```

## Arguments

- x:

  For `hg_growth()`, a temporal hypergraph created by
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md).
  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the
  `hypergraphs_series` data frame returned by `hg_growth()`.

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

- mode:

  Use `"active"` to include memberships active within each window or
  `"cumulative"` to include earlier memberships as well. See
  [`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md)
  for details.

- components:

  Logical. If `TRUE`, also compute the number of connected components,
  the proportion of nodes in the largest component, and the diameter.
  Two nodes are in one component when a chain of hyperedges connects
  them, and the diameter is the longest shortest path between two nodes
  of one component, whichever component holds it. The components are
  taken over the nodes that `n_nodes` counts. Defaults to `FALSE`. These
  computations require a breadth-first search from each node at each
  measurement time.

- columns:

  Numeric columns to plot. By default, all numeric columns except `time`
  are plotted.

- facets:

  Logical. If `TRUE` (the default), draw a separate panel for each
  column to accommodate differences in measurement scales. If `FALSE`,
  draw all selected columns in a single panel with a legend.

- ...:

  Unused. Included for consistency with the S3 generic.

## Value

A base data frame of class `hypergraphs_series` with one row per time
window and the following columns:

- `time`: the start of the window on the hypergraph's time scale.

- `n_nodes`: the number of nodes.

- `n_edges`: the number of hyperedges, including multiplicities.

- `n_edges_distinct`: the number of distinct sets of members.

- `n_memberships`: the number of membership table rows present. Repeated
  memberships of a node in a hyperedge, or repeated occurrences of a
  state at different positions in a sequence, are counted separately, as
  in [`summary()`](https://rdrr.io/r/base/summary.html) for temporal
  hypergraphs.

With `mode = "active"`, the result also contains `n_nodes_cumulative`,
`n_edges_cumulative`, and `n_edges_distinct_cumulative`.

With `components = TRUE`, the result additionally contains
`n_components` (the number of connected components), `largest_component`
(the proportion of the `n_nodes` counted nodes that are in the largest
component), and `diameter`.

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
displays the measurements over time, using calendar dates when the
hypergraph has a calendar time scale.

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
returns a ggplot object.

## Details

With `mode = "active"`, each window includes interval hyperedges that
are active during the window and contact hyperedges that occur within
it. Additional columns with the suffix `_cumulative` describe the
aggregate hypergraph formed by all hyperedges that have started by the
end of the window.

With `mode = "cumulative"`, only the cumulative hypergraph is measured.
If the hypergraph was constructed with a node table containing a `start`
column, nodes are counted from their recorded entry times. Otherwise,
nodes are counted from their first occurrence in a hyperedge.

When individual memberships have their own timestamps, as in an event
log, each hyperedge contains only the members that have joined it by the
measurement time, as in
[`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md).
Although the cumulative number of hyperedges cannot decrease, the
cumulative number of distinct member sets can decrease if a growing
hyperedge becomes identical to another hyperedge.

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
growth <- hg_growth(thg)
growth
#>   time n_nodes n_edges n_edges_distinct n_memberships n_nodes_cumulative
#> 1    1       3       1                1             3                  3
#> 2    2       5       2                2             6                  5
#> 3    3       5       2                2             6                  5
#> 4    4       5       2                2             6                  7
#> 5    6       3       1                1             3                  7
#>   n_edges_cumulative n_edges_distinct_cumulative
#> 1                  1                           1
#> 2                  2                           2
#> 3                  2                           2
#> 4                  3                           3
#> 5                  3                           3
plot(growth)

# a regular grid: every two steps, each window two steps wide
hg_growth(thg, step = 2)
#>   time n_nodes n_edges n_edges_distinct n_memberships n_nodes_cumulative
#> 1    1       5       2                2             6                  5
#> 2    3       7       3                3             9                  7
#> 3    5       3       1                1             3                  7
#>   n_edges_cumulative n_edges_distinct_cumulative
#> 1                  2                           2
#> 2                  3                           3
#> 3                  3                           3
```
