# Hyperedge-level structural measures

Compute structural measures for individual hyperedges or summarize their
distributions across a hypergraph. Whereas `hg_measures(what = "edges")`
reports only hyperedge cardinality, this function also computes the
total incidence weight, the number of incident hyperedges and the size
of the vertex neighborhood. The latter two measures are the
hyperedge-level counterparts of vertex degree and neighborhood size.

## Usage

``` r
hg_edges(
  hg,
  what = c("edges", "distribution", "summary"),
  measure = c("size", "weight", "n_incident_edges", "n_neighbors"),
  s = 1L,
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

  A `net_hg` object, including objects created by
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
  or
  [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md),
  or a
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md)
  object.

- what:

  The type of output: `"edges"` (the default) for individual hyperedge
  measures, `"distribution"` for the empirical distribution of the
  selected measure, or `"summary"` for descriptive statistics, including
  the mean, standard deviation and quartiles.

- measure:

  The measure to describe when `what = "distribution"` or
  `what = "summary"`. One of `"size"` (the default), `"weight"`,
  `"n_incident_edges"` or `"n_neighbors"`.

- s:

  The minimum number of shared vertices required for two hyperedges to
  be considered incident. The default, `1`, corresponds to ordinary
  incidence. Larger values correspond to the intersection thresholds
  used by
  [`hg_edge_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_edge_centrality.md).
  If multiple values are supplied, results are returned separately for
  each threshold and include an `s` column.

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

The return value depends on `what`:

- `"edges"`: A base `data.frame` with one row per hyperedge and the
  following columns:

  - `edge`: Hyperedge name.

  - `size`: Number of vertices in the hyperedge (integer).

  - `weight`: Sum of the hyperedge's incidence weights (numeric).

  - `n_incident_edges`: Number of other hyperedges sharing at least `s`
    vertices with the hyperedge (integer).

  - `n_neighbors`: Number of vertices adjacent to at least one member of
    the hyperedge, excluding the members themselves (integer).

- `"distribution"`: A `hypergraphs_distribution` table with one row per
  distinct observed value of `measure`, sorted in ascending order. The
  columns are `value`, `n` (frequency), `proportion` (relative
  frequency) and `ccdf` (complementary cumulative distribution, \\P(X
  \ge value)\\). The first `ccdf` value is always 1. The
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
  displays the CCDF.

- `"summary"`: A one-row table with columns `n_edges`, `mean`, `sd`,
  `min`, `q25`, `median`, `q75` and `max`.

When multiple values of `s` are supplied, the output includes an
additional `s` column. For temporal hypergraphs, the output includes a
leading `time` column identifying each snapshot. In this case, the
summary is a `hypergraphs_series` object whose
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method displays
each statistic over time.

## Details

For temporal hypergraphs, measures are computed separately for each
snapshot. This allows distributions and individual hyperedge measures to
be examined over time.

## See also

[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
for vertex-level measures and
[`hg_line_graph()`](https://pak.dynasite.org/hypergraphs/reference/hg_line_graph.md)
for the line graph whose vertex degrees correspond to
`n_incident_edges`.

## Examples

``` r
hg <- text_hypergraph(c(a = "salt and soup", b = "soup and stars",
                        c = "stars and salt"))
hg_edges(hg)
#>    edge size weight n_incident_edges n_neighbors
#> 1   and    3      3                3           0
#> 2  salt    2      2                3           1
#> 3  soup    2      2                3           1
#> 4 stars    2      2                3           1
hg_edges(hg, what = "distribution")
#>   value n proportion ccdf
#> 1     2 3       0.75 1.00
#> 2     3 1       0.25 0.25
hg_edges(hg, what = "summary", measure = "n_neighbors")
#>   n_edges mean  sd min  q25 median q75 max
#> 1       4 0.75 0.5   0 0.75      1   1   1
```
