# Hyperedge-level measures, as a tidy table

One row per hyperedge. `hg_measures(what = "edges")` reports cardinality
alone; this adds the incident weight, how many other hyperedges a
hyperedge meets, and how large its vertex neighbourhood is — the
hyperedge-side counterparts of degree and neighbourhood size, and the
descriptive layer used to characterise higher-order structure (Coupette
et al. 2024). A temporal hypergraph is evaluated snapshot by snapshot,
with a leading `time` column, so the distribution of hyperedge sizes at
several dates (the paper's Figure 4b) or the neighbourhood size of a
tribunal over time (Figure 5c) come from one call.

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

  A
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
  [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md),
  any hypergraphs `net_hg`, or a
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md).

- what:

  `"edges"` (default) for one row per hyperedge, `"distribution"` for
  the empirical distribution of `measure` across hyperedges, or
  `"summary"` for its mean, standard deviation and quartiles.

- measure:

  Which column `what = "distribution"` and `what = "summary"` describe:
  `"size"` (default), `"weight"`, `"n_incident_edges"` or
  `"n_neighbors"`.

- s:

  Minimum number of shared vertices for another hyperedge to count as
  incident. The default `1` is ordinary incidence; larger values match
  the thresholds used by
  [`hg_edge_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_edge_centrality.md).
  Several values give one block of rows each, with an `s` column.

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

With `what = "edges"`, a base data.frame with one row per hyperedge and
columns `edge` (name), `size` (integer, vertices it contains), `weight`
(numeric, its incidence weights summed), `n_incident_edges` (integer,
other hyperedges sharing at least `s` vertices) and `n_neighbors`
(integer, vertices adjacent to a member without being one). With
`what = "distribution"`, a `hypergraphs_distribution` table with one row
per distinct observed value of `measure`, ascending, with columns
`value`, `n`, `proportion` and `ccdf` — the complementary cumulative
distribution \\P(X \ge value)\\, so the first row's `ccdf` is always 1;
its [`plot()`](https://rdrr.io/r/graphics/plot.default.html) plots the
CCDF. With `what = "summary"`, one row with `n_edges`, `mean`, `sd`,
`min`, `q25`, `median`, `q75` and `max`. Several `s` values add an `s`
column; temporal input adds a leading `time` column, and the summary is
then a `hypergraphs_series` whose
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) plots each
statistic against time.

## References

Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs.
*Philosophical Transactions of the Royal Society A*, 382(2270),
20230141.
[doi:10.1098/rsta.2023.0141](https://doi.org/10.1098/rsta.2023.0141)

## See also

[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
for vertex-level measures,
[`hg_line_graph()`](https://pak.dynasite.org/hypergraphs/reference/hg_line_graph.md)
for the graph whose degrees `n_incident_edges` reports.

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
