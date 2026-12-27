# Plot a temporal hypergraph

Plots a snapshot of a temporal hypergraph or displays its history as a
storyline.

## Usage

``` r
# S3 method for class 'net_temporal_hypergraph'
plot(
  x,
  at = NULL,
  mode = c("active", "cumulative"),
  type = c("hulls", "incidence", "storyline"),
  top = 8L,
  start = NULL,
  end = NULL,
  ...
)
```

## Arguments

- x:

  A
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md)
  object.

- at:

  Time at which to take the snapshot. Defaults to the end of the
  observation period. Not used for storylines.

- mode:

  Snapshot mode passed to
  [`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md).
  If neither `at` nor `mode` is supplied, the cumulative snapshot at the
  end of the observation period is plotted, including all observed
  hyperedges. If `at` is supplied, the default is `"active"`, which
  includes only hyperedges active at that time. Not used for storylines.

- type:

  Plot type. One of `"hulls"` (default) or `"incidence"` for a snapshot
  (see
  [`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md)),
  or `"storyline"` for the temporal history.

- top:

  For `type = "storyline"`, the number of nodes with the most hyperedges
  to display. Defaults to `8`, providing a distinct Okabe-Ito colour for
  each node. Ties are broken by node name. Use `NULL` to display all
  nodes.

- start, end:

  For `type = "storyline"`, the bounds of the period within which
  hyperedges must begin to be included in the plot. Supply dates for a
  calendar hypergraph or numeric values on the hypergraph's time scale.
  `NULL` (default) leaves the corresponding bound unrestricted.

- ...:

  Additional plotting arguments. For `"hulls"` and `"incidence"`,
  arguments are passed to
  [`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md).
  For `"storyline"`, the following storyline options are available.

  **Snapshots**

  `color_by`

  :   A hyperedge attribute or a vector specifying hyperedge colours.

  `labels`

  :   Whether to display node names (`TRUE`, default) or omit them
      (`FALSE`), or a named vector of replacement labels indexed by node
      name.

  `legend_title`

  :   Replacement title for the colour legend.

  `layout`

  :   Hull layout, such as `"bipartite"` (default) or `"circle"`.

  **Storylines**

  `edge_labels`

  :   Whether to label each column with its hyperedge name and start
      time (`TRUE`, default). Use `FALSE` to omit the labels.

  `point_size`

  :   Size of the hyperedge membership points (default `2.5`).

  `spacing`

  :   With `"even"` (default), neighbouring lines are spaced one row
      apart. With `"strength"`, neighbouring lines are closer together
      when their nodes share more hyperedges. The strongest overlap
      reduces the spacing to 0.35 rows. The line order is unchanged.

  `width_by`

  :   Use equal line widths (`NULL`, default) or vary line width
      according to the number of hyperedges to which each node belongs
      (`"degree"`). The latter adds a legend.

## Value

A ggplot object.

## Details

For `type = "hulls"` or `type = "incidence"`, a snapshot is obtained
using
[`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md)
and plotted using
[`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md).
Hyperedge attributes and the original node and hyperedge names are
retained. Hyperedges can therefore be coloured by an attribute using
`color_by`, and the original names are used in the legends.

For `type = "storyline"`, each of the `top` nodes with the most
hyperedges is represented by a line extending from its first to its last
hyperedge. Each column represents a hyperedge, ordered by start time. A
grey bar connects the plotted members of each hyperedge. Columns are
equally spaced regardless of the elapsed time between hyperedges and are
labelled with the hyperedge name and start time.

The vertical order of the lines is determined using the barycentre rule.
At each column, members of the corresponding hyperedge are moved towards
the median of their current row positions. The ordering is refined over
repeated sweeps, retaining the arrangement with the fewest line
crossings.

Each node is represented by a line in an Okabe-Ito colour and a
corresponding point shape. Eight colours and nine shapes are recycled,
providing up to 72 distinct colour and shape combinations. The legend
lists nodes in decreasing order of their number of hyperedges.

## Conditions

Raises `hypergraphs_bad_input` if:

- The snapshot contains no hyperedges, or, for `type = "hulls"`, no
  hyperedges with at least two members.

- No hyperedges begin within the period specified by `start` and `end`.

- `top` is invalid.

- `at`, `mode` or an argument of
  [`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md)
  is supplied with `type = "storyline"`.

- `top`, `start` or `end` is supplied with a snapshot plot type.

- [`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md)
  raises this condition.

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
plot(thg, at = 2.5)

plot(thg, at = 2.5, type = "incidence", edge_labels = TRUE)

plot(thg, type = "storyline")
```
