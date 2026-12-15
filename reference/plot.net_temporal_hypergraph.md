# Plot a temporal hypergraph

Plots the snapshot that
[`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md)
takes at `at` as a hypergraph, with
[`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md):
the hyperedges active then, as hulls by default or as the incidence
matrix with `type = "incidence"`. The snapshot keeps the hyperedge
attributes and the data's names for nodes and hyperedges, so `color_by`
can name an attribute and the legends use the data's words.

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
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md).

- at:

  Snapshot time; defaults to the end of observation. Not used by the
  storyline.

- mode:

  Snapshot mode passed to
  [`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md).
  With neither `at` nor `mode` given, the plot shows every hyperedge of
  the observation, the cumulative snapshot at its end. With `at` given,
  the default is `"active"`, the hyperedges active at `at`. Not used by
  the storyline.

- type:

  `"hulls"` (default) or `"incidence"` plot the snapshot at `at` (see
  [`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md));
  `"storyline"` plots the whole history.

- top:

  For `type = "storyline"`: the number of nodes with the most hyperedges
  to plot as lines (default `8`, one Okabe-Ito colour each; ties broken
  by name), or `NULL` for every node.

- start, end:

  For `type = "storyline"`: plot only the hyperedges that begin in this
  period, as dates for a calendar hypergraph or numbers on its clock.
  `NULL` (default) leaves the period open.

- ...:

  For `"hulls"` or `"incidence"`, style the snapshot with the options in
  [`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md).
  For `"storyline"`, use the four options below with `top`, `start` and
  `end`.

  **Snapshots**

  `color_by`

  :   Attribute or vector assigning colours to hyperedges.

  `labels`

  :   Show node names (`TRUE`, default), hide them (`FALSE`) or supply
      replacement labels named by node.

  `legend_title`

  :   Override the colour key title.

  `layout`

  :   Hull layout, such as `"bipartite"` (default) or `"circle"`.

  **Storylines**

  `edge_labels`

  :   Label each column with the hyperedge and its start time (`TRUE`,
      default). Pass `FALSE` to hide the labels.

  `point_size`

  :   Size of the membership points (default `2.5`).

  `spacing`

  :   Keep neighbouring lines one row apart (`"even"`, default) or bring
      them closer when the nodes share more hyperedges (`"strength"`).
      The strongest overlap reduces the gap to 0.35 rows. The order
      stays fixed.

  `width_by`

  :   Use equal line widths (`NULL`, default) or make lines wider for
      nodes in more hyperedges and add a legend (`"degree"`).

## Value

A ggplot object.

## Details

`type = "storyline"` plots the whole history instead (Tanahashi and Ma
2012). Each of the `top` nodes with the most hyperedges is a line, from
its first hyperedge to its last, and each hyperedge is a column, in
order of its start, where a grey bar gathers the lines of its members
among the plotted nodes. The columns are spaced by order, not by elapsed
time, and are labelled with the hyperedge and its start. Lines are
ordered by the barycentre rule of Sugiyama, Tagawa and Toda (1981):
along the columns the members of each hyperedge move to the median of
their current rows, and the ordering is refined over repeated sweeps,
keeping the one with the fewest line crossings. Each line takes an
Okabe-Ito colour and its points a shape, and the legend names the nodes
in decreasing order of their number of hyperedges. Eight colours and
nine shapes cycle, so up to 72 lines differ in their pair of colour and
shape.

## Conditions

`hypergraphs_bad_input` when the snapshot holds no hyperedge (for
`"hulls"`, none of two or more members), when no hyperedge begins
between `start` and `end`, for an invalid `top`, for `at`, `mode` or an
argument of
[`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md)
with `type = "storyline"`, for `top`, `start` or `end` with another
type, and as
[`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md)
raises it.

## References

Tanahashi, Y., & Ma, K.-L. (2012). Design considerations for optimizing
storyline visualizations. *IEEE Transactions on Visualization and
Computer Graphics*, 18(12), 2679-2688.
[doi:10.1109/TVCG.2012.212](https://doi.org/10.1109/TVCG.2012.212)

Sugiyama, K., Tagawa, S., & Toda, M. (1981). Methods for visual
understanding of hierarchical system structures. *IEEE Transactions on
Systems, Man, and Cybernetics*, 11(2), 109-125.
[doi:10.1109/TSMC.1981.4308636](https://doi.org/10.1109/TSMC.1981.4308636)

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
