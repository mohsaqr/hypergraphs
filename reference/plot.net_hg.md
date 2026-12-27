# Plot a hypergraph with hyperedges as pebbles

Plots each hyperedge as a smooth, translucent shape enclosing its
members. The shape is constructed by expanding the convex hull of the
members by `padding` and smoothing its boundary. White outlines separate
overlapping hyperedges. Every member is guaranteed to lie inside its
hyperedge's boundary. Hyperedges with a single member are represented by
their node alone.

## Usage

``` r
# S3 method for class 'net_hg'
plot(
  x,
  layout = c("bipartite", "spring", "circle", "fan"),
  center = NULL,
  seed = 1L,
  color_by = NULL,
  linetype_by = NULL,
  labels = TRUE,
  label_size = NULL,
  edge_labels = FALSE,
  edge_label_size = 3,
  dismantled = FALSE,
  ncol = NULL,
  node_size = 2.5,
  detail = 5,
  outline = "white",
  alpha = 0.5,
  linewidth = 1.1,
  padding = 0.045,
  legend_title = NULL,
  node_sizes = NULL,
  direction = NULL,
  arrow_style = c("inside", "outside"),
  node_fill = "#000000",
  arrow_fill = NULL,
  transitions = NULL,
  size_title = NULL,
  titles = NULL,
  title_prefix = "",
  notes = NULL,
  unit = NULL,
  pieces = NULL,
  title_gap = 0.06,
  group = NULL,
  node_groups = NULL,
  type = c("hulls", "incidence", "storyline"),
  sort_by = NULL,
  ...
)
```

## Arguments

- x:

  A `net_hg` object containing at least one hyperedge with two or more
  members. Use
  [`hg_subset()`](https://pak.dynasite.org/hypergraphs/reference/hg_subset.md)
  to select a portion of a large hypergraph before plotting.

- layout:

  Layout algorithm: one of `"bipartite"`, `"spring"`, `"circle"` or
  `"fan"`, or a data frame containing `node`, `x` and `y` columns.

  `"bipartite"` (default) applies the Fruchterman-Reingold algorithm to
  the star expansion, positioning nodes and hyperedges together.
  `"spring"` applies the same algorithm to the clique projection. Both
  force-directed layouts position disconnected components separately
  before packing them into a common frame.

  `"fan"` provides a layered layout for nested sets. Nodes belonging to
  the largest number of sets form the bottom row, with successive rows
  containing nodes belonging to fewer sets. Each node's direction from
  the base is determined by its first principal coordinate computed from
  the sets containing it, so each set extends upward like a petal. Nodes
  specified by `center` are included in the bottom row.

  A data frame supplies fixed node coordinates, allowing the same layout
  to be reused across plots. Hyperedges are positioned at the centroids
  of their members, and the supplied coordinates are used unchanged.

- center:

  Character vector of node names to place at the center of the layout,
  such as outcome states shared by all hyperedges. In the `"bipartite"`
  and `"spring"` layouts, these nodes are fixed on a small central ring
  while the remaining nodes are arranged around them. In the `"circle"`
  layout, they are placed inside the ring of the remaining nodes. Names
  absent from the hypergraph are ignored, allowing the same vector to be
  used with several subsets. An error is raised if none of the names
  matches a node. `NULL` (default) leaves all node positions
  unconstrained. Ignored when `layout` is a data frame.

- seed:

  A whole number that seeds the force-directed layouts (default `1`), so
  that the same hypergraph is plotted the same way each time. Another
  value gives another arrangement of the nodes. The caller's random
  number stream is restored on exit.

- color_by:

  Variable determining hyperedge colors. One of:

  - `NULL` (default): use the recorded frequencies of frequent sets,
    text hyperedges or windows created by
    [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
    as described above. Otherwise, use a single color.

  - `"size"`: hyperedge cardinality, with a separate Okabe-Ito color for
    each size.

  - `"weight"`: hyperedge weights from
    [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
    representing the number of windows associated with each hyperedge.

  - The name of a column in `x$edge_data`.

  - A vector named by hyperedge, or a vector containing one value per
    hyperedge.

  Character and factor values use the Okabe-Ito palette. Numeric values
  use a sequential color scale derived from that palette. Hyperedges
  with missing values are colored gray.

- linetype_by:

  Variable determining the line types of hyperedge outlines, specified
  in the same way as `color_by`. Discrete variables receive a separate
  line type for each value. Numeric values are ranked in decreasing
  order and assigned solid, dashed, dotted, dot-dashed, long-dashed and
  two-dashed lines, respectively. If there are more than six distinct
  values, ranks are divided into six classes. No separate line type
  legend is displayed for numeric values, as the values are shown by the
  color scale.

- labels:

  Node labels: `TRUE` (default) displays node names, `FALSE` omits them,
  and a character vector named by node supplies custom labels.

- label_size:

  Node label size in mm. With `NULL` (default), the size depends on the
  number of labeled nodes, `n`: `3.2` for up to 12 labels, and
  `3.2 * sqrt(12 / n)` thereafter, subject to a minimum of `2.2`,
  reached at 25 labels. This scales the text size according to the area
  available per label. A supplied numeric value is used unchanged. For
  `type = "incidence"`, this argument controls row label size.

- edge_labels:

  Hyperedge labels. For storyline plots, column names are displayed by
  default; use `FALSE` to hide them. For other views, use `FALSE`
  (default) to omit labels, `TRUE` to display hyperedge names, or a
  vector named by hyperedge to supply custom labels.

  In the bipartite layout, labels appear at the positions of their
  hyperedges. In projection layouts, labels are placed just beyond the
  member farthest from the center, away from overlapping hulls.

- edge_label_size:

  Text size of hyperedge labels (default `3`). For dismantled plots with
  long panel titles, reduce `ncol` to provide more space for the titles.

- dismantled:

  Logical. If `TRUE`, draw each hyperedge in a separate panel using
  [`cograph::plot_simplicial()`](https://sonsoles.me/cograph/reference/plot_simplicial.html),
  rather than overlaying all hulls in one plot. Nodes are arranged in a
  circle, with a shape enclosing the members of the selected hyperedge.
  Panel titles identify the members, and panels for counted sets are
  ordered by their counts. The default is `FALSE`. The `edge_labels`
  argument does not apply.

- ncol:

  Number of columns in the panel grid when `dismantled = TRUE`. Defaults
  to a roughly square arrangement.

- node_size:

  Size of node points (default `2.5`).

- detail:

  Amount of boundary detail retained during hull smoothing, expressed as
  the width, in harmonics, of the Gaussian low-pass filter applied to
  the outline. The default (`5`) produces rounded, tapering shapes.
  Smaller values, such as `3`, produce rounder shapes; larger values,
  such as `8`, more closely follow the member positions. Use `Inf` to
  draw the rounded hull without smoothing.

- outline:

  Hyperedge outline color. The default, `"white"`, separates overlapping
  hyperedges with white borders. When `linetype_by` is supplied, the
  default is translucent dark gray to make the different line types
  visible. Use `"fill"` to match each outline to its hyperedge's fill
  color, preferably with a lower `alpha` such as `0.15`. Other color
  specifications are used unchanged.

- alpha:

  Fill opacity (default `0.5`). Outlines are not affected by this
  argument.

- linewidth:

  Width of hyperedge outlines (default `1.1`, or `0.3` when
  `linetype_by` is supplied).

- padding:

  Margin around hyperedge members, expressed as a fraction of the layout
  extent (default `0.045`). Also determines the separation between
  packed components, preventing their hulls from touching and suggesting
  shared membership where none exists.

- legend_title:

  Title of the color legend. Defaults to the name of the variable
  specified by `color_by`.

- node_sizes:

  Numeric values determining node sizes, such as node occurrence counts.
  Supply either a numeric vector named by node or a data frame
  containing node names and their associated values.

  If the data frame contains columns named `node` and `value`, these are
  used. Otherwise, it must contain one character or factor column
  identifying nodes and one numeric column containing values. For
  example, `data.frame(state, trials)` can be used without renaming its
  columns. Every node in the hypergraph must have a non-negative value.
  Names absent from the hypergraph are ignored, allowing the same input
  to be used with several subsets created by
  [`hg_subset()`](https://pak.dynasite.org/hypergraphs/reference/hg_subset.md).

  Without `direction`, nodes are drawn as points whose areas are scaled
  using
  [`ggplot2::scale_size_area()`](https://ggplot2.tidyverse.org/reference/scale_size.html),
  with a maximum size of 7 mm. A size legend is displayed, and node
  labels appear above the points.

  With `direction`, nodes are drawn as circles in data coordinates using
  a fixed 1:1 aspect ratio. The largest circle has a radius of 4% of the
  layout extent. The minimum radius is 30% of the largest radius to keep
  nodes with small values visible. A caption explains the meaning of the
  circle areas and directional markers.

  `NULL` (default) draws nodes as ordinary points.

- direction:

  Weighted transitions used to indicate the most frequent successor of
  each node. Supply a data frame containing `from`, `to` and a numeric
  weight column. The weight column must be named `weight` or be the only
  other numeric column, such as `trials`. Weights represent how often
  `to` follows `from`; weights for repeated pairs are summed.

  Each node receives a triangular marker pointing towards its successor
  with the largest weight, excluding self-transitions. Ties are resolved
  by node name. Nodes without a successor other than themselves receive
  no marker. Rows referring to nodes absent from the hypergraph are
  ignored. Requires `node_sizes`.

- arrow_style:

  Appearance of directional markers. `"inside"` (default) draws a
  triangle inscribed within the node circle, with its apex on the
  circumference facing the successor. `"outside"` extends the circle
  into a pointed tip beyond its circumference. If an outside marker
  points upward, the node label is placed below the circle.

- node_fill:

  Fill color of node circles when both `node_sizes` and `direction` are
  supplied (default black).

- arrow_fill:

  Fill color of the directional markers. `NULL` (default) uses dark
  slate (`"#1F3A44"`) for `arrow_style = "inside"` and `node_fill` for
  `arrow_style = "outside"`.

- transitions:

  Weighted transitions to display as curved arrows between nodes. Supply
  a data frame containing `from`, `to` and a weight column, interpreted
  in the same way as `direction`. Arrow widths vary according to
  transition weights. Self-transitions are represented by small loops
  below the corresponding nodes. Rows referring to nodes absent from the
  hypergraph are ignored.

  If `unit` is supplied, the line width legend is titled with the
  capitalized unit followed by "making the transition". Otherwise, the
  title is "Transition weight".

- size_title:

  Description of the quantity represented by node area, for example
  `"trials with the event"`. Used as the point size legend title and in
  the caption following "Circle area: ". With `NULL` (default), the
  description is the unit followed by "with the event", if a unit is
  available. Otherwise, the caption indicates that circle area is
  proportional to the event value.

- titles:

  Title boxes displayed beside hyperedges, just outside their hulls on
  the side facing away from the center of the plot.

  - `NULL` (default): display the recorded counts for the hypergraphs
    described above, except when `dismantled = TRUE`. Otherwise, omit
    title boxes.

  - `FALSE`: omit title boxes.

  - `TRUE`: display hyperedge names.

  - A numeric variable specified in the same way as `color_by`: display
    hyperedge names and a second line containing the corresponding value
    and `unit`, for example "3,667 trials". Supply an edge metadata
    column name, a vector named by hyperedge or a vector containing one
    value per hyperedge.

  For singleton hyperedges, title boxes are placed beside their nodes.
  Boxes are positioned in decreasing order of value, with ties resolved
  by hyperedge name. A box that would overlap a previously placed box is
  moved below it.

- title_prefix:

  Character string prepended to each hyperedge name in its title box,
  for example `"Mostly "`. Defaults to `""`.

- notes:

  Additional text displayed on a separate line in selected title boxes.
  Supply a character vector named by hyperedge or a data frame with a
  `note` column and hyperedge names in a `hyperedge`, `edge` or `group`
  column. Hyperedges without an associated note receive no additional
  text. Names absent from the hypergraph are ignored. Requires `titles`.

- unit:

  Character string identifying the quantity counted, such as `"trials"`
  or `"steps"`. Used in the color legend title (capitalized, unless
  `legend_title` is supplied), after numeric values in title boxes, and
  in descriptions of node areas and transition weights.

  `NULL` (default) uses the unit recorded in the hypergraph, such as
  `"sequences"` for a
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  object constructed from a clustering. If no unit is recorded, generic
  descriptions are used.

- pieces:

  Arrangement of disconnected components in the bipartite layout.
  `"packed"` (default) lays out each component separately and packs the
  components into a square frame, allocating space in proportion to
  their sizes. `"row"` lays out each component in its own frame as if it
  were plotted separately, then arranges the frames horizontally at
  intervals of 1.4 frame widths. Components are ordered according to
  their most prominent hyperedges (see `titles`). A component containing
  a single node is centered within its frame. This argument applies only
  to the bipartite layout. Using `"row"` with another layout raises an
  error.

- title_gap:

  Distance between each title box and its hyperedge's hull, in layout
  coordinates. The layout spans 0 to 1. Defaults to `0.06`.

- group:

  Character string selecting a single group from the hyperedges' `group`
  attribute, for example `"Cluster 1"` in a
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  object constructed from clustered sequences. Only hyperedges in the
  selected group and their members are plotted. A hypergraph of counted
  sets containing only one group is displayed as that group without
  explicitly supplying this argument.

  For clustered sequences, nodes are sized by the number of sequences in
  the selected group containing them, unless `node_sizes` is supplied.
  Each set is labeled by the states it contains in addition to those
  common to all displayed sets. The common states are listed in the
  subtitle. The plot title identifies the group and its number of
  sequences, `titles` defaults to `FALSE`, and legends are stacked.

  An unknown group name, or a hypergraph without a `group` attribute,
  raises `hypergraphs_bad_input`. `NULL` (default) plots all hyperedges.

- node_groups:

  Group assignments used to distinguish nodes by color and shape. Supply
  a fitted object from
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md),
  [`hg_mmsbm()`](https://pak.dynasite.org/hypergraphs/reference/hg_mmsbm.md)
  or
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md),
  a result from
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
  or
  [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md),
  or a data frame containing a `node` column and a `community`,
  `cluster`, `predicted`, `topic`, `block` or `label` column. Group
  assignments are interpreted in the same way as by
  [`hg_agreement()`](https://pak.dynasite.org/hypergraphs/reference/hg_agreement.md).

  Groups, taken in the natural order of their labels, receive the
  Okabe-Ito colors and a separate point shape. Unassigned nodes are
  drawn as small gray points. Unless `color_by` is supplied, all hulls
  are colored gray to emphasize the node groups. `NULL` (default) draws
  all nodes in the same style.

  Cannot be combined with `node_sizes`, `direction`, `transitions`,
  `dismantled = TRUE` or `outline = "fill"`. Such combinations raise
  `hypergraphs_bad_input`.

- type:

  Plot type. One of `"hulls"` (default), which draws enclosing shapes
  around hyperedge members; `"incidence"`, which displays the incidence
  matrix; or `"storyline"`, which displays ordered hyperedges as columns
  and nodes as lines. See Details.

- sort_by:

  Variable determining column order in incidence and storyline plots.
  For incidence plots, supply one of the following:

  - `NULL` (default): order by the highest member row and then by
    hyperedge name, or by frequency for counted sets as described above.

  - `"size"`: order by hyperedge size.

  - The name of an edge metadata column, such as a date.

  - A vector named by hyperedge, or a vector containing one value per
    hyperedge.

  Numeric values are sorted in decreasing order, as in
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).
  Dates, character values and time variables are sorted in increasing
  order. Time variables include the `start` and `end` times of temporal
  hypergraphs and snapshots, and columns declared as `time` or `end`.
  Ties are resolved using the default ordering.

  For storyline plots, supplied values are always sorted in increasing
  order. `NULL` retains the stored hyperedge order.

- ...:

  Additional named arguments for `type = "storyline"`. No additional
  arguments are accepted for hull or incidence plots.

  **Storylines**

  `top`

  :   Number of nodes to display, selected by decreasing hyperdegree
      (default `8`). Use `NULL` to display all nodes.

  `point_size`

  :   Size of the membership points (default `2.5`).

  `spacing`

  :   Spacing between neighboring node lines. `"even"` (default)
      separates lines by one row. `"strength"` reduces the separation
      between nodes that share more hyperedges, with a minimum
      separation of 0.35 rows for the strongest overlap. Node order
      remains unchanged.

  `width_by`

  :   Variable determining node line widths. `NULL` (default) uses equal
      widths. `"degree"` scales line widths according to the number of
      hyperedges containing each node and displays a legend.

## Value

A `ggplot` object. When `dismantled = TRUE`, the plot is drawn and the
panels are returned invisibly as a gtable if gridExtra is available, or
as a list of `ggplot` objects otherwise. Each displayed hyperedge
containing at least two members receives a separate panel.

When both `node_sizes` and `direction` are supplied, nodes are
represented by polygon layers in data coordinates, with a caption
identifying the quantities represented by circle areas and directional
markers. When only `node_sizes` is supplied, nodes are represented by
points with a size legend. Title boxes, when present, form the final
plot layer.

## Details

The default layout positions the nodes and hyperedges together using the
bipartite star expansion. Giving each hyperedge its own position helps
separate overlapping hulls and provides a location for its label.
Hyperedges can be colored or assigned line types according to their
size, edge metadata or user-supplied values.

By default, hyperedge colors and legend titles reflect frequencies
recorded when the hypergraph was constructed: the counts of frequent
sets, windows in a window hypergraph or occurrences of text hyperedges.
Text hypergraphs and frequent sets identified within several groups also
display a title box beside each hyperedge. Other numeric metadata
columns are used only when explicitly selected, for example
`plot(hg, color_by = "trials", titles = "trials", unit = "trials")`. The
`color_by`, `titles` and `unit` arguments override these defaults.

Node labels are bold with a white halo. Legends appear below the plot,
with color bars measuring 2.5 cm per key and discrete legends containing
at most four keys per row. The plot margins (40, 130, 30 and 130 pt)
accommodate title boxes outside the hulls. To approximate the appearance
of earlier versions, use `alpha = 0.45` and `label_size = 3`. Legend
positions and margins can be changed by adding
[`ggplot2::theme()`](https://ggplot2.tidyverse.org/reference/theme.html)
to the returned plot.

When several hyperedges have identical member sets, as in a hypergraph
constructed from an event log, each distinct set is drawn once and
colored by its frequency. Nodes are sized according to the number of
hyperedges containing them. All hyperedges are drawn separately when
`titles`, `color_by`, `linetype_by`, `edge_labels`, `notes`,
`dismantled` or `node_groups` is used to specify individual hyperedge or
node properties.

Disconnected components are laid out separately and packed into a
roughly square frame. This prevents the repulsion between disconnected
components in a force-directed layout from placing them excessively far
apart and reducing the space available for displaying their internal
structure. Each component retains its relative size within the packed
layout.

With `type = "storyline"`, ordered hyperedges, such as the windows of a
sequence created with `hypergraph_window(collapse = FALSE)`, are
displayed as a storyline. Each hyperedge occupies a column, and the most
frequent nodes are represented by lines that converge at their shared
hyperedges. Columns follow the stored hyperedge order unless `sort_by`
is supplied. The layout follows that of
[`plot.net_temporal_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_temporal_hypergraph.md).
This view accepts `sort_by`, `edge_labels` and the storyline options
supplied through `...`. Use `edge_labels = FALSE` to hide column names.

With `type = "incidence"`, the incidence matrix is displayed as an
UpSet-style plot. Rows represent nodes, columns represent hyperedges,
and vertical bars connect the members of each hyperedge. Rows are
ordered by decreasing hyperdegree, which is also shown by a bar to the
right of each row. Columns are ordered by `sort_by`, when supplied, and
then by their highest member row, bringing hyperedges that share the
most frequent nodes together.

For counted sets (`group`, `top` or `min_share`), the bar above each
column shows the number of hyperedges represented by the set (such as
steps or sessions). Columns are ordered by this count unless `sort_by`
is supplied. When sets are counted within several groups, the bars show
each set's share of its group, allowing comparison between groups of
different sizes. For other hypergraphs, the bars show hyperedge sizes
when these vary.

Empty incidence matrix cells are represented by gray points when the
matrix contains at most 20,000 cells. Every hyperedge occupies a
separate column, including repeated member sets. The figure grows
linearly with the number of hyperedges, providing an alternative when
overlapping hulls become difficult to distinguish. This view accepts
`color_by`, `legend_title`, `labels`, `edge_labels` (the column names),
`label_size` and `edge_label_size`. Discrete values of `color_by` are
distinguished by both color and point shape. Row and column label sizes
are specified in mm and default to 8 and 7 pt, respectively.

## Conditions

Raises `hypergraphs_bad_input` in the following cases:

- An invalid selector or layout.

- An invalid value of `alpha`, `padding`, `linewidth`, `node_size`,
  `detail`, `outline`, `dismantled`, `ncol` or `seed`.

- An unsupported argument.

- A `node_sizes` specification with missing nodes or negative values.

- A `direction` or `transitions` data frame without `from`, `to` and a
  non-negative numeric weight column.

- `direction` supplied without `node_sizes`.

- Non-numeric values supplied through a selector in `titles`.

- `notes` supplied without titles.

- An invalid value of `unit`, `title_prefix` or `title_gap`.

- `pieces = "row"` combined with a layout other than `"bipartite"`.

- Node overlays or titles combined with `dismantled = TRUE`.

- Hull-specific arguments other than those listed in Details supplied
  with `type = "incidence"`.

- `sort_by` supplied with `type = "hulls"`.

## Examples

``` r
dat <- data.frame(
  member = c("a", "b", "c", "b", "c", "d", "d", "e", "f"),
  event = c("e1", "e1", "e1", "e2", "e2", "e2", "e3", "e3", "e4")
)
hg <- hypergraph_membership(dat, node = "member", hyperedge = "event")
plot(hg, color_by = "size", edge_labels = TRUE)

plot(hg, detail = Inf, outline = "fill", alpha = 0.15)

plot(hg, center = c("b", "c"))

plot(hg, dismantled = TRUE)

plot(hg, type = "incidence", edge_labels = TRUE)


# the windows of one sequence, in order, as a storyline
steps <- list(c("plan", "monitor", "discuss", "plan", "adapt", "monitor",
                "discuss", "consensus"))
windows <- hypergraph_window(steps, window = 3, collapse = FALSE)
plot(windows, type = "storyline", top = NULL)


# tribunals in claims against Argentina, one column per tribunal by date
tribunals <- hypergraph_membership(icsid_tribunals, node = "arbitrator",
                              hyperedge = "case")
argentina <- hg_subset(tribunals,
                       where = list(respondent = "Argentine Republic"),
                       component = "largest")
plot(argentina, type = "incidence", color_by = "economic_sector",
     sort_by = "constituted")


# disconnected pieces are laid out separately and packed
apart <- hypergraph_membership(
  data.frame(member = c("a", "b", "c", "b", "c", "d", "x", "y", "z"),
             event = c("e1", "e1", "e1", "e2", "e2", "e2", "e3", "e3", "e3")),
  node = "member", hyperedge = "event"
)
plot(apart, color_by = "size")


# circles sized by how often each node occurs, pointing where it goes next
counts <- c(a = 40, b = 25, c = 12, d = 30, e = 5, f = 2)
moves <- data.frame(from = c("a", "b", "c", "d", "d", "e"),
                    to = c("b", "c", "a", "e", "b", "f"),
                    weight = c(20, 9, 4, 8, 3, 1))
plot(hg, node_sizes = counts, direction = moves,
     size_title = "occurrences of the node")

plot(hg, node_sizes = counts, direction = moves, transitions = moves,
     arrow_style = "outside")


# groups of events with their trial counts: named, the count colors the
# pebbles and writes a title box per group; points sized by how many trials
# contain each event
members <- data.frame(
  group = c("Hint", "Hint", "Hint", "Question", "Question", "Question"),
  state = c("Wrong", "Hint", "Retry", "Wrong", "Question", "Retry"),
  trials = c(120, 120, 120, 80, 80, 80)
)
trial_groups <- hypergraph_membership(members, node = "state",
                                      hyperedge = "group")
event_trials <- data.frame(state = c("Wrong", "Hint", "Question", "Retry"),
                           trials = c(200, 120, 80, 190))
plot(trial_groups, color_by = "trials", titles = "trials", unit = "trials",
     node_sizes = event_trials)
```
