# Plot memory-network communities

Visualize communities at the level of physical states or memory nodes
using one of three plot types:

- `type = "physical"` (default):

  Plots the community hypergraph using
  [`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md).
  Each community is represented by a pebble enclosing its physical
  states. States belonging to multiple communities appear within each
  corresponding pebble. Circles represent physical states, with areas
  proportional to their flow. Each circle has a triangle pointing
  towards the most likely next state. Community title boxes display the
  community flow.

- `type = "network"`:

  Plots the physical-state transition network using
  [`cograph::overlay_communities()`](https://sonsoles.me/cograph/reference/overlay_communities.html).
  Directed edges represent transitions and are labelled with their
  probabilities. By default, transitions with probabilities below 0.05
  are omitted. Circle areas are proportional to state flow, and colours
  from the Okabe-Ito palette identify the community containing the
  largest share of each state's flow. Coloured regions enclose the
  states of each community, with overlapping regions indicating shared
  states.

- `type = "states"`:

  Plots the memory-node transition network in the same manner. The
  layout is based on transitions between memory nodes, placing nodes
  from the same community close together. Memory nodes with zero flow
  are omitted unless `show_zero_flow = TRUE`, and the plot title reports
  the number omitted. Edge probability labels are suppressed when the
  network contains more than 20 nodes.

## Usage

``` r
# S3 method for class 'hypergraphs_memory_communities'
plot(x, type = c("physical", "network", "states"), show_zero_flow = FALSE, ...)
```

## Arguments

- x:

  A `hypergraphs_memory_communities` object.

- type:

  Character string specifying the plot type: `"physical"` (default),
  `"network"`, or `"states"`.

- show_zero_flow:

  Logical. If `TRUE`, include memory nodes with zero flow when
  `type = "states"`. Defaults to `FALSE`.

- ...:

  Named graphical arguments used to override the defaults for the
  selected plot type.

  **Physical view
  ([`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md))**

  `layout`

  :   Layout algorithm: `"bipartite"` (default), `"circle"`, `"spring"`,
      or `"fan"`.

  `seed`

  :   Integer random seed for the layout. Defaults to `1`.

  `label_size`

  :   Node label size in millimetres. Use `NULL` to select the size
      automatically.

  `arrow_style`

  :   Position of the next-state triangle relative to the node:
      `"inside"` (default) or `"outside"`.

  `legend_title`

  :   Title of the colour legend. Defaults to `"Community"`.

  **Network and memory-node views
  ([`cograph::overlay_communities()`](https://sonsoles.me/cograph/reference/overlay_communities.html))**

  `layout`

  :   A
      [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
      layout to use instead of the computed node positions.

  `threshold`

  :   Minimum edge weight to display. Defaults to `0.05`.

  `edge_label_style`

  :   Specify `"estimate"` to label edges with transition probabilities
      or `"none"` to omit edge labels.

  `blob_alpha`

  :   Opacity of the coloured community regions. Defaults to `0.15`.

## Value

For `type = "physical"`, a ggplot object that can be printed to display
the plot. For `type = "network"` and `type = "states"`, the object `x`,
invisibly. These two views are drawn using base graphics through
cograph.

## Details

Memory nodes with zero flow are reached only through random jumps (see
[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)).
They do not contribute to the flow of their physical states and are
never shown in the physical view. Their omission from plots does not
affect the tables returned by
[`hg_get.hypergraphs_memory_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.hypergraphs_memory_communities.md).

## Conditions

A `hypergraphs_bad_input` condition is raised by
[`plot.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/plot.net_hg.md)
if it rejects an argument supplied through `...`.

## Examples

``` r
seqs <- list(c("a", "h", "b", "a", "h", "b", "a"),
             c("c", "h", "d", "c", "h", "d", "c"))
comm <- hg_communities(hon(seqs, max_order = 2L), trials = 2L)
plot(comm)

plot(comm, type = "network")

plot(comm, type = "states")
```
