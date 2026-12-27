# Plot a pairwise hypergraph network

Plots a network created by
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
using
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
and the hypergraphs theme for pairwise networks.

## Usage

``` r
# S3 method for class 'net_hg_pairwise'
plot(x, overlay = FALSE, top = 4L, ...)
```

## Arguments

- x:

  An object of class `net_hg_pairwise`, created by
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

- overlay:

  Logical. Overlay the most frequent hyperedge member sets on the
  network. Defaults to `FALSE`.

- top:

  Number of member sets to display when `overlay = TRUE`, in decreasing
  order of frequency. Defaults to `4`.

- ...:

  Named arguments overriding the plotting defaults described below. See
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  for additional plotting options. When `overlay = TRUE`, the plotting
  method supplies the overlay regions, colours, and outlines.

  **Node and edge styles**

  `label_cex`

  :   Size multiplier for node labels with white halos (default `0.8`).

  `labels`

  :   With `FALSE` (default), node labels are drawn by hypergraphs with
      white halos. Set to `TRUE` to use the default labels provided by
      [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html).

  `layout`

  :   Node layout (default `"oval"`).

  `node_fill`

  :   Node fill colour (default `"#B3DDF5"`).

  `node_size`

  :   Node size (default `7.5`).

  `edge_color`

  :   Edge colour (default `"#5A5A5A"`).

  `edge_alpha`

  :   Edge opacity (default `0.55`).

  `edge_width_range`

  :   Minimum and maximum edge widths (default `c(0.4, 6)`). With the
      default `edge_scale_mode = "sqrt"`, edge widths are scaled by the
      square root of their weights.

## Value

`x`, invisibly. The plot is drawn using base graphics via cograph.

## Details

By default, nodes are arranged on an oval and drawn in opaque pale blue
(Okabe-Ito sky blue mixed with white), with subtle borders and node
names surrounded by white halos. Edges are grey, with widths scaled by
the square root of their weights.

The order of nodes around the oval is determined by their angles in a
two-dimensional classical multidimensional scaling of the distances \\1
/ \sqrt{w / \max w}\\, where \\w\\ denotes the edge weight. This places
nodes that share many hyperedges close together and reduces crossings of
high-weight edges.

With `overlay = TRUE`, the most frequent hyperedge member sets are
displayed as shaded regions using
[`cograph::overlay_communities()`](https://sonsoles.me/cograph/reference/overlay_communities.html).
A legend shows the number of hyperedges whose members are exactly those
in each displayed set.

## Examples

``` r
meetings <- data.frame(
  person = c("Alice", "Bob", "Carol", "Alice", "Bob", "Dave", "Eve"),
  meeting = c("m1", "m1", "m1", "m2", "m2", "m3", "m3"))
meeting_network <- pairwise_network(hypergraph(meetings, node = "person",
                                         hyperedge = "meeting"))
plot(meeting_network)
```
