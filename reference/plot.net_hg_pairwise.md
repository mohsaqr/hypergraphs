# Plot the pairwise network of a hypergraph

Plots the network returned by
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
with
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
in the hypergraphs theme for pairwise networks: the nodes on an oval,
opaque pale blue (Okabe-Ito sky blue mixed with white) with a faint
border and their names inside with a white halo, and grey edges whose
width grows with the square root of their weight. The nodes are ordered
around the oval by their angle in a two-dimensional classical scaling
(Gower 1966) of the distances \\1 / \sqrt{w / \max w}\\, so nodes that
share many hyperedges sit close together and few thick edges cross the
oval.

## Usage

``` r
# S3 method for class 'net_hg_pairwise'
plot(x, overlay = FALSE, top = 4L, ...)
```

## Arguments

- x:

  A `net_hg_pairwise` from
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

- overlay:

  Logical. Draw the most frequent sets of the hypergraph over the
  network. Default `FALSE`.

- top:

  With `overlay = TRUE`, the number of sets drawn, most frequent first.
  Default `4`.

- ...:

  Named options override the defaults below. See
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  for further drawing options. With `overlay = TRUE`, the plot supplies
  the regions, colours and outlines.

  **Node and link styles**

  `label_cex`

  :   Size multiplier for the haloed node labels (default `0.8`).

  `labels`

  :   With `FALSE` (default), the package draws node names with a halo.
      Set `TRUE` to use the labels drawn by
      [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html).

  `layout`

  :   Node layout (default `"oval"`).

  `node_fill`

  :   Node fill colour (default `"#B3DDF5"`).

  `node_size`

  :   Node size (default `7.5`).

  `edge_color`

  :   Link colour (default `"#5A5A5A"`).

  `edge_alpha`

  :   Link opacity (default `0.55`).

  `edge_width_range`

  :   Minimum and maximum widths (default `c(0.4, 6)`). The default
      `edge_scale_mode = "sqrt"` scales widths by the square root of the
      weight.

## Value

`x`, invisibly. cograph plots with base graphics.

## Details

With `overlay = TRUE` the most frequent sets of nodes of the hypergraph
are drawn over the network as shaded regions
([`cograph::overlay_communities()`](https://sonsoles.me/cograph/reference/overlay_communities.html)),
with a key giving the number of hyperedges that hold exactly each set.

## References

Gower, J. C. (1966). Some distance properties of latent root and vector
methods used in multivariate analysis. *Biometrika*, 53(3-4), 325-338.
[doi:10.1093/biomet/53.3-4.325](https://doi.org/10.1093/biomet/53.3-4.325)

## Examples

``` r
meetings <- data.frame(
  person = c("Alice", "Bob", "Carol", "Alice", "Bob", "Dave", "Eve"),
  meeting = c("m1", "m1", "m1", "m2", "m2", "m3", "m3"))
meeting_network <- pairwise_network(hypergraph(meetings, node = "person",
                                         hyperedge = "meeting"))
plot(meeting_network)
```
