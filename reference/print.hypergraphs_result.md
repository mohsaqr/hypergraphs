# Print an estimator result

Prints a one-line description of the result and its main settings,
followed by the first rows of the default table returned by
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).

## Usage

``` r
# S3 method for class 'hypergraphs_result'
hg_get(x, ...)

# S3 method for class 'hypergraphs_result'
print(x, n = 10L, ...)

# S3 method for class 'hypergraphs_result'
plot(x, y, what = c("states", "passage_time"), state = NULL, type = NULL, ...)
```

## Arguments

- x:

  A result returned by
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
  [`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md),
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
  [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md),
  [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md),
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md),
  [`hg_landscape()`](https://pak.dynasite.org/hypergraphs/reference/hg_landscape.md)
  or
  [`hg_qanalysis()`](https://pak.dynasite.org/hypergraphs/reference/hg_qanalysis.md).

- ...:

  Ignored by [`print()`](https://rdrr.io/r/base/print.html). To extract
  data with
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
  use the table selection and filtering arguments of the underlying fit.
  The following arguments are available for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html):

  `combined`

  :   For persistence diagrams, q-analysis and Markov order plots with
      both panels, `TRUE` (default) combines the panels into a single
      plot. Use `FALSE` to return a list of separate plots.

  `panel`

  :   For
      [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
      select both panels (`"both"`, the default), the information
      criteria (`"ic"`) or the permutation results (`"permutation"`).

  `dims`

  :   For
      [`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md),
      two embedding dimensions to plot. Defaults to `c(1, 2)`.

  `top`

  :   For
      [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md),
      the maximum number of contexts to display. Defaults to `15`.

  `title`

  :   Optional title for a
      [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)
      plot or a passage-time heatmap.

  `value_size`

  :   Text size of the values displayed in a passage-time heatmap.
      Defaults to `2.5`. Other styling arguments are described in
      [`cograph::plot_heatmap()`](https://sonsoles.me/cograph/reference/plot_heatmap.html).
      The method sets the colors, value precision, axis titles and
      legend title.

  Higher-order network plots, Markov state panels, barcodes and
  persistence landscapes do not accept additional arguments.

- n:

  Number of table rows to print. Defaults to `10`.

- y:

  Unused.

- what:

  For a Markov stability result, select `"states"` (default) to display
  a bar plot for each measure, or `"passage_time"` to display a heatmap
  of mean first-passage times, with rows representing starting states.

- state:

  For a higher-order network returned by
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md), the
  states whose memory nodes are plotted. Use `NULL` (default) to include
  all states.

- type:

  For persistent homology, select `"barcode"` (default) or `"diagram"`
  to display the Betti curve alongside the persistence diagram.
  Additional arguments, such as `combined`, can be supplied through
  `...`. For
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
  select `"ic"` (default) or `"likelihood"`.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.

For persistent homology,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
ggplot barcode by default. Each bar represents a feature and extends
from its birth to its death along the filtration. Each homological
dimension has a separate panel, with the longest bars at the top.
Features that persist until the end of the filtration are indicated by
arrows. Decreasing filtrations, such as clique or count filtrations
starting at the largest weight or count, are displayed from left to
right on a logarithmic axis when all filtration values are positive.

For a persistence landscape,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
ggplot showing all landscapes that are not identically zero,
distinguished by color and line type.

For a Markov stability result,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
ggplot.

For a higher-order network returned by
[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
ggplot heatmap of transition probabilities. Rows represent memory nodes,
grouped by their final state and ordered by memory length. Columns
represent possible next states, and each cell displays the corresponding
transition probability. Differences between rows within the same state
indicate how the preceding path affects the distribution of the next
state.

For all other results, the plot is produced by the corresponding
estimator's plotting method.

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
print(hon(seqs, max_order = 2), n = 3)
#> Higher-order network: 5 states, 7 nodes, 8 rules
#>   (highest order 2, min_freq 1, 4 sequences)
#>         path   from to count probability from_order to_order
#>       a -> b      a  b     4         1.0          1        2
#>  a -> b -> c a -> b  c     4         1.0          2        1
#>       b -> c      b  c     4         0.5          1        1
#> ... 5 more rows
```
